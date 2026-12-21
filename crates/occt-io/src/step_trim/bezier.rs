//! Exact homogeneous Bézier decomposition, blossom extraction, degree elevation,
//! and subdivision shared by multi-span lifting, seam checks, volume, and hull guards.

use super::{MAX_DEGREE, finite, invalid, valid_weight};
use occt_core::{KernelResult, NurbsSurfaceData, encode_knot_multiplicities};
use occt_math::{BBox3, Point3, Vec3};

pub(super) const KNOT_TOL: f64 = 1e-12;

/// Homogeneous 3D point `(w * x, w * y, w * z, w)` with `w > 0`.
#[derive(Debug, Clone, Copy, Default)]
pub(super) struct HPoint {
    pub v: Vec3,
    pub w: f64,
}

impl HPoint {
    pub(super) fn from_point(p: Point3, w: f64) -> Self {
        Self {
            v: Vec3::new(p.x * w, p.y * w, p.z * w),
            w,
        }
    }

    pub(super) fn lerp(self, other: Self, alpha: f64) -> Self {
        let beta = 1.0 - alpha;
        Self {
            v: self.v * beta + other.v * alpha,
            w: self.w * beta + other.w * alpha,
        }
    }

    pub(super) fn midpoint(self, other: Self) -> Self {
        Self {
            v: Vec3::new(
                self.v.x.midpoint(other.v.x),
                self.v.y.midpoint(other.v.y),
                self.v.z.midpoint(other.v.z),
            ),
            w: self.w.midpoint(other.w),
        }
    }

    pub(super) fn project(self) -> Option<Point3> {
        if !valid_weight(self.w) {
            return None;
        }
        let inv = 1.0 / self.w;
        let p = Point3::new(self.v.x * inv, self.v.y * inv, self.v.z * inv);
        finite(p).then_some(p)
    }

    pub(super) fn project_unchecked(self) -> Point3 {
        let inv = 1.0 / self.w;
        Point3::new(self.v.x * inv, self.v.y * inv, self.v.z * inv)
    }

    pub(super) fn scaled(self, factor: f64) -> Self {
        Self {
            v: self.v * factor,
            w: self.w * factor,
        }
    }

    pub(super) fn is_valid(self) -> bool {
        self.v.is_finite() && valid_weight(self.w)
    }
}

/// Stack-allocated homogeneous rational Bézier curve of degree `<= MAX_DEGREE`.
#[derive(Debug, Clone, Copy)]
pub(super) struct HCurve {
    pub degree: usize,
    pub start: f64,
    pub end: f64,
    pub poles: [HPoint; MAX_DEGREE + 1],
}

impl HCurve {
    pub(super) fn as_slice(&self) -> &[HPoint] {
        &self.poles[..=self.degree]
    }

    pub(super) fn as_mut_slice(&mut self) -> &mut [HPoint] {
        &mut self.poles[..=self.degree]
    }

    pub(super) fn split_half(&self) -> (Self, Self) {
        let p = self.degree;
        let mid = self.start.midpoint(self.end);
        let mut work = self.poles;
        let mut left = [HPoint::default(); MAX_DEGREE + 1];
        let mut right = [HPoint::default(); MAX_DEGREE + 1];
        left[0] = work[0];
        right[p] = work[p];
        for i in 1..=p {
            for j in 0..=p - i {
                work[j] = work[j].midpoint(work[j + 1]);
            }
            left[i] = work[0];
            right[p - i] = work[p - i];
        }
        (
            Self {
                degree: p,
                start: self.start,
                end: mid,
                poles: left,
            },
            Self {
                degree: p,
                start: mid,
                end: self.end,
                poles: right,
            },
        )
    }

    pub(super) fn elevate_to(&mut self, target: usize) {
        while self.degree < target {
            let d = self.degree;
            let mut next = [HPoint::default(); MAX_DEGREE + 1];
            next[0] = self.poles[0];
            let denom = (d + 1) as f64;
            for (i, slot) in next.iter_mut().enumerate().take(d + 1).skip(1) {
                let alpha = i as f64 / denom;
                *slot = self.poles[i].lerp(self.poles[i - 1], alpha);
            }
            next[d + 1] = self.poles[d];
            self.poles = next;
            self.degree = d + 1;
        }
    }

    pub(super) fn eval_point(&self, t: f64) -> Option<Point3> {
        let s = if self.end > self.start {
            ((t - self.start) / (self.end - self.start)).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let mut work = self.poles;
        for i in 1..=self.degree {
            for j in 0..=self.degree - i {
                work[j] = work[j].lerp(work[j + 1], s);
            }
        }
        work[0].project()
    }
}

/// One rational Bézier surface span with precomputed homogeneous poles.
#[derive(Debug, Clone)]
pub(super) struct BezierPatch {
    pub deg_u: usize,
    pub deg_v: usize,
    pub u: [f64; 2],
    pub v: [f64; 2],
    /// Row-major `poles[i * (deg_v + 1) + j]` for `0 <= i <= deg_u`, `0 <= j <= deg_v`.
    pub poles: Vec<HPoint>,
}

impl BezierPatch {
    #[inline]
    pub(super) fn pole(&self, i: usize, j: usize) -> HPoint {
        self.poles[i * (self.deg_v + 1) + j]
    }

    pub(super) fn bbox3(&self) -> KernelResult<BBox3> {
        let first = self.poles[0]
            .project()
            .ok_or_else(|| invalid("surface pole has invalid weight or coordinate"))?;
        let mut bbox = BBox3::from_point(first);
        for pole in &self.poles[1..] {
            let p = pole
                .project()
                .ok_or_else(|| invalid("surface pole has invalid weight or coordinate"))?;
            bbox.expand_point(p);
        }
        Ok(bbox)
    }

    /// Exact homogeneous de Casteljau split at `(u_mid, v_mid)` returning `[00, 10, 01, 11]`.
    pub(super) fn split_quad(&self) -> [Self; 4] {
        // Every interpolated component stays within the parent range. Hoist
        // the overflow check out of the quadratic de Casteljau loops.
        let limit = f64::MAX * 0.5;
        if self.poles.iter().all(|p| {
            p.w.abs() <= limit
                && p.v.x.abs() <= limit
                && p.v.y.abs() <= limit
                && p.v.z.abs() <= limit
        }) {
            self.split_quad_with(|a, b| HPoint {
                v: (a.v + b.v) * 0.5,
                w: (a.w + b.w) * 0.5,
            })
        } else {
            self.split_quad_with(HPoint::midpoint)
        }
    }

    fn split_quad_with(&self, midpoint: impl Fn(HPoint, HPoint) -> HPoint) -> [Self; 4] {
        let (du, dv) = (self.deg_u, self.deg_v);
        let nu = du + 1;
        let nv = dv + 1;
        let um = self.u[0].midpoint(self.u[1]);
        let vm = self.v[0].midpoint(self.v[1]);

        let mut u_left = vec![HPoint::default(); nu * nv];
        let mut u_right = vec![HPoint::default(); nu * nv];
        let mut work = [HPoint::default(); MAX_DEGREE + 1];
        for j in 0..nv {
            for (i, slot) in work.iter_mut().enumerate().take(nu) {
                *slot = self.poles[i * nv + j];
            }
            u_left[j] = work[0];
            u_right[du * nv + j] = work[du];
            for step in 1..=du {
                for i in 0..=du - step {
                    work[i] = midpoint(work[i], work[i + 1]);
                }
                u_left[step * nv + j] = work[0];
                u_right[(du - step) * nv + j] = work[du - step];
            }
        }

        let split_v = |mut v_lo: Vec<HPoint>| -> (Vec<HPoint>, Vec<HPoint>) {
            let mut v_hi = vec![HPoint::default(); nu * nv];
            let mut row = [HPoint::default(); MAX_DEGREE + 1];
            for i in 0..nu {
                let off = i * nv;
                row[..nv].copy_from_slice(&v_lo[off..off + nv]);
                v_hi[off + dv] = row[dv];
                for step in 1..=dv {
                    for j in 0..=dv - step {
                        row[j] = midpoint(row[j], row[j + 1]);
                    }
                    v_lo[off + step] = row[0];
                    v_hi[off + (dv - step)] = row[dv - step];
                }
            }
            (v_lo, v_hi)
        };

        let (p00, p01) = split_v(u_left);
        let (p10, p11) = split_v(u_right);
        [
            Self {
                deg_u: du,
                deg_v: dv,
                u: [self.u[0], um],
                v: [self.v[0], vm],
                poles: p00,
            },
            Self {
                deg_u: du,
                deg_v: dv,
                u: [um, self.u[1]],
                v: [self.v[0], vm],
                poles: p10,
            },
            Self {
                deg_u: du,
                deg_v: dv,
                u: [self.u[0], um],
                v: [vm, self.v[1]],
                poles: p01,
            },
            Self {
                deg_u: du,
                deg_v: dv,
                u: [um, self.u[1]],
                v: [vm, self.v[1]],
                poles: p11,
            },
        ]
    }

    /// Evaluates `(point, dS/du, dS/dv)` in a single pass using Bernstein polynomials.
    pub(super) fn eval_point_and_d1(&self, u: f64, v: f64) -> (Point3, Vec3, Vec3) {
        let du_len = self.u[1] - self.u[0];
        let dv_len = self.v[1] - self.v[0];
        let s = ((u - self.u[0]) / du_len).clamp(0.0, 1.0);
        let t = ((v - self.v[0]) / dv_len).clamp(0.0, 1.0);
        let (bu, dbu) = bernstein_and_d1(self.deg_u, s);
        let (bv, dbv) = bernstein_and_d1(self.deg_v, t);
        let nv = self.deg_v + 1;
        let (mut a00, mut a10, mut a01) = (Vec3::ZERO, Vec3::ZERO, Vec3::ZERO);
        let (mut w00, mut w10, mut w01) = (0.0, 0.0, 0.0);
        for i in 0..=self.deg_u {
            let off = i * nv;
            let bu_i = bu[i];
            let dbu_i = dbu[i];
            for j in 0..nv {
                let hp = self.poles[off + j];
                let bv_j = bv[j];
                let dbv_j = dbv[j];
                let b00 = bu_i * bv_j;
                let b10 = dbu_i * bv_j;
                let b01 = bu_i * dbv_j;
                a00 = a00 + hp.v * b00;
                a10 = a10 + hp.v * b10;
                a01 = a01 + hp.v * b01;
                w00 += hp.w * b00;
                w10 += hp.w * b10;
                w01 += hp.w * b01;
            }
        }
        let inv_w = 1.0 / w00;
        let p = a00 * inv_w;
        let su = (a10 - p * w10) * (inv_w / du_len);
        let sv = (a01 - p * w01) * (inv_w / dv_len);
        (Point3::new(p.x, p.y, p.z), su, sv)
    }

    /// Evaluates the corner derivatives from the three nonzero Bernstein terms.
    pub(super) fn corner_d1(&self, end_u: bool, end_v: bool) -> (Vec3, Vec3) {
        let row = self.deg_v + 1;
        let i = if end_u { self.deg_u } else { 0 };
        let j = if end_v { self.deg_v } else { 0 };
        let index = i * row + j;
        let corner = self.poles[index];
        let inv_w = corner.w.recip();
        let point = corner.v * inv_w;
        let derivative = |stride, degree, at_end, [lo, hi]: [f64; 2]| {
            if degree == 0 {
                return Vec3::ZERO;
            }
            let (before, after) = if at_end {
                (self.poles[index - stride], corner)
            } else {
                (corner, self.poles[index + stride])
            };
            let degree = degree as f64;
            let delta = after.v * degree - before.v * degree;
            let dw = after.w * degree - before.w * degree;
            (delta - point * dw) * (inv_w / (hi - lo))
        };
        (
            derivative(row, self.deg_u, end_u, self.u),
            derivative(1, self.deg_v, end_v, self.v),
        )
    }
}

/// Cached Bézier patch decomposition of a clamped rational NURBS surface.
#[derive(Debug, Clone)]
pub(super) struct SurfaceBezierGrid {
    pub deg_u: usize,
    pub deg_v: usize,
    pub knots_u: Vec<f64>,
    pub knots_v: Vec<f64>,
    pub patches: Vec<BezierPatch>,
    pub n_u: usize,
    pub n_v: usize,
}

impl SurfaceBezierGrid {
    pub(super) fn from_nurbs(data: &NurbsSurfaceData) -> KernelResult<Self> {
        let (deg_u, deg_v) = (data.degree_u, data.degree_v);
        let nu = data.control_grid.len();
        let nv = data.control_grid[0].len();
        let weight_scale = data
            .weights
            .iter()
            .flatten()
            .copied()
            .fold(0.0_f64, f64::max);
        if !valid_weight(weight_scale) {
            return Err(invalid("surface weights must be finite and positive"));
        }

        // Fast zero-insertion path for single-span Bézier surfaces.
        if nu == deg_u + 1 && nv == deg_v + 1 {
            let u0 = data.knots_u[deg_u];
            let u1 = data.knots_u[nu];
            let v0 = data.knots_v[deg_v];
            let v1 = data.knots_v[nv];
            let mut poles = Vec::with_capacity(nu * nv);
            for i in 0..nu {
                for j in 0..nv {
                    let hp = HPoint::from_point(
                        data.control_grid[i][j],
                        data.weights[i][j] / weight_scale,
                    );
                    if !hp.is_valid() {
                        return Err(invalid("surface control point overflow or invalid weight"));
                    }
                    poles.push(hp);
                }
            }
            return Ok(Self {
                deg_u,
                deg_v,
                knots_u: vec![u0, u1],
                knots_v: vec![v0, v1],
                patches: vec![BezierPatch {
                    deg_u,
                    deg_v,
                    u: [u0, u1],
                    v: [v0, v1],
                    poles,
                }],
                n_u: 1,
                n_v: 1,
            });
        }

        let (unique_u, mult_u) = encode_knot_multiplicities(&data.knots_u);
        let (unique_v, mult_v) = encode_knot_multiplicities(&data.knots_v);
        let mut grid: Vec<Vec<HPoint>> = (0..nu)
            .map(|i| {
                (0..nv)
                    .map(|j| {
                        HPoint::from_point(
                            data.control_grid[i][j],
                            data.weights[i][j] / weight_scale,
                        )
                    })
                    .collect()
            })
            .collect();
        let mut ku = data.knots_u.clone();
        for idx in 1..unique_u.len() - 1 {
            let target = unique_u[idx];
            let missing = deg_u.saturating_sub(mult_u[idx]);
            for _ in 0..missing {
                insert_knot_rows(&mut ku, &mut grid, deg_u, target)?;
            }
        }
        let mut kv = data.knots_v.clone();
        for idx in 1..unique_v.len() - 1 {
            let target = unique_v[idx];
            let missing = deg_v.saturating_sub(mult_v[idx]);
            for _ in 0..missing {
                insert_knot_cols(&mut kv, &mut grid, deg_v, target)?;
            }
        }

        let n_u = unique_u.len() - 1;
        let n_v = unique_v.len() - 1;
        let expected_u = n_u * deg_u + 1;
        let expected_v = n_v * deg_v + 1;
        if grid.len() != expected_u || grid.iter().any(|row| row.len() != expected_v) {
            return Err(invalid(
                "surface Bezier decomposition produced unexpected grid size",
            ));
        }

        let mut patches = Vec::with_capacity(n_u * n_v);
        for su in 0..n_u {
            let u0 = unique_u[su];
            let u1 = unique_u[su + 1];
            for sv in 0..n_v {
                let v0 = unique_v[sv];
                let v1 = unique_v[sv + 1];
                let mut poles = Vec::with_capacity((deg_u + 1) * (deg_v + 1));
                for row in &grid[su * deg_u..=(su + 1) * deg_u] {
                    for &hp in &row[sv * deg_v..=(sv + 1) * deg_v] {
                        if !hp.is_valid() {
                            return Err(invalid("decomposed Bezier pole is invalid"));
                        }
                        poles.push(hp);
                    }
                }
                patches.push(BezierPatch {
                    deg_u,
                    deg_v,
                    u: [u0, u1],
                    v: [v0, v1],
                    poles,
                });
            }
        }

        Ok(Self {
            deg_u,
            deg_v,
            knots_u: unique_u,
            knots_v: unique_v,
            patches,
            n_u,
            n_v,
        })
    }

    #[inline]
    pub(super) fn is_single_span(&self) -> bool {
        self.n_u == 1 && self.n_v == 1
    }

    #[inline]
    pub(super) fn patch(&self, su: usize, sv: usize) -> &BezierPatch {
        &self.patches[su * self.n_v + sv]
    }

    #[inline]
    pub(super) fn u_domain(&self) -> [f64; 2] {
        [self.knots_u[0], self.knots_u[self.n_u]]
    }

    #[inline]
    pub(super) fn v_domain(&self) -> [f64; 2] {
        [self.knots_v[0], self.knots_v[self.n_v]]
    }

    #[inline]
    pub(super) fn span_for(&self, u: f64, v: f64) -> (usize, usize) {
        (find_span(&self.knots_u, u), find_span(&self.knots_v, v))
    }

    #[inline]
    pub(super) fn point_and_d1(&self, u: f64, v: f64) -> (Point3, Vec3, Vec3) {
        let (su, sv) = self.span_for(u, v);
        self.patch(su, sv).eval_point_and_d1(u, v)
    }
}

fn find_span(unique: &[f64], value: f64) -> usize {
    let last = unique.len() - 2;
    if value <= unique[0] {
        return 0;
    }
    if value >= unique[last + 1] {
        return last;
    }
    let mut lo = 0;
    let mut hi = unique.len() - 1;
    while hi - lo > 1 {
        let mid = (lo + hi) / 2;
        if value < unique[mid] {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    lo.min(last)
}

fn locate_knot_insert(knots: &[f64], degree: usize, u: f64) -> KernelResult<(usize, usize)> {
    let n = knots.len() - degree - 1;
    let mut span = degree;
    while span + 1 < n && knots[span + 1] <= u + KNOT_TOL {
        span += 1;
    }
    while span > degree && knots[span] > u + KNOT_TOL {
        span -= 1;
    }
    let mut mult = 0;
    let mut i = span;
    loop {
        if (knots[i] - u).abs() <= KNOT_TOL {
            mult += 1;
        } else {
            break;
        }
        if i == 0 {
            break;
        }
        i -= 1;
    }
    if span + 1 >= knots.len() || mult >= degree {
        return Err(invalid("knot insertion index out of range"));
    }
    Ok((span, mult))
}

fn insert_knot_rows(
    knots: &mut Vec<f64>,
    grid: &mut Vec<Vec<HPoint>>,
    degree: usize,
    u: f64,
) -> KernelResult<()> {
    let (k, s) = locate_knot_insert(knots, degree, u)?;
    let n = grid.len();
    let nv = grid[0].len();
    let mut next = vec![vec![HPoint::default(); nv]; n + 1];
    let start = k - degree + 1;
    let end = k - s;
    for i in 0..start {
        next[i].copy_from_slice(&grid[i]);
    }
    for i in start..=end {
        let denom = knots[i + degree] - knots[i];
        if denom <= 0.0 {
            return Err(invalid("degenerate knot span during U insertion"));
        }
        let alpha = (u - knots[i]) / denom;
        for j in 0..nv {
            next[i][j] = grid[i - 1][j].lerp(grid[i][j], alpha);
        }
    }
    for i in end + 1..=n {
        next[i].copy_from_slice(&grid[i - 1]);
    }
    knots.insert(k + 1, u);
    *grid = next;
    Ok(())
}

fn insert_knot_cols(
    knots: &mut Vec<f64>,
    grid: &mut [Vec<HPoint>],
    degree: usize,
    v: f64,
) -> KernelResult<()> {
    let (k, s) = locate_knot_insert(knots, degree, v)?;
    let nv = grid[0].len();
    let start = k - degree + 1;
    let end = k - s;
    let mut alphas = [0.0; MAX_DEGREE + 1];
    for i in start..=end {
        let denom = knots[i + degree] - knots[i];
        if denom <= 0.0 {
            return Err(invalid("degenerate knot span during V insertion"));
        }
        alphas[i - start] = (v - knots[i]) / denom;
    }
    let mut row_out = vec![HPoint::default(); nv + 1];
    for row in grid.iter_mut() {
        row_out[..start].copy_from_slice(&row[..start]);
        for i in start..=end {
            row_out[i] = row[i - 1].lerp(row[i], alphas[i - start]);
        }
        row_out[end + 1..=nv].copy_from_slice(&row[end..nv]);
        row.resize(nv + 1, HPoint::default());
        row.copy_from_slice(&row_out);
    }
    knots.insert(k + 1, v);
    Ok(())
}

/// Evaluates degree-`deg` Bernstein polynomials and their first derivatives at `t in [0, 1]`.
pub(super) fn bernstein_and_d1(
    deg: usize,
    t: f64,
) -> ([f64; MAX_DEGREE + 1], [f64; MAX_DEGREE + 1]) {
    let mut b = [0.0; MAX_DEGREE + 1];
    let mut db = [0.0; MAX_DEGREE + 1];
    let s = 1.0 - t;
    b[0] = 1.0;
    for r in 1..=deg {
        if r == deg {
            // Snapshot degree-(deg - 1) basis for exact derivative formula.
            let d = deg as f64;
            db[0] = -d * b[0];
            for i in 1..deg {
                db[i] = d * (b[i - 1] - b[i]);
            }
            db[deg] = d * b[deg - 1];
        }
        let mut saved = 0.0;
        for slot in b.iter_mut().take(r) {
            let cur = *slot;
            *slot = saved + s * cur;
            saved = t * cur;
        }
        b[r] = saved;
    }
    (b, db)
}

mod chain;
pub(super) use chain::{assemble_bezier_chain, subcurve_bezier};

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn subdividing_uses_the_robust_midpoint_values_at_every_scale() {
        for scale in [f64::from_bits(1), 1.0, f64::MAX] {
            let patch = BezierPatch {
                deg_u: 3,
                deg_v: 2,
                u: [0.0, 1.0],
                v: [0.0, 1.0],
                poles: (0..12)
                    .map(|i| HPoint {
                        v: Vec3::new(
                            (0.125 + f64::from(i) / 24.0) * scale,
                            (0.5 - f64::from(i) / 18.0) * scale,
                            (-f64::from(i) / 12.0) * scale,
                        ),
                        w: 1.0 - f64::from(i) / 24.0,
                    })
                    .collect(),
            };
            for (fast, robust) in patch
                .split_quad()
                .iter()
                .zip(patch.split_quad_with(HPoint::midpoint))
            {
                assert_eq!(fast.u, robust.u);
                assert_eq!(fast.v, robust.v);
                for (a, b) in fast.poles.iter().zip(robust.poles) {
                    assert_eq!(a.v, b.v);
                    assert_eq!(a.w, b.w);
                }
            }
        }
    }
}
