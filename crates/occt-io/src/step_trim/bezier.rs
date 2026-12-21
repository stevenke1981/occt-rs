//! Exact homogeneous Bézier decomposition, blossom extraction, degree elevation,
//! and subdivision shared by multi-span lifting, seam checks, volume, and hull guards.

use super::{MAX_DEGREE, finite, invalid, valid_weight};
use occt_core::{KernelResult, NurbsCurveData, NurbsSurfaceData, encode_knot_multiplicities};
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
                    work[i] = work[i].midpoint(work[i + 1]);
                }
                u_left[step * nv + j] = work[0];
                u_right[(du - step) * nv + j] = work[du - step];
            }
        }

        let split_v = |grid: &[HPoint]| -> (Vec<HPoint>, Vec<HPoint>) {
            let mut v_lo = vec![HPoint::default(); nu * nv];
            let mut v_hi = vec![HPoint::default(); nu * nv];
            let mut row = [HPoint::default(); MAX_DEGREE + 1];
            for i in 0..nu {
                let off = i * nv;
                row[..nv].copy_from_slice(&grid[off..off + nv]);
                v_lo[off] = row[0];
                v_hi[off + dv] = row[dv];
                for step in 1..=dv {
                    for j in 0..=dv - step {
                        row[j] = row[j].midpoint(row[j + 1]);
                    }
                    v_lo[off + step] = row[0];
                    v_hi[off + (dv - step)] = row[dv - step];
                }
            }
            (v_lo, v_hi)
        };

        let (p00, p01) = split_v(&u_left);
        let (p10, p11) = split_v(&u_right);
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

/// Extracts the exact homogeneous rational Bézier segment of `curve` on `[a, b]`
/// using de Boor blossom evaluation on the single knot span containing `a.midpoint(b)`.
/// Preserves the caller's global `weight_scale` so adjacent segments share weights.
pub(super) fn subcurve_bezier(
    curve: &NurbsCurveData,
    a: f64,
    b: f64,
    weight_scale: f64,
) -> KernelResult<HCurve> {
    let p = curve.degree;
    if p == 0 || p > MAX_DEGREE || !valid_weight(weight_scale) {
        return Err(invalid("invalid curve degree or weight scale for subcurve"));
    }
    let n = curve.control_points.len();
    let mut poles = [HPoint::default(); MAX_DEGREE + 1];
    if n == p + 1 && a <= curve.knots[p] + KNOT_TOL && b >= curve.knots[n] - KNOT_TOL {
        for (i, slot) in poles.iter_mut().enumerate().take(p + 1) {
            *slot = HPoint::from_point(curve.control_points[i], curve.weights[i] / weight_scale);
        }
        return Ok(HCurve {
            degree: p,
            start: curve.knots[p],
            end: curve.knots[n],
            poles,
        });
    }
    let mid = a.midpoint(b);
    let span = occt_core::find_knot_span(n, p, mid, &curve.knots);
    let lo = curve.knots[span];
    let hi = curve.knots[span + 1];
    if hi <= lo {
        return Err(invalid("zero-width knot span during subcurve extraction"));
    }
    let ta = a.clamp(lo, hi);
    let tb = b.clamp(lo, hi);
    if tb <= ta {
        return Err(invalid("degenerate subcurve parameter interval"));
    }
    let mut base_poles = [HPoint::default(); MAX_DEGREE + 1];
    for (i, slot) in base_poles.iter_mut().enumerate().take(p + 1) {
        let idx = span - p + i;
        *slot = HPoint::from_point(curve.control_points[idx], curve.weights[idx] / weight_scale);
    }
    for (i, out) in poles.iter_mut().enumerate().take(p + 1) {
        let mut scratch = base_poles;
        for r in 1..=p {
            let t = if r <= p - i { ta } else { tb };
            for j in (r..=p).rev() {
                let idx = span - p + j;
                let left = curve.knots[idx];
                let right = curve.knots[idx + p + 1 - r];
                let denom = right - left;
                let alpha = (t - left) / denom;
                scratch[j] = scratch[j - 1].lerp(scratch[j], alpha);
            }
        }
        *out = scratch[p];
    }
    Ok(HCurve {
        degree: p,
        start: ta,
        end: tb,
        poles,
    })
}

/// Converts a sequence of homogeneous Bézier curves (already sharing degree `D`
/// and continuous endpoint weights) over `[0, 1]` into one `NurbsCurveData`.
pub(super) fn assemble_bezier_chain(segments: &[HCurve], eps: f64) -> KernelResult<NurbsCurveData> {
    if segments.is_empty() {
        return Err(invalid("cannot assemble empty curve chain"));
    }
    let degree = segments[0].degree;
    if segments.len() == 1 {
        let seg = &segments[0];
        let max_w = seg.as_slice().iter().map(|p| p.w).fold(0.0_f64, f64::max);
        if !valid_weight(max_w) {
            return Err(invalid("lifted curve has invalid weight scale"));
        }
        let mut control_points = Vec::with_capacity(degree + 1);
        let mut weights = Vec::with_capacity(degree + 1);
        for hp in seg.as_slice() {
            let p = hp
                .project()
                .ok_or_else(|| invalid("lifted curve control point is non-finite"))?;
            let w = hp.w / max_w;
            if !valid_weight(w) {
                return Err(invalid("lifted curve weight is invalid"));
            }
            control_points.push(p);
            weights.push(w);
        }
        let knots = [0.0, 1.0]
            .into_iter()
            .flat_map(|t| std::iter::repeat_n(t, degree + 1))
            .collect();
        return Ok(NurbsCurveData {
            degree,
            knots,
            control_points,
            weights,
        });
    }

    let mut scaled_poles = Vec::with_capacity(1 + segments.len() * degree);
    let mut knots = Vec::with_capacity(degree * (segments.len() + 1) + 2);
    knots.extend(std::iter::repeat_n(0.0, degree + 1));

    let mut prev_end = segments[0].poles[degree];
    scaled_poles.extend_from_slice(segments[0].as_slice());

    let mut max_w = prev_end.w;
    for hp in segments[0].as_slice() {
        max_w = max_w.max(hp.w);
    }

    for seg in &segments[1..] {
        let start = seg.poles[0];
        if !valid_weight(start.w) || !valid_weight(prev_end.w) {
            return Err(invalid("lifted curve junction has invalid weight"));
        }
        let junction_a = prev_end
            .project()
            .ok_or_else(|| invalid("lifted curve junction point is invalid"))?;
        let junction_b = start
            .project()
            .ok_or_else(|| invalid("lifted curve junction point is invalid"))?;
        let coord_scale = junction_a
            .x
            .abs()
            .max(junction_a.y.abs())
            .max(junction_a.z.abs())
            .max(1.0);
        if junction_a.distance(junction_b) > eps.max(1e-9 * coord_scale) {
            return Err(invalid(
                "lifted curve spans are discontinuous at surface knot",
            ));
        }
        let factor = prev_end.w / start.w;
        if !valid_weight(factor) {
            return Err(invalid("lifted curve junction weight ratio is invalid"));
        }
        knots.extend(std::iter::repeat_n(seg.start, degree));
        for hp in &seg.poles[1..=degree] {
            let s = hp.scaled(factor);
            if !s.is_valid() {
                return Err(invalid("lifted curve pole overflowed during assembly"));
            }
            max_w = max_w.max(s.w);
            scaled_poles.push(s);
        }
        prev_end = seg.poles[degree].scaled(factor);
    }
    knots.extend(std::iter::repeat_n(1.0, degree + 1));

    if !valid_weight(max_w) {
        return Err(invalid("assembled lifted curve has invalid global weight"));
    }
    if knots
        .windows(2)
        .any(|w| w[0] != w[1] && w[1] - w[0] <= KNOT_TOL)
    {
        return Err(invalid(
            "assembled lifted curve has knots closer than 1e-12",
        ));
    }

    let mut control_points = Vec::with_capacity(scaled_poles.len());
    let mut weights = Vec::with_capacity(scaled_poles.len());
    for hp in scaled_poles {
        let p = hp
            .project()
            .ok_or_else(|| invalid("assembled lifted curve pole is invalid"))?;
        let w = hp.w / max_w;
        if !valid_weight(w) {
            return Err(invalid("assembled lifted curve weight is invalid"));
        }
        control_points.push(p);
        weights.push(w);
    }
    Ok(NurbsCurveData {
        degree,
        knots,
        control_points,
        weights,
    })
}
