//! Shared rational NURBS data contracts and evaluators (used by `occt-geom` and `occt-io`).

use std::f64::consts::{FRAC_PI_2, TAU};
use std::ops::Index;

use occt_math::{Ax1, Point3, Trsf, Vec3};

use crate::{Curve3d, KernelError, KernelResult, ParamRange, Surface, UvRange};

/// Owned rational NURBS 3D curve data for serialization (STEP AP214) and affine transforms.
#[derive(Debug, Clone, PartialEq)]
pub struct NurbsCurveData {
    pub degree: usize,
    pub knots: Vec<f64>,
    pub control_points: Vec<Point3>,
    pub weights: Vec<f64>,
}

impl NurbsCurveData {
    #[must_use]
    pub fn is_rational(&self) -> bool {
        let Some(&w0) = self.weights.first() else {
            return false;
        };
        self.weights.iter().any(|&w| (w - w0).abs() > 1e-12)
    }

    /// Run-length encodes `knots` into `(unique_knots, multiplicities)` per ISO 10303-21.
    #[must_use]
    pub fn knots_with_multiplicities(&self) -> (Vec<f64>, Vec<usize>) {
        encode_knot_multiplicities(&self.knots)
    }
}

/// Owned rational NURBS tensor-product surface data for serialization (STEP AP214) and transforms.
#[derive(Debug, Clone, PartialEq)]
pub struct NurbsSurfaceData {
    pub degree_u: usize,
    pub degree_v: usize,
    pub knots_u: Vec<f64>,
    pub knots_v: Vec<f64>,
    pub control_grid: Vec<Vec<Point3>>,
    pub weights: Vec<Vec<f64>>,
}

impl NurbsSurfaceData {
    #[must_use]
    pub fn is_rational(&self) -> bool {
        let Some(first_row) = self.weights.first() else {
            return false;
        };
        let Some(&w0) = first_row.first() else {
            return false;
        };
        self.weights
            .iter()
            .flatten()
            .any(|&w| (w - w0).abs() > 1e-12)
    }

    #[must_use]
    pub fn knots_u_with_multiplicities(&self) -> (Vec<f64>, Vec<usize>) {
        encode_knot_multiplicities(&self.knots_u)
    }

    #[must_use]
    pub fn knots_v_with_multiplicities(&self) -> (Vec<f64>, Vec<usize>) {
        encode_knot_multiplicities(&self.knots_v)
    }
}

/// Tensor product of a profile curve with the segment `C(u) + v * direction`
/// for `v` in `v_range` (linear extrusion of NURBS data).
#[must_use]
pub fn extruded_nurbs_surface_data(
    profile: &NurbsCurveData,
    direction: Vec3,
    v_range: ParamRange,
) -> Option<NurbsSurfaceData> {
    if profile.control_points.is_empty()
        || profile.weights.len() != profile.control_points.len()
        || profile.knots.len() != profile.control_points.len() + profile.degree + 1
        || !v_range.start.is_finite()
        || !v_range.end.is_finite()
        || v_range.length() <= 0.0
    {
        return None;
    }
    Some(NurbsSurfaceData {
        degree_u: profile.degree,
        degree_v: 1,
        knots_u: profile.knots.clone(),
        knots_v: vec![v_range.start, v_range.start, v_range.end, v_range.end],
        control_grid: profile
            .control_points
            .iter()
            .map(|p| vec![*p + direction * v_range.start, *p + direction * v_range.end])
            .collect(),
        weights: profile.weights.iter().map(|w| vec![*w, *w]).collect(),
    })
}

/// Tensor product of a profile curve with its circular orbits about `axis`
/// for azimuths in `u_range` (surface of revolution of NURBS data). Each
/// orbit is split into rational quadratic arcs of at most a quarter turn.
#[must_use]
pub fn revolved_nurbs_surface_data(
    profile: &NurbsCurveData,
    axis: Ax1,
    u_range: ParamRange,
) -> Option<NurbsSurfaceData> {
    let sweep = u_range.length();
    if profile.control_points.is_empty()
        || profile.weights.len() != profile.control_points.len()
        || profile.knots.len() != profile.control_points.len() + profile.degree + 1
        || !sweep.is_finite()
        || sweep <= 1e-12
        || sweep > TAU + 1e-9
    {
        return None;
    }
    let segments = ((sweep / FRAC_PI_2).ceil() as usize).clamp(1, 4);
    let step = sweep / segments as f64;
    let weight = (0.5 * step).cos();
    let at = |k: usize| u_range.lerp(k as f64 / segments as f64);
    let mut orbits: Vec<Vec<Point3>> = Vec::with_capacity(profile.control_points.len());
    let mut orbit_weights: Vec<Vec<f64>> = Vec::with_capacity(profile.control_points.len());
    for (&p, &wp) in profile.control_points.iter().zip(&profile.weights) {
        let axial = axis.origin + axis.direction * ((p - axis.origin).dot(axis.direction.as_vec()));
        let rot = |theta: f64| Trsf::rotation(axis, theta).apply_point(p);
        let mut pts = Vec::with_capacity(2 * segments + 1);
        let mut wts = Vec::with_capacity(2 * segments + 1);
        pts.push(rot(at(0)));
        wts.push(wp);
        for k in 0..segments {
            let mid = rot(0.5 * (at(k) + at(k + 1)));
            pts.push(axial + (mid - axial) * (1.0 / weight));
            wts.push(wp * weight);
            pts.push(rot(at(k + 1)));
            wts.push(wp);
        }
        orbits.push(pts);
        orbit_weights.push(wts);
    }
    let mut knots_u = Vec::with_capacity(2 * segments + 4);
    knots_u.extend(std::iter::repeat_n(u_range.start, 3));
    for k in 1..segments {
        knots_u.push(at(k));
        knots_u.push(at(k));
    }
    knots_u.extend(std::iter::repeat_n(u_range.end, 3));
    Some(NurbsSurfaceData {
        degree_u: 2,
        degree_v: profile.degree,
        knots_u,
        knots_v: profile.knots.clone(),
        control_grid: (0..2 * segments + 1)
            .map(|i| orbits.iter().map(|o| o[i]).collect())
            .collect(),
        weights: (0..2 * segments + 1)
            .map(|i| orbit_weights.iter().map(|w| w[i]).collect())
            .collect(),
    })
}

/// Run-length encodes a non-decreasing knot vector into `(unique_knots, multiplicities)`.
#[must_use]
pub fn encode_knot_multiplicities(knots: &[f64]) -> (Vec<f64>, Vec<usize>) {
    let mut unique: Vec<f64> = Vec::new();
    let mut mults: Vec<usize> = Vec::new();
    for &k in knots {
        if let Some((_, last_m)) = unique
            .last()
            .zip(mults.last_mut())
            .filter(|(last_k, _)| (k - **last_k).abs() <= 1e-12)
        {
            *last_m += 1;
            continue;
        }
        unique.push(k);
        mults.push(1);
    }
    (unique, mults)
}

/// Expands ISO 10303-21 `(unique_knots, multiplicities)` into a flat knot vector.
pub fn decode_knot_multiplicities(knots: &[f64], mults: &[usize]) -> KernelResult<Vec<f64>> {
    if knots.len() != mults.len() || knots.is_empty() {
        return Err(KernelError::InvalidParameter {
            context: "decode_knot_multiplicities",
            detail: "knots and multiplicities must be non-empty and equal length".to_owned(),
        });
    }
    let total: usize = mults.iter().sum();
    let mut out = Vec::with_capacity(total);
    for (&k, &m) in knots.iter().zip(mults) {
        if !k.is_finite() || m == 0 {
            return Err(KernelError::InvalidParameter {
                context: "decode_knot_multiplicities",
                detail: "knot must be finite and multiplicity >= 1".to_owned(),
            });
        }
        out.extend(std::iter::repeat_n(k, m));
    }
    Ok(out)
}

/// Validates a B-spline knot vector for `n_ctrl` control points and `degree`.
pub fn validate_nurbs_knots(
    knots: &[f64],
    n_ctrl: usize,
    degree: usize,
    ctx: &'static str,
) -> KernelResult<()> {
    if degree == 0 {
        return Err(KernelError::InvalidParameter {
            context: ctx,
            detail: "degree must be >= 1".to_owned(),
        });
    }
    if n_ctrl <= degree {
        return Err(KernelError::InvalidParameter {
            context: ctx,
            detail: format!("control point count ({n_ctrl}) must exceed degree ({degree})"),
        });
    }
    let expected = n_ctrl + degree + 1;
    if knots.len() != expected {
        return Err(KernelError::InvalidParameter {
            context: ctx,
            detail: format!("expected {expected} knots, got {}", knots.len()),
        });
    }
    for w in knots.windows(2) {
        if !w[0].is_finite() || !w[1].is_finite() || w[1] < w[0] {
            return Err(KernelError::InvalidParameter {
                context: ctx,
                detail: "knots must be finite and non-decreasing".to_owned(),
            });
        }
    }
    if knots[n_ctrl] <= knots[degree] {
        return Err(KernelError::InvalidParameter {
            context: ctx,
            detail: "knot vector has zero-length active domain".to_owned(),
        });
    }
    Ok(())
}

/// Binary search for knot span index `i` such that `knots[i] <= u < knots[i + 1]`.
#[must_use]
pub fn find_knot_span(n_ctrl: usize, degree: usize, u: f64, knots: &[f64]) -> usize {
    if n_ctrl <= degree || !u.is_finite() {
        return degree;
    }
    let n = n_ctrl - 1;
    if u >= knots[n + 1] {
        return n;
    }
    if u <= knots[degree] {
        return degree;
    }
    let mut low = degree;
    let mut high = n + 1;
    let mut mid = (low + high) / 2;
    while u < knots[mid] || u >= knots[mid + 1] {
        if u < knots[mid] {
            high = mid;
        } else {
            low = mid;
        }
        mid = (low + high) / 2;
    }
    mid
}

const STACK_WIDTH: usize = 8;

#[derive(Debug)]
enum BasisStorage<const ROWS: usize> {
    Inline([[f64; STACK_WIDTH]; ROWS]),
    Heap([Vec<f64>; ROWS]),
}

/// B-spline basis values indexed by derivative order, with row zero for the basis itself.
#[derive(Debug)]
pub struct BasisDerivatives<const ROWS: usize> {
    width: usize,
    values: BasisStorage<ROWS>,
}

impl<const ROWS: usize> BasisDerivatives<ROWS> {
    /// Iterates over the rows in increasing derivative order.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = &[f64]> {
        (0..ROWS).map(|k| &self[k])
    }
}

impl<const ROWS: usize> Index<usize> for BasisDerivatives<ROWS> {
    type Output = [f64];

    fn index(&self, index: usize) -> &Self::Output {
        match &self.values {
            BasisStorage::Inline(rows) => &rows[index][..self.width],
            BasisStorage::Heap(rows) => &rows[index],
        }
    }
}

/// Evaluates a fixed number of basis derivative rows, including the order-zero row.
/// For degrees through seven, all working storage and output rows stay on the stack.
///
/// # Panics
///
/// Panics if `ROWS` is zero.
#[must_use]
pub fn eval_basis_ders_fixed<const ROWS: usize>(
    span: usize,
    u: f64,
    p: usize,
    knots: &[f64],
) -> BasisDerivatives<ROWS> {
    assert!(ROWS > 0, "the order-zero basis row is required");
    let width = p + 1;
    let values = if width <= STACK_WIDTH {
        let mut rows = [[0.0; STACK_WIDTH]; ROWS];
        compute_basis_ders(span, u, p, knots, &mut rows);
        BasisStorage::Inline(rows)
    } else {
        let mut rows = std::array::from_fn(|_| vec![0.0; width]);
        compute_basis_ders(span, u, p, knots, &mut rows);
        BasisStorage::Heap(rows)
    };
    BasisDerivatives { width, values }
}

/// Computes non-vanishing B-spline basis functions and derivatives up to `order` (Piegl & Tiller Alg. A2.3).
#[must_use]
pub fn eval_basis_ders(
    span: usize,
    u: f64,
    p: usize,
    order: usize,
    knots: &[f64],
) -> Vec<Vec<f64>> {
    let mut ders = vec![vec![0.0; p + 1]; order + 1];
    compute_basis_ders(span, u, p, knots, &mut ders);
    ders
}

fn compute_basis_ders(
    span: usize,
    u: f64,
    p: usize,
    knots: &[f64],
    ders: &mut [impl AsMut<[f64]>],
) {
    const STACK_CELLS: usize = STACK_WIDTH * (STACK_WIDTH + 4);

    let n = (ders.len() - 1).min(p);
    let width = p + 1;
    let scratch_len = width * (width + 4);
    // Keep the working table and recurrence rows on the stack for common degrees.
    let mut stack = [0.0; STACK_CELLS];
    let mut heap;
    let scratch = if width <= STACK_WIDTH {
        &mut stack[..scratch_len]
    } else {
        heap = vec![0.0; scratch_len];
        &mut heap
    };
    let (ndu, scratch) = scratch.split_at_mut(width * width);
    let (left, scratch) = scratch.split_at_mut(width);
    let (right, a) = scratch.split_at_mut(width);
    ndu[0] = 1.0;

    for j in 1..=p {
        left[j] = u - knots[span + 1 - j];
        right[j] = knots[span + j] - u;
        let mut saved = 0.0;
        for r in 0..j {
            let denom = right[r + 1] + left[j - r];
            ndu[j * width + r] = denom;
            let temp = if denom.abs() > 1e-15 {
                ndu[r * width + j - 1] / denom
            } else {
                0.0
            };
            ndu[r * width + j] = saved + right[r + 1] * temp;
            saved = left[j - r] * temp;
        }
        ndu[j * width + j] = saved;
    }

    for (slot, row) in ders[0].as_mut().iter_mut().zip(ndu.chunks_exact(width)) {
        *slot = row[p];
    }

    if n == 0 {
        return;
    }
    for r in 0..=p {
        let mut prev = 0;
        let mut next = width;
        a[0] = 1.0;
        for k in 1..=n {
            let mut d = 0.0;
            let rk = r as isize - k as isize;
            let pk = p - k;
            let denom_row = (pk + 1) * width;
            if r >= k {
                let denom = ndu[denom_row + rk as usize];
                a[next] = if denom.abs() > 1e-15 {
                    a[prev] / denom
                } else {
                    0.0
                };
                d = a[next] * ndu[rk as usize * width + pk];
            }
            let j1 = if rk >= -1 { 1usize } else { (-rk) as usize };
            let j2 = if r <= pk + 1 { k - 1 } else { p - r };
            for j in j1..=j2 {
                let row = (rk + j as isize) as usize;
                let denom = ndu[denom_row + row];
                a[next + j] = if denom.abs() > 1e-15 {
                    (a[prev + j] - a[prev + j - 1]) / denom
                } else {
                    0.0
                };
                d += a[next + j] * ndu[row * width + pk];
            }
            if r <= pk {
                let denom = ndu[denom_row + r];
                a[next + k] = if denom.abs() > 1e-15 {
                    -a[prev + k - 1] / denom
                } else {
                    0.0
                };
                d += a[next + k] * ndu[r * width + pk];
            }
            ders[k].as_mut()[r] = d;
            std::mem::swap(&mut prev, &mut next);
        }
    }

    let mut factor = p as f64;
    for (k, row) in ders.iter_mut().enumerate().take(n + 1).skip(1) {
        for cell in row.as_mut().iter_mut().take(p + 1) {
            *cell *= factor;
        }
        factor *= (p - k) as f64;
    }
}

/// Evaluatable `Curve3d` backed by [`NurbsCurveData`] (used by `occt-io` STEP import).
#[derive(Debug, Clone, PartialEq)]
pub struct RawNurbsCurve3d {
    data: NurbsCurveData,
    domain: ParamRange,
}

impl RawNurbsCurve3d {
    pub fn try_new(data: NurbsCurveData) -> KernelResult<Self> {
        let n = data.control_points.len();
        validate_nurbs_knots(&data.knots, n, data.degree, "RawNurbsCurve3d::try_new")?;
        if data.weights.len() != n || data.weights.iter().any(|w| !w.is_finite() || *w <= 0.0) {
            return Err(KernelError::InvalidParameter {
                context: "RawNurbsCurve3d::try_new",
                detail: "weights must match control points and be positive".to_owned(),
            });
        }
        let domain = ParamRange::try_new(data.knots[data.degree], data.knots[n])?;
        Ok(Self { data, domain })
    }

    fn eval_h<const ROWS: usize>(&self, u: f64) -> ([Vec3; 3], [f64; 3]) {
        let uc = self.domain.clamp(u);
        let p = self.data.degree;
        let span = find_knot_span(self.data.control_points.len(), p, uc, &self.data.knots);
        let ders = eval_basis_ders_fixed::<ROWS>(span, uc, p, &self.data.knots);
        let mut a = [Vec3::ZERO; 3];
        let mut w = [0.0; 3];
        for (k, row) in ders.iter().enumerate() {
            for (j, &basis) in row.iter().enumerate().take(p + 1) {
                let idx = span - p + j;
                let cp = self.data.control_points[idx];
                let b = basis * self.data.weights[idx];
                a[k] = a[k] + Vec3::new(cp.x * b, cp.y * b, cp.z * b);
                w[k] += b;
            }
        }
        (a, w)
    }
}

impl Curve3d for RawNurbsCurve3d {
    fn domain(&self) -> ParamRange {
        self.domain
    }

    fn point(&self, t: f64) -> Point3 {
        let (a, w) = self.eval_h::<1>(t);
        let inv = 1.0 / w[0];
        Point3::new(a[0].x * inv, a[0].y * inv, a[0].z * inv)
    }

    fn d1(&self, t: f64) -> Vec3 {
        let (a, w) = self.eval_h::<2>(t);
        let c0 = a[0] / w[0];
        (a[1] - c0 * w[1]) / w[0]
    }

    fn d2(&self, t: f64) -> Vec3 {
        let (a, w) = self.eval_h::<3>(t);
        let c0 = a[0] / w[0];
        let c1 = (a[1] - c0 * w[1]) / w[0];
        (a[2] - c1 * (2.0 * w[1]) - c0 * w[2]) / w[0]
    }

    fn nurbs_curve_data(&self) -> Option<NurbsCurveData> {
        Some(self.data.clone())
    }
}

/// Evaluatable `Surface` backed by [`NurbsSurfaceData`] (used by `occt-io` STEP import).
#[derive(Debug, Clone, PartialEq)]
pub struct RawNurbsSurface {
    data: NurbsSurfaceData,
    domain: UvRange,
}

impl RawNurbsSurface {
    pub fn try_new(data: NurbsSurfaceData) -> KernelResult<Self> {
        let nu = data.control_grid.len();
        if nu == 0 {
            return Err(KernelError::InvalidParameter {
                context: "RawNurbsSurface::try_new",
                detail: "control grid must not be empty".to_owned(),
            });
        }
        let nv = data.control_grid[0].len();
        if data.control_grid.iter().any(|r| r.len() != nv)
            || data.weights.len() != nu
            || data.weights.iter().any(|r| r.len() != nv)
        {
            return Err(KernelError::InvalidParameter {
                context: "RawNurbsSurface::try_new",
                detail: "control grid and weights must be rectangular and matching".to_owned(),
            });
        }
        validate_nurbs_knots(&data.knots_u, nu, data.degree_u, "RawNurbsSurface(u)")?;
        validate_nurbs_knots(&data.knots_v, nv, data.degree_v, "RawNurbsSurface(v)")?;
        let domain = UvRange::new(
            ParamRange::try_new(data.knots_u[data.degree_u], data.knots_u[nu])?,
            ParamRange::try_new(data.knots_v[data.degree_v], data.knots_v[nv])?,
        );
        Ok(Self { data, domain })
    }
}

impl Surface for RawNurbsSurface {
    fn domain(&self) -> UvRange {
        self.domain
    }

    fn point(&self, u: f64, v: f64) -> Point3 {
        let uc = self.domain.u.clamp(u);
        let vc = self.domain.v.clamp(v);
        let (pu, pv) = (self.data.degree_u, self.data.degree_v);
        let su = find_knot_span(self.data.control_grid.len(), pu, uc, &self.data.knots_u);
        let sv = find_knot_span(self.data.control_grid[0].len(), pv, vc, &self.data.knots_v);
        let bu = eval_basis_ders_fixed::<1>(su, uc, pu, &self.data.knots_u);
        let bv = eval_basis_ders_fixed::<1>(sv, vc, pv, &self.data.knots_v);
        let mut num = Vec3::ZERO;
        let mut den = 0.0;
        for (i, &bu0) in bu[0].iter().enumerate().take(pu + 1) {
            let ui = su - pu + i;
            for (j, &bv0) in bv[0].iter().enumerate().take(pv + 1) {
                let vj = sv - pv + j;
                let cp = self.data.control_grid[ui][vj];
                let w = bu0 * bv0 * self.data.weights[ui][vj];
                num = num + Vec3::new(cp.x * w, cp.y * w, cp.z * w);
                den += w;
            }
        }
        Point3::new(num.x / den, num.y / den, num.z / den)
    }

    fn d1(&self, u: f64, v: f64) -> (Vec3, Vec3) {
        let uc = self.domain.u.clamp(u);
        let vc = self.domain.v.clamp(v);
        let (pu, pv) = (self.data.degree_u, self.data.degree_v);
        let su = find_knot_span(self.data.control_grid.len(), pu, uc, &self.data.knots_u);
        let sv = find_knot_span(self.data.control_grid[0].len(), pv, vc, &self.data.knots_v);
        let bu = eval_basis_ders_fixed::<2>(su, uc, pu, &self.data.knots_u);
        let bv = eval_basis_ders_fixed::<2>(sv, vc, pv, &self.data.knots_v);
        let (mut a00, mut a10, mut a01) = (Vec3::ZERO, Vec3::ZERO, Vec3::ZERO);
        let (mut w00, mut w10, mut w01) = (0.0, 0.0, 0.0);
        for (i, (&bu0, &bu1)) in bu[0].iter().zip(&bu[1]).enumerate().take(pu + 1) {
            let ui = su - pu + i;
            for (j, (&bv0, &bv1)) in bv[0].iter().zip(&bv[1]).enumerate().take(pv + 1) {
                let vj = sv - pv + j;
                let cp = self.data.control_grid[ui][vj];
                let wt = self.data.weights[ui][vj];
                let p = Vec3::new(cp.x, cp.y, cp.z);
                let (b00, b10, b01) = (bu0 * bv0 * wt, bu1 * bv0 * wt, bu0 * bv1 * wt);
                a00 = a00 + p * b00;
                a10 = a10 + p * b10;
                a01 = a01 + p * b01;
                w00 += b00;
                w10 += b10;
                w01 += b01;
            }
        }
        let s = a00 / w00;
        ((a10 - s * w10) / w00, (a01 - s * w01) / w00)
    }

    fn nurbs_surface_data(&self) -> Option<NurbsSurfaceData> {
        Some(self.data.clone())
    }
}

#[cfg(test)]
mod tests {
    use super::{eval_basis_ders, eval_basis_ders_fixed, find_knot_span};

    fn bernstein(degree: usize, index: isize, u: f64) -> f64 {
        if index < 0 || index as usize > degree {
            return 0.0;
        }
        let index = index as usize;
        let choose: usize = (0..index).fold(1, |value, j| value * (degree - j) / (j + 1));
        choose as f64 * u.powi(index as i32) * (1.0 - u).powi((degree - index) as i32)
    }

    #[test]
    fn basis_derivatives_match_bernstein_across_scratch_storage_boundary() {
        for degree in [0, 1, 3, 7, 8, 12] {
            let mut knots = vec![0.0; degree + 1];
            knots.extend(std::iter::repeat_n(1.0, degree + 1));
            for u in [0.0, 0.125, 0.5, 0.875, 1.0] {
                let ders = eval_basis_ders(degree, u, degree, 3, &knots);
                assert_eq!(ders.len(), 4);
                for (order, row) in ders.iter().enumerate() {
                    assert_eq!(row.len(), degree + 1);
                    for (index, &value) in row.iter().enumerate() {
                        let expected = if let Some(reduced) = degree.checked_sub(order) {
                            let basis =
                                |shift: isize| bernstein(reduced, index as isize - shift, u);
                            let factor = ((reduced + 1)..=degree).product::<usize>() as f64;
                            factor
                                * match order {
                                    0 => basis(0),
                                    1 => basis(1) - basis(0),
                                    2 => basis(2) - 2.0 * basis(1) + basis(0),
                                    _ => basis(3) - 3.0 * basis(2) + 3.0 * basis(1) - basis(0),
                                }
                        } else {
                            0.0
                        };
                        assert!(
                            (value - expected).abs() <= 1e-12,
                            "degree {degree}, parameter {u}, derivative {order}, basis {index}: {value} != {expected}"
                        );
                    }
                }
                assert_eq!(eval_basis_ders(degree, u, degree, 0, &knots), ders[..1]);
            }
        }
    }

    #[test]
    fn basis_derivatives_use_the_right_span_at_a_repeated_knot() {
        let knots = [0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0];
        let span = find_knot_span(5, 2, 0.5, &knots);
        let ders = eval_basis_ders(span, 0.5, 2, 2, &knots);
        assert_eq!(span, 4);
        assert_eq!(ders, [[1.0, 0.0, 0.0], [-4.0, 4.0, 0.0], [8.0, -16.0, 8.0]]);
    }

    #[test]
    fn fixed_basis_rows_match_owned_rows_at_repeated_knots_and_endpoints() {
        for degree in [1, 3, 7, 8, 12] {
            let mut knots = vec![0.0; degree + 1];
            knots.extend([0.25, 0.5, 0.5, 0.75]);
            knots.extend(std::iter::repeat_n(1.0, degree + 1));
            let n_ctrl = knots.len() - degree - 1;

            for u in [0.0, 0.125, 0.499, 0.5, 0.501, 0.875, 1.0] {
                let span = find_knot_span(n_ctrl, degree, u, &knots);
                let owned = eval_basis_ders(span, u, degree, 2, &knots);
                let point = eval_basis_ders_fixed::<1>(span, u, degree, &knots);
                let tangent = eval_basis_ders_fixed::<2>(span, u, degree, &knots);
                let curvature = eval_basis_ders_fixed::<3>(span, u, degree, &knots);

                let check = |rows: &[&[f64]]| {
                    for (order, (row, expected)) in rows.iter().zip(&owned).enumerate() {
                        assert_eq!(row.len(), degree + 1);
                        assert!(
                            row.iter()
                                .zip(expected)
                                .all(|(a, b)| a.to_bits() == b.to_bits()),
                            "degree {degree}, parameter {u}, derivative {order}",
                        );
                    }
                };
                check(&[&point[0]]);
                check(&[&tangent[0], &tangent[1]]);
                check(&[&curvature[0], &curvature[1], &curvature[2]]);
            }
        }
    }
}

#[cfg(test)]
mod swept_data_tests {
    use super::*;
    use crate::CurveDescriptor;
    use occt_math::{Ax3, Dir3};
    use std::f64::consts::TAU;

    fn close(a: Point3, b: Point3) -> bool {
        (a - b).norm() < 1e-9
    }

    // Samples land on segment endpoints/midpoints, where the rational
    // quadratic parameter and the conic angle agree exactly.
    #[test]
    fn extruded_ellipse_data_matches_analytic_surface() {
        let desc = CurveDescriptor::Ellipse {
            frame: Ax3::STANDARD,
            major_radius: 6.0,
            minor_radius: 3.0,
        };
        let full = ParamRange::try_new(0.0, TAU).expect("range");
        let profile = desc.nurbs_curve_data(full).expect("ellipse data");
        let v_range = ParamRange::try_new(0.0, 10.0).expect("range");
        let data = extruded_nurbs_surface_data(&profile, Vec3::new(0.0, 0.0, 1.0), v_range)
            .expect("extrusion data");
        let surface = RawNurbsSurface::try_new(data).expect("surface");
        for i in 0..=8 {
            let u = TAU * i as f64 / 8.0;
            for j in 0..=2 {
                let v = 10.0 * j as f64 / 2.0;
                let expected = desc.point(u) + Vec3::new(0.0, 0.0, v);
                assert!(close(surface.point(u, v), expected), "u={u} v={v}");
            }
        }
    }

    #[test]
    fn revolved_ellipse_data_matches_analytic_surface() {
        let frame =
            Ax3::try_from_origin_z_x(Point3::new(8.0, 0.0, 0.0), Dir3::Y, Dir3::X).expect("frame");
        let desc = CurveDescriptor::Ellipse {
            frame,
            major_radius: 2.0,
            minor_radius: 1.0,
        };
        let full = ParamRange::try_new(0.0, TAU).expect("range");
        let profile = desc.nurbs_curve_data(full).expect("ellipse data");
        let axis = Ax1 {
            origin: Point3::ORIGIN,
            direction: Dir3::Z,
        };
        let data = revolved_nurbs_surface_data(&profile, axis, full).expect("revolve data");
        let surface = RawNurbsSurface::try_new(data).expect("surface");
        for i in 0..=8 {
            let u = TAU * i as f64 / 8.0;
            for j in 0..=4 {
                let v = TAU * j as f64 / 4.0;
                let expected = Trsf::rotation(axis, u).apply_point(desc.point(v));
                assert!(close(surface.point(u, v), expected), "u={u} v={v}");
            }
        }
    }
}
