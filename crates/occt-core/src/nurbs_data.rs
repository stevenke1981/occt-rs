//! Shared rational NURBS data contracts and evaluators (used by `occt-geom` and `occt-io`).

use occt_math::{Point3, Vec3};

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

/// Computes non-vanishing B-spline basis functions and derivatives up to `order` (Piegl & Tiller Alg. A2.3).
#[must_use]
pub fn eval_basis_ders(
    span: usize,
    u: f64,
    p: usize,
    order: usize,
    knots: &[f64],
) -> Vec<Vec<f64>> {
    let n = order.min(p);
    let mut ndu = vec![vec![0.0; p + 1]; p + 1];
    let mut left = vec![0.0; p + 1];
    let mut right = vec![0.0; p + 1];
    ndu[0][0] = 1.0;

    for j in 1..=p {
        left[j] = u - knots[span + 1 - j];
        right[j] = knots[span + j] - u;
        let mut saved = 0.0;
        for r in 0..j {
            ndu[j][r] = right[r + 1] + left[j - r];
            let temp = if ndu[j][r].abs() > 1e-15 {
                ndu[r][j - 1] / ndu[j][r]
            } else {
                0.0
            };
            ndu[r][j] = saved + right[r + 1] * temp;
            saved = left[j - r] * temp;
        }
        ndu[j][j] = saved;
    }

    let mut ders = vec![vec![0.0; p + 1]; order + 1];
    for (j, slot) in ders[0].iter_mut().enumerate().take(p + 1) {
        *slot = ndu[j][p];
    }

    let mut a = vec![vec![0.0; p + 1]; 2];
    for r in 0..=p {
        let mut s1 = 0usize;
        let mut s2 = 1usize;
        a[0][0] = 1.0;
        for k in 1..=n {
            let mut d = 0.0;
            let rk = r as isize - k as isize;
            let pk = p as isize - k as isize;
            if r >= k {
                let denom = ndu[(pk + 1) as usize][rk as usize];
                a[s2][0] = if denom.abs() > 1e-15 {
                    a[s1][0] / denom
                } else {
                    0.0
                };
                d = a[s2][0] * ndu[rk as usize][pk as usize];
            }
            let j1 = if rk >= -1 { 1usize } else { (-rk) as usize };
            let j2 = if (r as isize - 1) <= pk { k - 1 } else { p - r };
            for j in j1..=j2 {
                let denom = ndu[(pk + 1) as usize][(rk + j as isize) as usize];
                a[s2][j] = if denom.abs() > 1e-15 {
                    (a[s1][j] - a[s1][j - 1]) / denom
                } else {
                    0.0
                };
                d += a[s2][j] * ndu[(rk + j as isize) as usize][pk as usize];
            }
            if (r as isize) <= pk {
                let denom = ndu[(pk + 1) as usize][r];
                a[s2][k] = if denom.abs() > 1e-15 {
                    -a[s1][k - 1] / denom
                } else {
                    0.0
                };
                d += a[s2][k] * ndu[r][pk as usize];
            }
            ders[k][r] = d;
            std::mem::swap(&mut s1, &mut s2);
        }
    }

    let mut factor = p as f64;
    for (k, row) in ders.iter_mut().enumerate().take(n + 1).skip(1) {
        for cell in row.iter_mut().take(p + 1) {
            *cell *= factor;
        }
        factor *= (p - k) as f64;
    }
    ders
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

    fn eval_h(&self, u: f64, order: usize) -> ([Vec3; 3], [f64; 3]) {
        let uc = self.domain.clamp(u);
        let p = self.data.degree;
        let span = find_knot_span(self.data.control_points.len(), p, uc, &self.data.knots);
        let ders = eval_basis_ders(span, uc, p, order, &self.data.knots);
        let mut a = [Vec3::ZERO; 3];
        let mut w = [0.0; 3];
        for (k, row) in ders.iter().enumerate().take(order.min(2) + 1) {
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
        let (a, w) = self.eval_h(t, 0);
        let inv = 1.0 / w[0];
        Point3::new(a[0].x * inv, a[0].y * inv, a[0].z * inv)
    }

    fn d1(&self, t: f64) -> Vec3 {
        let (a, w) = self.eval_h(t, 1);
        let c0 = a[0] / w[0];
        (a[1] - c0 * w[1]) / w[0]
    }

    fn d2(&self, t: f64) -> Vec3 {
        let (a, w) = self.eval_h(t, 2);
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
        let bu = eval_basis_ders(su, uc, pu, 0, &self.data.knots_u);
        let bv = eval_basis_ders(sv, vc, pv, 0, &self.data.knots_v);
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
        let bu = eval_basis_ders(su, uc, pu, 1, &self.data.knots_u);
        let bv = eval_basis_ders(sv, vc, pv, 1, &self.data.knots_v);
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
