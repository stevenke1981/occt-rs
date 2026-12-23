//! Rational and non-rational NURBS B-Spline curves and surfaces
//! (Cox-de Boor basis + derivatives, Boehm knot insertion, tensor-product surfaces).

use occt_core::nurbs_data::eval_basis_ders_fixed;
use occt_core::{
    Curve3d, KernelError, KernelResult, NurbsCurveData, NurbsSurfaceData, ParamRange, Surface,
    UvRange, find_knot_span, validate_nurbs_knots,
};
use occt_math::{Point3, Vec3};

pub(crate) fn validate_knot_vector(
    knots: &[f64],
    n_ctrl: usize,
    degree: usize,
    ctx: &'static str,
) -> KernelResult<()> {
    validate_nurbs_knots(knots, n_ctrl, degree, ctx)
}

pub(crate) fn find_span(n_ctrl: usize, degree: usize, u: f64, knots: &[f64]) -> usize {
    find_knot_span(n_ctrl, degree, u, knots)
}

/// Rational 3D NURBS B-Spline curve (`Geom_BSplineCurve`).
#[derive(Debug, Clone, PartialEq)]
pub struct BSplineCurve3d {
    degree: usize,
    knots: Vec<f64>,
    control_points: Vec<Point3>,
    weights: Vec<f64>,
    domain: ParamRange,
}

impl BSplineCurve3d {
    pub fn new(
        degree: usize,
        knots: Vec<f64>,
        control_points: Vec<Point3>,
        weights: Vec<f64>,
    ) -> KernelResult<Self> {
        let n_ctrl = control_points.len();
        validate_knot_vector(&knots, n_ctrl, degree, "BSplineCurve3d::new")?;
        if weights.len() != n_ctrl || weights.iter().any(|w| !w.is_finite() || *w <= 0.0) {
            return Err(KernelError::InvalidParameter {
                context: "BSplineCurve3d::new",
                detail: "weights must match control points and be strictly positive".to_owned(),
            });
        }
        if control_points.iter().any(|p| !p.is_finite()) {
            return Err(KernelError::InvalidParameter {
                context: "BSplineCurve3d::new",
                detail: "control points must be finite".to_owned(),
            });
        }
        let domain = ParamRange::try_new(knots[degree], knots[n_ctrl])?;
        Ok(Self {
            degree,
            knots,
            control_points,
            weights,
            domain,
        })
    }

    /// Creates a non-rational clamped uniform B-spline curve over `[0, 1]`.
    pub fn clamped_uniform(degree: usize, control_points: Vec<Point3>) -> KernelResult<Self> {
        let n = control_points.len();
        if degree == 0 || n <= degree {
            return Err(KernelError::InvalidParameter {
                context: "BSplineCurve3d::clamped_uniform",
                detail: format!("invalid degree {degree} for {n} control points"),
            });
        }
        let n_knots = n + degree + 1;
        let interior = n - degree - 1;
        let mut knots = Vec::with_capacity(n_knots);
        knots.extend(std::iter::repeat_n(0.0, degree + 1));
        for i in 1..=interior {
            knots.push(i as f64 / (interior + 1) as f64);
        }
        knots.extend(std::iter::repeat_n(1.0, degree + 1));
        let weights = vec![1.0; n];
        Self::new(degree, knots, control_points, weights)
    }

    #[must_use]
    pub const fn degree(&self) -> usize {
        self.degree
    }

    #[must_use]
    pub fn control_points(&self) -> &[Point3] {
        &self.control_points
    }

    #[must_use]
    pub fn weights(&self) -> &[f64] {
        &self.weights
    }

    #[must_use]
    pub fn knots(&self) -> &[f64] {
        &self.knots
    }

    /// Estimates arc length over the curve domain using composite Simpson's rule.
    #[must_use]
    pub fn arc_length(&self, segments: usize) -> f64 {
        let n = segments.max(2);
        let n_even = if n % 2 == 0 { n } else { n + 1 };
        let h = self.domain.length() / n_even as f64;
        let mut sum = self.d1(self.domain.start).norm() + self.d1(self.domain.end).norm();
        for i in 1..n_even {
            let t = self.domain.start + i as f64 * h;
            let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
            sum += weight * self.d1(t).norm();
        }
        sum * h / 3.0
    }

    /// Evaluates homogeneous `(A, A', A'')` and `(w, w', w'')` at parameter `u`.
    fn eval_homogeneous_ders<const ROWS: usize>(&self, u: f64) -> ([Vec3; 3], [f64; 3]) {
        let u_clamped = self.domain.clamp(u);
        let p = self.degree;
        let span = find_span(self.control_points.len(), p, u_clamped, &self.knots);
        let ders = eval_basis_ders_fixed::<ROWS>(span, u_clamped, p, &self.knots);

        let mut a = [Vec3::ZERO; 3];
        let mut w = [0.0; 3];
        for (k, row) in ders.iter().enumerate() {
            for (j, &basis) in row.iter().enumerate().take(p + 1) {
                let idx = span - p + j;
                let cp = self.control_points[idx];
                let wt = self.weights[idx];
                let b = basis * wt;
                a[k] = a[k] + Vec3::new(cp.x * b, cp.y * b, cp.z * b);
                w[k] += b;
            }
        }
        (a, w)
    }

    /// Inserts a single knot `u` using Boehm's algorithm, preserving the exact curve geometry.
    pub fn insert_knot(&self, u: f64) -> KernelResult<Self> {
        let p = self.degree;
        let (k, new_knots) = insert_knot_vector(
            &self.knots,
            self.control_points.len(),
            p,
            u,
            self.domain,
            "BSplineCurve3d::insert_knot",
        )?;
        let (new_pts, new_wts) =
            boehm_insert_line(&self.knots, p, k, u, &self.control_points, &self.weights);
        Self::new(p, new_knots, new_pts, new_wts)
    }
}

impl Curve3d for BSplineCurve3d {
    fn domain(&self) -> ParamRange {
        self.domain
    }

    fn point(&self, t: f64) -> Point3 {
        let (a, w) = self.eval_homogeneous_ders::<1>(t);
        let inv = 1.0 / w[0];
        Point3::new(a[0].x * inv, a[0].y * inv, a[0].z * inv)
    }

    fn d1(&self, t: f64) -> Vec3 {
        let (a, w) = self.eval_homogeneous_ders::<2>(t);
        let c0 = a[0] / w[0];
        (a[1] - c0 * w[1]) / w[0]
    }

    fn d2(&self, t: f64) -> Vec3 {
        let (a, w) = self.eval_homogeneous_ders::<3>(t);
        let c0 = a[0] / w[0];
        let c1 = (a[1] - c0 * w[1]) / w[0];
        (a[2] - c1 * (2.0 * w[1]) - c0 * w[2]) / w[0]
    }

    fn nurbs_curve_data(&self) -> Option<NurbsCurveData> {
        Some(NurbsCurveData {
            degree: self.degree,
            knots: self.knots.clone(),
            control_points: self.control_points.clone(),
            weights: self.weights.clone(),
        })
    }
}

/// Tensor-product rational NURBS B-Spline surface (`Geom_BSplineSurface`).
#[derive(Debug, Clone, PartialEq)]
pub struct BSplineSurface {
    degree_u: usize,
    degree_v: usize,
    knots_u: Vec<f64>,
    knots_v: Vec<f64>,
    control_grid: Vec<Vec<Point3>>,
    weights: Vec<Vec<f64>>,
    domain: UvRange,
}

impl BSplineSurface {
    pub fn new(
        degree_u: usize,
        degree_v: usize,
        knots_u: Vec<f64>,
        knots_v: Vec<f64>,
        control_grid: Vec<Vec<Point3>>,
        weights: Vec<Vec<f64>>,
    ) -> KernelResult<Self> {
        let nu = control_grid.len();
        if nu == 0 {
            return Err(KernelError::InvalidParameter {
                context: "BSplineSurface::new",
                detail: "control grid must not be empty".to_owned(),
            });
        }
        let nv = control_grid[0].len();
        if control_grid.iter().any(|row| row.len() != nv)
            || weights.len() != nu
            || weights.iter().any(|row| row.len() != nv)
        {
            return Err(KernelError::InvalidParameter {
                context: "BSplineSurface::new",
                detail: "control grid and weights must be rectangular and matching".to_owned(),
            });
        }
        validate_knot_vector(&knots_u, nu, degree_u, "BSplineSurface::new(u)")?;
        validate_knot_vector(&knots_v, nv, degree_v, "BSplineSurface::new(v)")?;
        if weights
            .iter()
            .flatten()
            .any(|w| !w.is_finite() || *w <= 0.0)
            || control_grid.iter().flatten().any(|p| !p.is_finite())
        {
            return Err(KernelError::InvalidParameter {
                context: "BSplineSurface::new",
                detail: "all control points must be finite and weights strictly positive"
                    .to_owned(),
            });
        }

        let domain = UvRange::new(
            ParamRange::try_new(knots_u[degree_u], knots_u[nu])?,
            ParamRange::try_new(knots_v[degree_v], knots_v[nv])?,
        );
        Ok(Self {
            degree_u,
            degree_v,
            knots_u,
            knots_v,
            control_grid,
            weights,
            domain,
        })
    }

    #[must_use]
    pub const fn degree_u(&self) -> usize {
        self.degree_u
    }

    #[must_use]
    pub const fn degree_v(&self) -> usize {
        self.degree_v
    }

    #[must_use]
    pub fn knots_u(&self) -> &[f64] {
        &self.knots_u
    }

    #[must_use]
    pub fn knots_v(&self) -> &[f64] {
        &self.knots_v
    }

    #[must_use]
    pub fn control_grid(&self) -> &[Vec<Point3>] {
        &self.control_grid
    }

    #[must_use]
    pub fn weights(&self) -> &[Vec<f64>] {
        &self.weights
    }

    // Fused evaluation shares the span lookup, basis values, and homogeneous accumulation.
    // ROWS = 2 gives the first partials; ROWS = 3 adds the second partials.
    /// The point and both first partials from one evaluation.
    #[must_use]
    pub fn point_d1(&self, u: f64, v: f64) -> (Point3, Vec3, Vec3) {
        let (p, [du, dv, ..]) = self.point_and_partials::<2>(u, v);
        (p, du, dv)
    }

    pub(crate) fn point_and_partials<const ROWS: usize>(
        &self,
        u: f64,
        v: f64,
    ) -> (Point3, [Vec3; 5]) {
        let u = self.domain.u.clamp(u);
        let v = self.domain.v.clamp(v);
        let pu = self.degree_u;
        let pv = self.degree_v;
        let su = find_span(self.control_grid.len(), pu, u, &self.knots_u);
        let sv = find_span(self.control_grid[0].len(), pv, v, &self.knots_v);
        let bu = eval_basis_ders_fixed::<ROWS>(su, u, pu, &self.knots_u);
        let bv = eval_basis_ders_fixed::<ROWS>(sv, v, pv, &self.knots_v);

        let mut sums = [Vec3::ZERO; 6];
        let mut weights = [0.0; 6];
        for i in 0..=pu {
            for j in 0..=pv {
                let (ui, vj) = (su - pu + i, sv - pv + j);
                let cp = self.control_grid[ui][vj] - Point3::ORIGIN;
                let w = self.weights[ui][vj];
                let u0 = bu[0][i] * w;
                let u1 = bu[1][i] * w;
                let mut coeffs = [u0 * bv[0][j], u1 * bv[0][j], u0 * bv[1][j], 0.0, 0.0, 0.0];
                let terms = if ROWS == 3 {
                    coeffs[3] = bu[2][i] * w * bv[0][j];
                    coeffs[4] = u1 * bv[1][j];
                    coeffs[5] = u0 * bv[2][j];
                    6
                } else {
                    3
                };
                for ((sum, weight), c) in sums.iter_mut().zip(&mut weights).zip(coeffs).take(terms)
                {
                    *sum = *sum + cp * c;
                    *weight += c;
                }
            }
        }

        let [w, wu, wv, wuu, wuv, wvv] = weights;
        let [p, pu, pv, puu, puv, pvv] = sums;
        let p = p / w;
        let du = (pu - p * wu) / w;
        let dv = (pv - p * wv) / w;
        let second = if ROWS == 3 {
            [
                (puu - du * (2.0 * wu) - p * wuu) / w,
                (puv - du * wv - dv * wu - p * wuv) / w,
                (pvv - dv * (2.0 * wv) - p * wvv) / w,
            ]
        } else {
            [Vec3::ZERO; 3]
        };
        (
            Point3::ORIGIN + p,
            [du, dv, second[0], second[1], second[2]],
        )
    }

    /// Inserts knot `u` along the U direction using Boehm's algorithm.
    pub fn insert_knot_u(&self, u: f64) -> KernelResult<Self> {
        let p = self.degree_u;
        let nu = self.control_grid.len();
        let nv = self.control_grid[0].len();
        let (k, new_knots_u) = insert_knot_vector(
            &self.knots_u,
            nu,
            p,
            u,
            self.domain.u,
            "BSplineSurface::insert_knot_u",
        )?;

        let mut new_grid = vec![vec![Point3::ORIGIN; nv]; nu + 1];
        let mut new_weights = vec![vec![1.0; nv]; nu + 1];
        for j in 0..nv {
            let col_pts: Vec<Point3> = (0..nu).map(|i| self.control_grid[i][j]).collect();
            let col_wts: Vec<f64> = (0..nu).map(|i| self.weights[i][j]).collect();
            let (out_pts, out_wts) = boehm_insert_line(&self.knots_u, p, k, u, &col_pts, &col_wts);
            for i in 0..=nu {
                new_grid[i][j] = out_pts[i];
                new_weights[i][j] = out_wts[i];
            }
        }
        Self::new(
            self.degree_u,
            self.degree_v,
            new_knots_u,
            self.knots_v.clone(),
            new_grid,
            new_weights,
        )
    }

    /// Inserts knot `v` along the V direction using Boehm's algorithm.
    pub fn insert_knot_v(&self, v: f64) -> KernelResult<Self> {
        let p = self.degree_v;
        let nv = self.control_grid[0].len();
        let (k, new_knots_v) = insert_knot_vector(
            &self.knots_v,
            nv,
            p,
            v,
            self.domain.v,
            "BSplineSurface::insert_knot_v",
        )?;

        let mut new_grid = Vec::with_capacity(self.control_grid.len());
        let mut new_weights = Vec::with_capacity(self.weights.len());
        for (row_pts, row_wts) in self.control_grid.iter().zip(&self.weights) {
            let (out_pts, out_wts) = boehm_insert_line(&self.knots_v, p, k, v, row_pts, row_wts);
            new_grid.push(out_pts);
            new_weights.push(out_wts);
        }
        Self::new(
            self.degree_u,
            self.degree_v,
            self.knots_u.clone(),
            new_knots_v,
            new_grid,
            new_weights,
        )
    }
}

fn insert_knot_vector(
    knots: &[f64],
    n: usize,
    p: usize,
    u: f64,
    domain: ParamRange,
    ctx: &'static str,
) -> KernelResult<(usize, Vec<f64>)> {
    if !u.is_finite() || u < domain.start || u > domain.end {
        return Err(KernelError::InvalidParameter {
            context: ctx,
            detail: format!("knot {u} outside domain [{}, {}]", domain.start, domain.end),
        });
    }
    let mult = knots.iter().filter(|&&kv| (kv - u).abs() <= 1e-15).count();
    if mult > p {
        return Err(KernelError::InvalidParameter {
            context: ctx,
            detail: format!("knot {u} already has maximum multiplicity {mult}"),
        });
    }
    let k = find_span(n, p, u, knots);
    let mut new_knots = Vec::with_capacity(knots.len() + 1);
    new_knots.extend_from_slice(&knots[..=k]);
    new_knots.push(u);
    new_knots.extend_from_slice(&knots[k + 1..]);
    Ok((k, new_knots))
}

fn boehm_insert_line(
    knots: &[f64],
    p: usize,
    k: usize,
    u: f64,
    pts: &[Point3],
    wts: &[f64],
) -> (Vec<Point3>, Vec<f64>) {
    let n = pts.len();
    let mut new_pts = Vec::with_capacity(n + 1);
    let mut new_wts = Vec::with_capacity(n + 1);
    for i in 0..=n {
        if i <= k - p {
            new_pts.push(pts[i]);
            new_wts.push(wts[i]);
        } else if i > k {
            new_pts.push(pts[i - 1]);
            new_wts.push(wts[i - 1]);
        } else {
            let denom = knots[i + p] - knots[i];
            let alpha = if denom.abs() > 1e-15 {
                (u - knots[i]) / denom
            } else {
                0.0
            };
            let (w0, w1) = (wts[i - 1], wts[i]);
            let (p0, p1) = (pts[i - 1], pts[i]);
            let w_new = (1.0 - alpha) * w0 + alpha * w1;
            let hx = (1.0 - alpha) * (p0.x * w0) + alpha * (p1.x * w1);
            let hy = (1.0 - alpha) * (p0.y * w0) + alpha * (p1.y * w1);
            let hz = (1.0 - alpha) * (p0.z * w0) + alpha * (p1.z * w1);
            new_pts.push(Point3::new(hx / w_new, hy / w_new, hz / w_new));
            new_wts.push(w_new);
        }
    }
    (new_pts, new_wts)
}

impl Surface for BSplineSurface {
    fn domain(&self) -> UvRange {
        self.domain
    }

    fn point(&self, u: f64, v: f64) -> Point3 {
        let uc = self.domain.u.clamp(u);
        let vc = self.domain.v.clamp(v);
        let pu = self.degree_u;
        let pv = self.degree_v;
        let su = find_span(self.control_grid.len(), pu, uc, &self.knots_u);
        let sv = find_span(self.control_grid[0].len(), pv, vc, &self.knots_v);
        let bu = eval_basis_ders_fixed::<1>(su, uc, pu, &self.knots_u);
        let bv = eval_basis_ders_fixed::<1>(sv, vc, pv, &self.knots_v);

        let mut num = Vec3::ZERO;
        let mut den = 0.0;
        for (i, &bu0) in bu[0].iter().enumerate().take(pu + 1) {
            let ui = su - pu + i;
            for (j, &bv0) in bv[0].iter().enumerate().take(pv + 1) {
                let vj = sv - pv + j;
                let cp = self.control_grid[ui][vj];
                let w = bu0 * bv0 * self.weights[ui][vj];
                num = num + Vec3::new(cp.x * w, cp.y * w, cp.z * w);
                den += w;
            }
        }
        Point3::new(num.x / den, num.y / den, num.z / den)
    }

    fn d1(&self, u: f64, v: f64) -> (Vec3, Vec3) {
        let (_, [du, dv, ..]) = self.point_and_partials::<2>(u, v);
        (du, dv)
    }

    fn nurbs_surface_data(&self) -> Option<NurbsSurfaceData> {
        Some(NurbsSurfaceData {
            degree_u: self.degree_u,
            degree_v: self.degree_v,
            knots_u: self.knots_u.clone(),
            knots_v: self.knots_v.clone(),
            control_grid: self.control_grid.clone(),
            weights: self.weights.clone(),
        })
    }
}
