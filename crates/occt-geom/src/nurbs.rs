//! Rational and non-rational NURBS B-Spline curves and surfaces
//! (Cox-de Boor basis + derivatives, Boehm knot insertion, tensor-product surfaces).

use occt_core::{Curve3d, KernelError, KernelResult, ParamRange, Surface, UvRange};
use occt_math::{Point3, Vec3};

pub(crate) fn validate_knot_vector(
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

/// Binary search for knot span index `i` such that `knots[i] <= u < knots[i + 1]`
/// (clamping right endpoint `u == knots[n]` to `n - 1`).
pub(crate) fn find_span(n_ctrl: usize, degree: usize, u: f64, knots: &[f64]) -> usize {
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
pub(crate) fn ders_basis_funs(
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
    for j in 0..=p {
        ders[0][j] = ndu[j][p];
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
    fn eval_homogeneous_ders(&self, u: f64, order: usize) -> ([Vec3; 3], [f64; 3]) {
        let u_clamped = self.domain.clamp(u);
        let p = self.degree;
        let span = find_span(self.control_points.len(), p, u_clamped, &self.knots);
        let ders = ders_basis_funs(span, u_clamped, p, order, &self.knots);

        let mut a = [Vec3::ZERO; 3];
        let mut w = [0.0; 3];
        for (k, row) in ders.iter().enumerate().take(order.min(2) + 1) {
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
        let (a, w) = self.eval_homogeneous_ders(t, 0);
        let inv = 1.0 / w[0];
        Point3::new(a[0].x * inv, a[0].y * inv, a[0].z * inv)
    }

    fn d1(&self, t: f64) -> Vec3 {
        let (a, w) = self.eval_homogeneous_ders(t, 1);
        let c0 = a[0] / w[0];
        (a[1] - c0 * w[1]) / w[0]
    }

    fn d2(&self, t: f64) -> Vec3 {
        let (a, w) = self.eval_homogeneous_ders(t, 2);
        let c0 = a[0] / w[0];
        let c1 = (a[1] - c0 * w[1]) / w[0];
        (a[2] - c1 * (2.0 * w[1]) - c0 * w[2]) / w[0]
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
        let bu = ders_basis_funs(su, uc, pu, 0, &self.knots_u);
        let bv = ders_basis_funs(sv, vc, pv, 0, &self.knots_v);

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
        let uc = self.domain.u.clamp(u);
        let vc = self.domain.v.clamp(v);
        let pu = self.degree_u;
        let pv = self.degree_v;
        let su = find_span(self.control_grid.len(), pu, uc, &self.knots_u);
        let sv = find_span(self.control_grid[0].len(), pv, vc, &self.knots_v);
        let bu = ders_basis_funs(su, uc, pu, 1, &self.knots_u);
        let bv = ders_basis_funs(sv, vc, pv, 1, &self.knots_v);

        let mut a00 = Vec3::ZERO;
        let mut a10 = Vec3::ZERO;
        let mut a01 = Vec3::ZERO;
        let mut w00 = 0.0;
        let mut w10 = 0.0;
        let mut w01 = 0.0;

        for (i, (&bu0, &bu1)) in bu[0].iter().zip(&bu[1]).enumerate().take(pu + 1) {
            let ui = su - pu + i;
            for (j, (&bv0, &bv1)) in bv[0].iter().zip(&bv[1]).enumerate().take(pv + 1) {
                let vj = sv - pv + j;
                let cp = self.control_grid[ui][vj];
                let wt = self.weights[ui][vj];
                let b00 = bu0 * bv0 * wt;
                let b10 = bu1 * bv0 * wt;
                let b01 = bu0 * bv1 * wt;

                let p = Vec3::new(cp.x, cp.y, cp.z);
                a00 = a00 + p * b00;
                a10 = a10 + p * b10;
                a01 = a01 + p * b01;
                w00 += b00;
                w10 += b10;
                w01 += b01;
            }
        }

        let s = a00 / w00;
        let du = (a10 - s * w10) / w00;
        let dv = (a01 - s * w01) / w00;
        (du, dv)
    }
}
