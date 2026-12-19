//! Rational and non-rational NURBS B-Spline curves and surfaces
//! (Cox-de Boor basis + derivatives, Boehm knot insertion, tensor-product surfaces).

use occt_core::{Curve3d, KernelError, KernelResult, ParamRange, Surface, UvRange};
use occt_math::{Point3, Vec3};

fn validate_knot_vector(knots: &[f64], n_ctrl: usize, degree: usize, ctx: &'static str) -> KernelResult<()> {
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
fn find_span(n_ctrl: usize, degree: usize, u: f64, knots: &[f64]) -> usize {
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
fn ders_basis_funs(span: usize, u: f64, p: usize, order: usize, knots: &[f64]) -> Vec<Vec<f64>> {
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
            let j2 = if (r as isize - 1) <= pk {
                k - 1
            } else {
                p - r
            };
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
    for k in 1..=n {
        for j in 0..=p {
            ders[k][j] *= factor;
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
        for _ in 0..=degree {
            knots.push(0.0);
        }
        for i in 1..=interior {
            knots.push(i as f64 / (interior + 1) as f64);
        }
        for _ in 0..=degree {
            knots.push(1.0);
        }
        let weights = vec![1.0; n];
        Self::new(degree, knots, control_points, weights)
    }

    #[must_use]
    pub fn control_points(&self) -> &[Point3] {
        &self.control_points
    }

    #[must_use]
    pub fn knots(&self) -> &[f64] {
        &self.knots
    }

    /// Evaluates homogeneous `(A, A', A'')` and `(w, w', w'')` at parameter `u`.
    fn eval_homogeneous_ders(&self, u: f64, order: usize) -> ([Vec3; 3], [f64; 3]) {
        let u_clamped = self.domain.clamp(u);
        let p = self.degree;
        let span = find_span(self.control_points.len(), p, u_clamped, &self.knots);
        let ders = ders_basis_funs(span, u_clamped, p, order, &self.knots);

        let mut a = [Vec3::ZERO; 3];
        let mut w = [0.0; 3];
        for k in 0..=order.min(2) {
            for j in 0..=p {
                let idx = span - p + j;
                let cp = self.control_points[idx];
                let wt = self.weights[idx];
                let b = ders[k][j] * wt;
                a[k] = a[k] + Vec3::new(cp.x * b, cp.y * b, cp.z * b);
                w[k] += b;
            }
        }
        (a, w)
    }

    /// Inserts a single knot `u` using Boehm's algorithm, preserving the exact curve geometry.
    pub fn insert_knot(&self, u: f64) -> KernelResult<Self> {
        if !u.is_finite() || u < self.domain.start || u > self.domain.end {
            return Err(KernelError::InvalidParameter {
                context: "BSplineCurve3d::insert_knot",
                detail: format!("knot {u} outside domain [{}, {}]", self.domain.start, self.domain.end),
            });
        }
        let p = self.degree;
        let n = self.control_points.len();
        let mult = self.knots.iter().filter(|&&kv| (kv - u).abs() <= 1e-15).count();
        if mult >= p + 1 {
            return Err(KernelError::InvalidParameter {
                context: "BSplineCurve3d::insert_knot",
                detail: format!("knot {u} already has maximum multiplicity {mult}"),
            });
        }
        let k = find_span(n, p, u, &self.knots);

        let mut new_knots = Vec::with_capacity(self.knots.len() + 1);
        new_knots.extend_from_slice(&self.knots[..=k]);
        new_knots.push(u);
        new_knots.extend_from_slice(&self.knots[k + 1..]);

        let mut new_pts = Vec::with_capacity(n + 1);
        let mut new_wts = Vec::with_capacity(n + 1);

        for i in 0..=n {
            if i <= k - p {
                new_pts.push(self.control_points[i]);
                new_wts.push(self.weights[i]);
            } else if i >= k + 1 {
                new_pts.push(self.control_points[i - 1]);
                new_wts.push(self.weights[i - 1]);
            } else {
                let denom = self.knots[i + p] - self.knots[i];
                let alpha = if denom.abs() > 1e-15 {
                    (u - self.knots[i]) / denom
                } else {
                    0.0
                };
                let w0 = self.weights[i - 1];
                let w1 = self.weights[i];
                let p0 = self.control_points[i - 1];
                let p1 = self.control_points[i];
                let w_new = (1.0 - alpha) * w0 + alpha * w1;
                let hx = (1.0 - alpha) * (p0.x * w0) + alpha * (p1.x * w1);
                let hy = (1.0 - alpha) * (p0.y * w0) + alpha * (p1.y * w1);
                let hz = (1.0 - alpha) * (p0.z * w0) + alpha * (p1.z * w1);
                new_pts.push(Point3::new(hx / w_new, hy / w_new, hz / w_new));
                new_wts.push(w_new);
            }
        }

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
                detail: "all control points must be finite and weights strictly positive".to_owned(),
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
        for i in 0..=pu {
            let ui = su - pu + i;
            for j in 0..=pv {
                let vj = sv - pv + j;
                let cp = self.control_grid[ui][vj];
                let w = bu[0][i] * bv[0][j] * self.weights[ui][vj];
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

        for i in 0..=pu {
            let ui = su - pu + i;
            for j in 0..=pv {
                let vj = sv - pv + j;
                let cp = self.control_grid[ui][vj];
                let wt = self.weights[ui][vj];
                let b00 = bu[0][i] * bv[0][j] * wt;
                let b10 = bu[1][i] * bv[0][j] * wt;
                let b01 = bu[0][i] * bv[1][j] * wt;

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
