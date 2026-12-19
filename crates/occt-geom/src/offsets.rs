//! Offset curves/surfaces (`Geom_OffsetCurve`, `Geom_OffsetSurface`) and tensor-product
//! grid B-spline surface interpolation (`GeomAPI_PointsToBSplineSurface`, Piegl & Tiller A9.4).

use std::sync::Arc;

use occt_core::{
    Curve3d, KernelError, KernelResult, ParamRange, Surface, UvRange, eval_basis_ders,
    find_knot_span,
};
use occt_math::{Dir3, Point3, Vec3};

use crate::interp::solve_linear_system;
use crate::nurbs::BSplineSurface;

/// 3D curve offset along `normalize(tangent(t) × ref_dir)` (`Geom_OffsetCurve`).
#[derive(Clone)]
pub struct OffsetCurve3d {
    basis: Arc<dyn Curve3d>,
    offset: f64,
    ref_dir: Dir3,
}

impl std::fmt::Debug for OffsetCurve3d {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("OffsetCurve3d")
            .field("offset", &self.offset)
            .field("ref_dir", &self.ref_dir)
            .finish_non_exhaustive()
    }
}

impl OffsetCurve3d {
    pub fn new(basis: Arc<dyn Curve3d>, offset: f64, ref_dir: Dir3) -> KernelResult<Self> {
        if !offset.is_finite() {
            return Err(KernelError::InvalidParameter {
                context: "OffsetCurve3d::new",
                detail: "offset must be finite".to_owned(),
            });
        }
        Ok(Self {
            basis,
            offset,
            ref_dir,
        })
    }

    #[must_use]
    pub fn offset(&self) -> f64 {
        self.offset
    }

    fn offset_dir(&self, t: f64) -> Vec3 {
        let tan = self.basis.d1(t);
        Dir3::try_from_vec(tan.cross(self.ref_dir.as_vec())).map_or(Vec3::ZERO, Dir3::as_vec)
    }
}

impl Curve3d for OffsetCurve3d {
    fn domain(&self) -> ParamRange {
        self.basis.domain()
    }

    fn point(&self, t: f64) -> Point3 {
        self.basis.point(t) + self.offset_dir(t) * self.offset
    }

    fn d1(&self, t: f64) -> Vec3 {
        let dom = self.basis.domain();
        let h = (dom.length() * 1e-6).clamp(1e-7, 1e-4);
        let t0 = (t - h).max(dom.start);
        let t1 = (t + h).min(dom.end);
        let span = t1 - t0;
        if span <= 1e-12 {
            return self.basis.d1(t);
        }
        (self.point(t1) - self.point(t0)) / span
    }

    fn d2(&self, t: f64) -> Vec3 {
        let dom = self.basis.domain();
        let h = (dom.length() * 1e-5).clamp(1e-6, 1e-3);
        let t0 = (t - h).max(dom.start);
        let t1 = (t + h).min(dom.end);
        let span = t1 - t0;
        if span <= 1e-12 {
            return self.basis.d2(t);
        }
        (self.d1(t1) - self.d1(t0)) / span
    }
}

/// 3D surface offset along the unit normal `S(u, v) + offset * N(u, v)` (`Geom_OffsetSurface`).
#[derive(Clone)]
pub struct OffsetSurface {
    basis: Arc<dyn Surface>,
    offset: f64,
}

impl std::fmt::Debug for OffsetSurface {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("OffsetSurface")
            .field("offset", &self.offset)
            .finish_non_exhaustive()
    }
}

impl OffsetSurface {
    pub fn new(basis: Arc<dyn Surface>, offset: f64) -> KernelResult<Self> {
        if !offset.is_finite() {
            return Err(KernelError::InvalidParameter {
                context: "OffsetSurface::new",
                detail: "offset must be finite".to_owned(),
            });
        }
        Ok(Self { basis, offset })
    }

    #[must_use]
    pub fn offset(&self) -> f64 {
        self.offset
    }

    fn unit_normal(&self, u: f64, v: f64) -> Vec3 {
        if let Some(n) = self.basis.normal(u, v) {
            return n.as_vec();
        }
        let (du, dv) = self.basis.d1(u, v);
        Dir3::try_from_vec(du.cross(dv)).map_or(Vec3::ZERO, Dir3::as_vec)
    }
}

impl Surface for OffsetSurface {
    fn domain(&self) -> UvRange {
        self.basis.domain()
    }

    fn point(&self, u: f64, v: f64) -> Point3 {
        self.basis.point(u, v) + self.unit_normal(u, v) * self.offset
    }

    fn d1(&self, u: f64, v: f64) -> (Vec3, Vec3) {
        let dom = self.basis.domain();
        let hu = (dom.u.length() * 1e-6).clamp(1e-7, 1e-4);
        let hv = (dom.v.length() * 1e-6).clamp(1e-7, 1e-4);
        let (u0, u1) = ((u - hu).max(dom.u.start), (u + hu).min(dom.u.end));
        let (v0, v1) = ((v - hv).max(dom.v.start), (v + hv).min(dom.v.end));
        let du = if u1 - u0 > 1e-12 {
            (self.point(u1, v) - self.point(u0, v)) / (u1 - u0)
        } else {
            self.basis.d1(u, v).0
        };
        let dv = if v1 - v0 > 1e-12 {
            (self.point(u, v1) - self.point(u, v0)) / (v1 - v0)
        } else {
            self.basis.d1(u, v).1
        };
        (du, dv)
    }

    fn normal(&self, u: f64, v: f64) -> Option<Dir3> {
        let (du, dv) = self.d1(u, v);
        Dir3::try_from_vec(du.cross(dv)).or_else(|| self.basis.normal(u, v))
    }

    fn is_u_periodic(&self) -> bool {
        self.basis.is_u_periodic()
    }

    fn is_v_periodic(&self) -> bool {
        self.basis.is_v_periodic()
    }
}

/// Interpolates a rectangular `nu x nv` grid of 3D points into a polynomial `BSplineSurface`
/// of degrees `(degree_u, degree_v)` (Piegl & Tiller Algorithm A9.4).
pub fn interpolate_bspline_surface(
    grid: &[Vec<Point3>],
    degree_u: usize,
    degree_v: usize,
) -> KernelResult<BSplineSurface> {
    let nu = grid.len();
    let nv = grid.first().map_or(0, Vec::len);
    if nu < 2 || nv < 2 || grid.iter().any(|row| row.len() != nv) {
        return Err(KernelError::InvalidParameter {
            context: "interpolate_bspline_surface",
            detail: "grid must be rectangular with at least 2x2 points".to_owned(),
        });
    }
    if degree_u == 0 || degree_u >= nu || degree_v == 0 || degree_v >= nv {
        return Err(KernelError::InvalidParameter {
            context: "interpolate_bspline_surface",
            detail: format!("require 1 <= degree_u < {nu} and 1 <= degree_v < {nv}"),
        });
    }

    let u_params = averaged_grid_params_u(grid, nu, nv);
    let v_params = averaged_grid_params_v(grid, nu, nv);
    let knots_u = averaged_knots(&u_params, degree_u);
    let knots_v = averaged_knots(&v_params, degree_v);
    let mat_u = basis_matrix(&u_params, &knots_u, degree_u);
    let mat_v = basis_matrix(&v_params, &knots_v, degree_v);

    // Step 1: solve along U for each column j.
    let mut temp = vec![vec![Point3::ORIGIN; nv]; nu];
    for j in 0..nv {
        let bx: Vec<f64> = (0..nu).map(|i| grid[i][j].x).collect();
        let by: Vec<f64> = (0..nu).map(|i| grid[i][j].y).collect();
        let bz: Vec<f64> = (0..nu).map(|i| grid[i][j].z).collect();
        let sx = solve_linear_system(&mat_u, &bx)?;
        let sy = solve_linear_system(&mat_u, &by)?;
        let sz = solve_linear_system(&mat_u, &bz)?;
        for i in 0..nu {
            temp[i][j] = Point3::new(sx[i], sy[i], sz[i]);
        }
    }

    // Step 2: solve along V for each row i.
    let mut ctrl = vec![vec![Point3::ORIGIN; nv]; nu];
    for i in 0..nu {
        let bx: Vec<f64> = temp[i].iter().map(|p| p.x).collect();
        let by: Vec<f64> = temp[i].iter().map(|p| p.y).collect();
        let bz: Vec<f64> = temp[i].iter().map(|p| p.z).collect();
        let sx = solve_linear_system(&mat_v, &bx)?;
        let sy = solve_linear_system(&mat_v, &by)?;
        let sz = solve_linear_system(&mat_v, &bz)?;
        for j in 0..nv {
            ctrl[i][j] = Point3::new(sx[j], sy[j], sz[j]);
        }
    }

    let weights = vec![vec![1.0; nv]; nu];
    BSplineSurface::new(degree_u, degree_v, knots_u, knots_v, ctrl, weights)
}

fn averaged_grid_params_u(grid: &[Vec<Point3>], nu: usize, nv: usize) -> Vec<f64> {
    let mut params = vec![0.0; nu];
    for j in 0..nv {
        let mut cum = vec![0.0; nu];
        let mut total = 0.0;
        for (i, pair) in grid.windows(2).enumerate() {
            total += pair[1][j].distance(pair[0][j]);
            cum[i + 1] = total;
        }
        if total > 1e-12 {
            for i in 1..nu {
                params[i] += cum[i] / total;
            }
        } else {
            for (i, p) in params.iter_mut().enumerate().skip(1) {
                *p += i as f64 / (nu - 1) as f64;
            }
        }
    }
    for p in &mut params {
        *p /= nv as f64;
    }
    params[0] = 0.0;
    params[nu - 1] = 1.0;
    params
}

fn averaged_grid_params_v(grid: &[Vec<Point3>], nu: usize, nv: usize) -> Vec<f64> {
    let mut params = vec![0.0; nv];
    for row in grid {
        let mut cum = vec![0.0; nv];
        let mut total = 0.0;
        for j in 1..nv {
            total += row[j].distance(row[j - 1]);
            cum[j] = total;
        }
        if total > 1e-12 {
            for j in 1..nv {
                params[j] += cum[j] / total;
            }
        } else {
            for (j, p) in params.iter_mut().enumerate().skip(1) {
                *p += j as f64 / (nv - 1) as f64;
            }
        }
    }
    for p in &mut params {
        *p /= nu as f64;
    }
    params[0] = 0.0;
    params[nv - 1] = 1.0;
    params
}

fn averaged_knots(params: &[f64], degree: usize) -> Vec<f64> {
    let n = params.len();
    let mut knots = Vec::with_capacity(n + degree + 1);
    knots.extend(std::iter::repeat_n(0.0, degree + 1));
    for j in 1..(n - degree) {
        let avg: f64 = params[j..(j + degree)].iter().sum::<f64>() / degree as f64;
        knots.push(avg);
    }
    knots.extend(std::iter::repeat_n(1.0, degree + 1));
    knots
}

fn basis_matrix(params: &[f64], knots: &[f64], degree: usize) -> Vec<Vec<f64>> {
    let n = params.len();
    let mut mat = vec![vec![0.0; n]; n];
    for (row_i, &t) in params.iter().enumerate() {
        let span = find_knot_span(n - 1, degree, t, knots);
        let ders = eval_basis_ders(span, t, degree, 0, knots);
        let start = span - degree;
        for (k, &val) in ders[0].iter().enumerate() {
            mat[row_i][start + k] = val;
        }
    }
    mat
}
