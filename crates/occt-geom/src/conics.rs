//! Analytic conics (`Geom_Parabola`, `Geom_Hyperbola`) and least-squares B-spline curve
//! approximation (`GeomAPI_PointsToBSpline`, Piegl & Tiller A9.7).

use occt_core::{Curve3d, KernelError, KernelResult, ParamRange, eval_basis_ders, find_knot_span};
use occt_math::{Ax3, Point3, Vec3, solve_linear_nxn};

use crate::{BSplineCurve3d, frame_vec};

/// 3D parabola in the XY plane of `frame` (`Geom_Parabola`):
/// `P(t) = O + (t² / (4 f)) X + t Y` where `f = focal > 0`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Parabola3d {
    frame: Ax3,
    focal: f64,
    range: ParamRange,
}

impl Parabola3d {
    pub fn new(frame: Ax3, focal: f64, range: ParamRange) -> KernelResult<Self> {
        if !focal.is_finite() || focal <= 0.0 {
            return Err(KernelError::InvalidParameter {
                context: "Parabola3d::new",
                detail: "focal distance must be finite and > 0".to_owned(),
            });
        }
        Ok(Self {
            frame,
            focal,
            range,
        })
    }

    #[must_use]
    pub const fn frame(&self) -> Ax3 {
        self.frame
    }

    #[must_use]
    pub const fn focal(&self) -> f64 {
        self.focal
    }
}

impl Curve3d for Parabola3d {
    fn domain(&self) -> ParamRange {
        self.range
    }

    fn point(&self, t: f64) -> Point3 {
        self.frame
            .to_world_point(t * t / (4.0 * self.focal), t, 0.0)
    }

    fn d1(&self, t: f64) -> Vec3 {
        frame_vec(&self.frame, t / (2.0 * self.focal), 1.0, 0.0)
    }

    fn d2(&self, _t: f64) -> Vec3 {
        frame_vec(&self.frame, 1.0 / (2.0 * self.focal), 0.0, 0.0)
    }
}

/// 3D hyperbola major branch in the XY plane of `frame` (`Geom_Hyperbola`):
/// `P(t) = O + major * cosh(t) * X + minor * sinh(t) * Y`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Hyperbola3d {
    frame: Ax3,
    major_radius: f64,
    minor_radius: f64,
    range: ParamRange,
}

impl Hyperbola3d {
    pub fn new(
        frame: Ax3,
        major_radius: f64,
        minor_radius: f64,
        range: ParamRange,
    ) -> KernelResult<Self> {
        if !major_radius.is_finite()
            || !minor_radius.is_finite()
            || major_radius <= 0.0
            || minor_radius <= 0.0
        {
            return Err(KernelError::InvalidParameter {
                context: "Hyperbola3d::new",
                detail: "major and minor radii must be finite and > 0".to_owned(),
            });
        }
        Ok(Self {
            frame,
            major_radius,
            minor_radius,
            range,
        })
    }

    #[must_use]
    pub const fn frame(&self) -> Ax3 {
        self.frame
    }

    #[must_use]
    pub const fn major_radius(&self) -> f64 {
        self.major_radius
    }

    #[must_use]
    pub const fn minor_radius(&self) -> f64 {
        self.minor_radius
    }
}

impl Curve3d for Hyperbola3d {
    fn domain(&self) -> ParamRange {
        self.range
    }

    fn point(&self, t: f64) -> Point3 {
        self.frame.to_world_point(
            self.major_radius * t.cosh(),
            self.minor_radius * t.sinh(),
            0.0,
        )
    }

    fn d1(&self, t: f64) -> Vec3 {
        frame_vec(
            &self.frame,
            self.major_radius * t.sinh(),
            self.minor_radius * t.cosh(),
            0.0,
        )
    }

    fn d2(&self, t: f64) -> Vec3 {
        frame_vec(
            &self.frame,
            self.major_radius * t.cosh(),
            self.minor_radius * t.sinh(),
            0.0,
        )
    }
}

/// Approximates `points` with a clamped polynomial `BSplineCurve3d` of `num_ctrl` control points
/// and `degree`, pinning endpoints exactly via constrained least squares (Piegl & Tiller A9.7).
pub fn fit_bspline_curve_least_squares(
    points: &[Point3],
    degree: usize,
    num_ctrl: usize,
) -> KernelResult<BSplineCurve3d> {
    let m = points.len();
    if m < 3 || degree == 0 || num_ctrl <= degree || num_ctrl > m {
        return Err(KernelError::InvalidParameter {
            context: "fit_bspline_curve_least_squares",
            detail: format!(
                "require 1 <= degree < num_ctrl <= num_points (got degree={degree}, num_ctrl={num_ctrl}, points={m})"
            ),
        });
    }
    if points.iter().any(|p| !p.is_finite()) {
        return Err(KernelError::InvalidParameter {
            context: "fit_bspline_curve_least_squares",
            detail: "all points must be finite".to_owned(),
        });
    }
    let u = chord_params(points);
    let knots = least_squares_knots(&u, num_ctrl, degree);
    if num_ctrl == 2 {
        return BSplineCurve3d::new(
            degree,
            knots,
            vec![points[0], points[m - 1]],
            vec![1.0, 1.0],
        );
    }

    // Solve normal equations (N^T N) P = N^T R for interior control points 1..(num_ctrl - 1).
    let n_int = num_ctrl - 2;
    let mut ata = vec![vec![0.0; n_int]; n_int];
    let mut rhs_x = vec![0.0; n_int];
    let mut rhs_y = vec![0.0; n_int];
    let mut rhs_z = vec![0.0; n_int];

    let p_first = points[0];
    let p_last = points[m - 1];
    for (&uk, &pk) in u[1..(m - 1)].iter().zip(&points[1..(m - 1)]) {
        let span = find_knot_span(num_ctrl - 1, degree, uk, &knots);
        let ders = eval_basis_ders(span, uk, degree, 0, &knots);
        let start = span - degree;
        let mut basis = vec![0.0; num_ctrl];
        for (j, &val) in ders[0].iter().enumerate() {
            basis[start + j] = val;
        }
        let rx = pk.x - basis[0] * p_first.x - basis[num_ctrl - 1] * p_last.x;
        let ry = pk.y - basis[0] * p_first.y - basis[num_ctrl - 1] * p_last.y;
        let rz = pk.z - basis[0] * p_first.z - basis[num_ctrl - 1] * p_last.z;
        for i in 0..n_int {
            let ni = basis[i + 1];
            rhs_x[i] += ni * rx;
            rhs_y[i] += ni * ry;
            rhs_z[i] += ni * rz;
            for j in 0..n_int {
                ata[i][j] += ni * basis[j + 1];
            }
        }
    }

    let err = || KernelError::ConvergenceFailure {
        context: "fit_bspline_curve_least_squares",
        iterations: 0,
    };
    let sx = solve_linear_nxn(&ata, &rhs_x).ok_or_else(err)?;
    let sy = solve_linear_nxn(&ata, &rhs_y).ok_or_else(err)?;
    let sz = solve_linear_nxn(&ata, &rhs_z).ok_or_else(err)?;

    let mut ctrl = Vec::with_capacity(num_ctrl);
    ctrl.push(p_first);
    for i in 0..n_int {
        ctrl.push(Point3::new(sx[i], sy[i], sz[i]));
    }
    ctrl.push(p_last);
    BSplineCurve3d::new(degree, knots, ctrl, vec![1.0; num_ctrl])
}

fn chord_params(points: &[Point3]) -> Vec<f64> {
    let mut u = vec![0.0; points.len()];
    let mut total = 0.0;
    for (i, pair) in points.windows(2).enumerate() {
        total += pair[1].distance(pair[0]);
        u[i + 1] = total;
    }
    if total > 1e-12 {
        for val in &mut u {
            *val /= total;
        }
    } else {
        let denom = (points.len() - 1) as f64;
        for (i, val) in u.iter_mut().enumerate() {
            *val = i as f64 / denom;
        }
    }
    u[points.len() - 1] = 1.0;
    u
}

/// Piegl & Tiller Eq. (9.69) knot placement guaranteeing positive diagonal entries in `N^T N`.
fn least_squares_knots(params: &[f64], num_ctrl: usize, degree: usize) -> Vec<f64> {
    let m = params.len() - 1;
    let n_int = num_ctrl - degree - 1;
    let mut knots = Vec::with_capacity(num_ctrl + degree + 1);
    knots.extend(std::iter::repeat_n(0.0, degree + 1));
    let d = (m + 1) as f64 / (num_ctrl - degree) as f64;
    for j in 1..=n_int {
        let i = (j as f64 * d).floor() as usize;
        let alpha = j as f64 * d - i as f64;
        let k = (1.0 - alpha) * params[i - 1] + alpha * params[i];
        knots.push(k);
    }
    knots.extend(std::iter::repeat_n(1.0, degree + 1));
    knots
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parabola_hyperbola_fd_and_least_squares_fit() {
        let rng = ParamRange::try_new(-2.0, 2.0).expect("range");
        let par = Parabola3d::new(Ax3::STANDARD, 1.5, rng).expect("par");
        let d_num = (par.point(0.7 + 1e-6) - par.point(0.7 - 1e-6)) * 0.5e6;
        assert!((par.d1(0.7) - d_num).norm() < 1e-5);
        let d2_num = (par.d1(0.7 + 1e-6) - par.d1(0.7 - 1e-6)) * 0.5e6;
        assert!((par.d2(0.7) - d2_num).norm() < 1e-5);

        let hyp = Hyperbola3d::new(Ax3::STANDARD, 2.0, 1.5, rng).expect("hyp");
        let hd_num = (hyp.point(0.5 + 1e-6) - hyp.point(0.5 - 1e-6)) * 0.5e6;
        assert!((hyp.d1(0.5) - hd_num).norm() < 1e-5);

        let samples: Vec<Point3> = (0..25)
            .map(|i| par.point(-2.0 + 4.0 * i as f64 / 24.0))
            .collect();
        let fit6 = fit_bspline_curve_least_squares(&samples, 3, 6).expect("fit6");
        let fit10 = fit_bspline_curve_least_squares(&samples, 3, 10).expect("fit10");
        assert!(fit6.point(0.0).distance(samples[0]) < 1e-12);
        assert!(fit6.point(1.0).distance(samples[24]) < 1e-12);
        let err6 = samples
            .iter()
            .map(|&p| {
                crate::project_point_on_curve(&fit6, p, 32, occt_math::Tolerance::STANDARD)
                    .expect("proj")
                    .2
            })
            .fold(0.0_f64, f64::max);
        let err10 = samples
            .iter()
            .map(|&p| {
                crate::project_point_on_curve(&fit10, p, 32, occt_math::Tolerance::STANDARD)
                    .expect("proj")
                    .2
            })
            .fold(0.0_f64, f64::max);
        assert!(err6 < 1e-2, "err6={err6}");
        assert!(err10 < err6 && err10 < 1e-3, "err10={err10} err6={err6}");
    }
}
