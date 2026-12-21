//! Analytic and NURBS 2D parametric curves (`Geom2d_Line`, `Geom2d_Circle`, `Geom2d_BSplineCurve`).

use std::f64::consts::TAU;

use occt_core::nurbs_data::eval_basis_ders_fixed;
use occt_core::{Curve2d, KernelError, KernelResult, ParamRange};
use occt_math::{Point2, Tolerance, Vec2};

use crate::nurbs::{find_span, validate_knot_vector};

/// 2D parametric line: `P(t) = origin + t * unit_dir`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Line2d {
    origin: Point2,
    dir: Vec2,
    range: ParamRange,
}

impl Line2d {
    pub fn from_points(a: Point2, b: Point2) -> KernelResult<Self> {
        if !a.is_finite() || !b.is_finite() {
            return Err(KernelError::InvalidParameter {
                context: "Line2d::from_points",
                detail: "endpoints must be finite".to_owned(),
            });
        }
        let delta = b - a;
        let len = delta.norm();
        if len <= Tolerance::STANDARD.confusion {
            return Err(KernelError::DegenerateGeometry {
                context: "Line2d::from_points",
            });
        }
        let inv = 1.0 / len;
        Ok(Self {
            origin: a,
            dir: Vec2::new(delta.x * inv, delta.y * inv),
            range: ParamRange::try_new(0.0, len)?,
        })
    }

    #[must_use]
    pub const fn origin(&self) -> Point2 {
        self.origin
    }

    #[must_use]
    pub const fn dir(&self) -> Vec2 {
        self.dir
    }
}

impl Curve2d for Line2d {
    fn domain(&self) -> ParamRange {
        self.range
    }

    fn point(&self, t: f64) -> Point2 {
        self.origin + self.dir * t
    }

    fn d1(&self, _t: f64) -> Vec2 {
        self.dir
    }
}

/// 2D circle centered at `center` with radius `radius` and CCW parameterization.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Circle2d {
    center: Point2,
    radius: f64,
    range: ParamRange,
}

impl Circle2d {
    pub fn new(center: Point2, radius: f64, range: ParamRange) -> KernelResult<Self> {
        if !center.is_finite() || !radius.is_finite() || radius <= 0.0 {
            return Err(KernelError::InvalidParameter {
                context: "Circle2d::new",
                detail: format!("center must be finite and radius positive, got {radius}"),
            });
        }
        Ok(Self {
            center,
            radius,
            range,
        })
    }

    pub fn full(center: Point2, radius: f64) -> KernelResult<Self> {
        Self::new(center, radius, ParamRange::try_new(0.0, TAU)?)
    }

    #[must_use]
    pub const fn center(&self) -> Point2 {
        self.center
    }

    #[must_use]
    pub const fn radius(&self) -> f64 {
        self.radius
    }
}

impl Curve2d for Circle2d {
    fn domain(&self) -> ParamRange {
        self.range
    }

    fn point(&self, t: f64) -> Point2 {
        let (s, c) = t.sin_cos();
        Point2::new(
            self.center.x + self.radius * c,
            self.center.y + self.radius * s,
        )
    }

    fn d1(&self, t: f64) -> Vec2 {
        let (s, c) = t.sin_cos();
        Vec2::new(-self.radius * s, self.radius * c)
    }
}

/// Rational 2D NURBS B-Spline curve (`Geom2d_BSplineCurve`), e.g. surface p-curves.
#[derive(Debug, Clone, PartialEq)]
pub struct BSplineCurve2d {
    degree: usize,
    knots: Vec<f64>,
    control_points: Vec<Point2>,
    weights: Vec<f64>,
    domain: ParamRange,
}

impl BSplineCurve2d {
    pub fn new(
        degree: usize,
        knots: Vec<f64>,
        control_points: Vec<Point2>,
        weights: Vec<f64>,
    ) -> KernelResult<Self> {
        let n_ctrl = control_points.len();
        validate_knot_vector(&knots, n_ctrl, degree, "BSplineCurve2d::new")?;
        if weights.len() != n_ctrl || weights.iter().any(|w| !w.is_finite() || *w <= 0.0) {
            return Err(KernelError::InvalidParameter {
                context: "BSplineCurve2d::new",
                detail: "weights must match control points and be strictly positive".to_owned(),
            });
        }
        if control_points.iter().any(|p| !p.is_finite()) {
            return Err(KernelError::InvalidParameter {
                context: "BSplineCurve2d::new",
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

    fn eval_homog<const ROWS: usize>(&self, u: f64) -> ([Vec2; 2], [f64; 2]) {
        let uc = self.domain.clamp(u);
        let p = self.degree;
        let span = find_span(self.control_points.len(), p, uc, &self.knots);
        let ders = eval_basis_ders_fixed::<ROWS>(span, uc, p, &self.knots);

        let mut a = [Vec2::ZERO; 2];
        let mut w = [0.0; 2];
        for (k, row) in ders.iter().enumerate() {
            for (j, &basis) in row.iter().enumerate().take(p + 1) {
                let idx = span - p + j;
                let cp = self.control_points[idx];
                let b = basis * self.weights[idx];
                a[k] = a[k] + Vec2::new(cp.x * b, cp.y * b);
                w[k] += b;
            }
        }
        (a, w)
    }
}

impl Curve2d for BSplineCurve2d {
    fn domain(&self) -> ParamRange {
        self.domain
    }

    fn point(&self, t: f64) -> Point2 {
        let (a, w) = self.eval_homog::<1>(t);
        let inv = 1.0 / w[0];
        Point2::new(a[0].x * inv, a[0].y * inv)
    }

    fn d1(&self, t: f64) -> Vec2 {
        let (a, w) = self.eval_homog::<2>(t);
        let inv = 1.0 / w[0];
        let c0 = a[0] * inv;
        (a[1] - c0 * w[1]) * inv
    }
}
