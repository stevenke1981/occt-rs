//! Analytic and trimmed 3D parametric curves (`Geom_Line`, `Geom_Circle`, `Geom_Ellipse`, `Geom_TrimmedCurve`).

use std::f64::consts::TAU;

use occt_core::{Curve3d, CurveDescriptor, KernelError, KernelResult, NurbsCurveData, ParamRange};
use occt_math::{Ax3, Dir3, Point3, Tolerance, Vec3};

use crate::frame_vec;

/// Infinite or bounded 3D line parameterized by arc length: `P(t) = origin + t * dir`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Line3d {
    origin: Point3,
    dir: Dir3,
    range: ParamRange,
}

impl Line3d {
    #[must_use]
    pub const fn new(origin: Point3, dir: Dir3, range: ParamRange) -> Self {
        Self { origin, dir, range }
    }

    pub fn from_points(a: Point3, b: Point3) -> KernelResult<Self> {
        if !a.is_finite() || !b.is_finite() {
            return Err(KernelError::InvalidParameter {
                context: "Line3d::from_points",
                detail: "endpoints must be finite".to_owned(),
            });
        }
        let delta = b - a;
        let len = delta.norm();
        if len <= Tolerance::STANDARD.confusion {
            return Err(KernelError::DegenerateGeometry {
                context: "Line3d::from_points",
            });
        }
        let dir = Dir3::try_from_vec(delta).ok_or(KernelError::DegenerateGeometry {
            context: "Line3d::from_points",
        })?;
        let range = ParamRange::try_new(0.0, len)?;
        Ok(Self {
            origin: a,
            dir,
            range,
        })
    }

    #[must_use]
    pub const fn origin(&self) -> Point3 {
        self.origin
    }

    #[must_use]
    pub const fn dir(&self) -> Dir3 {
        self.dir
    }
}

impl Curve3d for Line3d {
    fn domain(&self) -> ParamRange {
        self.range
    }

    fn point(&self, t: f64) -> Point3 {
        self.origin + self.dir * t
    }

    fn d1(&self, _t: f64) -> Vec3 {
        self.dir.as_vec()
    }

    fn d2(&self, _t: f64) -> Vec3 {
        Vec3::ZERO
    }

    fn descriptor(&self) -> Option<CurveDescriptor> {
        Some(CurveDescriptor::Line {
            origin: self.origin,
            dir: self.dir,
        })
    }

    fn nurbs_curve_data(&self) -> Option<NurbsCurveData> {
        self.descriptor()?.nurbs_curve_data(self.range)
    }
}

/// 3D circle in the XY plane of `frame`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Circle3d {
    frame: Ax3,
    radius: f64,
    range: ParamRange,
}

impl Circle3d {
    pub fn new(frame: Ax3, radius: f64, range: ParamRange) -> KernelResult<Self> {
        if !radius.is_finite() || radius <= 0.0 {
            return Err(KernelError::InvalidParameter {
                context: "Circle3d::new",
                detail: format!("radius must be finite and positive, got {radius}"),
            });
        }
        Ok(Self {
            frame,
            radius,
            range,
        })
    }

    pub fn full(frame: Ax3, radius: f64) -> KernelResult<Self> {
        Self::new(frame, radius, ParamRange::try_new(0.0, TAU)?)
    }

    #[must_use]
    pub const fn frame(&self) -> Ax3 {
        self.frame
    }

    #[must_use]
    pub const fn radius(&self) -> f64 {
        self.radius
    }
}

impl Curve3d for Circle3d {
    fn domain(&self) -> ParamRange {
        self.range
    }

    fn point(&self, t: f64) -> Point3 {
        let (s, c) = t.sin_cos();
        self.frame
            .to_world_point(self.radius * c, self.radius * s, 0.0)
    }

    fn d1(&self, t: f64) -> Vec3 {
        let (s, c) = t.sin_cos();
        frame_vec(&self.frame, -self.radius * s, self.radius * c, 0.0)
    }

    fn d2(&self, t: f64) -> Vec3 {
        let (s, c) = t.sin_cos();
        frame_vec(&self.frame, -self.radius * c, -self.radius * s, 0.0)
    }

    fn descriptor(&self) -> Option<CurveDescriptor> {
        Some(CurveDescriptor::Circle {
            frame: self.frame,
            radius: self.radius,
        })
    }

    fn nurbs_curve_data(&self) -> Option<NurbsCurveData> {
        self.descriptor()?.nurbs_curve_data(self.range)
    }
}

/// 3D ellipse in the XY plane of `frame`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ellipse3d {
    frame: Ax3,
    major_radius: f64,
    minor_radius: f64,
    range: ParamRange,
}

impl Ellipse3d {
    pub fn new(
        frame: Ax3,
        major_radius: f64,
        minor_radius: f64,
        range: ParamRange,
    ) -> KernelResult<Self> {
        if !major_radius.is_finite()
            || !minor_radius.is_finite()
            || minor_radius <= 0.0
            || major_radius < minor_radius
        {
            return Err(KernelError::InvalidParameter {
                context: "Ellipse3d::new",
                detail: format!(
                    "expected major >= minor > 0, got ({major_radius}, {minor_radius})"
                ),
            });
        }
        Ok(Self {
            frame,
            major_radius,
            minor_radius,
            range,
        })
    }

    pub fn full(frame: Ax3, major_radius: f64, minor_radius: f64) -> KernelResult<Self> {
        Self::new(
            frame,
            major_radius,
            minor_radius,
            ParamRange::try_new(0.0, TAU)?,
        )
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

impl Curve3d for Ellipse3d {
    fn domain(&self) -> ParamRange {
        self.range
    }

    fn point(&self, t: f64) -> Point3 {
        let (s, c) = t.sin_cos();
        self.frame
            .to_world_point(self.major_radius * c, self.minor_radius * s, 0.0)
    }

    fn d1(&self, t: f64) -> Vec3 {
        let (s, c) = t.sin_cos();
        frame_vec(
            &self.frame,
            -self.major_radius * s,
            self.minor_radius * c,
            0.0,
        )
    }

    fn d2(&self, t: f64) -> Vec3 {
        let (s, c) = t.sin_cos();
        frame_vec(
            &self.frame,
            -self.major_radius * c,
            -self.minor_radius * s,
            0.0,
        )
    }

    fn descriptor(&self) -> Option<CurveDescriptor> {
        Some(CurveDescriptor::Ellipse {
            frame: self.frame,
            major_radius: self.major_radius,
            minor_radius: self.minor_radius,
        })
    }

    fn nurbs_curve_data(&self) -> Option<NurbsCurveData> {
        self.descriptor()?.nurbs_curve_data(self.range)
    }
}

/// Sub-range trimmed wrapper over any `Curve3d`.
#[derive(Debug, Clone, PartialEq)]
pub struct TrimmedCurve3d<C: Curve3d> {
    inner: C,
    range: ParamRange,
}

impl<C: Curve3d> TrimmedCurve3d<C> {
    pub fn new(inner: C, range: ParamRange) -> KernelResult<Self> {
        let base = inner.domain();
        let tol = Tolerance::STANDARD.parametric;
        if range.start < base.start - tol || range.end > base.end + tol {
            return Err(KernelError::InvalidParameter {
                context: "TrimmedCurve3d::new",
                detail: format!(
                    "sub-range [{}, {}] outside [{}, {}]",
                    range.start, range.end, base.start, base.end
                ),
            });
        }
        Ok(Self { inner, range })
    }

    #[must_use]
    pub const fn inner(&self) -> &C {
        &self.inner
    }
}

impl<C: Curve3d> Curve3d for TrimmedCurve3d<C> {
    fn domain(&self) -> ParamRange {
        self.range
    }

    fn point(&self, t: f64) -> Point3 {
        self.inner.point(t)
    }

    fn d1(&self, t: f64) -> Vec3 {
        self.inner.d1(t)
    }

    fn d2(&self, t: f64) -> Vec3 {
        self.inner.d2(t)
    }

    fn descriptor(&self) -> Option<CurveDescriptor> {
        self.inner.descriptor()
    }
}
