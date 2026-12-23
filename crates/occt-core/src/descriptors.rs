//! Analytic geometry descriptors and generic affine-transformed curve/surface wrappers.

use std::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use occt_math::{Ax3, Dir3, Point3, Tolerance, Trsf, Vec3};

use crate::{Curve3d, NurbsCurveData, ParamRange, Surface, TrimDomain, UvRange};

/// Analytic representation metadata for 3D curves (`STEP` export & specialized solvers).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum CurveDescriptor {
    Line {
        origin: Point3,
        dir: Dir3,
    },
    Circle {
        frame: Ax3,
        radius: f64,
    },
    Ellipse {
        frame: Ax3,
        major_radius: f64,
        minor_radius: f64,
    },
}

impl CurveDescriptor {
    /// Returns the transformed descriptor when `trsf` preserves the analytic curve class.
    #[must_use]
    pub fn transformed(self, trsf: &Trsf, tol: Tolerance) -> Option<Self> {
        match self {
            Self::Line { origin, dir } => Some(Self::Line {
                origin: trsf.apply_point(origin),
                dir: trsf.try_apply_dir(dir)?,
            }),
            Self::Circle { frame, radius } => {
                let scale = trsf.similarity_scale(tol)?;
                let new_frame = trsf.try_apply_ax3_proper(frame, tol)?;
                Some(Self::Circle {
                    frame: new_frame,
                    radius: radius * scale,
                })
            }
            Self::Ellipse {
                frame,
                major_radius,
                minor_radius,
            } => {
                let scale = trsf.similarity_scale(tol)?;
                let new_frame = trsf.try_apply_ax3_proper(frame, tol)?;
                Some(Self::Ellipse {
                    frame: new_frame,
                    major_radius: major_radius * scale,
                    minor_radius: minor_radius * scale,
                })
            }
        }
    }

    #[must_use]
    pub fn point(self, t: f64) -> Point3 {
        match self {
            Self::Line { origin, dir } => origin + dir * t,
            Self::Circle { frame, radius } => {
                let (s, c) = t.sin_cos();
                frame.to_world_point(radius * c, radius * s, 0.0)
            }
            Self::Ellipse {
                frame,
                major_radius,
                minor_radius,
            } => {
                let (s, c) = t.sin_cos();
                frame.to_world_point(major_radius * c, minor_radius * s, 0.0)
            }
        }
    }

    #[must_use]
    pub fn d1(self, t: f64) -> Vec3 {
        match self {
            Self::Line { dir, .. } => dir.as_vec(),
            Self::Circle { frame, radius } => {
                let (s, c) = t.sin_cos();
                frame.x_dir * (-radius * s) + frame.y_dir * (radius * c)
            }
            Self::Ellipse {
                frame,
                major_radius,
                minor_radius,
            } => {
                let (s, c) = t.sin_cos();
                frame.x_dir * (-major_radius * s) + frame.y_dir * (minor_radius * c)
            }
        }
    }

    #[must_use]
    pub fn d2(self, t: f64) -> Vec3 {
        match self {
            Self::Line { .. } => Vec3::ZERO,
            Self::Circle { frame, radius } => {
                let (s, c) = t.sin_cos();
                frame.x_dir * (-radius * c) + frame.y_dir * (-radius * s)
            }
            Self::Ellipse {
                frame,
                major_radius,
                minor_radius,
            } => {
                let (s, c) = t.sin_cos();
                frame.x_dir * (-major_radius * c) + frame.y_dir * (-minor_radius * s)
            }
        }
    }

    /// Exact rational B-spline data over `range`: degree 1 for a line and
    /// rational quadratic segments of at most a quarter turn for conics.
    /// Returns `None` outside a finite range of at most one full turn.
    #[must_use]
    pub fn nurbs_curve_data(self, range: ParamRange) -> Option<NurbsCurveData> {
        match self {
            Self::Line { origin, dir } => {
                if range.length() <= 0.0 || !range.start.is_finite() || !range.end.is_finite() {
                    return None;
                }
                Some(NurbsCurveData {
                    degree: 1,
                    knots: vec![range.start, range.start, range.end, range.end],
                    control_points: vec![origin + dir * range.start, origin + dir * range.end],
                    weights: vec![1.0, 1.0],
                })
            }
            Self::Circle { frame, radius } => conic_nurbs_curve_data(frame, radius, radius, range),
            Self::Ellipse {
                frame,
                major_radius,
                minor_radius,
            } => conic_nurbs_curve_data(frame, major_radius, minor_radius, range),
        }
    }
}

fn conic_nurbs_curve_data(
    frame: Ax3,
    major: f64,
    minor: f64,
    range: ParamRange,
) -> Option<NurbsCurveData> {
    let sweep = range.length();
    if !major.is_finite()
        || !minor.is_finite()
        || major <= 0.0
        || minor <= 0.0
        || !sweep.is_finite()
        || sweep <= 1e-12
        || sweep > TAU + 1e-9
    {
        return None;
    }
    let segments = ((sweep / FRAC_PI_2).ceil() as usize).clamp(1, 4);
    let step = sweep / segments as f64;
    let weight = (0.5 * step).cos();
    let point = |theta: f64, scale: f64| {
        let (s, c) = theta.sin_cos();
        frame.to_world_point(major * c * scale, minor * s * scale, 0.0)
    };
    let at = |k: usize| range.lerp(k as f64 / segments as f64);
    let mut control_points = Vec::with_capacity(2 * segments + 1);
    let mut weights = Vec::with_capacity(2 * segments + 1);
    let mut knots = Vec::with_capacity(2 * segments + 4);
    knots.extend(std::iter::repeat_n(range.start, 3));
    control_points.push(point(at(0), 1.0));
    weights.push(1.0);
    for k in 0..segments {
        control_points.push(point(0.5 * (at(k) + at(k + 1)), 1.0 / weight));
        weights.push(weight);
        control_points.push(point(at(k + 1), 1.0));
        weights.push(1.0);
        if k + 1 < segments {
            knots.push(at(k + 1));
            knots.push(at(k + 1));
        }
    }
    knots.extend(std::iter::repeat_n(range.end, 3));
    Some(NurbsCurveData {
        degree: 2,
        knots,
        control_points,
        weights,
    })
}

/// Evaluatable `Curve3d` backed directly by a [`CurveDescriptor`] and [`ParamRange`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DescriptorCurve {
    pub descriptor: CurveDescriptor,
    pub range: ParamRange,
}

impl DescriptorCurve {
    #[must_use]
    pub const fn new(descriptor: CurveDescriptor, range: ParamRange) -> Self {
        Self { descriptor, range }
    }
}

impl Curve3d for DescriptorCurve {
    fn domain(&self) -> ParamRange {
        self.range
    }

    fn point(&self, t: f64) -> Point3 {
        self.descriptor.point(t)
    }

    fn d1(&self, t: f64) -> Vec3 {
        self.descriptor.d1(t)
    }

    fn d2(&self, t: f64) -> Vec3 {
        self.descriptor.d2(t)
    }

    fn descriptor(&self) -> Option<CurveDescriptor> {
        Some(self.descriptor)
    }

    fn nurbs_curve_data(&self) -> Option<NurbsCurveData> {
        self.descriptor.nurbs_curve_data(self.range)
    }
}

/// Analytic representation metadata for 3D surfaces (`STEP` export & tessellation matching).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SurfaceDescriptor {
    Plane {
        frame: Ax3,
    },
    Cylinder {
        frame: Ax3,
        radius: f64,
    },
    Cone {
        frame: Ax3,
        ref_radius: f64,
        semi_angle: f64,
    },
    Sphere {
        frame: Ax3,
        radius: f64,
    },
    Torus {
        frame: Ax3,
        major_radius: f64,
        minor_radius: f64,
    },
}

impl SurfaceDescriptor {
    /// Returns the transformed descriptor when `trsf` is a proper similarity (`det > 0`).
    #[must_use]
    pub fn transformed(self, trsf: &Trsf, tol: Tolerance) -> Option<Self> {
        let scale = trsf.similarity_scale(tol)?;
        match self {
            Self::Plane { frame } => Some(Self::Plane {
                frame: trsf.try_apply_ax3_proper(frame, tol)?,
            }),
            Self::Cylinder { frame, radius } => Some(Self::Cylinder {
                frame: trsf.try_apply_ax3_proper(frame, tol)?,
                radius: radius * scale,
            }),
            Self::Cone {
                frame,
                ref_radius,
                semi_angle,
            } => Some(Self::Cone {
                frame: trsf.try_apply_ax3_proper(frame, tol)?,
                ref_radius: ref_radius * scale,
                semi_angle,
            }),
            Self::Sphere { frame, radius } => Some(Self::Sphere {
                frame: trsf.try_apply_ax3_proper(frame, tol)?,
                radius: radius * scale,
            }),
            Self::Torus {
                frame,
                major_radius,
                minor_radius,
            } => Some(Self::Torus {
                frame: trsf.try_apply_ax3_proper(frame, tol)?,
                major_radius: major_radius * scale,
                minor_radius: minor_radius * scale,
            }),
        }
    }

    #[must_use]
    pub fn point(self, u: f64, v: f64) -> Point3 {
        match self {
            Self::Plane { frame } => frame.to_world_point(u, v, 0.0),
            Self::Cylinder { frame, radius } => {
                let (su, cu) = u.sin_cos();
                frame.to_world_point(radius * cu, radius * su, v)
            }
            Self::Cone {
                frame,
                ref_radius,
                semi_angle,
            } => {
                let (su, cu) = u.sin_cos();
                let (sa, ca) = semi_angle.sin_cos();
                let r = ref_radius + v * sa;
                frame.to_world_point(r * cu, r * su, v * ca)
            }
            Self::Sphere { frame, radius } => {
                let (su, cu) = u.sin_cos();
                let (sv, cv) = v.sin_cos();
                frame.to_world_point(radius * cv * cu, radius * cv * su, radius * sv)
            }
            Self::Torus {
                frame,
                major_radius,
                minor_radius,
            } => {
                let (su, cu) = u.sin_cos();
                let (sv, cv) = v.sin_cos();
                let r = major_radius + minor_radius * cv;
                frame.to_world_point(r * cu, r * su, minor_radius * sv)
            }
        }
    }

    #[must_use]
    pub fn d1(self, u: f64, v: f64) -> (Vec3, Vec3) {
        match self {
            Self::Plane { frame } => (frame.x_dir.as_vec(), frame.y_dir.as_vec()),
            Self::Cylinder { frame, radius } => {
                let (su, cu) = u.sin_cos();
                let du = frame.x_dir * (-radius * su) + frame.y_dir * (radius * cu);
                (du, frame.z_dir.as_vec())
            }
            Self::Cone {
                frame,
                ref_radius,
                semi_angle,
            } => {
                let (su, cu) = u.sin_cos();
                let (sa, ca) = semi_angle.sin_cos();
                let r = ref_radius + v * sa;
                let du = frame.x_dir * (-r * su) + frame.y_dir * (r * cu);
                let dv = frame.x_dir * (sa * cu) + frame.y_dir * (sa * su) + frame.z_dir * ca;
                (du, dv)
            }
            Self::Sphere { frame, radius } => {
                let (su, cu) = u.sin_cos();
                let (sv, cv) = v.sin_cos();
                let du = frame.x_dir * (-radius * cv * su) + frame.y_dir * (radius * cv * cu);
                let dv = frame.x_dir * (-radius * sv * cu)
                    + frame.y_dir * (-radius * sv * su)
                    + frame.z_dir * (radius * cv);
                (du, dv)
            }
            Self::Torus {
                frame,
                major_radius,
                minor_radius,
            } => {
                let (su, cu) = u.sin_cos();
                let (sv, cv) = v.sin_cos();
                let r = major_radius + minor_radius * cv;
                let du = frame.x_dir * (-r * su) + frame.y_dir * (r * cu);
                let dv = frame.x_dir * (-minor_radius * sv * cu)
                    + frame.y_dir * (-minor_radius * sv * su)
                    + frame.z_dir * (minor_radius * cv);
                (du, dv)
            }
        }
    }

    #[must_use]
    pub fn normal(self, u: f64, v: f64) -> Option<Dir3> {
        match self {
            Self::Plane { frame } => Some(frame.z_dir),
            Self::Cylinder { frame, .. } => {
                let (su, cu) = u.sin_cos();
                Dir3::try_from_vec(frame.x_dir * cu + frame.y_dir * su)
            }
            Self::Cone {
                frame, semi_angle, ..
            } => {
                let (su, cu) = u.sin_cos();
                let (sa, ca) = semi_angle.sin_cos();
                Dir3::try_from_vec(
                    frame.x_dir * (ca * cu) + frame.y_dir * (ca * su) + frame.z_dir * (-sa),
                )
            }
            Self::Sphere { frame, .. } | Self::Torus { frame, .. } => {
                let (su, cu) = u.sin_cos();
                let (sv, cv) = v.sin_cos();
                Dir3::try_from_vec(
                    frame.x_dir * (cv * cu) + frame.y_dir * (cv * su) + frame.z_dir * sv,
                )
            }
        }
    }

    #[must_use]
    pub const fn is_u_periodic(self) -> bool {
        !matches!(self, Self::Plane { .. })
    }

    #[must_use]
    pub const fn is_v_periodic(self) -> bool {
        matches!(self, Self::Torus { .. })
    }
}

/// Evaluatable `Surface` backed directly by a [`SurfaceDescriptor`] and [`UvRange`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DescriptorSurface {
    pub descriptor: SurfaceDescriptor,
    pub domain: UvRange,
}

impl DescriptorSurface {
    #[must_use]
    pub const fn new(descriptor: SurfaceDescriptor, domain: UvRange) -> Self {
        Self { descriptor, domain }
    }
}

impl Surface for DescriptorSurface {
    fn domain(&self) -> UvRange {
        self.domain
    }

    fn point(&self, u: f64, v: f64) -> Point3 {
        self.descriptor.point(u, v)
    }

    fn d1(&self, u: f64, v: f64) -> (Vec3, Vec3) {
        self.descriptor.d1(u, v)
    }

    fn normal(&self, u: f64, v: f64) -> Option<Dir3> {
        self.descriptor.normal(u, v)
    }

    fn is_u_periodic(&self) -> bool {
        self.descriptor.is_u_periodic()
    }

    fn is_v_periodic(&self) -> bool {
        self.descriptor.is_v_periodic()
    }

    fn descriptor(&self) -> Option<SurfaceDescriptor> {
        Some(self.descriptor)
    }
}

/// Affine-transformed view over any `Curve3d`.
#[derive(Debug, Clone)]
pub struct TransformedCurve3d {
    inner: Arc<dyn Curve3d>,
    trsf: Trsf,
}

impl TransformedCurve3d {
    #[must_use]
    pub fn new(inner: Arc<dyn Curve3d>, trsf: Trsf) -> Self {
        Self { inner, trsf }
    }

    #[must_use]
    pub const fn trsf(&self) -> &Trsf {
        &self.trsf
    }
}

impl Curve3d for TransformedCurve3d {
    fn domain(&self) -> ParamRange {
        self.inner.domain()
    }

    fn point(&self, t: f64) -> Point3 {
        self.trsf.apply_point(self.inner.point(t))
    }

    fn d1(&self, t: f64) -> Vec3 {
        self.trsf.apply_vec(self.inner.d1(t))
    }

    fn d2(&self, t: f64) -> Vec3 {
        self.trsf.apply_vec(self.inner.d2(t))
    }

    fn descriptor(&self) -> Option<CurveDescriptor> {
        self.inner
            .descriptor()
            .and_then(|d| d.transformed(&self.trsf, Tolerance::STANDARD))
    }

    fn nurbs_curve_data(&self) -> Option<crate::NurbsCurveData> {
        let mut data = self.inner.nurbs_curve_data()?;
        data.control_points = data
            .control_points
            .into_iter()
            .map(|p| self.trsf.apply_point(p))
            .collect();
        Some(data)
    }
}

/// Affine-transformed view over any `Surface`.
///
/// Normals follow the identity `normalize((A u) x (A v)) = sign(det(A)) * normalize(A^{-T} (u x v))`,
/// keeping `normal()` consistent with `d1()` even at poles and under reflections.
#[derive(Debug, Clone)]
pub struct TransformedSurface {
    inner: Arc<dyn Surface>,
    trsf: Trsf,
    flip_normal: bool,
}

impl TransformedSurface {
    #[must_use]
    pub fn new(inner: Arc<dyn Surface>, trsf: Trsf) -> Self {
        let flip_normal = trsf.determinant() < 0.0;
        Self {
            inner,
            trsf,
            flip_normal,
        }
    }

    #[must_use]
    pub const fn trsf(&self) -> &Trsf {
        &self.trsf
    }
}

impl TransformedSurface {
    fn moved(&self, mut data: crate::NurbsSurfaceData) -> crate::NurbsSurfaceData {
        for p in data.control_grid.iter_mut().flatten() {
            *p = self.trsf.apply_point(*p);
        }
        data
    }
}

impl Surface for TransformedSurface {
    fn domain(&self) -> UvRange {
        self.inner.domain()
    }

    fn point(&self, u: f64, v: f64) -> Point3 {
        self.trsf.apply_point(self.inner.point(u, v))
    }

    fn d1(&self, u: f64, v: f64) -> (Vec3, Vec3) {
        let (du, dv) = self.inner.d1(u, v);
        (self.trsf.apply_vec(du), self.trsf.apply_vec(dv))
    }

    fn normal(&self, u: f64, v: f64) -> Option<Dir3> {
        let (du, dv) = self.d1(u, v);
        if let Some(n) = Dir3::try_from_vec(du.cross(dv)) {
            return Some(n);
        }
        let inner_n = self.inner.normal(u, v)?;
        let transformed = self.trsf.try_apply_normal(inner_n)?;
        Some(if self.flip_normal {
            -transformed
        } else {
            transformed
        })
    }

    fn is_u_periodic(&self) -> bool {
        self.inner.is_u_periodic()
    }

    fn is_v_periodic(&self) -> bool {
        self.inner.is_v_periodic()
    }

    fn descriptor(&self) -> Option<SurfaceDescriptor> {
        self.inner
            .descriptor()
            .and_then(|d| d.transformed(&self.trsf, Tolerance::STANDARD))
    }

    fn trim_domain(&self) -> Option<TrimDomain> {
        self.inner.trim_domain()
    }

    fn parameters_of(&self, point: Point3, hint: Option<(f64, f64)>) -> Option<(f64, f64)> {
        let local = self.trsf.try_inverse()?.apply_point(point);
        self.inner.parameters_of(local, hint)
    }

    fn nurbs_surface_data(&self) -> Option<crate::NurbsSurfaceData> {
        Some(self.moved(self.inner.nurbs_surface_data()?))
    }

    fn spline_form(&self) -> Option<crate::NurbsSurfaceData> {
        Some(self.moved(self.inner.spline_form()?))
    }
}
