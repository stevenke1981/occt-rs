//! Analytic geometry descriptors and generic affine-transformed curve/surface wrappers.

use std::sync::Arc;

use occt_math::{Ax3, Dir3, Point3, Tolerance, Trsf, Vec3};

use crate::{Curve3d, ParamRange, Surface, UvRange};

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
}
