//! Analytic 3D parametric surfaces (`Geom_Plane`, `Geom_CylindricalSurface`,
//! `Geom_ConicalSurface`, `Geom_SphericalSurface`, `Geom_ToroidalSurface`).

use std::f64::consts::FRAC_PI_2;

use occt_core::{KernelError, KernelResult, Surface, SurfaceDescriptor, UvRange};
use occt_math::{Ax3, Dir3, Point3, Vec3};

use crate::frame_vec;

/// Planar surface: `S(u, v) = origin + u * x_dir + v * y_dir`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Plane {
    frame: Ax3,
    domain: UvRange,
}

impl Plane {
    #[must_use]
    pub const fn new(frame: Ax3, domain: UvRange) -> Self {
        Self { frame, domain }
    }

    #[must_use]
    pub fn from_origin_normal(origin: Point3, normal: Dir3, domain: UvRange) -> Self {
        Self {
            frame: Ax3::from_origin_and_z(origin, normal),
            domain,
        }
    }

    #[must_use]
    pub const fn frame(&self) -> Ax3 {
        self.frame
    }

    #[must_use]
    pub fn project_point(&self, p: Point3) -> (f64, f64, Point3) {
        let (u, v, _) = self.frame.to_local_coords(p);
        (u, v, self.frame.to_world_point(u, v, 0.0))
    }
}

impl Surface for Plane {
    fn domain(&self) -> UvRange {
        self.domain
    }

    fn point(&self, u: f64, v: f64) -> Point3 {
        self.frame.to_world_point(u, v, 0.0)
    }

    fn d1(&self, _u: f64, _v: f64) -> (Vec3, Vec3) {
        (self.frame.x_dir.as_vec(), self.frame.y_dir.as_vec())
    }

    fn normal(&self, _u: f64, _v: f64) -> Option<Dir3> {
        Some(self.frame.z_dir)
    }

    fn descriptor(&self) -> Option<SurfaceDescriptor> {
        Some(SurfaceDescriptor::Plane { frame: self.frame })
    }
}

/// Circular cylinder: `S(u, v) = origin + r*(cos(u)*X + sin(u)*Y) + v*Z`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cylinder {
    frame: Ax3,
    radius: f64,
    domain: UvRange,
}

impl Cylinder {
    pub fn new(frame: Ax3, radius: f64, domain: UvRange) -> KernelResult<Self> {
        if !radius.is_finite() || radius <= 0.0 {
            return Err(KernelError::InvalidParameter {
                context: "Cylinder::new",
                detail: format!("radius must be finite and positive, got {radius}"),
            });
        }
        Ok(Self {
            frame,
            radius,
            domain,
        })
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

impl Surface for Cylinder {
    fn domain(&self) -> UvRange {
        self.domain
    }

    fn point(&self, u: f64, v: f64) -> Point3 {
        let (su, cu) = u.sin_cos();
        self.frame
            .to_world_point(self.radius * cu, self.radius * su, v)
    }

    fn d1(&self, u: f64, _v: f64) -> (Vec3, Vec3) {
        let (su, cu) = u.sin_cos();
        let du = frame_vec(&self.frame, -self.radius * su, self.radius * cu, 0.0);
        let dv = self.frame.z_dir.as_vec();
        (du, dv)
    }

    fn normal(&self, u: f64, _v: f64) -> Option<Dir3> {
        let (su, cu) = u.sin_cos();
        Dir3::try_from_vec(frame_vec(&self.frame, cu, su, 0.0))
    }

    fn is_u_periodic(&self) -> bool {
        true
    }

    fn descriptor(&self) -> Option<SurfaceDescriptor> {
        Some(SurfaceDescriptor::Cylinder {
            frame: self.frame,
            radius: self.radius,
        })
    }
}

/// Circular cone: `S(u, v) = origin + (ref_radius + v*sin(semi_angle))*(cos(u)*X + sin(u)*Y) + v*cos(semi_angle)*Z`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cone {
    frame: Ax3,
    ref_radius: f64,
    semi_angle: f64,
    domain: UvRange,
}

impl Cone {
    pub fn new(
        frame: Ax3,
        ref_radius: f64,
        semi_angle: f64,
        domain: UvRange,
    ) -> KernelResult<Self> {
        if !ref_radius.is_finite() || ref_radius < 0.0 {
            return Err(KernelError::InvalidParameter {
                context: "Cone::new",
                detail: format!("ref_radius must be >= 0, got {ref_radius}"),
            });
        }
        if !semi_angle.is_finite()
            || semi_angle.abs() <= 1e-12
            || semi_angle.abs() >= FRAC_PI_2 - 1e-12
        {
            return Err(KernelError::InvalidParameter {
                context: "Cone::new",
                detail: format!("semi_angle must lie in (-pi/2, 0) U (0, pi/2), got {semi_angle}"),
            });
        }
        Ok(Self {
            frame,
            ref_radius,
            semi_angle,
            domain,
        })
    }

    #[must_use]
    pub const fn frame(&self) -> Ax3 {
        self.frame
    }

    #[must_use]
    pub const fn ref_radius(&self) -> f64 {
        self.ref_radius
    }

    #[must_use]
    pub const fn semi_angle(&self) -> f64 {
        self.semi_angle
    }
}

impl Surface for Cone {
    fn domain(&self) -> UvRange {
        self.domain
    }

    fn point(&self, u: f64, v: f64) -> Point3 {
        let (su, cu) = u.sin_cos();
        let (sa, ca) = self.semi_angle.sin_cos();
        let r = self.ref_radius + v * sa;
        self.frame.to_world_point(r * cu, r * su, v * ca)
    }

    fn d1(&self, u: f64, v: f64) -> (Vec3, Vec3) {
        let (su, cu) = u.sin_cos();
        let (sa, ca) = self.semi_angle.sin_cos();
        let r = self.ref_radius + v * sa;
        let du = frame_vec(&self.frame, -r * su, r * cu, 0.0);
        let dv = frame_vec(&self.frame, sa * cu, sa * su, ca);
        (du, dv)
    }

    fn normal(&self, u: f64, _v: f64) -> Option<Dir3> {
        // Outward limiting normal stays well-defined even at the cone apex.
        let (su, cu) = u.sin_cos();
        let (sa, ca) = self.semi_angle.sin_cos();
        Dir3::try_from_vec(frame_vec(&self.frame, ca * cu, ca * su, -sa))
    }

    fn is_u_periodic(&self) -> bool {
        true
    }

    fn descriptor(&self) -> Option<SurfaceDescriptor> {
        Some(SurfaceDescriptor::Cone {
            frame: self.frame,
            ref_radius: self.ref_radius,
            semi_angle: self.semi_angle,
        })
    }
}

/// Sphere parameterized by azimuth `u` and latitude `v in [-pi/2, pi/2]`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Sphere {
    frame: Ax3,
    radius: f64,
    domain: UvRange,
}

impl Sphere {
    pub fn new(frame: Ax3, radius: f64, domain: UvRange) -> KernelResult<Self> {
        if !radius.is_finite() || radius <= 0.0 {
            return Err(KernelError::InvalidParameter {
                context: "Sphere::new",
                detail: format!("radius must be finite and positive, got {radius}"),
            });
        }
        Ok(Self {
            frame,
            radius,
            domain,
        })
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

impl Surface for Sphere {
    fn domain(&self) -> UvRange {
        self.domain
    }

    fn point(&self, u: f64, v: f64) -> Point3 {
        let (su, cu) = u.sin_cos();
        let (sv, cv) = v.sin_cos();
        self.frame.to_world_point(
            self.radius * cv * cu,
            self.radius * cv * su,
            self.radius * sv,
        )
    }

    fn d1(&self, u: f64, v: f64) -> (Vec3, Vec3) {
        let (su, cu) = u.sin_cos();
        let (sv, cv) = v.sin_cos();
        let du = frame_vec(
            &self.frame,
            -self.radius * cv * su,
            self.radius * cv * cu,
            0.0,
        );
        let dv = frame_vec(
            &self.frame,
            -self.radius * sv * cu,
            -self.radius * sv * su,
            self.radius * cv,
        );
        (du, dv)
    }

    fn normal(&self, u: f64, v: f64) -> Option<Dir3> {
        // Outward radial normal remains well-defined even at the north/south poles.
        let (su, cu) = u.sin_cos();
        let (sv, cv) = v.sin_cos();
        Dir3::try_from_vec(frame_vec(&self.frame, cv * cu, cv * su, sv))
    }

    fn is_u_periodic(&self) -> bool {
        true
    }

    fn descriptor(&self) -> Option<SurfaceDescriptor> {
        Some(SurfaceDescriptor::Sphere {
            frame: self.frame,
            radius: self.radius,
        })
    }
}

/// Torus parameterized by major angle `u` and minor tube angle `v`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Torus {
    frame: Ax3,
    major_radius: f64,
    minor_radius: f64,
    domain: UvRange,
}

impl Torus {
    pub fn new(
        frame: Ax3,
        major_radius: f64,
        minor_radius: f64,
        domain: UvRange,
    ) -> KernelResult<Self> {
        if !major_radius.is_finite()
            || !minor_radius.is_finite()
            || minor_radius <= 0.0
            || major_radius <= minor_radius
        {
            return Err(KernelError::InvalidParameter {
                context: "Torus::new",
                detail: format!("expected major > minor > 0, got ({major_radius}, {minor_radius})"),
            });
        }
        Ok(Self {
            frame,
            major_radius,
            minor_radius,
            domain,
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

impl Surface for Torus {
    fn domain(&self) -> UvRange {
        self.domain
    }

    fn point(&self, u: f64, v: f64) -> Point3 {
        let (su, cu) = u.sin_cos();
        let (sv, cv) = v.sin_cos();
        let r = self.major_radius + self.minor_radius * cv;
        self.frame
            .to_world_point(r * cu, r * su, self.minor_radius * sv)
    }

    fn d1(&self, u: f64, v: f64) -> (Vec3, Vec3) {
        let (su, cu) = u.sin_cos();
        let (sv, cv) = v.sin_cos();
        let r = self.major_radius + self.minor_radius * cv;
        let du = frame_vec(&self.frame, -r * su, r * cu, 0.0);
        let dv = frame_vec(
            &self.frame,
            -self.minor_radius * sv * cu,
            -self.minor_radius * sv * su,
            self.minor_radius * cv,
        );
        (du, dv)
    }

    fn normal(&self, u: f64, v: f64) -> Option<Dir3> {
        let (su, cu) = u.sin_cos();
        let (sv, cv) = v.sin_cos();
        Dir3::try_from_vec(frame_vec(&self.frame, cv * cu, cv * su, sv))
    }

    fn is_u_periodic(&self) -> bool {
        true
    }

    fn is_v_periodic(&self) -> bool {
        true
    }

    fn descriptor(&self) -> Option<SurfaceDescriptor> {
        Some(SurfaceDescriptor::Torus {
            frame: self.frame,
            major_radius: self.major_radius,
            minor_radius: self.minor_radius,
        })
    }
}
