//! Procedural swept surfaces (`Geom_SurfaceOfLinearExtrusion`, `Geom_SurfaceOfRevolution`).

use std::f64::consts::TAU;
use std::sync::Arc;

use occt_core::{
    Curve3d, KernelError, KernelResult, NurbsSurfaceData, ParamRange, Surface, UvRange,
    extruded_nurbs_surface_data, revolved_nurbs_surface_data,
};
use occt_math::{Ax1, Dir3, Point3, Trsf, Vec3};

/// Linear extrusion of a profile curve along a unit direction: `S(u, v) = C(u) + v * dir`.
#[derive(Debug, Clone)]
pub struct SurfaceOfLinearExtrusion {
    profile: Arc<dyn Curve3d>,
    direction: Dir3,
    v_range: ParamRange,
}

impl SurfaceOfLinearExtrusion {
    pub fn new(
        profile: Arc<dyn Curve3d>,
        direction: Dir3,
        v_range: ParamRange,
    ) -> KernelResult<Self> {
        if v_range.length() <= 0.0 {
            return Err(KernelError::InvalidParameter {
                context: "SurfaceOfLinearExtrusion::new",
                detail: "v_range length must be positive".to_owned(),
            });
        }
        Ok(Self {
            profile,
            direction,
            v_range,
        })
    }

    #[must_use]
    pub const fn direction(&self) -> Dir3 {
        self.direction
    }
}

impl Surface for SurfaceOfLinearExtrusion {
    fn domain(&self) -> UvRange {
        UvRange::new(self.profile.domain(), self.v_range)
    }

    fn point(&self, u: f64, v: f64) -> Point3 {
        self.profile.point(u) + self.direction * v
    }

    fn d1(&self, u: f64, _v: f64) -> (Vec3, Vec3) {
        (self.profile.d1(u), self.direction.as_vec())
    }

    fn is_u_periodic(&self) -> bool {
        self.profile.is_closed()
    }

    fn nurbs_surface_data(&self) -> Option<NurbsSurfaceData> {
        let profile = self.profile.nurbs_curve_data()?;
        extruded_nurbs_surface_data(&profile, self.direction.as_vec(), self.v_range)
    }
}

/// Surface of revolution of a profile curve around `axis`:
/// `u` is the azimuth angle in `[u_start, u_end]` and `v` is the profile parameter.
#[derive(Debug, Clone)]
pub struct SurfaceOfRevolution {
    profile: Arc<dyn Curve3d>,
    axis: Ax1,
    u_range: ParamRange,
    is_full: bool,
}

impl SurfaceOfRevolution {
    pub fn new(profile: Arc<dyn Curve3d>, axis: Ax1, u_range: ParamRange) -> KernelResult<Self> {
        if u_range.length() <= 0.0 || u_range.length() > TAU + 1e-9 {
            return Err(KernelError::InvalidParameter {
                context: "SurfaceOfRevolution::new",
                detail: "u_range length must lie in (0, 2*pi]".to_owned(),
            });
        }
        let is_full = (u_range.length() - TAU).abs() <= 1e-9;
        Ok(Self {
            profile,
            axis,
            u_range,
            is_full,
        })
    }

    pub fn full(profile: Arc<dyn Curve3d>, axis: Ax1) -> KernelResult<Self> {
        Self::new(profile, axis, ParamRange::try_new(0.0, TAU)?)
    }

    #[must_use]
    pub const fn axis(&self) -> Ax1 {
        self.axis
    }
}

impl Surface for SurfaceOfRevolution {
    fn domain(&self) -> UvRange {
        UvRange::new(self.u_range, self.profile.domain())
    }

    fn point(&self, u: f64, v: f64) -> Point3 {
        let rot = Trsf::rotation(self.axis, u);
        rot.apply_point(self.profile.point(v))
    }

    fn d1(&self, u: f64, v: f64) -> (Vec3, Vec3) {
        let rot = Trsf::rotation(self.axis, u);
        let p = rot.apply_point(self.profile.point(v));
        let radial = p - self.axis.origin;
        // d/du (Rodrigues rotation around k) = k x (p - origin)
        let du = self.axis.direction.as_vec().cross(radial);
        let dv = rot.apply_vec(self.profile.d1(v));
        (du, dv)
    }

    fn is_u_periodic(&self) -> bool {
        self.is_full
    }

    fn is_v_periodic(&self) -> bool {
        self.profile.is_closed()
    }

    fn nurbs_surface_data(&self) -> Option<NurbsSurfaceData> {
        let profile = self.profile.nurbs_curve_data()?;
        revolved_nurbs_surface_data(&profile, self.axis, self.u_range)
    }
}
