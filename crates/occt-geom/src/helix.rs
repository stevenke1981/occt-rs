//! Analytic 3D helical curve (`HelixCurve3d`) and local surface differential properties
//! (`GeomLProp_SLProps`: Gaussian, mean, and principal curvatures).

use std::f64::consts::TAU;

use occt_core::{Curve3d, KernelError, KernelResult, ParamRange, Surface};
use occt_math::{Ax3, Dir3, Point3, Vec3};

use crate::frame_vec;

/// 3D circular helix in `frame`: `P(t) = O + R cos(t) X + R sin(t) Y + (pitch / 2π) t Z`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HelixCurve3d {
    frame: Ax3,
    radius: f64,
    pitch: f64,
    range: ParamRange,
}

impl HelixCurve3d {
    pub fn new(frame: Ax3, radius: f64, pitch: f64, range: ParamRange) -> KernelResult<Self> {
        if !radius.is_finite() || radius <= 0.0 || !pitch.is_finite() {
            return Err(KernelError::InvalidParameter {
                context: "HelixCurve3d::new",
                detail: "radius must be finite > 0 and pitch finite".to_owned(),
            });
        }
        Ok(Self {
            frame,
            radius,
            pitch,
            range,
        })
    }

    /// Exact closed-form arc length over the curve's parameter range.
    #[must_use]
    pub fn arc_length(&self) -> f64 {
        let slope = self.pitch / TAU;
        self.range.length() * self.radius.hypot(slope)
    }
}

impl Curve3d for HelixCurve3d {
    fn domain(&self) -> ParamRange {
        self.range
    }

    fn point(&self, t: f64) -> Point3 {
        let (s, c) = t.sin_cos();
        let z = (self.pitch / TAU) * t;
        self.frame
            .to_world_point(self.radius * c, self.radius * s, z)
    }

    fn d1(&self, t: f64) -> Vec3 {
        let (s, c) = t.sin_cos();
        frame_vec(
            &self.frame,
            -self.radius * s,
            self.radius * c,
            self.pitch / TAU,
        )
    }

    fn d2(&self, t: f64) -> Vec3 {
        let (s, c) = t.sin_cos();
        frame_vec(&self.frame, -self.radius * c, -self.radius * s, 0.0)
    }
}

/// Local surface curvature metrics matching OCCT `GeomLProp_SLProps`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfaceCurvature {
    pub gaussian: f64,
    pub mean: f64,
    pub k_min: f64,
    pub k_max: f64,
    pub normal: Dir3,
}

/// Evaluates Gaussian (`K`), mean (`H`), and principal curvatures (`k_min`, `k_max`) at `(u, v)`
/// using the first (`E, F, G`) and second (`L, M, N`) fundamental forms via central finite differences.
pub fn surface_principal_curvatures(
    surface: &dyn Surface,
    u: f64,
    v: f64,
) -> KernelResult<SurfaceCurvature> {
    let dom = surface.domain();
    let hu = (dom.u.length() * 1e-4).clamp(1e-6, 1e-3);
    let hv = (dom.v.length() * 1e-4).clamp(1e-6, 1e-3);
    let u0 = (u - hu).max(dom.u.start);
    let u1 = (u + hu).min(dom.u.end);
    let v0 = (v - hv).max(dom.v.start);
    let v1 = (v + hv).min(dom.v.end);
    let du_span = u1 - u0;
    let dv_span = v1 - v0;
    if du_span <= 1e-12 || dv_span <= 1e-12 {
        return Err(KernelError::DegenerateGeometry {
            context: "surface_principal_curvatures(domain span)",
        });
    }

    let (su, sv) = surface.d1(u, v);
    let normal = surface
        .normal(u, v)
        .or_else(|| Dir3::try_from_vec(su.cross(sv)))
        .ok_or(KernelError::DegenerateGeometry {
            context: "surface_principal_curvatures(normal)",
        })?;
    let n = normal.as_vec();

    let (su_u1, sv_u1) = surface.d1(u1, v);
    let (su_u0, sv_u0) = surface.d1(u0, v);
    let (_, sv_v1) = surface.d1(u, v1);
    let (_, sv_v0) = surface.d1(u, v0);

    let suu = (su_u1 - su_u0) / du_span;
    let suv = (sv_u1 - sv_u0) / du_span;
    let svv = (sv_v1 - sv_v0) / dv_span;

    let e = su.dot(su);
    let f = su.dot(sv);
    let g = sv.dot(sv);
    let denom = e * g - f * f;
    if denom <= 1e-18 {
        return Err(KernelError::DegenerateGeometry {
            context: "surface_principal_curvatures(first form)",
        });
    }
    let l = suu.dot(n);
    let m = suv.dot(n);
    let nn = svv.dot(n);

    let gaussian = (l * nn - m * m) / denom;
    let mean = 0.5 * (e * nn - 2.0 * f * m + g * l) / denom;
    let disc = (mean * mean - gaussian).max(0.0).sqrt();
    let k_min = mean - disc;
    let k_max = mean + disc;

    Ok(SurfaceCurvature {
        gaussian,
        mean,
        k_min,
        k_max,
        normal,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Cylinder, Sphere};
    use occt_core::UvRange;
    use std::f64::consts::FRAC_PI_2;

    #[test]
    fn helix_fd_and_surface_principal_curvatures() {
        let range = ParamRange::try_new(0.0, TAU * 2.0).expect("range");
        let h = HelixCurve3d::new(Ax3::STANDARD, 3.0, 2.0, range).expect("helix");
        let d_num = (h.point(1.2 + 1e-6) - h.point(1.2 - 1e-6)) * 0.5e6;
        assert!((h.d1(1.2) - d_num).norm() < 1e-5);
        let d2_num = (h.d1(1.2 + 1e-6) - h.d1(1.2 - 1e-6)) * 0.5e6;
        assert!((h.d2(1.2) - d2_num).norm() < 1e-5);
        let expected_len = 2.0 * (TAU * 3.0).hypot(2.0);
        assert!((h.arc_length() - expected_len).abs() < 1e-12);

        let s_uv = UvRange::new(
            ParamRange::try_new(0.0, TAU).expect("u"),
            ParamRange::try_new(-FRAC_PI_2, FRAC_PI_2).expect("v"),
        );
        let sph = Sphere::new(Ax3::STANDARD, 4.0, s_uv).expect("sph");
        let sc = surface_principal_curvatures(&sph, 0.5, 0.3).expect("sph curv");
        assert!((sc.gaussian - 1.0 / 16.0).abs() < 1e-5, "K={}", sc.gaussian);
        assert!((sc.mean.abs() - 0.25).abs() < 1e-5, "H={}", sc.mean);
        assert!((sc.k_max - sc.k_min).abs() < 1e-4);

        let c_uv = UvRange::new(
            ParamRange::try_new(0.0, TAU).expect("u"),
            ParamRange::try_new(0.0, 5.0).expect("v"),
        );
        let cyl = Cylinder::new(Ax3::STANDARD, 2.0, c_uv).expect("cyl");
        let cc = surface_principal_curvatures(&cyl, 0.7, 2.5).expect("cyl curv");
        assert!(cc.gaussian.abs() < 1e-6, "K={}", cc.gaussian);
        assert!((cc.mean.abs() - 0.25).abs() < 1e-5, "H={}", cc.mean);
    }
}
