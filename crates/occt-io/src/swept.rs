//! Evaluators for imported geometry that has no analytic descriptor: surfaces of
//! revolution and linear extrusion, offset surfaces and curves, composite curves
//! and re-parameterised (reversed or seam-crossing) edge curves.

use std::sync::Arc;

use occt_core::{
    Curve3d, NurbsSurfaceData, ParamRange, Surface, UvRange, extruded_nurbs_surface_data,
    revolved_nurbs_surface_data,
};
use occt_math::{Ax1, Dir3, Point3, Vec3};

/// Maps `t` into `[start, start + period)` while leaving values already inside the
/// closed period untouched.
pub(crate) fn wrap(t: f64, start: f64, period: f64) -> f64 {
    if t >= start - 1e-12 * period && t <= start + period + 1e-12 * period {
        t
    } else {
        start + (t - start).rem_euclid(period)
    }
}

/// Parameter of the point of `curve` closest to `p` and the remaining distance.
pub(crate) fn project_on_curve(curve: &dyn Curve3d, domain: ParamRange, p: Point3) -> (f64, f64) {
    const SAMPLES: usize = 256;
    let mut seeds: Vec<(f64, f64)> = (0..=SAMPLES)
        .map(|i| {
            let t = domain.lerp(i as f64 / SAMPLES as f64);
            (curve.point(t).distance(p), t)
        })
        .collect();
    seeds.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut best = seeds[0];
    for &(_, seed) in seeds.iter().take(4) {
        let mut t = seed;
        for _ in 0..40 {
            let delta = curve.point(t) - p;
            let d1 = curve.d1(t);
            let speed = d1.dot(d1);
            if speed <= 1e-300 {
                break;
            }
            let next = domain.clamp(t - delta.dot(d1) / speed);
            if (next - t).abs() <= 1e-15 * (1.0 + t.abs()) {
                break;
            }
            t = next;
        }
        let distance = curve.point(t).distance(p);
        if distance < best.0 {
            best = (distance, t);
        }
    }
    (best.1, best.0)
}

fn difference(f: impl Fn(f64) -> Point3, t: f64, h: f64) -> Vec3 {
    (f(t + h) - f(t - h)) * (0.5 / h)
}

/// `point(s) = inner(origin + sign * s)`, wrapping around closed curves.
#[derive(Debug)]
pub(crate) struct ShiftedCurve {
    pub inner: Arc<dyn Curve3d>,
    pub origin: f64,
    pub sign: f64,
    pub period: Option<f64>,
    pub length: f64,
}

impl ShiftedCurve {
    fn map(&self, s: f64) -> f64 {
        let t = self.origin + self.sign * s;
        self.period
            .map_or(t, |p| wrap(t, self.inner.domain().start, p))
    }
}

impl Curve3d for ShiftedCurve {
    fn domain(&self) -> ParamRange {
        ParamRange {
            start: 0.0,
            end: self.length,
        }
    }
    fn point(&self, s: f64) -> Point3 {
        self.inner.point(self.map(s))
    }
    fn d1(&self, s: f64) -> Vec3 {
        self.inner.d1(self.map(s)) * self.sign
    }
    fn d2(&self, s: f64) -> Vec3 {
        self.inner.d2(self.map(s))
    }
}

/// Segment `i` covers parameter `[i, i + 1]`, running from `from` to `to` on its parent.
#[derive(Debug)]
pub(crate) struct CompositeCurve {
    pub pieces: Vec<(Arc<dyn Curve3d>, f64, f64)>,
}

impl CompositeCurve {
    fn locate(&self, t: f64) -> (&dyn Curve3d, f64, f64) {
        let last = self.pieces.len().saturating_sub(1);
        let index = (t.max(0.0).floor() as usize).min(last);
        let (curve, from, to) = &self.pieces[index];
        (
            curve.as_ref(),
            from + (to - from) * (t - index as f64),
            to - from,
        )
    }
}

impl Curve3d for CompositeCurve {
    fn domain(&self) -> ParamRange {
        ParamRange {
            start: 0.0,
            end: self.pieces.len() as f64,
        }
    }
    fn point(&self, t: f64) -> Point3 {
        let (curve, local, _) = self.locate(t);
        curve.point(local)
    }
    fn d1(&self, t: f64) -> Vec3 {
        let (curve, local, scale) = self.locate(t);
        curve.d1(local) * scale
    }
    fn d2(&self, t: f64) -> Vec3 {
        let (curve, local, scale) = self.locate(t);
        curve.d2(local) * (scale * scale)
    }
}

/// `C(t) + distance * unit(C'(t) x direction)` (Open CASCADE `Geom_OffsetCurve`).
#[derive(Debug)]
pub(crate) struct OffsetCurve {
    pub basis: Arc<dyn Curve3d>,
    pub distance: f64,
    pub direction: Vec3,
}

impl Curve3d for OffsetCurve {
    fn domain(&self) -> ParamRange {
        self.basis.domain()
    }
    fn point(&self, t: f64) -> Point3 {
        let side = self.basis.d1(t).cross(self.direction);
        let length = side.norm();
        let p = self.basis.point(t);
        if length > 1e-300 {
            p + side * (self.distance / length)
        } else {
            p
        }
    }
    fn d1(&self, t: f64) -> Vec3 {
        let h = 1e-6 * self.basis.domain().length().clamp(1e-3, 1e3);
        difference(|s| self.point(s), t, h)
    }
    fn d2(&self, t: f64) -> Vec3 {
        let h = 1e-5 * self.basis.domain().length().clamp(1e-3, 1e3);
        (self.d1(t + h) - self.d1(t - h)) * (0.5 / h)
    }
}

/// `SURFACE_OF_REVOLUTION`: `u` is the angle about the axis, `v` the profile parameter.
#[derive(Debug)]
pub(crate) struct RevolutionSurface {
    pub profile: Arc<dyn Curve3d>,
    pub domain: ParamRange,
    pub closed_profile: bool,
    pub origin: Point3,
    pub axis: Dir3,
}

impl RevolutionSurface {
    fn parameter(&self, v: f64) -> f64 {
        if self.closed_profile {
            wrap(v, self.domain.start, self.domain.length())
        } else {
            v
        }
    }

    fn rotate(&self, v: Vec3, u: f64) -> Vec3 {
        let (s, c) = u.sin_cos();
        let z = self.axis.as_vec();
        v * c + z.cross(v) * s + z * (z.dot(v) * (1.0 - c))
    }
}

impl Surface for RevolutionSurface {
    fn domain(&self) -> UvRange {
        UvRange::new(
            ParamRange {
                start: 0.0,
                end: std::f64::consts::TAU,
            },
            self.domain,
        )
    }
    fn point(&self, u: f64, v: f64) -> Point3 {
        let local = self.profile.point(self.parameter(v)) - self.origin;
        self.origin + self.rotate(local, u)
    }
    fn d1(&self, u: f64, v: f64) -> (Vec3, Vec3) {
        let radial = self.point(u, v) - self.origin;
        (
            self.axis.as_vec().cross(radial),
            self.rotate(self.profile.d1(self.parameter(v)), u),
        )
    }
    fn is_u_periodic(&self) -> bool {
        true
    }
    fn is_v_periodic(&self) -> bool {
        self.closed_profile
    }

    fn nurbs_surface_data(&self) -> Option<NurbsSurfaceData> {
        let profile = self.profile.nurbs_curve_data()?;
        let pd = self.profile.domain();
        let tol = 1e-9 * (1.0 + pd.length());
        if pd.start > self.domain.start + tol || pd.end < self.domain.end - tol {
            return None;
        }
        let axis = Ax1 {
            origin: self.origin,
            direction: self.axis,
        };
        let u_range = ParamRange::try_new(0.0, std::f64::consts::TAU).ok()?;
        revolved_nurbs_surface_data(&profile, axis, u_range)
    }
}

/// `SURFACE_OF_LINEAR_EXTRUSION`: `S(u, v) = C(u) + v * direction`.
#[derive(Debug)]
pub(crate) struct ExtrusionSurface {
    pub profile: Arc<dyn Curve3d>,
    pub domain: UvRange,
    pub closed_profile: bool,
    pub direction: Vec3,
}

impl ExtrusionSurface {
    fn parameter(&self, u: f64) -> f64 {
        if self.closed_profile {
            wrap(u, self.domain.u.start, self.domain.u.length())
        } else {
            u
        }
    }
}

impl Surface for ExtrusionSurface {
    fn domain(&self) -> UvRange {
        self.domain
    }
    fn point(&self, u: f64, v: f64) -> Point3 {
        self.profile.point(self.parameter(u)) + self.direction * v
    }
    fn d1(&self, u: f64, _v: f64) -> (Vec3, Vec3) {
        (self.profile.d1(self.parameter(u)), self.direction)
    }
    fn is_u_periodic(&self) -> bool {
        self.closed_profile
    }

    fn nurbs_surface_data(&self) -> Option<NurbsSurfaceData> {
        let profile = self.profile.nurbs_curve_data()?;
        let pd = self.profile.domain();
        let tol = 1e-9 * (1.0 + pd.length());
        if pd.start > self.domain.u.start + tol || pd.end < self.domain.u.end - tol {
            return None;
        }
        extruded_nurbs_surface_data(&profile, self.direction, self.domain.v)
    }
}

/// `OFFSET_SURFACE`: the basis displaced along its `du x dv` normal.
#[derive(Debug)]
pub(crate) struct OffsetSurface {
    pub basis: Arc<dyn Surface>,
    pub distance: f64,
}

impl OffsetSurface {
    fn normal_of_basis(&self, u: f64, v: f64) -> Vec3 {
        let unit = |u, v| {
            let (du, dv) = self.basis.d1(u, v);
            let n = du.cross(dv);
            let length = n.norm();
            (length > 1e-12 * du.norm().max(dv.norm()).powi(2)).then(|| n * (1.0 / length))
        };
        // At a collapsed boundary take the limit from just inside the domain.
        let domain = self.basis.domain();
        unit(u, v)
            .or_else(|| {
                let step = 1e-6 * domain.v.length();
                let inward = if v > domain.v.lerp(0.5) { -step } else { step };
                unit(u, v + inward)
            })
            .or_else(|| {
                let step = 1e-6 * domain.u.length();
                let inward = if u > domain.u.lerp(0.5) { -step } else { step };
                unit(u + inward, v)
            })
            .unwrap_or(Vec3::ZERO)
    }
}

impl Surface for OffsetSurface {
    fn domain(&self) -> UvRange {
        self.basis.domain()
    }
    fn point(&self, u: f64, v: f64) -> Point3 {
        self.basis.point(u, v) + self.normal_of_basis(u, v) * self.distance
    }
    fn d1(&self, u: f64, v: f64) -> (Vec3, Vec3) {
        let domain = self.basis.domain();
        let h = 1e-6 * domain.u.length().clamp(1e-3, 1e3);
        let k = 1e-6 * domain.v.length().clamp(1e-3, 1e3);
        (
            difference(|s| self.point(s, v), u, h),
            difference(|t| self.point(u, t), v, k),
        )
    }
    fn is_u_periodic(&self) -> bool {
        self.basis.is_u_periodic()
    }
    fn is_v_periodic(&self) -> bool {
        self.basis.is_v_periodic()
    }
}
