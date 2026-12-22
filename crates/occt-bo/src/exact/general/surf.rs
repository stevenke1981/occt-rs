//! Face carrier model: analytic quadrics and tori with closed forms, and
//! free-form NURBS surfaces through projection.

use std::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use occt_core::{Curve3d, KernelResult, ParamRange, Surface, SurfaceDescriptor, UvRange};
use occt_geom::{Cone, Cylinder, Plane, Sphere, Torus};
use occt_math::{Ax3, Dir3, Point3, Vec3};

use super::curve::{self, Roots};
use super::nurbs::Nurbs;
use super::unsupported;

#[derive(Debug, Clone)]
pub(super) enum Kind {
    Plane,
    Cylinder { r: f64 },
    Cone { r: f64, a: f64 },
    Sphere { r: f64 },
    Torus { major: f64, minor: f64 },
    Nurbs(Arc<Nurbs>),
}

#[derive(Debug, Clone)]
pub(super) struct Surf {
    pub frame: Ax3,
    pub kind: Kind,
}

impl Surf {
    pub fn from_surface(surface: &dyn Surface) -> KernelResult<Self> {
        let (frame, kind) = match surface.descriptor() {
            Some(SurfaceDescriptor::Plane { frame }) => (frame, Kind::Plane),
            Some(SurfaceDescriptor::Cylinder { frame, radius }) => {
                (frame, Kind::Cylinder { r: radius })
            }
            Some(SurfaceDescriptor::Cone {
                frame,
                ref_radius,
                semi_angle,
            }) => (
                frame,
                Kind::Cone {
                    r: ref_radius,
                    a: semi_angle,
                },
            ),
            Some(SurfaceDescriptor::Sphere { frame, radius }) => {
                (frame, Kind::Sphere { r: radius })
            }
            Some(SurfaceDescriptor::Torus {
                frame,
                major_radius,
                minor_radius,
            }) => (
                frame,
                Kind::Torus {
                    major: major_radius,
                    minor: minor_radius,
                },
            ),
            _ => {
                let Some(data) = surface.spline_form() else {
                    return Err(unsupported(
                        "face surface is neither analytic nor a NURBS surface",
                    ));
                };
                (Ax3::STANDARD, Kind::Nurbs(Arc::new(Nurbs::new(data)?)))
            }
        };
        let hand = frame.x_dir.cross(frame.y_dir).dot(frame.z_dir.as_vec());
        if (hand - 1.0).abs() > 1e-9 {
            return Err(unsupported("surface frame is not right-handed orthonormal"));
        }
        Ok(match kind {
            // The same surface and normal with a positive angle, as STEP requires.
            Kind::Cone { r, a } if a < 0.0 => Self {
                frame: Ax3 {
                    y_dir: -frame.y_dir,
                    z_dir: -frame.z_dir,
                    ..frame
                },
                kind: Kind::Cone { r, a: -a },
            },
            _ => Self { frame, kind },
        })
    }

    pub fn is_plane(&self) -> bool {
        matches!(self.kind, Kind::Plane)
    }

    /// Period of parameter `k`, for closed directions.
    pub fn period(&self, k: usize) -> Option<f64> {
        match &self.kind {
            Kind::Plane => None,
            Kind::Nurbs(n) => n.closed[k].then(|| n.hi[k] - n.lo[k]),
            Kind::Torus { .. } => Some(TAU),
            _ => (k == 0).then_some(TAU),
        }
    }

    pub fn u_periodic(&self) -> bool {
        self.period(0).is_some()
    }

    pub fn v_periodic(&self) -> bool {
        self.period(1).is_some()
    }

    /// Moves `uv` by whole periods to the branch nearest `near`.
    pub fn unwrap_near(&self, uv: &mut [f64; 2], near: [f64; 2]) {
        for k in 0..2 {
            if let Some(period) = self.period(k) {
                uv[k] += period * ((near[k] - uv[k]) / period).round();
            }
        }
    }

    /// Degenerate parameter lines as `(v, traversed towards +u)`.
    pub fn poles(&self) -> Vec<(f64, bool)> {
        match &self.kind {
            Kind::Sphere { .. } => vec![(-FRAC_PI_2, true), (FRAC_PI_2, false)],
            Kind::Nurbs(n) => n.poles.iter().map(|x| (x.0, x.0 == n.lo[1])).collect(),
            _ => Vec::new(),
        }
    }

    /// `u` range covered by a degenerate line.
    pub fn u_window(&self) -> [f64; 2] {
        match &self.kind {
            Kind::Nurbs(n) => [n.lo[0], n.hi[0]],
            _ => [0.0, TAU],
        }
    }

    /// Parameters where a curve meets this surface.
    pub fn crossings(&self, curve: &dyn Curve3d, speed: f64, a: f64, b: f64) -> Roots {
        match &self.kind {
            Kind::Nurbs(n) => n.crossings(curve, speed, a, b),
            _ => {
                let f = |t: f64| self.implicit(curve.point(t));
                curve::roots(&f, speed, a, b)
            }
        }
    }

    fn radial(&self, u: f64) -> Vec3 {
        let (s, c) = u.sin_cos();
        self.frame.x_dir * c + self.frame.y_dir * s
    }

    pub fn point(&self, u: f64, v: f64) -> Point3 {
        let f = &self.frame;
        let z = f.z_dir.as_vec();
        match self.kind {
            Kind::Nurbs(ref n) => n.point(u, v),
            Kind::Plane => f.to_world_point(u, v, 0.0),
            Kind::Cylinder { r } => f.origin + self.radial(u) * r + z * v,
            Kind::Cone { r, a } => {
                f.origin + self.radial(u) * (r + v * a.sin()) + z * (v * a.cos())
            }
            Kind::Sphere { r } => f.origin + self.radial(u) * (r * v.cos()) + z * (r * v.sin()),
            Kind::Torus { major, minor } => {
                f.origin + self.radial(u) * (major + minor * v.cos()) + z * (minor * v.sin())
            }
        }
    }

    pub fn point_d1(&self, u: f64, v: f64) -> (Point3, Vec3, Vec3) {
        if let Kind::Nurbs(n) = &self.kind {
            return n.point_d1(u, v);
        }
        let (su, sv) = self.d1(u, v);
        (self.point(u, v), su, sv)
    }

    pub fn d1(&self, u: f64, v: f64) -> (Vec3, Vec3) {
        let f = &self.frame;
        let z = f.z_dir.as_vec();
        let (su, cu) = u.sin_cos();
        let tangent = f.y_dir * cu - f.x_dir * su;
        match self.kind {
            Kind::Nurbs(ref n) => n.d1(u, v),
            Kind::Plane => (f.x_dir.as_vec(), f.y_dir.as_vec()),
            Kind::Cylinder { r } => (tangent * r, z),
            Kind::Cone { r, a } => (
                tangent * (r + v * a.sin()),
                self.radial(u) * a.sin() + z * a.cos(),
            ),
            Kind::Sphere { r } => (
                tangent * (r * v.cos()),
                self.radial(u) * (-r * v.sin()) + z * (r * v.cos()),
            ),
            Kind::Torus { major, minor } => (
                tangent * (major + minor * v.cos()),
                self.radial(u) * (-minor * v.sin()) + z * (minor * v.cos()),
            ),
        }
    }

    /// Natural unit normal `du x dv` (limit value at poles and apices).
    pub fn normal(&self, u: f64, v: f64) -> Vec3 {
        let z = self.frame.z_dir.as_vec();
        match self.kind {
            Kind::Nurbs(ref n) => n.normal(u, v),
            Kind::Plane => z,
            Kind::Cylinder { .. } => self.radial(u),
            Kind::Cone { a, .. } => self.radial(u) * a.cos() - z * a.sin(),
            Kind::Sphere { .. } | Kind::Torus { .. } => self.radial(u) * v.cos() + z * v.sin(),
        }
    }

    /// Signed distance, positive on the side of the natural normal.
    pub fn implicit(&self, p: Point3) -> f64 {
        let (x, y, z) = self.frame.to_local_coords(p);
        match self.kind {
            Kind::Nurbs(ref n) => n.implicit(p),
            Kind::Plane => z,
            Kind::Cylinder { r } => x.hypot(y) - r,
            Kind::Cone { r, a } => (x.hypot(y) - r) * a.cos() - z * a.sin(),
            Kind::Sphere { r } => x.hypot(y).hypot(z) - r,
            Kind::Torus { major, minor } => (x.hypot(y) - major).hypot(z) - minor,
        }
    }

    /// Unit gradient of [`Self::implicit`].
    pub fn gradient(&self, p: Point3) -> Vec3 {
        let (x, y, z) = self.frame.to_local_coords(p);
        let f = &self.frame;
        let rho = x.hypot(y);
        let radial = if rho > 1e-12 {
            (f.x_dir * x + f.y_dir * y) / rho
        } else {
            f.x_dir.as_vec()
        };
        let zd = f.z_dir.as_vec();
        match self.kind {
            Kind::Nurbs(ref n) => {
                let q = n.project(p, None).0;
                n.normal(q[0], q[1])
            }
            Kind::Plane => zd,
            Kind::Cylinder { .. } => radial,
            Kind::Cone { a, .. } => radial * a.cos() - zd * a.sin(),
            Kind::Sphere { .. } => {
                let d = p - f.origin;
                let n = d.norm();
                if n > 1e-12 { d / n } else { zd }
            }
            Kind::Torus { major, .. } => {
                let q = rho - major;
                let n = q.hypot(z);
                if n > 1e-12 {
                    radial * (q / n) + zd * (z / n)
                } else {
                    radial
                }
            }
        }
    }

    /// Parameters of the closest surface point; analytic `u` in `(-pi, pi]`.
    pub fn invert(&self, p: Point3) -> [f64; 2] {
        let (x, y, z) = self.frame.to_local_coords(p);
        match self.kind {
            Kind::Nurbs(ref n) => n.project(p, None).0,
            Kind::Plane => [x, y],
            Kind::Cylinder { .. } => [y.atan2(x), z],
            Kind::Cone { r, a } => [y.atan2(x), (x.hypot(y) - r) * a.sin() + z * a.cos()],
            Kind::Sphere { .. } => [y.atan2(x), z.atan2(x.hypot(y))],
            Kind::Torus { major, .. } => [y.atan2(x), z.atan2(x.hypot(y) - major)],
        }
    }

    /// Inversion of a point known to be close to the parameters `near`.
    pub fn invert_near(&self, p: Point3, near: [f64; 2]) -> [f64; 2] {
        match &self.kind {
            Kind::Nurbs(n) => n.project(p, Some(near)).0,
            _ => self.invert(p),
        }
    }

    /// True where `u` is undefined (sphere pole, cone apex).
    pub fn singular(&self, p: Point3) -> bool {
        if let Kind::Nurbs(n) = &self.kind {
            return n.pole(p);
        }
        if !matches!(self.kind, Kind::Sphere { .. } | Kind::Cone { .. }) {
            return false;
        }
        let (x, y, _) = self.frame.to_local_coords(p);
        x.hypot(y) < 1e-7
    }

    pub fn apex_v(&self) -> Option<f64> {
        match self.kind {
            Kind::Cone { r, a } => Some(-r / a.sin()),
            _ => None,
        }
    }

    /// Characteristic radius used to scale parameter differences.
    pub fn size(&self) -> f64 {
        match self.kind {
            Kind::Nurbs(ref n) => 0.5 * n.size,
            Kind::Plane => 1.0,
            Kind::Cylinder { r } | Kind::Sphere { r } => r,
            Kind::Cone { r, .. } => r.max(1.0),
            Kind::Torus { major, minor } => major + minor,
        }
    }

    /// Least-squares `(du, dv)` reproducing the tangent `d` at `(u, v)`.
    pub fn uv_direction(&self, u: f64, v: f64, d: Vec3) -> [f64; 2] {
        let (su, sv) = self.d1(u, v);
        let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let det = a * c - b * b;
        let (g, h) = (su.dot(d), sv.dot(d));
        if det.abs() <= 1e-20 {
            return [0.0, if c > 0.0 { h / c } else { 0.0 }];
        }
        [(c * g - b * h) / det, (a * h - b * g) / det]
    }

    /// Returns `Some(true)` for coincident surfaces with equal natural normals,
    /// `Some(false)` for coincident surfaces with opposite ones.
    pub fn same_surface(&self, other: &Self, eps: f64) -> Option<bool> {
        let z = self.frame.z_dir.as_vec();
        let oz = other.frame.z_dir.as_vec();
        let parallel = z.cross(oz).norm() < 1e-10;
        let delta = other.frame.origin - self.frame.origin;
        let on_axis = delta.cross(z).norm() < eps;
        match (&self.kind, &other.kind) {
            (Kind::Nurbs(a), Kind::Nurbs(b)) => (a.data == b.data).then_some(true),
            (Kind::Plane, Kind::Plane) => {
                (parallel && delta.dot(z).abs() < eps).then_some(z.dot(oz) > 0.0)
            }
            (&Kind::Cylinder { r: a }, &Kind::Cylinder { r: b }) => {
                (parallel && on_axis && (a - b).abs() < eps).then_some(true)
            }
            (&Kind::Sphere { r: a }, &Kind::Sphere { r: b }) => {
                (delta.norm() < eps && (a - b).abs() < eps).then_some(true)
            }
            (&Kind::Torus { major: a, minor: b }, &Kind::Torus { major: c, minor: d }) => {
                (parallel && delta.norm() < eps && (a - c).abs() < eps && (b - d).abs() < eps)
                    .then_some(true)
            }
            (&Kind::Cone { r: ra, a: aa }, &Kind::Cone { r: rb, a: ab }) => {
                let apex_a = self.frame.origin + z * (-ra / aa.tan());
                let apex_b = other.frame.origin + oz * (-rb / ab.tan());
                // Opening direction of the nappe with non-negative radius.
                let open_a = z * aa.signum();
                let open_b = oz * ab.signum();
                (parallel
                    && apex_a.distance(apex_b) < eps
                    && open_a.dot(open_b) > 0.0
                    && (aa.abs() - ab.abs()).abs() < 1e-10)
                    .then_some(true)
            }
            _ => None,
        }
    }

    /// The same point set reparameterized by a new frame.
    pub fn with_frame(&self, frame: Ax3) -> Self {
        Self {
            frame,
            kind: self.kind.clone(),
        }
    }

    /// Rotates the `u = 0` meridian by `angle` about the axis.
    pub fn rotated(&self, angle: f64) -> Self {
        if self.is_plane() || matches!(self.kind, Kind::Nurbs(_)) || angle == 0.0 {
            return self.clone();
        }
        let f = self.frame;
        let (s, c) = angle.sin_cos();
        let x = Dir3::try_from_vec(f.x_dir * c + f.y_dir * s).unwrap_or(f.x_dir);
        let y = Dir3::try_from_vec(f.z_dir.cross(x)).unwrap_or(f.y_dir);
        self.with_frame(Ax3 {
            origin: f.origin,
            x_dir: x,
            y_dir: y,
            z_dir: f.z_dir,
        })
    }

    /// Builds the kernel surface covering the given parameter box.
    pub fn to_surface(&self, u: [f64; 2], v: [f64; 2]) -> KernelResult<Arc<dyn Surface>> {
        let mut v = v;
        if matches!(self.kind, Kind::Sphere { .. }) {
            v = [v[0].max(-FRAC_PI_2), v[1].min(FRAC_PI_2)];
        }
        let domain = UvRange::new(
            ParamRange::try_new(u[0], u[1].max(u[0] + 1e-9))?,
            ParamRange::try_new(v[0], v[1].max(v[0] + 1e-9))?,
        );
        Ok(match self.kind {
            Kind::Nurbs(ref n) => n.surface.clone(),
            Kind::Plane => Arc::new(Plane::new(self.frame, domain)),
            Kind::Cylinder { r } => Arc::new(Cylinder::new(self.frame, r, domain)?),
            Kind::Cone { r, a } => Arc::new(Cone::new(self.frame, r, a, domain)?),
            Kind::Sphere { r } => Arc::new(Sphere::new(self.frame, r, domain)?),
            Kind::Torus { major, minor } => Arc::new(Torus::new(self.frame, major, minor, domain)?),
        })
    }
}
