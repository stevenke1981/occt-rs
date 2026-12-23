//! Signed distance from a face surface, positive out of the material, for
//! analytic and free-form surfaces.

use std::sync::Arc;

use occt_core::{KernelResult, Surface, SurfaceDescriptor};
use occt_math::{Point3, Vec3};
use occt_topo::{BRepStore, FaceId};

use super::adjacency::Topology;
use super::framed::closed_directions;
use super::unsupported;

pub(super) enum Carrier {
    /// `flip` turns the gradient of the implicit form out of the material.
    Analytic {
        surface: SurfaceDescriptor,
        flip: f64,
    },
    /// Projected from the parameters of the previous query.
    Free {
        surface: Arc<dyn Surface>,
        flip: f64,
        closed: [bool; 2],
    },
}

impl Carrier {
    pub fn new(store: &BRepStore, topo: &Topology, face: FaceId) -> KernelResult<Self> {
        let surface = store.face(face)?.surface.clone();
        let sense = if topo.sense[&face] { 1.0 } else { -1.0 };
        if let Some(d) = surface.descriptor() {
            let frame = match d {
                SurfaceDescriptor::Plane { frame }
                | SurfaceDescriptor::Cylinder { frame, .. }
                | SurfaceDescriptor::Cone { frame, .. }
                | SurfaceDescriptor::Sphere { frame, .. }
                | SurfaceDescriptor::Torus { frame, .. } => frame,
                _ => return Err(unsupported("an unknown analytic surface")),
            };
            let hand = frame.x_dir.cross(frame.y_dir).dot(frame.z_dir.as_vec());
            // A plane's normal flips with its axes; radial surfaces likewise.
            let flip = sense * hand.signum();
            return Ok(Self::Analytic { surface: d, flip });
        }
        if surface.nurbs_surface_data().is_none() {
            return Err(unsupported(
                "a face is neither analytic nor a NURBS surface",
            ));
        }
        let closed = closed_directions(surface.as_ref());
        Ok(Self::Free {
            surface,
            flip: sense,
            closed,
        })
    }

    /// Parameters near `p` to start projecting from.
    pub fn locate(&self, p: Point3) -> [f64; 2] {
        let Self::Free { surface, .. } = self else {
            return [0.0; 2];
        };
        let d = surface.domain();
        let mut best = (f64::INFINITY, [d.u.start, d.v.start]);
        for i in 0..=48 {
            for j in 0..=48 {
                let uv = [d.u.lerp(f64::from(i) / 48.0), d.v.lerp(f64::from(j) / 48.0)];
                let distance = surface.point(uv[0], uv[1]).distance(p);
                if distance < best.0 {
                    best = (distance, uv);
                }
            }
        }
        best.1
    }

    /// Signed distance of `p` and its gradient.
    pub fn distance(&self, p: Point3, hint: &mut [f64; 2]) -> KernelResult<(f64, Vec3)> {
        match self {
            Self::Analytic { surface, flip } => {
                let (d, n) = implicit(*surface, p)
                    .ok_or_else(|| unsupported("a blend centre on a surface axis"))?;
                Ok((d * flip, n * *flip))
            }
            Self::Free {
                surface,
                flip,
                closed,
            } => {
                let domain = surface.domain();
                let limits = [domain.u, domain.v];
                let mut uv = *hint;
                for _ in 0..60 {
                    let r = surface.point(uv[0], uv[1]) - p;
                    let (du, dv) = surface.d1(uv[0], uv[1]);
                    let (a, b, c) = (du.dot(du), du.dot(dv), dv.dot(dv));
                    let det = a * c - b * b;
                    if det <= 1e-20 {
                        return Err(unsupported("a singular free-form surface"));
                    }
                    let (g, h) = (r.dot(du), r.dot(dv));
                    let step = [-(c * g - b * h) / det, -(a * h - b * g) / det];
                    for k in 0..2 {
                        let next = uv[k] + step[k];
                        uv[k] = if closed[k] {
                            limits[k].start
                                + (next - limits[k].start).rem_euclid(limits[k].length())
                        } else {
                            limits[k].clamp(next)
                        };
                    }
                    if (du * step[0] + dv * step[1]).norm() < 1e-13 {
                        break;
                    }
                }
                *hint = uv;
                let q = surface.point(uv[0], uv[1]);
                let (du, dv) = surface.d1(uv[0], uv[1]);
                let n = du
                    .cross(dv)
                    .try_normalize()
                    .ok_or_else(|| unsupported("a singular free-form surface"))?
                    .as_vec();
                let r = p - q;
                if (r - n * r.dot(n)).norm() > 1e-7 {
                    return Err(unsupported("the blend runs off a free-form surface"));
                }
                Ok((r.dot(n) * flip, n * *flip))
            }
        }
    }
}

/// Signed distance and unit gradient of the natural side of an analytic surface.
fn implicit(surface: SurfaceDescriptor, p: Point3) -> Option<(f64, Vec3)> {
    let radial = |frame: occt_math::Ax3| {
        let (x, y, z) = frame.to_local_coords(p);
        let rho = x.hypot(y);
        (rho > 1e-9).then(|| ((frame.x_dir * x + frame.y_dir * y) / rho, rho, z))
    };
    Some(match surface {
        SurfaceDescriptor::Plane { frame } => (frame.to_local_coords(p).2, frame.z_dir.as_vec()),
        SurfaceDescriptor::Cylinder { frame, radius } => {
            let (e, rho, _) = radial(frame)?;
            (rho - radius, e)
        }
        SurfaceDescriptor::Cone {
            frame,
            ref_radius,
            semi_angle,
        } => {
            let (e, rho, z) = radial(frame)?;
            let (s, c) = semi_angle.sin_cos();
            (
                (rho - ref_radius) * c - z * s,
                e * c - frame.z_dir.as_vec() * s,
            )
        }
        SurfaceDescriptor::Sphere { frame, radius } => {
            let d = p - frame.origin;
            let n = d.norm();
            (n > 1e-9).then(|| (n - radius, d / n))?
        }
        SurfaceDescriptor::Torus {
            frame,
            major_radius,
            minor_radius,
        } => {
            let (e, rho, z) = radial(frame)?;
            let q = rho - major_radius;
            let n = q.hypot(z);
            (n > 1e-9).then(|| {
                (
                    n - minor_radius,
                    e * (q / n) + frame.z_dir.as_vec() * (z / n),
                )
            })?
        }
        _ => return None,
    })
}
