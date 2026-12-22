//! Face surfaces: analytic descriptors, B-splines, swept, offset and trimmed.

use std::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use occt_core::{
    Curve3d, KernelResult, ParamRange, RawNurbsSurface, Surface, SurfaceDescriptor, TrimDomain,
    UvRange,
};
use occt_math::Point3;

use super::args::{Args, unsupported};
use super::curves::MAX_NESTING;
use super::{StepEntity, StepLoader};
use crate::imported::descriptor_domain;
use crate::step_units::{component, invalid};
use crate::swept::{ExtrusionSurface, OffsetSurface, RevolutionSurface};

pub(super) enum Shape {
    Analytic(SurfaceDescriptor),
    Free(Arc<dyn Surface>),
}

pub(super) struct LoadedSurface {
    pub shape: Shape,
    pub trim: TrimDomain,
}

/// A curve segment as a standalone parameter range for sweeping.
fn profile_range(from: f64, to: f64) -> KernelResult<ParamRange> {
    ParamRange::try_new(from.min(to), from.max(to))
}

fn closes(curve: &dyn Curve3d, range: ParamRange) -> bool {
    curve.point(range.start).distance(curve.point(range.end)) <= 1e-6
}

fn spline_domain(surface: &dyn Surface) -> TrimDomain {
    let natural = surface.domain();
    let (u, v) = (natural.u, natural.v);
    let samples = |r: ParamRange| (0..=8).map(move |i| r.lerp(f64::from(i) / 8.0));
    let joined = |a: Point3, b: Point3| a.distance(b) <= 1e-6;
    let u_closed = samples(v).all(|b| joined(surface.point(u.start, b), surface.point(u.end, b)));
    let v_closed = samples(u).all(|a| joined(surface.point(a, v.start), surface.point(a, v.end)));
    let pole = |at: f64| {
        let first = surface.point(u.start, at);
        samples(u)
            .all(|a| joined(surface.point(a, at), first))
            .then_some(at)
    };
    TrimDomain {
        natural,
        u_period: u_closed.then(|| u.length()),
        v_period: v_closed.then(|| v.length()),
        lower_pole: pole(v.start),
        upper_pole: pole(v.end),
    }
}

impl StepLoader<'_> {
    pub(super) fn surface(&self, id: u64, depth: u8) -> KernelResult<LoadedSurface> {
        if depth > MAX_NESTING {
            return Err(invalid(format!("cyclic or deeply nested surface #{id}")));
        }
        let e = self.entity(id)?;
        if let Some(mut data) = self.spline_surface(e)? {
            // Poles are already in millimetres.
            data.weights.truncate(data.control_grid.len());
            let surface: Arc<dyn Surface> = Arc::new(RawNurbsSurface::try_new(data)?);
            let trim = spline_domain(surface.as_ref());
            return Ok(LoadedSurface {
                shape: Shape::Free(surface),
                trim,
            });
        }
        if let Some(desc) = self.analytic_surface(e)? {
            let mut trim = descriptor_domain(desc, self.extent());
            if let Some(limit) = degenerate_limit(e, desc) {
                // Only the outer or the inner lens of a self-intersecting torus.
                let (start, end) = if Args::of(e).flag(4) {
                    (-limit, limit)
                } else {
                    (limit, TAU - limit)
                };
                trim.natural.v = ParamRange::try_new(start, end)?;
                trim.v_period = None;
                trim.lower_pole = Some(start);
                trim.upper_pole = Some(end);
            }
            return Ok(LoadedSurface {
                shape: Shape::Analytic(desc),
                trim,
            });
        }
        let args = Args::of(e);
        match e.entity_type.as_str() {
            "RECTANGULAR_TRIMMED_SURFACE" | "CURVE_BOUNDED_SURFACE" => {
                // The face's own loops bound the material.
                self.surface(args.id_at(1)?, depth + 1)
            }
            "SURFACE_OF_REVOLUTION" => self.revolution(&args),
            "SURFACE_OF_LINEAR_EXTRUSION" => self.extrusion(&args),
            "OFFSET_SURFACE" => {
                let basis = self.surface(args.id_at(1)?, depth + 1)?;
                let distance = self.length(&args, 2)?;
                let trim = basis.trim;
                let analytic = match basis.shape {
                    Shape::Analytic(desc) => offset_descriptor(desc, distance),
                    Shape::Free(_) => None,
                };
                if let Some(shape) = analytic {
                    return Ok(LoadedSurface {
                        shape: Shape::Analytic(shape),
                        trim: descriptor_domain(shape, self.extent()),
                    });
                }
                let basis: Arc<dyn Surface> = match basis.shape {
                    Shape::Free(surface) => surface,
                    Shape::Analytic(desc) => {
                        Arc::new(occt_core::DescriptorSurface::new(desc, trim.natural))
                    }
                };
                Ok(LoadedSurface {
                    shape: Shape::Free(Arc::new(OffsetSurface { basis, distance })),
                    trim,
                })
            }
            _ => Err(unsupported("surface entity", e)),
        }
    }

    fn analytic_surface(&self, e: &StepEntity) -> KernelResult<Option<SurfaceDescriptor>> {
        let kind = e.entity_type.as_str();
        if !matches!(
            kind,
            "PLANE"
                | "CYLINDRICAL_SURFACE"
                | "CONICAL_SURFACE"
                | "SPHERICAL_SURFACE"
                | "TOROIDAL_SURFACE"
                | "DEGENERATE_TOROIDAL_SURFACE"
        ) {
            return Ok(None);
        }
        let args = Args::of(e);
        let frame = self.load_axis2(args.id_at(1)?)?;
        Ok(Some(match kind {
            "PLANE" => SurfaceDescriptor::Plane { frame },
            "CYLINDRICAL_SURFACE" => SurfaceDescriptor::Cylinder {
                frame,
                radius: self.radius(&args, 2)?,
            },
            "CONICAL_SURFACE" => {
                let semi_angle = args.number(3)? * self.units.rad;
                if !(semi_angle.abs() > 1e-12 && semi_angle.abs() < FRAC_PI_2) {
                    return Err(invalid(format!("invalid cone angle in #{}", e.id)));
                }
                SurfaceDescriptor::Cone {
                    frame,
                    ref_radius: self.length(&args, 2)?,
                    semi_angle,
                }
            }
            "SPHERICAL_SURFACE" => SurfaceDescriptor::Sphere {
                frame,
                radius: self.radius(&args, 2)?,
            },
            _ => SurfaceDescriptor::Torus {
                frame,
                major_radius: self.radius(&args, 2)?,
                minor_radius: self.radius(&args, 3)?,
            },
        }))
    }

    fn revolution(&self, args: &Args<'_>) -> KernelResult<LoadedSurface> {
        let profile = self.bounded_curve(args.id_at(1)?, 1)?;
        let axis = self.entity(args.id_at(2)?)?;
        if axis.entity_type != "AXIS1_PLACEMENT" {
            return Err(unsupported("revolution axis", axis));
        }
        let axis = Args::of(axis);
        let origin = self.load_point(axis.id_at(1)?)?;
        let direction = self.load_dir(axis.id_at(2)?)?;
        let range = profile_range(profile.from, profile.to)?;
        let closed = closes(profile.curve.as_ref(), range);
        let off_axis = |t: f64| {
            let d = profile.curve.point(t) - origin;
            d.cross(direction.as_vec()).norm()
        };
        let pole = |t: f64| (off_axis(t) <= 1e-6).then_some(t);
        let trim = TrimDomain {
            natural: UvRange::new(ParamRange::try_new(0.0, TAU)?, range),
            u_period: Some(TAU),
            v_period: closed.then(|| range.length()),
            lower_pole: pole(range.start),
            upper_pole: pole(range.end),
        };
        let surface = RevolutionSurface {
            profile: profile.curve,
            domain: range,
            closed_profile: closed,
            origin,
            axis: direction,
        };
        Ok(LoadedSurface {
            shape: Shape::Free(Arc::new(surface)),
            trim,
        })
    }

    fn extrusion(&self, args: &Args<'_>) -> KernelResult<LoadedSurface> {
        let profile = self.bounded_curve(args.id_at(1)?, 1)?;
        let vector = self.entity(args.id_at(2)?)?;
        if vector.entity_type != "VECTOR" {
            return Err(unsupported("extrusion vector", vector));
        }
        let vector = Args::of(vector);
        let magnitude = self.radius(&vector, 2)?;
        let direction = self.load_dir(vector.id_at(1)?)?.as_vec() * magnitude;
        let range = profile_range(profile.from, profile.to)?;
        let closed = closes(profile.curve.as_ref(), range);
        let reach = self.extent() / magnitude;
        let domain = UvRange::new(range, ParamRange::try_new(-reach, reach)?);
        let trim = TrimDomain {
            natural: domain,
            u_period: closed.then(|| range.length()),
            v_period: None,
            lower_pole: None,
            upper_pole: None,
        };
        let surface = ExtrusionSurface {
            profile: profile.curve,
            domain,
            closed_profile: closed,
            direction,
        };
        Ok(LoadedSurface {
            shape: Shape::Free(Arc::new(surface)),
            trim,
        })
    }
}

fn degenerate_limit(e: &StepEntity, desc: SurfaceDescriptor) -> Option<f64> {
    component(e, "DEGENERATE_TOROIDAL_SURFACE")?;
    match desc {
        SurfaceDescriptor::Torus {
            major_radius,
            minor_radius,
            ..
        } if major_radius < minor_radius => Some((-major_radius / minor_radius).acos()),
        _ => None,
    }
}

/// Offsets of the natural quadrics stay analytic.
fn offset_descriptor(desc: SurfaceDescriptor, d: f64) -> Option<SurfaceDescriptor> {
    Some(match desc {
        SurfaceDescriptor::Plane { mut frame } => {
            frame.origin = frame.origin + frame.z_dir * d;
            SurfaceDescriptor::Plane { frame }
        }
        SurfaceDescriptor::Cylinder { frame, radius } if radius + d > 0.0 => {
            SurfaceDescriptor::Cylinder {
                frame,
                radius: radius + d,
            }
        }
        SurfaceDescriptor::Sphere { frame, radius } if radius + d > 0.0 => {
            SurfaceDescriptor::Sphere {
                frame,
                radius: radius + d,
            }
        }
        SurfaceDescriptor::Torus {
            frame,
            major_radius,
            minor_radius,
        } if minor_radius + d > 0.0 => SurfaceDescriptor::Torus {
            frame,
            major_radius,
            minor_radius: minor_radius + d,
        },
        _ => return None,
    })
}
