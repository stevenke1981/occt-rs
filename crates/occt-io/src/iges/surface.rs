//! IGES surface entities as analytic descriptors, B-splines, offsets and ruled
//! surfaces, with the boundary of each untrimmed bounded surface.

use std::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use occt_core::{
    Curve3d, DescriptorSurface, KernelResult, NurbsSurfaceData, ParamRange, RawNurbsSurface,
    Surface, SurfaceDescriptor, TrimDomain, UvRange,
};
use occt_math::{Ax1, Ax3, Dir3, Point3, Trsf, Vec3};

use super::curve::{Geo, MAX_DEPTH, Source, scale_of};
use super::nurbs;
use super::parse::{Entry, bad};
use super::revolution;
use crate::imported::descriptor_domain;
use crate::swept::OffsetSurface;

#[derive(Debug, Clone)]
pub(super) enum Shape {
    Analytic(SurfaceDescriptor),
    Spline(NurbsSurfaceData),
    Offset(Box<Shape>, f64),
    /// `(1 - v) a(u) + v b(u)` with `u` running over both curves.
    Ruled(Geo, Geo),
}

#[derive(Debug, Clone)]
pub(super) struct Surf {
    pub shape: Shape,
    /// The IGES normal is opposite to the normal of `shape`.
    pub reversed: bool,
    /// Loop around the untrimmed surface, counterclockwise about the IGES normal.
    /// Empty when the surface is unbounded or its boundary is not known.
    pub boundary: Vec<Geo>,
}

impl Surf {
    pub fn new(shape: Shape, reversed: bool, boundary: Vec<Geo>) -> Self {
        Self {
            shape,
            reversed,
            boundary,
        }
    }
}

#[derive(Debug)]
struct RuledSurface {
    a: (Arc<dyn Curve3d>, ParamRange),
    b: (Arc<dyn Curve3d>, ParamRange),
}

impl Surface for RuledSurface {
    fn domain(&self) -> UvRange {
        let unit = ParamRange {
            start: 0.0,
            end: 1.0,
        };
        UvRange::new(unit, unit)
    }
    fn point(&self, u: f64, v: f64) -> Point3 {
        let p = self.a.0.point(self.a.1.lerp(u));
        let q = self.b.0.point(self.b.1.lerp(u));
        p + (q - p) * v
    }
    fn d1(&self, u: f64, v: f64) -> (Vec3, Vec3) {
        let (s, t) = (self.a.1.lerp(u), self.b.1.lerp(u));
        let du = self.a.0.d1(s) * ((1.0 - v) * self.a.1.length())
            + self.b.0.d1(t) * (v * self.b.1.length());
        (du, self.b.0.point(t) - self.a.0.point(s))
    }
}

/// Parameter facts of a free-form surface read from its sampled edges.
fn free_domain(surface: &dyn Surface) -> TrimDomain {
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

impl Shape {
    /// An evaluator and its parameter facts; `extent` bounds unbounded directions.
    pub fn build(&self, extent: f64) -> KernelResult<(Arc<dyn Surface>, TrimDomain)> {
        Ok(match self {
            &Self::Analytic(desc) => {
                let trim = descriptor_domain(desc, extent);
                (Arc::new(DescriptorSurface::new(desc, trim.natural)), trim)
            }
            Self::Spline(data) => {
                let surface: Arc<dyn Surface> = Arc::new(RawNurbsSurface::try_new(data.clone())?);
                let trim = free_domain(surface.as_ref());
                (surface, trim)
            }
            Self::Offset(basis, distance) => {
                let (basis, trim) = basis.build(extent)?;
                let surface = OffsetSurface {
                    basis,
                    distance: *distance,
                };
                (Arc::new(surface), trim)
            }
            Self::Ruled(a, b) => {
                let surface: Arc<dyn Surface> = Arc::new(RuledSurface {
                    a: a.curve()?,
                    b: b.curve()?,
                });
                let trim = free_domain(surface.as_ref());
                (surface, trim)
            }
        })
    }
}

/// A right-handed frame from the placement entities of types 190 to 198.
fn frame(origin: Point3, z: Dir3, x: Option<Dir3>) -> Option<Ax3> {
    let fallback = || {
        if z.cross(Dir3::X).norm() > 1e-6 {
            Dir3::X
        } else {
            Dir3::Y
        }
    };
    x.and_then(|x| Ax3::try_from_origin_z_x(origin, z, x))
        .or_else(|| Ax3::try_from_origin_z_x(origin, z, fallback()))
}

/// Analytic surfaces of types 190, 192, 194, 196 and 198.
fn analytic(src: &Source<'_>, e: &Entry, m: &Trsf) -> KernelResult<Surf> {
    let origin = src.location(e.pointer(1)?, m)?;
    let scale = scale_of(m);
    let radius = |i: usize| -> KernelResult<f64> {
        let r = e.real(i)? * scale;
        (r > 0.0)
            .then_some(r)
            .ok_or_else(|| e.error("radius must be positive"))
    };
    // Parameter positions of the axis and of the optional reference direction.
    let (axis_at, x_at) = match e.etype {
        190 => (2, 3),
        192 => (2, 4),
        194 => (2, 5),
        196 => (3, 4),
        _ => (2, 5),
    };
    let axis = match e.pointer(axis_at)? {
        0 => Dir3::try_from_vec(m.apply_vec(Vec3::Z)).unwrap_or(Dir3::Z),
        p => src.direction(p, m)?,
    };
    let x = match e.pointer(x_at)? {
        0 => None,
        p => Some(src.direction(p, m)?),
    };
    let frame = frame(origin, axis, x).ok_or_else(|| e.error("invalid placement"))?;
    let desc = match e.etype {
        190 => SurfaceDescriptor::Plane { frame },
        192 => SurfaceDescriptor::Cylinder {
            frame,
            radius: radius(3)?,
        },
        194 => {
            let semi_angle = e.real(4)?.to_radians();
            if !(semi_angle > 1e-9 && semi_angle < FRAC_PI_2) {
                return Err(e.error("cone angle must lie between 0 and 90 degrees"));
            }
            let ref_radius = e.real(3)? * scale;
            if ref_radius.is_nan() || ref_radius < 0.0 {
                return Err(e.error("negative cone radius"));
            }
            SurfaceDescriptor::Cone {
                frame,
                ref_radius,
                semi_angle,
            }
        }
        196 => SurfaceDescriptor::Sphere {
            frame,
            radius: radius(2)?,
        },
        _ => SurfaceDescriptor::Torus {
            frame,
            major_radius: radius(3)?,
            minor_radius: radius(4)?,
        },
    };
    Ok(Surf::new(
        Shape::Analytic(desc),
        m.determinant() < 0.0,
        natural_boundary(desc),
    ))
}

/// The seams of closed quadrics, so that they can stand without trimming.
fn natural_boundary(desc: SurfaceDescriptor) -> Vec<Geo> {
    let meridian = |frame: Ax3, center: Point3, radius: f64, (t0, t1): (f64, f64)| {
        let turned = Ax3 {
            origin: center,
            x_dir: frame.x_dir,
            y_dir: frame.z_dir,
            z_dir: -frame.y_dir,
        };
        Geo::Conic {
            frame: turned,
            rx: radius,
            ry: radius,
            t0,
            t1,
        }
    };
    match desc {
        SurfaceDescriptor::Sphere { frame, radius } => {
            let seam = meridian(frame, frame.origin, radius, (-FRAC_PI_2, FRAC_PI_2));
            vec![seam.clone(), seam.reversed()]
        }
        SurfaceDescriptor::Torus {
            frame,
            major_radius,
            minor_radius,
        } => {
            let equator = Geo::Conic {
                frame,
                rx: major_radius + minor_radius,
                ry: major_radius + minor_radius,
                t0: 0.0,
                t1: TAU,
            };
            let center = frame.origin + frame.x_dir * major_radius;
            let tube = meridian(frame, center, minor_radius, (0.0, TAU));
            vec![
                equator.clone(),
                tube.clone(),
                equator.reversed(),
                tube.reversed(),
            ]
        }
        _ => Vec::new(),
    }
}

/// Type 108: `A x + B y + C z = D`.
pub(super) fn plane(e: &Entry, m: &Trsf) -> KernelResult<Surf> {
    let normal = Vec3::new(e.real(1)?, e.real(2)?, e.real(3)?);
    let length = normal.norm();
    let unit = Dir3::try_from_vec(normal).ok_or_else(|| e.error("zero plane normal"))?;
    let origin = Point3::ORIGIN + unit * (e.real(4)? / length);
    let world = Dir3::try_from_vec(m.apply_vec(unit.as_vec()))
        .ok_or_else(|| e.error("degenerate transformation"))?;
    let frame = frame(m.apply_point(origin), world, None).ok_or_else(|| e.error("bad plane"))?;
    Ok(Surf::new(
        Shape::Analytic(SurfaceDescriptor::Plane { frame }),
        m.determinant() < 0.0,
        Vec::new(),
    ))
}

/// Restricts a B-spline to the parameter rectangle of its entity and lists its sides.
fn bounded_spline(data: NurbsSurfaceData, u: (f64, f64), v: (f64, f64)) -> KernelResult<Surf> {
    RawNurbsSurface::try_new(data.clone())?;
    let side = |along_u: bool, at: f64, (t0, t1): (f64, f64), back: bool| -> KernelResult<Geo> {
        let geo = Geo::Spline {
            data: nurbs::iso_curve(&data, along_u, at),
            t0,
            t1,
        };
        Ok(if back { geo.reversed() } else { geo })
    };
    let boundary = vec![
        side(true, v.0, u, false)?,
        side(false, u.1, v, false)?,
        side(true, v.1, u, true)?,
        side(false, u.0, v, true)?,
    ];
    Ok(Surf::new(Shape::Spline(data), false, boundary))
}

/// Type 128, with poles mapped by `m`.
fn b_spline(e: &Entry, m: &Trsf) -> KernelResult<Surf> {
    let (k1, k2) = (e.count(1, 1)?, e.count(2, 1)?);
    let (m1, m2) = (e.count(3, 0)?, e.count(4, 0)?);
    let (nu, nv) = (k1 + 1, k2 + 1);
    if !(1..=25).contains(&m1) || !(1..=25).contains(&m2) || nu <= m1 || nv <= m2 {
        return Err(e.error("invalid B-spline degree or pole count"));
    }
    let poles = nu.checked_mul(nv).ok_or_else(|| e.error("oversized"))?;
    e.fits(poles, 4, 10)?;
    let knots_u = e.reals(10, nu + m1 + 1)?;
    let mut at = 10 + knots_u.len();
    let knots_v = e.reals(at, nv + m2 + 1)?;
    at += knots_v.len();
    let w = e.reals(at, poles)?;
    at += poles;
    let c = e.reals(at, 3 * poles)?;
    at += c.len();
    if w.iter().any(|&w| w.is_nan() || w <= 0.0) {
        return Err(e.error("weights must be positive"));
    }
    occt_core::validate_nurbs_knots(&knots_u, nu, m1, "IGES 128")?;
    occt_core::validate_nurbs_knots(&knots_v, nv, m2, "IGES 128")?;
    let range = |i: usize, knots: &[f64], degree: usize, n: usize| -> KernelResult<(f64, f64)> {
        let (lo, hi) = (knots[degree], knots[n]);
        let (a, b) = (e.real(i)?.max(lo), e.real(i + 1)?.min(hi));
        Ok(if a < b { (a, b) } else { (lo, hi) })
    };
    let u = range(at, &knots_u, m1, nu)?;
    let v = range(at + 2, &knots_v, m2, nv)?;
    let control_grid = (0..nu)
        .map(|i| {
            (0..nv)
                .map(|j| {
                    let p = 3 * (j * nu + i);
                    m.apply_point(Point3::new(c[p], c[p + 1], c[p + 2]))
                })
                .collect()
        })
        .collect();
    let weights = (0..nu)
        .map(|i| (0..nv).map(|j| w[j * nu + i]).collect())
        .collect();
    bounded_spline(
        NurbsSurfaceData {
            degree_u: m1,
            degree_v: m2,
            knots_u,
            knots_v,
            control_grid,
            weights,
        },
        u,
        v,
    )
}

/// Type 114: a grid of bicubic patches.
fn parametric_spline(e: &Entry, m: &Trsf) -> KernelResult<Surf> {
    let (nu, nv) = (e.count(3, 1)?, e.count(4, 1)?);
    if nu == 0 || nv == 0 {
        return Err(e.error("spline surface without patches"));
    }
    // The file stores one padding row and column of patches.
    let blocks = (nu + 1)
        .checked_mul(nv + 1)
        .ok_or_else(|| e.error("oversized"))?;
    let tu = e.reals(5, nu + 1)?;
    let tv = e.reals(6 + nu, nv + 1)?;
    let first = 7 + nu + nv;
    // The last padding block may be left out.
    e.fits(blocks - 1, 48, first)?;
    let increasing = |t: &[f64]| t.windows(2).all(|w| w[1] > w[0]);
    if !increasing(&tu) || !increasing(&tv) {
        return Err(e.error("breakpoints must increase"));
    }
    let coefficients = e.reals(first, (nu * (nv + 1) - 1) * 48)?;
    let mut data = nurbs::patches(&tu, &tv, |i, j, axis, k| {
        coefficients[(i * (nv + 1) + j) * 48 + axis * 16 + k]
    });
    for row in &mut data.control_grid {
        for p in row {
            *p = m.apply_point(*p);
        }
    }
    bounded_spline(data, (tu[0], tu[nu]), (tv[0], tv[nv]))
}

fn single(mut pieces: Vec<Geo>, e: &Entry) -> KernelResult<Geo> {
    match (pieces.pop(), pieces.is_empty()) {
        (Some(geo), true) => Ok(geo),
        _ => Err(e.unsupported("generating curve with several segments")),
    }
}

/// Type 118: the surface between two curves.
fn ruled(src: &Source<'_>, e: &Entry, m: &Trsf) -> KernelResult<Surf> {
    let a = single(src.curve(e.pointer(1)?, m)?, e)?;
    let mut b = single(src.curve(e.pointer(2)?, m)?, e)?;
    if e.int(3)? == 1 {
        b = b.reversed();
    }
    // Form 0 joins points of equal arc length, which parameters only match on
    // constant speed curves and identical splines.
    let uniform = |g: &Geo| match g {
        Geo::Line { .. } => true,
        Geo::Conic { rx, ry, .. } => (rx - ry).abs() <= 1e-9 * rx,
        Geo::Spline { .. } => false,
    };
    let data = nurbs::ruled(&nurbs::curve_data(&a)?, &nurbs::curve_data(&b)?);
    if e.form == 0 && !(uniform(&a) && uniform(&b)) && data.is_none() {
        return Err(e.unsupported("arc length ruled surface between these curves"));
    }
    let boundary = vec![
        a.clone(),
        Geo::Line {
            a: a.end()?,
            b: b.end()?,
        },
        b.reversed(),
        Geo::Line {
            a: b.start()?,
            b: a.start()?,
        },
    ];
    let shape = match data {
        // Matching arcs also need matching sweeps to keep the circle rulings.
        Some(data) => Shape::Spline(data),
        None => Shape::Ruled(a, b),
    };
    Ok(Surf::new(shape, false, boundary))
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
        SurfaceDescriptor::Cone {
            mut frame,
            ref_radius,
            semi_angle,
        } => {
            frame.origin = frame.origin + frame.z_dir * (-d * semi_angle.sin());
            SurfaceDescriptor::Cone {
                frame,
                ref_radius: ref_radius + d * semi_angle.cos(),
                semi_angle,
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

/// Type 140: the base surface displaced towards the indicator direction.
fn offset(src: &Source<'_>, e: &Entry, m: &Trsf, depth: u8) -> KernelResult<Surf> {
    let indicator = e.point(1)?;
    let indicator = m.apply_vec(Vec3::new(indicator.x, indicator.y, indicator.z));
    let distance = e.real(4)? * scale_of(m);
    let base = surface_at(src, e.pointer(5)?, m, depth + 1)?;
    // The indicator refers to the middle of the parameter region.
    let (surface, trim) = base.shape.build(1.0)?;
    let n = trim.natural;
    let middle = match base.shape {
        Shape::Analytic(_) => (0.0, 0.0),
        _ => (n.u.lerp(0.5), n.v.lerp(0.5)),
    };
    let normal = surface
        .normal(middle.0, middle.1)
        .ok_or_else(|| e.error("base surface has no normal at its middle"))?;
    let d = if normal.as_vec().dot(indicator) < 0.0 {
        -distance
    } else {
        distance
    };
    let shape = match base.shape {
        Shape::Analytic(desc) => match offset_descriptor(desc, d) {
            Some(desc) => Shape::Analytic(desc),
            None => Shape::Offset(Box::new(Shape::Analytic(desc)), d),
        },
        other => Shape::Offset(Box::new(other), d),
    };
    Ok(Surf::new(shape, base.reversed, Vec::new()))
}

/// Whether an entity type is a surface this module reads.
pub(super) fn is_surface(etype: u32) -> bool {
    matches!(
        etype,
        108 | 114 | 118 | 120 | 122 | 128 | 140 | 190 | 192 | 194 | 196 | 198
    )
}

pub(super) fn surface(src: &Source<'_>, pointer: usize, outer: &Trsf) -> KernelResult<Surf> {
    surface_at(src, pointer, outer, 0)
}

fn surface_at(src: &Source<'_>, pointer: usize, outer: &Trsf, depth: u8) -> KernelResult<Surf> {
    let e = src.entry(pointer)?;
    if depth > MAX_DEPTH {
        return Err(e.error("cyclic or deeply nested surface"));
    }
    let m = src.placed(e, outer)?;
    match e.etype {
        108 => plane(e, &m),
        114 => parametric_spline(e, &m),
        118 => ruled(src, e, &m),
        120 => {
            let axis = src.typed(e.pointer(1)?, 110)?;
            let at = src.placed(axis, &m)?;
            let origin = at.apply_point(axis.point(1)?);
            let tip = at.apply_point(axis.point(4)?);
            // Mirroring turns the sense of rotation around the mapped axis.
            let along = if m.determinant() < 0.0 {
                origin - tip
            } else {
                tip - origin
            };
            let direction = Dir3::try_from_vec(along).ok_or_else(|| axis.error("zero axis"))?;
            let profile = single(src.curve(e.pointer(2)?, &m)?, e)?;
            let angles = (e.real(3)?, e.real(4)?);
            let axis = Ax1 { origin, direction };
            revolution::revolve(profile, axis, angles)
        }
        122 => {
            let profile = single(src.curve(e.pointer(1)?, &m)?, e)?;
            let end = m.apply_point(e.point(2)?);
            let direction = end - profile.start()?;
            revolution::extrude(profile, direction)
        }
        128 => b_spline(e, &m),
        140 => offset(src, e, &m, depth),
        190 | 192 | 194 | 196 | 198 => analytic(src, e, &m),
        _ => Err(e.unsupported("not a supported surface")),
    }
}

/// Rotation of a curve about an axis.
pub(super) fn turned(geo: &Geo, axis: Ax1, angle: f64) -> KernelResult<Geo> {
    geo.transformed(&Trsf::rotation(axis, angle))
}

/// Snaps a sweep written with few digits to a full turn.
pub(super) fn full_turn((from, to): (f64, f64)) -> KernelResult<(f64, f64)> {
    let sweep = to - from;
    if (sweep - TAU).abs() <= 1e-6 {
        return Ok((from, from + TAU));
    }
    if !(sweep > 1e-9 && sweep < TAU) {
        return Err(bad("sweep angle must lie between 0 and a full turn"));
    }
    Ok((from, to))
}
