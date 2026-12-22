//! Parsed definitions to placed, evaluatable kernel geometry.

use std::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use occt_core::{
    Curve3d, CurveDescriptor, DescriptorCurve, DescriptorSurface, KernelResult, NurbsSurfaceData,
    ParamRange, RawNurbsCurve3d, RawNurbsSurface, Surface, SurfaceDescriptor, TrimDomain, UvRange,
};
use occt_math::{Ax3, Dir3, Point3, Vec3};

use crate::imported::{ImportedSurface, descriptor_domain, spline_domain};

use super::geom::{CurveDef, KnotsDef, Pole, SplineSurfaceDef, SurfaceDef};
use super::lex::{bad, unsupported};
use super::loc::Motion;
use super::spline::{Flat, curve_spline, flat_knots, flatten, margin};

fn move_pole(m: &Motion, p: Pole) -> Pole {
    let w = p[3];
    let q = m.point(Point3::new(p[0] / w, p[1] / w, p[2] / w));
    [q.x * w, q.y * w, q.z * w, w]
}

pub(super) fn move_curve(m: &Motion, curve: &CurveDef) -> CurveDef {
    let mut out = curve.clone();
    match &mut out {
        CurveDef::Line { origin, dir } => {
            *origin = m.point(*origin);
            *dir = m.vec(*dir);
        }
        CurveDef::Circle { frame, .. }
        | CurveDef::Ellipse { frame, .. }
        | CurveDef::Parabola { frame, .. }
        | CurveDef::Hyperbola { frame, .. } => *frame = m.frame(*frame),
        CurveDef::Spline(s) => s.poles.iter_mut().for_each(|p| *p = move_pole(m, *p)),
        CurveDef::Unsupported(_) => {}
    }
    out
}

/// Right-handed conic frame with identical parametrisation.
fn right_handed(mut frame: Ax3) -> Ax3 {
    frame.z_dir = Dir3::try_from_vec(frame.x_dir.cross(frame.y_dir)).unwrap_or(frame.z_dir);
    frame
}

pub(super) fn edge_curve(curve: &CurveDef, range: ParamRange) -> KernelResult<Arc<dyn Curve3d>> {
    let descriptor = match *curve {
        CurveDef::Line { origin, dir } => Some(CurveDescriptor::Line {
            origin,
            dir: Dir3::try_from_vec(dir).ok_or_else(|| bad("zero line direction"))?,
        }),
        CurveDef::Circle { frame, radius } => Some(CurveDescriptor::Circle {
            frame: right_handed(frame),
            radius,
        }),
        CurveDef::Ellipse {
            frame,
            major,
            minor,
        } => Some(CurveDescriptor::Ellipse {
            frame: right_handed(frame),
            major_radius: major,
            minor_radius: minor,
        }),
        _ => None,
    };
    if let Some(descriptor) = descriptor {
        return Ok(Arc::new(DescriptorCurve::new(descriptor, range)));
    }
    let flat = match curve {
        CurveDef::Spline(def) if !def.basis.periodic => flatten(def, range.start, range.end)?,
        _ => curve_spline(curve, range.start, range.end)?,
    };
    Ok(Arc::new(RawNurbsCurve3d::try_new(flat.to_data())?))
}

/// Places a surface and rewrites indirect analytic frames as direct ones.
/// Returns `true` when that mirrors the U parameter (and the natural normal).
pub(super) fn place_surface(m: &Motion, def: &SurfaceDef) -> (SurfaceDef, bool) {
    let mut out = def.clone();
    let mut mirrored = false;
    match &mut out {
        SurfaceDef::Analytic(d) => {
            let (frame, plane) = match d {
                SurfaceDescriptor::Plane { frame } => (frame, true),
                SurfaceDescriptor::Cylinder { frame, .. }
                | SurfaceDescriptor::Cone { frame, .. }
                | SurfaceDescriptor::Sphere { frame, .. }
                | SurfaceDescriptor::Torus { frame, .. } => (frame, false),
                _ => return (out, false),
            };
            *frame = m.frame(*frame);
            let natural = frame.x_dir.cross(frame.y_dir);
            if plane {
                // The plane normal is not a parameter direction, so it can simply follow.
                *frame = right_handed(*frame);
            } else if natural.dot(frame.z_dir.as_vec()) < 0.0 {
                frame.y_dir = -frame.y_dir;
                mirrored = true;
            }
        }
        SurfaceDef::Spline(s) => s
            .poles
            .iter_mut()
            .flatten()
            .for_each(|p| *p = move_pole(m, *p)),
        SurfaceDef::Extrusion { dir, basis } => {
            *dir = m.dir(*dir);
            *basis = move_curve(m, basis);
        }
        SurfaceDef::Revolution { origin, dir, basis } => {
            *origin = m.point(*origin);
            *dir = m.dir(*dir);
            *basis = move_curve(m, basis);
        }
        SurfaceDef::Unsupported(_) => {}
    }
    (out, mirrored)
}

fn range(lo: f64, hi: f64) -> KernelResult<ParamRange> {
    ParamRange::try_new(lo, hi.max(lo + 1e-9))
}

/// Builds the face surface as an imported one, bounded by the face's wires.
/// `uv` bounds the face's p-curves and sizes the unbounded directions.
pub(super) fn face_surface(def: &SurfaceDef, uv: [[f64; 2]; 2]) -> KernelResult<Arc<dyn Surface>> {
    let [[u0, v0], [u1, v1]] = uv;
    let (inner, trim): (Arc<dyn Surface>, TrimDomain) = match def {
        SurfaceDef::Analytic(descriptor) => {
            let domain = UvRange::new(range(u0, u1)?, range(v0, v1)?);
            let reach = [u0, v0, u1, v1].iter().fold(1.0_f64, |a, x| a.max(x.abs()));
            let trim = descriptor_domain(*descriptor, 4.0 * reach);
            (Arc::new(DescriptorSurface::new(*descriptor, domain)), trim)
        }
        _ => {
            let surface = free_surface(def, uv)?;
            let trim = spline_domain(surface.as_ref());
            (surface, trim)
        }
    };
    Ok(Arc::new(ImportedSurface::new(inner, trim)))
}

/// A swept or free-form surface as a B-spline that covers the whole face.
fn free_surface(def: &SurfaceDef, uv: [[f64; 2]; 2]) -> KernelResult<Arc<dyn Surface>> {
    let [[u0, v0], [u1, v1]] = uv;
    match def {
        SurfaceDef::Spline(s) => spline_surface(s),
        SurfaceDef::Extrusion { dir, basis } => {
            let (a, b) = profile_range(basis, u0, u1, |_| true)?;
            let profile = curve_spline(basis, a, b)?;
            let (v0, v1) = (v0 - reach(v0, v1), v1 + reach(v0, v1));
            let shift = |p: &Pole, v: f64| {
                let d = dir.as_vec() * (v * p[3]);
                [p[0] + d.x, p[1] + d.y, p[2] + d.z, p[3]]
            };
            let grid = profile
                .poles
                .iter()
                .map(|p| vec![shift(p, v0), shift(p, v1)])
                .collect();
            nurbs(
                (profile.degree, profile.knots),
                (1, vec![v0, v0, v1, v1]),
                grid,
            )
        }
        SurfaceDef::Revolution { origin, dir, basis } => {
            // A profile end on the axis is a pole and must stay the boundary.
            let off_axis = |p: Point3| (p - *origin).cross(dir.as_vec()).norm() > 1e-6;
            let (a, b) = profile_range(basis, v0, v1, off_axis)?;
            revolution(*origin, *dir, &curve_spline(basis, a, b)?, 0.0, TAU)
        }
        SurfaceDef::Unsupported(name) => Err(unsupported(format!("unsupported geometry: {name}"))),
        SurfaceDef::Analytic(_) => Err(bad("analytic surface is not swept")),
    }
}

/// Slack around the sampled extent, which can fall just short of a curved trim.
fn reach(lo: f64, hi: f64) -> f64 {
    0.02 * (hi - lo).abs() + 1e-6
}

/// Parameter range of a swept profile: a B-spline whole, other curves a little
/// past the face, ending where `may_extend` says so.
fn profile_range(
    curve: &CurveDef,
    lo: f64,
    hi: f64,
    may_extend: impl Fn(Point3) -> bool,
) -> KernelResult<(f64, f64)> {
    if let CurveDef::Spline(def) = curve {
        let knots = &def.basis.knots;
        let ends = knots.first().zip(knots.last());
        let (&first, &last) = ends.ok_or_else(|| bad("spline without knots"))?;
        return Ok((first, last));
    }
    let closed = matches!(curve, CurveDef::Circle { .. } | CurveDef::Ellipse { .. });
    if closed && hi - lo >= TAU - 1e-9 {
        return Ok((lo, lo + TAU));
    }
    let pad = reach(lo, hi);
    let pad = if closed {
        pad.min(0.5 * (TAU - (hi - lo)).max(0.0))
    } else {
        pad
    };
    let probe = curve_spline(curve, lo, hi.max(lo + 1e-9))?;
    let (first, last) = probe.domain();
    Ok((
        if may_extend(probe.eval(first)) {
            lo - pad
        } else {
            lo
        },
        if may_extend(probe.eval(last)) {
            hi + pad
        } else {
            hi
        },
    ))
}

fn nurbs(
    u: (usize, Vec<f64>),
    v: (usize, Vec<f64>),
    grid: Vec<Vec<Pole>>,
) -> KernelResult<Arc<dyn Surface>> {
    let data = NurbsSurfaceData {
        degree_u: u.0,
        degree_v: v.0,
        knots_u: u.1,
        knots_v: v.1,
        control_grid: grid
            .iter()
            .map(|row| {
                row.iter()
                    .map(|p| Point3::new(p[0] / p[3], p[1] / p[3], p[2] / p[3]))
                    .collect()
            })
            .collect(),
        weights: grid
            .iter()
            .map(|row| row.iter().map(|p| p[3]).collect())
            .collect(),
    };
    Ok(Arc::new(RawNurbsSurface::try_new(data)?))
}

fn transpose(grid: &[Vec<Pole>]) -> Vec<Vec<Pole>> {
    let width = grid.first().map_or(0, Vec::len);
    (0..width)
        .map(|j| grid.iter().map(|row| row[j]).collect())
        .collect()
}

/// The whole surface; a periodic direction is unrolled over one period.
fn spline_surface(s: &SplineSurfaceDef) -> KernelResult<Arc<dyn Surface>> {
    let width = s.poles.first().map_or(0, Vec::len);
    let span = |def: &KnotsDef| {
        let ends = def.knots.first().zip(def.knots.last());
        ends.map_or((0.0, 0.0), |(&a, &b)| (a, b))
    };
    let ((ua, ub), (va, vb)) = (span(&s.u), span(&s.v));
    let pad = [margin(&s.u), margin(&s.v)];
    let (ku, iu) = flat_knots(&s.u, s.poles.len(), ua - pad[0], ub + pad[0])?;
    let (kv, iv) = flat_knots(&s.v, width, va - pad[1], vb + pad[1])?;
    let grid: Vec<Vec<Pole>> = iu
        .iter()
        .map(|&i| iv.iter().map(|&j| s.poles[i][j]).collect())
        .collect();
    let (mut ku, mut kv, mut grid) = (ku, kv, grid);
    for (dim, (def, (a, b))) in [(&s.u, (ua, ub)), (&s.v, (va, vb))].into_iter().enumerate() {
        if !def.periodic {
            continue;
        }
        let knots = if dim == 0 { &mut ku } else { &mut kv };
        let lines = if dim == 0 {
            transpose(&grid)
        } else {
            grid.clone()
        };
        let mut new_knots = Vec::new();
        let mut cut = Vec::with_capacity(lines.len());
        for poles in lines {
            let part = Flat {
                degree: def.degree,
                knots: knots.clone(),
                poles,
            }
            .restrict(a, b)?;
            new_knots = part.knots;
            cut.push(part.poles);
        }
        *knots = new_knots;
        grid = if dim == 0 { transpose(&cut) } else { cut };
    }
    nurbs((s.u.degree, ku), (s.v.degree, kv), grid)
}

/// Rational surface of revolution of `profile` (V) about an axis, swept over `[u0, u1]`.
fn revolution(
    origin: Point3,
    axis: Dir3,
    profile: &Flat,
    u0: f64,
    u1: f64,
) -> KernelResult<Arc<dyn Surface>> {
    let sweep = u1 - u0;
    if !(1e-9..=TAU + 1e-6).contains(&sweep) {
        return Err(bad("revolution angle out of range"));
    }
    let arcs = (sweep / FRAC_PI_2 - 1e-9).ceil().max(1.0) as usize;
    let step = sweep / arcs as f64;
    let half = (0.5 * step).cos();
    let mut knots = vec![u0; 3];
    for i in 1..arcs {
        let t = u0 + step * i as f64;
        knots.extend([t, t]);
    }
    knots.extend([u1; 3]);
    let mut grid = vec![Vec::with_capacity(profile.poles.len()); 2 * arcs + 1];
    for pole in &profile.poles {
        let w = pole[3];
        let p = Point3::new(pole[0] / w, pole[1] / w, pole[2] / w);
        let center = origin + axis.as_vec() * (p - origin).dot(axis.as_vec());
        let e: Vec3 = p - center;
        let f = axis.as_vec().cross(e);
        for (i, row) in grid.iter_mut().enumerate() {
            let t = u0 + 0.5 * step * i as f64;
            let (scale, weight) = if i % 2 == 1 {
                (1.0 / half, w * half)
            } else {
                (1.0, w)
            };
            let q = center + (e * t.cos() + f * t.sin()) * scale;
            row.push([q.x * weight, q.y * weight, q.z * weight, weight]);
        }
    }
    nurbs((2, knots), (profile.degree, profile.knots.clone()), grid)
}
