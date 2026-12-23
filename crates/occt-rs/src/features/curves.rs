//! Edge curve helpers: recognising lines and circles, projection, distance.

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use occt_core::{Curve3d, CurveDescriptor, KernelResult, ParamRange};
use occt_geom::{Circle3d, Line3d};
use occt_math::{Ax3, Dir3, Point3, Vec3};

use super::unsupported;

/// Geometry of an edge as far as blending needs it.
#[derive(Debug, Clone, Copy)]
pub(super) enum Path {
    Line {
        start: Point3,
        dir: Dir3,
        length: f64,
    },
    /// `frame.x_dir` points at the start; parameters run counter-clockwise
    /// about `frame.z_dir` through `sweep`.
    Circle { frame: Ax3, radius: f64, sweep: f64 },
}

/// Recognises a straight or circular edge.
pub(super) fn path(
    curve: Option<&dyn Curve3d>,
    range: ParamRange,
    ends: [Point3; 2],
) -> KernelResult<Path> {
    let line = |a: Point3, b: Point3| {
        Dir3::try_from_vec(b - a)
            .map(|dir| Path::Line {
                start: a,
                dir,
                length: a.distance(b),
            })
            .ok_or_else(|| unsupported("an edge has no length"))
    };
    let Some(curve) = curve else {
        return line(ends[0], ends[1]);
    };
    let sample = |k: usize| curve.point(range.lerp(k as f64 / 16.0));
    match curve.descriptor() {
        Some(CurveDescriptor::Line { .. }) => return line(ends[0], ends[1]),
        Some(CurveDescriptor::Circle { frame, radius }) => {
            let start = sample(0) - frame.origin;
            let frame = Ax3::try_from_origin_z_x(
                frame.origin,
                frame.z_dir,
                Dir3::try_from_vec(start).ok_or_else(|| unsupported("degenerate circle"))?,
            )
            .ok_or_else(|| unsupported("degenerate circle"))?;
            return Ok(Path::Circle {
                frame,
                radius,
                sweep: range.length(),
            });
        }
        _ => {}
    }
    let (a, m, b) = (sample(0), sample(5), sample(11));
    let scale = 1.0 + a.distance(m).max(a.distance(b));
    let normal = (m - a).cross(b - a);
    if normal.norm() <= 1e-9 * scale * scale {
        let chord = ends[1] - ends[0];
        let straight = Dir3::try_from_vec(chord).is_some_and(|d| {
            (0..=16).all(|k| (sample(k) - ends[0]).cross(d.as_vec()).norm() < 1e-7 * scale)
        });
        if straight {
            return line(ends[0], ends[1]);
        }
        return Err(unsupported("an edge is neither straight nor circular"));
    }
    let (u, v) = (m - a, b - a);
    let centre = a
        + (normal.cross(u) * v.norm_squared() + v.cross(normal) * u.norm_squared())
            / (2.0 * normal.norm_squared());
    let radius = centre.distance(a);
    let z = Dir3::try_from_vec(normal).ok_or_else(|| unsupported("degenerate circle"))?;
    let mut sweep = 0.0;
    let mut previous = a - centre;
    for k in 1..=16 {
        let next = sample(k) - centre;
        if (next.norm() - radius).abs() > 1e-7 * scale || next.dot(z.as_vec()).abs() > 1e-7 * scale
        {
            return Err(unsupported("an edge is neither straight nor circular"));
        }
        sweep += previous
            .cross(next)
            .dot(z.as_vec())
            .atan2(previous.dot(next));
        previous = next;
    }
    let x = Dir3::try_from_vec(a - centre).ok_or_else(|| unsupported("degenerate circle"))?;
    let frame =
        Ax3::try_from_origin_z_x(centre, z, x).ok_or_else(|| unsupported("degenerate circle"))?;
    Ok(Path::Circle {
        frame,
        radius,
        sweep,
    })
}

/// Distance from `p` to the edge, by sampling and local refinement.
pub(super) fn distance(
    curve: Option<&dyn Curve3d>,
    range: ParamRange,
    ends: [Point3; 2],
    p: Point3,
) -> f64 {
    let at = |s: f64| match curve {
        Some(c) => c.point(range.lerp(s)).distance(p),
        None => (ends[0] + (ends[1] - ends[0]) * s).distance(p),
    };
    let best = (0..=64)
        .map(|k| f64::from(k) / 64.0)
        .min_by(|&a, &b| at(a).total_cmp(&at(b)))
        .unwrap_or(0.0);
    let (mut lo, mut hi) = ((best - 1.0 / 64.0).max(0.0), (best + 1.0 / 64.0).min(1.0));
    for _ in 0..60 {
        let third = (hi - lo) / 3.0;
        if at(lo + third) < at(hi - third) {
            hi -= third;
        } else {
            lo += third;
        }
    }
    at(0.5 * (lo + hi))
}

/// The new curve and range of an edge whose ends move to `a` and `b`; `ends`
/// tells which of the two moved.
pub(super) fn retrim(
    curve: Option<&Arc<dyn Curve3d>>,
    range: ParamRange,
    old: [Point3; 2],
    new: [Point3; 2],
) -> KernelResult<(Arc<dyn Curve3d>, ParamRange)> {
    match path(curve.map(AsRef::as_ref), range, old)? {
        Path::Line { dir, .. } => {
            if (new[1] - new[0]).dot(dir.as_vec()) <= 1e-7 {
                return Err(super::too_large("a neighbouring edge is used up"));
            }
            for p in new {
                if (p - old[0]).cross(dir.as_vec()).norm() > 1e-6 {
                    return Err(unsupported(
                        "the blend does not end on the neighbouring edge",
                    ));
                }
            }
            segment(new[0], new[1])
        }
        Path::Circle {
            frame,
            radius,
            sweep,
        } => {
            let angle = |p: Point3, near: f64| {
                let (x, y, _) = frame.to_local_coords(p);
                let a = y.atan2(x);
                a + TAU * ((near - a) / TAU).round()
            };
            for p in new {
                let (x, y, z) = frame.to_local_coords(p);
                if (x.hypot(y) - radius).abs() > 1e-6 || z.abs() > 1e-6 {
                    return Err(unsupported(
                        "the blend does not end on the neighbouring edge",
                    ));
                }
            }
            let t0 = angle(new[0], 0.0);
            let t1 = angle(new[1], sweep);
            if t1 - t0 <= 1e-7 || t1 - t0 > TAU + 1e-7 {
                return Err(super::too_large("a neighbouring edge is used up"));
            }
            let turned = rotate(frame, t0);
            arc(turned, radius, (t1 - t0).min(TAU))
        }
    }
}

/// `frame` turned by `angle` about its own axis.
pub(super) fn rotate(frame: Ax3, angle: f64) -> Ax3 {
    let (s, c) = angle.sin_cos();
    let x = Dir3::try_from_vec(frame.x_dir * c + frame.y_dir * s).unwrap_or(frame.x_dir);
    Ax3::try_from_origin_z_x(frame.origin, frame.z_dir, x).unwrap_or(frame)
}

pub(super) fn segment(a: Point3, b: Point3) -> KernelResult<(Arc<dyn Curve3d>, ParamRange)> {
    let line = Line3d::from_points(a, b)?;
    let range = line.domain();
    Ok((Arc::new(line), range))
}

/// Arc of `sweep` radians from `frame.x_dir` about `frame.z_dir`.
pub(super) fn arc(
    frame: Ax3,
    radius: f64,
    sweep: f64,
) -> KernelResult<(Arc<dyn Curve3d>, ParamRange)> {
    let range = ParamRange::try_new(0.0, sweep)?;
    Ok((Arc::new(Circle3d::new(frame, radius, range)?), range))
}

/// The shorter arc about `centre` from `a` to `b`.
pub(super) fn short_arc(
    centre: Point3,
    a: Point3,
    b: Point3,
) -> KernelResult<(Arc<dyn Curve3d>, ParamRange)> {
    let (u, v): (Vec3, Vec3) = (a - centre, b - centre);
    let angle = u.cross(v).norm().atan2(u.dot(v));
    if !(1e-9..PI - 1e-9).contains(&angle) {
        return Err(unsupported("a cross section of the blend is degenerate"));
    }
    let frame = Dir3::try_from_vec(u.cross(v))
        .zip(Dir3::try_from_vec(u))
        .and_then(|(z, x)| Ax3::try_from_origin_z_x(centre, z, x))
        .ok_or_else(|| unsupported("a cross section of the blend is degenerate"))?;
    arc(frame, u.norm(), angle)
}
