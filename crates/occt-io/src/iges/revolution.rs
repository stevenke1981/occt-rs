//! Types 120 and 122. Lines and circles that sweep a quadric or torus stay
//! analytic; other profiles become the exact rational B-spline.

use occt_core::{KernelResult, NurbsSurfaceData, SurfaceDescriptor};
use occt_math::{Ax1, Ax3, Dir3, Point3, Trsf, Vec3};

use super::curve::Geo;
use super::nurbs;
use super::parse::bad;
use super::surface::{Shape, Surf, full_turn, turned};

/// Position of a point relative to the axis: height and radial offset.
fn split(axis: Ax1, p: Point3) -> (f64, Vec3) {
    let d = p - axis.origin;
    let a = axis.direction.as_vec();
    let h = d.dot(a);
    (h, d - a * h)
}

fn frame(origin: Point3, z: Dir3, x: Vec3) -> Option<Ax3> {
    Ax3::try_from_origin_z_x(origin, z, Dir3::try_from_vec(x)?)
}

/// The circle a point travels, from angle `from` to `to`.
fn orbit(axis: Ax1, p: Point3, (from, to): (f64, f64), tol: f64) -> Geo {
    let (h, radial) = split(axis, p);
    let origin = axis.origin + axis.direction * h;
    let radius = radial.norm();
    match frame(origin, axis.direction, radial) {
        Some(frame) if radius > tol => Geo::Conic {
            frame,
            rx: radius,
            ry: radius,
            t0: from,
            t1: to,
        },
        _ => Geo::Line { a: p, b: p },
    }
}

fn line_shape(axis: Ax1, p0: Point3, p1: Point3, tol: f64) -> Option<(SurfaceDescriptor, bool)> {
    let ((h0, r0), (h1, r1)) = (split(axis, p0), split(axis, p1));
    let x = if r0.norm() >= r1.norm() { r0 } else { r1 };
    let x = Dir3::try_from_vec(x)?;
    let (a, b) = (r0.dot(x.as_vec()), r1.dot(x.as_vec()));
    // Both ends must lie in one half plane through the axis.
    let planar = (r0 - x * a).norm() <= tol && (r1 - x * b).norm() <= tol;
    if !planar || a < -tol || b < -tol {
        return None;
    }
    let a3 = axis.direction;
    let at = |h: f64| frame(axis.origin + a3 * h, a3, x.as_vec());
    if (a - b).abs() <= tol {
        let desc = SurfaceDescriptor::Cylinder {
            frame: at(0.0)?,
            radius: a,
        };
        return Some((desc, h1 > h0));
    }
    if (h1 - h0).abs() <= tol {
        return Some((SurfaceDescriptor::Plane { frame: at(h0)? }, b < a));
    }
    let ((low_h, low_r), (high_h, high_r)) = if h1 > h0 {
        ((h0, a), (h1, b))
    } else {
        ((h1, b), (h0, a))
    };
    let desc = SurfaceDescriptor::Cone {
        frame: at(low_h)?,
        ref_radius: low_r.max(0.0),
        semi_angle: (high_r - low_r).atan2(high_h - low_h),
    };
    Some((desc, h1 > h0))
}

fn circle_shape(
    axis: Ax1,
    circle: Ax3,
    radius: f64,
    (t0, t1): (f64, f64),
    tol: f64,
) -> Option<(SurfaceDescriptor, bool)> {
    let a = axis.direction.as_vec();
    let normal = circle.z_dir.as_vec();
    let (h, radial) = split(axis, circle.origin);
    if normal.dot(a).abs() > 1e-7 || (circle.origin - axis.origin).dot(normal).abs() > tol {
        return None;
    }
    let point = |t: f64| {
        let (s, c) = t.sin_cos();
        circle.to_world_point(radius * c, radius * s, 0.0)
    };
    let major = radial.norm();
    let x = if major > tol {
        radial
    } else {
        split(axis, point(0.5 * (t0 + t1))).1
    };
    let x = Dir3::try_from_vec(x)?;
    let center = axis.origin + axis.direction * h;
    let placed = frame(center, axis.direction, x.as_vec())?;
    let desc = if major <= tol {
        // A sphere needs the whole arc on one side of the axis.
        let one_sided = (0..=16).all(|i| {
            let t = t0 + (t1 - t0) * f64::from(i) / 16.0;
            split(axis, point(t)).1.dot(x.as_vec()) >= -tol
        });
        if !one_sided {
            return None;
        }
        SurfaceDescriptor::Sphere {
            frame: placed,
            radius,
        }
    } else if major >= radius - tol {
        SurfaceDescriptor::Torus {
            frame: placed,
            major_radius: major,
            minor_radius: radius,
        }
    } else {
        return None;
    };
    // Whether the latitude grows with the circle parameter.
    let grows = normal.dot(x.as_vec().cross(a)) > 0.0;
    Some((desc, grows))
}

/// `profile` turned about `axis`; the IGES parameters are (profile, angle).
pub(super) fn revolve(profile: Geo, axis: Ax1, angles: (f64, f64)) -> KernelResult<Surf> {
    let angles = full_turn(angles)?;
    let (start, end) = (profile.start()?, profile.end()?);
    let size = start
        .distance(axis.origin)
        .max(end.distance(axis.origin))
        .max(start.distance(end));
    let tol = 1e-7 * size.max(1.0);
    let found = match profile {
        Geo::Line { a, b } => line_shape(axis, a, b, tol),
        Geo::Conic {
            frame,
            rx,
            ry,
            t0,
            t1,
        } if (rx - ry).abs() <= tol => circle_shape(axis, frame, rx, (t0, t1), tol),
        _ => None,
    };
    let (shape, reversed) = match found {
        Some((desc, reversed)) => (Shape::Analytic(desc), reversed),
        None => {
            let data = nurbs::curve_data(&profile)?;
            let surface = nurbs::revolve(&data, axis.origin, axis.direction.as_vec(), angles);
            (Shape::Spline(surface), false)
        }
    };
    let boundary = vec![
        turned(&profile, axis, angles.0)?,
        orbit(axis, end, angles, tol),
        turned(&profile, axis, angles.1)?.reversed(),
        orbit(axis, start, angles, tol).reversed(),
    ];
    Ok(Surf::new(shape, reversed, boundary))
}

/// `profile` swept along `direction` (tabulated cylinder).
pub(super) fn extrude(profile: Geo, direction: Vec3) -> KernelResult<Surf> {
    let along = Dir3::try_from_vec(direction).ok_or_else(|| bad("zero extrusion"))?;
    let moved = profile.transformed(&Trsf::translation(direction))?;
    let (start, end) = (profile.start()?, profile.end()?);
    let analytic = match profile {
        Geo::Line { a, b } => Dir3::try_from_vec((b - a).cross(direction))
            .and_then(|z| frame(a, z, b - a))
            .map(|frame| (SurfaceDescriptor::Plane { frame }, false)),
        Geo::Conic {
            frame: circle,
            rx,
            ry,
            ..
        } if (rx - ry).abs() <= 1e-9 * rx
            && circle.z_dir.as_vec().cross(along.as_vec()).norm() <= 1e-9 =>
        {
            let desc = frame(circle.origin, along, circle.x_dir.as_vec())
                .map(|frame| SurfaceDescriptor::Cylinder { frame, radius: rx });
            desc.map(|d| (d, circle.z_dir.dot(along) < 0.0))
        }
        _ => None,
    };
    let (shape, reversed) = match analytic {
        Some((desc, reversed)) => (Shape::Analytic(desc), reversed),
        None => {
            let data = nurbs::curve_data(&profile)?;
            let surface = NurbsSurfaceData {
                degree_u: data.degree,
                degree_v: 1,
                knots_u: data.knots,
                knots_v: vec![0.0, 0.0, 1.0, 1.0],
                control_grid: data
                    .control_points
                    .iter()
                    .map(|&p| vec![p, p + direction])
                    .collect(),
                weights: data.weights.iter().map(|&w| vec![w, w]).collect(),
            };
            (Shape::Spline(surface), false)
        }
    };
    let boundary = vec![
        profile.clone(),
        Geo::Line {
            a: end,
            b: end + direction,
        },
        moved.reversed(),
        Geo::Line {
            a: start + direction,
            b: start,
        },
    ];
    Ok(Surf::new(shape, reversed, boundary))
}
