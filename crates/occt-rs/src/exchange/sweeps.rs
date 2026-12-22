//! Linear extrusions and revolutions of a spline are themselves B-spline
//! surfaces. Imported swept surfaces do not expose their profile, so it is
//! taken from the face edge that carries it and checked against the surface.

use std::f64::consts::FRAC_1_SQRT_2;

use occt_core::{KernelResult, NurbsCurveData, Surface};
use occt_geom::BSplineSurface;
use occt_math::{Point3, Vec3};
use occt_topo::{BRepStore, Face};

/// Samples of the parameter the profile runs along.
const SAMPLES: u32 = 16;

struct Profile {
    data: NurbsCurveData,
    /// Where on the other parameter the edge lies.
    at: f64,
}

/// An edge of `face` that carries whole spline data over `[start, end]` and
/// lies on the surface: `locate` gives the other parameter of its first point,
/// and `evaluate` the surface point for (profile, other) parameters.
fn profile(
    store: &BRepStore,
    face: &Face,
    (start, end): (f64, f64),
    locate: impl Fn(Point3) -> f64,
    evaluate: impl Fn(f64, f64) -> Point3,
) -> KernelResult<Option<Profile>> {
    for &wire in std::iter::once(&face.outer_wire).chain(&face.inner_wires) {
        for oriented in &store.wire(wire)?.edges {
            let edge = store.edge(oriented.id)?;
            let Some(curve) = edge.curve.as_ref() else {
                continue;
            };
            let Some(data) = curve.nurbs_curve_data() else {
                continue;
            };
            let knots = &data.knots;
            if (knots[data.degree] - start).abs() > 1e-12
                || (knots[knots.len() - 1 - data.degree] - end).abs() > 1e-12
            {
                continue;
            }
            let at = locate(curve.point(start + 0.5 * (end - start)));
            let size = data
                .control_points
                .iter()
                .map(|p| p.distance(data.control_points[0]))
                .fold(1.0_f64, f64::max);
            let same = (0..=SAMPLES).all(|i| {
                let t = start + (end - start) * f64::from(i) / f64::from(SAMPLES);
                curve.point(t).distance(evaluate(t, at)) <= 1e-9 * size
            });
            if same {
                return Ok(Some(Profile { data, at }));
            }
        }
    }
    Ok(None)
}

/// Every vertex and edge sample of the face.
fn boundary(store: &BRepStore, face: &Face) -> KernelResult<Vec<Point3>> {
    let mut out = Vec::new();
    for &wire in std::iter::once(&face.outer_wire).chain(&face.inner_wires) {
        for oriented in &store.wire(wire)?.edges {
            let edge = store.edge(oriented.id)?;
            if let Some(curve) = edge.curve.as_ref() {
                out.extend((0..=8).map(|i| curve.point(edge.range.lerp(f64::from(i) / 8.0))));
            }
        }
    }
    Ok(out)
}

fn extrusion(store: &BRepStore, face: &Face) -> KernelResult<Option<BSplineSurface>> {
    let surface = face.surface.as_ref();
    let domain = surface.domain();
    let start = domain.u.start;
    let direction = surface.d1(start, domain.v.lerp(0.5)).1;
    let square = direction.dot(direction);
    let straight = (0..=SAMPLES).all(|i| {
        let u = domain.u.lerp(f64::from(i) / f64::from(SAMPLES));
        [0.1, 0.7]
            .iter()
            .all(|&f| (surface.d1(u, domain.v.lerp(f)).1 - direction).norm() <= 1e-12)
    });
    if !straight || !(square > 0.0) {
        return Ok(None);
    }
    let middle = domain.u.lerp(0.5);
    let height = |p: Point3, u: f64| (p - surface.point(u, 0.0)).dot(direction) / square;
    let Some(found) = profile(
        store,
        face,
        (start, domain.u.end),
        |p| height(p, middle),
        |u, v| surface.point(u, v),
    )?
    else {
        return Ok(None);
    };
    let heights: Vec<f64> = boundary(store, face)?
        .into_iter()
        .map(|p| height(p, start))
        .collect();
    let low = heights.iter().copied().fold(f64::INFINITY, f64::min);
    let high = heights.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if !(high - low > 1e-9) {
        return Ok(None);
    }
    // The profile's own ends are not heights measured from `start`; pad well.
    let pad = 0.5 * (high - low);
    let (low, high) = (low - pad, high + pad);
    let data = found.data;
    let grid = data
        .control_points
        .iter()
        .map(|&p| {
            vec![
                p + direction * (low - found.at),
                p + direction * (high - found.at),
            ]
        })
        .collect();
    let weights = data.weights.iter().map(|&w| vec![w, w]).collect();
    BSplineSurface::new(
        data.degree,
        1,
        data.knots,
        vec![low, low, high, high],
        grid,
        weights,
    )
    .map(Some)
}

/// Centre and unit axis of the circle through three points, turning from the
/// first to the last.
fn circle(a: Point3, b: Point3, c: Point3) -> Option<(Point3, Vec3)> {
    let (u, v) = (b - a, c - a);
    let w = u.cross(v);
    let square = w.dot(w);
    if !(square > 1e-12 * u.dot(u) * v.dot(v)) {
        return None;
    }
    let centre = a + (w.cross(u) * v.dot(v) + v.cross(w) * u.dot(u)) * (0.5 / square);
    Some((centre, w * (1.0 / square.sqrt())))
}

fn revolution(store: &BRepStore, face: &Face) -> KernelResult<Option<BSplineSurface>> {
    let surface = face.surface.as_ref();
    let domain = surface.domain();
    let turns: Vec<f64> = [0.1, 0.4, 0.7].iter().map(|&f| domain.u.lerp(f)).collect();
    // The axis comes from the widest of a few parallels.
    let parallel = [0.13, 0.5, 0.87]
        .iter()
        .filter_map(|&f| {
            let v = domain.v.lerp(f);
            let [a, b, c] = [0, 1, 2].map(|i| surface.point(turns[i], v));
            circle(a, b, c).map(|found| (a.distance(found.0), found))
        })
        .max_by(|a, b| a.0.total_cmp(&b.0));
    let Some((radius, (centre, axis))) = parallel else {
        return Ok(None);
    };
    let tol = 1e-9 * radius.max(1.0);
    let split = |p: Point3| {
        let height = (p - centre).dot(axis);
        let radial = p - centre + axis * -height;
        (height, radial)
    };
    let angle = |from: Vec3, to: Vec3| axis.dot(from.cross(to)).atan2(from.dot(to));
    let revolves = (0..=SAMPLES).all(|i| {
        let v = domain.v.lerp(f64::from(i) / f64::from(SAMPLES));
        let (h0, r0) = split(surface.point(domain.u.start, v));
        [0.21, 0.55, 0.83].iter().all(|&f| {
            let u = domain.u.lerp(f);
            let (h, r) = split(surface.point(u, v));
            let turned = u - domain.u.start;
            let (s, c) = turned.sin_cos();
            (h - h0).abs() <= tol && (r + -(r0 * c + axis.cross(r0) * s)).norm() <= tol
        })
    });
    if !revolves {
        return Ok(None);
    }
    let reference = domain.v.lerp(0.5);
    let zero = split(surface.point(domain.u.start, reference)).1;
    let Some(found) = profile(
        store,
        face,
        (domain.v.start, domain.v.end),
        |p| domain.u.start + angle(zero, split(p).1),
        |v, u| surface.point(u, v),
    )?
    else {
        return Ok(None);
    };
    // A full turn as four rational quadratic arcs.
    let data = found.data;
    let mut grid = vec![Vec::with_capacity(data.control_points.len()); 9];
    let mut weights = vec![Vec::with_capacity(data.weights.len()); 9];
    for (&pole, &weight) in data.control_points.iter().zip(&data.weights) {
        let (height, r) = split(pole);
        let base = centre + axis * height;
        let y = axis.cross(r);
        let ring = [
            r,
            r + y,
            y,
            y + r * -1.0,
            r * -1.0,
            r * -1.0 + y * -1.0,
            y * -1.0,
            r + y * -1.0,
            r,
        ];
        for (i, offset) in ring.into_iter().enumerate() {
            grid[i].push(base + offset);
            weights[i].push(if i % 2 == 1 {
                weight * FRAC_1_SQRT_2
            } else {
                weight
            });
        }
    }
    let knots = vec![0., 0., 0., 1., 1., 2., 2., 3., 3., 4., 4., 4.];
    BSplineSurface::new(2, data.degree, knots, data.knots, grid, weights).map(Some)
}

/// The B-spline surface equal to the swept spline under `face`, if it is one.
pub(super) fn as_spline(store: &BRepStore, face: &Face) -> KernelResult<Option<BSplineSurface>> {
    let surface: &dyn Surface = face.surface.as_ref();
    if surface.descriptor().is_some() || surface.nurbs_surface_data().is_some() {
        return Ok(None);
    }
    if let Some(found) = extrusion(store, face)? {
        return Ok(Some(found));
    }
    revolution(store, face)
}
