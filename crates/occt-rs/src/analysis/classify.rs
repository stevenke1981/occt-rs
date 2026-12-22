//! Point in solid by casting a ray and counting the faces it crosses, each
//! crossing found on the exact surface and tested against the face's trim.

use occt_core::{KernelResult, SurfaceDescriptor};
use occt_math::{Point3, Vec3};

use super::bezier::BezierPatch;
use super::cell::Cell;
use super::model::{FaceModel, Model, VertexModel};
use super::poly::roots;
use super::search::Search;
use super::trim::Place;
use super::unsupported;

/// Hits closer than this to a face boundary make a ray unusable.
const NEAR_EDGE: f64 = 1e-6;
/// Smallest cosine between a ray and a crossed face.
const GRAZING: f64 = 1e-6;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PointState {
    In,
    On,
    Out,
}

const DIRECTIONS: [[f64; 3]; 12] = [
    [0.5377, 0.6121, 0.5799],
    [-0.7113, 0.3217, 0.6249],
    [0.2311, -0.8837, 0.4067],
    [0.3571, 0.2713, -0.8939],
    [-0.6733, -0.5431, -0.5021],
    [0.9131, -0.1733, 0.3691],
    [-0.1137, 0.9719, -0.2061],
    [0.1913, -0.3217, -0.9273],
    [-0.8871, -0.4513, 0.0971],
    [0.6029, 0.7781, -0.1762],
    [-0.3305, 0.1447, 0.9326],
    [0.7643, -0.6105, -0.2072],
];

/// The ray meets an edge or touches a face; another direction is needed.
struct Degenerate;

/// Distance from `p` to the boundary of the model if it is at most `limit`.
pub(super) fn near_boundary(model: &Model, p: Point3, limit: f64) -> bool {
    let mut probe = Model {
        vertices: vec![VertexModel {
            id: occt_core::Id::new(0, 0),
            point: p,
            tolerance: 0.0,
        }],
        ..Model::default()
    };
    probe.build_tree();
    let mut search = Search::new(limit, p.distance(Point3::ORIGIN));
    search.run(&probe, model);
    search.best.is_some()
}

fn polynomial(descriptor: SurfaceDescriptor, o: Point3, d: Vec3) -> Option<Vec<f64>> {
    let local = |frame: occt_math::Ax3| {
        let (x, y, z) = frame.to_local_coords(o);
        let e = [
            d.dot(frame.x_dir.as_vec()),
            d.dot(frame.y_dir.as_vec()),
            d.dot(frame.z_dir.as_vec()),
        ];
        ([x, y, z], e)
    };
    Some(match descriptor {
        SurfaceDescriptor::Plane { frame } => {
            let (w, e) = local(frame);
            vec![w[2], e[2]]
        }
        SurfaceDescriptor::Sphere { frame, radius } => {
            let (w, e) = local(frame);
            let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
            vec![dot(w, w) - radius * radius, 2.0 * dot(w, e), dot(e, e)]
        }
        SurfaceDescriptor::Cylinder { frame, radius } => {
            let (w, e) = local(frame);
            vec![
                w[0] * w[0] + w[1] * w[1] - radius * radius,
                2.0 * (w[0] * e[0] + w[1] * e[1]),
                e[0] * e[0] + e[1] * e[1],
            ]
        }
        SurfaceDescriptor::Cone {
            frame,
            ref_radius,
            semi_angle,
        } => {
            let (w, e) = local(frame);
            let k = semi_angle.tan();
            let (r, s) = (ref_radius + k * w[2], k * e[2]);
            vec![
                w[0] * w[0] + w[1] * w[1] - r * r,
                2.0 * (w[0] * e[0] + w[1] * e[1] - r * s),
                e[0] * e[0] + e[1] * e[1] - s * s,
            ]
        }
        SurfaceDescriptor::Torus {
            frame,
            major_radius,
            minor_radius,
        } => {
            let (w, e) = local(frame);
            let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
            let square = major_radius * major_radius;
            // (|p|^2 + R^2 - r^2)^2 - 4 R^2 (x^2 + y^2)
            let a = [
                dot(w, w) + square - minor_radius * minor_radius,
                2.0 * dot(w, e),
                dot(e, e),
            ];
            let b = [
                w[0] * w[0] + w[1] * w[1],
                2.0 * (w[0] * e[0] + w[1] * e[1]),
                e[0] * e[0] + e[1] * e[1],
            ];
            vec![
                a[0] * a[0] - 4.0 * square * b[0],
                2.0 * a[0] * a[1] - 4.0 * square * b[1],
                a[1] * a[1] + 2.0 * a[0] * a[2] - 4.0 * square * b[2],
                2.0 * a[1] * a[2],
                a[2] * a[2],
            ]
        }
        _ => return None,
    })
}

/// Whether the ray crosses the trimmed face at the surface point `uv`.
fn crossing(face: &FaceModel, uv: [f64; 2], h: Point3, d: Vec3) -> Result<bool, Degenerate> {
    match face.trim.place(&face.carrier, h, uv, NEAR_EDGE) {
        Place::Out => Ok(false),
        Place::On => Err(Degenerate),
        Place::In => {
            let n = face.outward_normal(uv).ok_or(Degenerate)?;
            if n.dot(d).abs() < GRAZING {
                Err(Degenerate)
            } else {
                Ok(true)
            }
        }
    }
}

fn analytic_hits(
    face: &FaceModel,
    descriptor: SurfaceDescriptor,
    o: Point3,
    d: Vec3,
) -> Result<Vec<f64>, Degenerate> {
    // Measure from the point nearest the surface's frame for conditioning.
    let frame = match descriptor {
        SurfaceDescriptor::Plane { frame }
        | SurfaceDescriptor::Cylinder { frame, .. }
        | SurfaceDescriptor::Cone { frame, .. }
        | SurfaceDescriptor::Sphere { frame, .. }
        | SurfaceDescriptor::Torus { frame, .. } => frame,
        _ => return Err(Degenerate),
    };
    let shift = (frame.origin - o).dot(d);
    let start = o + d * shift;
    let c = polynomial(descriptor, start, d).ok_or(Degenerate)?;
    let found = roots(&c);
    let at = |s: f64| {
        let h = start + d * s;
        let uv = face.carrier.invert(h, None);
        let on = face.carrier.point(uv).distance(h) <= 1e-6 * (1.0 + s.abs());
        (h, uv, on)
    };
    // A line in the plane or along the surface has no isolated crossings.
    if c.len() == 2 && c[1].abs() <= 1e-9 && c[0].abs() <= 1e-7 {
        return Err(Degenerate);
    }
    for &s in &found.touch {
        let (h, uv, on) = at(s);
        if on && shift + s > -NEAR_EDGE && face.place(h, uv) != Place::Out {
            return Err(Degenerate);
        }
    }
    let mut out = Vec::new();
    for &s in &found.cross {
        let t = shift + s;
        if t <= 0.0 {
            continue;
        }
        let (h, uv, on) = at(s);
        if on && crossing(face, uv, h, d)? {
            out.push(t);
        }
    }
    Ok(out)
}

/// Newton on `S(u, v) = o + t d`.
fn meet(face: &FaceModel, mut uv: [f64; 2], o: Point3, d: Vec3) -> Option<([f64; 2], f64)> {
    let surface = &face.carrier.surface;
    let domain = surface.domain();
    let mut t = (face.carrier.point(uv) - o).dot(d);
    for _ in 0..40 {
        let r = surface.point(uv[0], uv[1]) - (o + d * t);
        if r.norm() <= 1e-11 * (1.0 + t.abs()) {
            return Some((uv, t));
        }
        let (du, dv) = surface.d1(uv[0], uv[1]);
        let det = du.dot(dv.cross(-d));
        if det.abs() <= 1e-14 * du.norm() * dv.norm() {
            return None;
        }
        let x = (-r).dot(dv.cross(-d)) / det;
        let y = du.dot((-r).cross(-d)) / det;
        let z = du.dot(dv.cross(-r)) / det;
        uv = [domain.u.clamp(uv[0] + x), domain.v.clamp(uv[1] + y)];
        t += z;
    }
    None
}

fn spline_hits(face: &FaceModel, o: Point3, d: Vec3) -> Result<Vec<f64>, Degenerate> {
    let helper = if d.x.abs() < 0.6 { Vec3::X } else { Vec3::Y };
    let e1 = d.cross(helper) / d.cross(helper).norm();
    let e2 = d.cross(e1);
    let width = [face.uv[0][1] - face.uv[0][0], face.uv[1][1] - face.uv[1][0]];
    let mut stack: Vec<(BezierPatch, u32)> = face
        .cells
        .iter()
        .filter_map(|c| match c {
            Cell::Surface {
                hull: Some(patch), ..
            } => Some(((**patch).clone(), 0)),
            _ => None,
        })
        .collect();
    let mut hits: Vec<f64> = Vec::new();
    let mut visited = 0;
    while let Some((patch, depth)) = stack.pop() {
        visited += 1;
        if visited > 20_000 {
            return Err(Degenerate);
        }
        let mut range = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
        for h in &patch.points {
            let q = Vec3::new(h[0] - o.x * h[3], h[1] - o.y * h[3], h[2] - o.z * h[3]);
            for (k, axis) in [e1, e2, d].into_iter().enumerate() {
                let v = q.dot(axis) / h[3];
                range[k] = [range[k][0].min(v), range[k][1].max(v)];
            }
        }
        let pad = 1e-12;
        if range[0][0] > pad
            || range[0][1] < -pad
            || range[1][0] > pad
            || range[1][1] < -pad
            || range[2][1] < -pad
        {
            continue;
        }
        let small = patch.u[1] - patch.u[0] <= width[0] / 32.0
            && patch.v[1] - patch.v[0] <= width[1] / 32.0;
        if small {
            let mid = [
                0.5 * (patch.u[0] + patch.u[1]),
                0.5 * (patch.v[0] + patch.v[1]),
            ];
            if let Some((uv, t)) = meet(face, mid, o, d) {
                let inside = |x: f64, r: [f64; 2]| {
                    let pad = 1e-9 * (r[1] - r[0]);
                    x >= r[0] - pad && x <= r[1] + pad
                };
                if inside(uv[0], patch.u) && inside(uv[1], patch.v) {
                    if t > 0.0
                        && hits.iter().all(|&h| (h - t).abs() > 1e-7)
                        && crossing(face, uv, o + d * t, d)?
                    {
                        hits.push(t);
                    }
                    continue;
                }
            }
            if depth > 30 {
                return Err(Degenerate);
            }
        }
        let axis = usize::from(
            (patch.v[1] - patch.v[0]) / width[1] > (patch.u[1] - patch.u[0]) / width[0],
        );
        for half in patch.halves(axis) {
            stack.push((half, depth + 1));
        }
    }
    Ok(hits)
}

fn ray_misses(bounds: &[(f64, f64); 3], o: Point3, d: Vec3) -> bool {
    let (mut lo, mut hi) = (0.0_f64, f64::INFINITY);
    for (k, (from, to)) in bounds.iter().enumerate() {
        let (p, v) = ([o.x, o.y, o.z][k], [d.x, d.y, d.z][k]);
        let (from, to) = (from - 1e-9, to + 1e-9);
        if v.abs() <= 1e-15 {
            if p < from || p > to {
                return true;
            }
            continue;
        }
        let (a, b) = ((from - p) / v, (to - p) / v);
        lo = lo.max(a.min(b));
        hi = hi.min(a.max(b));
    }
    lo > hi
}

/// Ray parity of a point that is not on the boundary.
pub(super) fn inside(model: &Model, p: Point3) -> KernelResult<bool> {
    'direction: for d in DIRECTIONS {
        let d = Vec3::new(d[0], d[1], d[2]);
        let d = d / d.norm();
        let mut count = 0;
        for face in &model.faces {
            if face.cells.is_empty() || ray_misses(&face.bounds, p, d) {
                continue;
            }
            let hits = match face.carrier.surface.descriptor() {
                Some(descriptor) => analytic_hits(face, descriptor, p, d),
                None => spline_hits(face, p, d),
            };
            let Ok(hits) = hits else {
                continue 'direction;
            };
            count += hits.len();
        }
        return Ok(count % 2 == 1);
    }
    Err(unsupported("every classification ray is degenerate"))
}

/// State of `p` against the closed region bounded by the model's faces.
pub(super) fn state(model: &Model, p: Point3, tolerance: f64) -> KernelResult<PointState> {
    if !p.is_finite() {
        return Err(unsupported("the point is not finite"));
    }
    let bounds = model.bounds();
    let beyond = (0..3).any(|k| {
        let v = [p.x, p.y, p.z][k];
        v < bounds[k].0 - tolerance || v > bounds[k].1 + tolerance
    });
    if beyond {
        return Ok(PointState::Out);
    }
    if near_boundary(model, p, tolerance) {
        return Ok(PointState::On);
    }
    Ok(if inside(model, p)? {
        PointState::In
    } else {
        PointState::Out
    })
}
