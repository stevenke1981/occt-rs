//! Subtract a full-height cylinder crossing the box boundary twice.
//! The remaining XY loop follows the outside perimeter, then one clockwise arc.
use super::{blind::linear_edge, unsupported};
use occt_core::{KernelResult, ParamRange, UvRange};
use occt_geom::{Circle3d, Cylinder};
use occt_math::{Ax3, BBox3, Point3, Vec3};
use occt_topo::{
    BRepStore, Edge, Face, Orientation, Oriented, Shell, Solid, SolidId, Wire, make_planar_face,
};
use std::f64::consts::TAU;
use std::sync::Arc;

fn perimeter(
    bb: BBox3,
    center: Point3,
    r: f64,
    eps: f64,
) -> KernelResult<(Vec<Point3>, ParamRange)> {
    let (a, b) = (bb.min, bb.max);
    let corners = [
        a,
        Point3::new(b.x, a.y, a.z),
        Point3::new(b.x, b.y, a.z),
        Point3::new(a.x, b.y, a.z),
    ];
    let (mut entry, mut exit) = (None, None);
    for (i, &p) in corners.iter().enumerate() {
        let edge = corners[(i + 1) % 4] - p;
        let length = edge.norm();
        if length <= eps {
            return Err(unsupported("short box edge"));
        }
        let dir = edge / length;
        let along = (center - p).dot(dir);
        let offset = (center - p).cross(dir).norm();
        if offset > r + eps {
            continue;
        }
        if (r - offset).abs() <= eps {
            if (-eps..=length + eps).contains(&along) {
                return Err(unsupported("tangent cylinder at box wall"));
            }
            continue;
        }
        let half = ((r - offset) * (r + offset)).sqrt();
        for (t, hit) in [(along - half, &mut entry), (along + half, &mut exit)] {
            if t < -eps || t > length + eps {
                continue;
            }
            if t <= eps || t >= length - eps {
                return Err(unsupported("circle intersects a box vertex"));
            }
            if hit.replace((i, p + dir * t)).is_some() {
                return Err(unsupported("multiple cylindrical notches"));
            }
        }
    }
    let (Some((first, start)), Some((last, end))) = (exit, entry) else {
        return Err(unsupported("expected two transverse cylinder crossings"));
    };
    // An exit and entry on the same edge leave all four corners in the loop.
    let mut points = vec![start];
    for i in 1..=4 {
        let k = (first + i) % 4;
        points.push(corners[k]);
        if k == last {
            break;
        }
    }
    points.push(end);
    let angle = |p: Point3| (p.y - center.y).atan2(p.x - center.x);
    let t0 = angle(start);
    let sweep = (angle(end) - t0).rem_euclid(TAU);
    if start.distance(end) <= eps || !sweep.is_finite() {
        return Err(unsupported("indistinguishable cylinder crossings"));
    }
    Ok((points, ParamRange::try_new(t0, t0 + sweep)?))
}

pub(super) fn through_cut(
    s: &mut BRepStore,
    bb: BBox3,
    frame: Ax3,
    r: f64,
    eps: f64,
) -> KernelResult<SolidId> {
    let (points, span) = perimeter(bb, frame.origin, r, eps)?;
    let h = bb.size().z;
    let n = points.len() - 1;
    let mut rim = |z: f64| -> KernelResult<_> {
        let shift = Vec3::Z * z;
        let vertices: Vec<_> = points
            .iter()
            .map(|&p| s.add_vertex(p + shift, eps))
            .collect();
        let mut edges = Vec::with_capacity(points.len());
        for pair in vertices.windows(2) {
            edges.push(Oriented::forward(linear_edge(s, pair[0], pair[1], eps)?));
        }
        let axis = Ax3 {
            origin: frame.origin + shift,
            ..frame
        };
        let arc = s.add_edge(Edge {
            start: vertices[0],
            end: vertices[n],
            curve: Some(Arc::new(Circle3d::new(axis, r, span)?)),
            range: span,
            tolerance: eps,
            is_degenerated: false,
        });
        edges.push(Oriented::reversed(arc));
        Ok((vertices, edges))
    };
    let (bot, lower) = rim(0.)?;
    let (top, upper) = rim(h)?;
    let vertical = (0..=n)
        .map(|i| linear_edge(s, bot[i], top[i], eps))
        .collect::<KernelResult<Vec<_>>>()?;
    let mut faces = Vec::with_capacity(n + 3);
    let mut plane = |edges| -> KernelResult<()> {
        let wire = s.add_wire(Wire::new(edges, true));
        faces.push(Oriented::forward(make_planar_face(s, wire, vec![])?));
        Ok(())
    };
    for i in 0..n {
        plane(vec![
            lower[i],
            Oriented::forward(vertical[i + 1]),
            upper[i].flipped(),
            Oriented::reversed(vertical[i]),
        ])?;
    }
    plane(lower.iter().rev().map(|e| e.flipped()).collect())?;
    plane(upper.clone())?;
    // The cylinder parameterization faces outward from the tool. Reverse the
    // face (not its parameter domain) to point into the removed material.
    let outer_wire = s.add_wire(Wire::new(
        vec![
            lower[n].flipped(),
            Oriented::forward(vertical[n]),
            upper[n],
            Oriented::reversed(vertical[0]),
        ],
        true,
    ));
    let uv = UvRange::new(span, ParamRange::try_new(0., h)?);
    let wall = s.add_face(Face {
        surface: Arc::new(Cylinder::new(frame, r, uv)?),
        outer_wire,
        inner_wires: vec![],
        orientation: Orientation::Reversed,
        tolerance: eps,
    });
    faces.push(Oriented::forward(wall));
    let shell = s.add_shell(Shell::new(faces, true));
    Ok(s.add_solid(Solid::new(shell, vec![])))
}
