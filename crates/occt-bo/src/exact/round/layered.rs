//! Layered exact boundary for transversely intersecting parallel cylinders.
use super::{BooleanOp, Cylinder, unsupported};
use crate::exact::blind::linear_edge;
use occt_core::{KernelResult, ParamRange, UvRange};
use occt_geom::{Circle3d, Cylinder as CylSurface, Plane};
use occt_math::{Ax3, Dir3, Point3};
use occt_topo::{
    BRepStore, Edge, EdgeId, Face, Orientation, Oriented, Shell, Solid, SolidId, VertexId, Wire,
};
use std::{f64::consts::TAU, sync::Arc};

struct ArcSpec {
    c: Cylinder,
    start: usize,
    end: usize,
    span: ParamRange,
}
struct Level {
    vertices: [VertexId; 2],
    edges: [EdgeId; 4],
}

pub(super) fn apply(
    s: &mut BRepStore,
    a: Cylinder,
    b: Cylinder,
    op: BooleanOp,
    eps: f64,
) -> KernelResult<Vec<SolidId>> {
    if a.hi.min(b.hi) <= a.lo.max(b.lo) + eps {
        match op {
            BooleanOp::Cut => return Ok(vec![a.id]),
            BooleanOp::Common => return Ok(vec![]),
            BooleanOp::Fuse => {}
        }
    }
    let dx = b.x - a.x;
    let dy = b.y - a.y;
    let d = dx.hypot(dy);
    if d <= (a.r - b.r).abs() + eps || d >= a.r + b.r - eps {
        return Err(unsupported(
            "eccentric cylinders require transverse intersections",
        ));
    }
    let x = (a.r * a.r - b.r * b.r + d * d) / (2.0 * d);
    let y = (a.r * a.r - x * x).sqrt();
    let (ux, uy) = (dx / d, dy / d);
    let points = [
        (a.x + ux * x - uy * y, a.y + uy * x + ux * y),
        (a.x + ux * x + uy * y, a.y + uy * x - ux * y),
    ];
    let spec = |c: Cylinder, start: usize, end: usize| -> KernelResult<ArcSpec> {
        let angle = |i: usize| (points[i].1 - c.y).atan2(points[i].0 - c.x);
        let t = angle(start);
        Ok(ArcSpec {
            c,
            start,
            end,
            span: ParamRange::try_new(t, t + (angle(end) - t).rem_euclid(TAU))?,
        })
    };
    // A inner, A outer, B inner, B outer. Every arc travels counterclockwise.
    let arcs = [
        spec(a, 1, 0)?,
        spec(a, 0, 1)?,
        spec(b, 0, 1)?,
        spec(b, 1, 0)?,
    ];
    let mut zs = vec![a.lo, a.hi, b.lo, b.hi];
    zs.sort_by(f64::total_cmp);
    zs.dedup_by(|x, y| (*x - *y).abs() <= eps);
    let mut levels = Vec::new();
    for &z in &zs {
        let vertices = points.map(|(x, y)| s.add_vertex(Point3::new(x, y, z), eps));
        let mut edges = Vec::new();
        for arc in &arcs {
            edges.push(s.add_edge(Edge {
                start: vertices[arc.start],
                end: vertices[arc.end],
                curve: Some(Arc::new(Circle3d::new(arc.c.frame(z), arc.c.r, arc.span)?)),
                range: arc.span,
                tolerance: eps,
                is_degenerated: false,
            }));
        }
        levels.push(Level {
            vertices,
            edges: [edges[0], edges[1], edges[2], edges[3]],
        });
    }
    // Membership for A-only, overlap, B-only.
    let membership = |z: f64| {
        let ia = z > a.lo && z < a.hi;
        let ib = z > b.lo && z < b.hi;
        match op {
            BooleanOp::Cut => [ia, ia && !ib, false],
            BooleanOp::Common => [false, ia && ib, false],
            BooleanOp::Fuse => [ia, ia || ib, ib],
        }
    };
    let cells: Vec<_> = zs
        .windows(2)
        .map(|p| membership((p[0] + p[1]) * 0.5))
        .collect();
    let mut faces = Vec::new();
    for i in 0..cells.len() {
        let lo = &levels[i];
        let hi = &levels[i + 1];
        let vertical = [
            linear_edge(s, lo.vertices[0], hi.vertices[0], eps)?,
            linear_edge(s, lo.vertices[1], hi.vertices[1], eps)?,
        ];
        let c = cells[i];
        // For each oriented arc: occupancy on inside and outside of its circle.
        let sides = [(c[1], c[2]), (c[0], false), (c[1], c[0]), (c[2], false)];
        for (j, arc) in arcs.iter().enumerate() {
            let (inside, outside) = sides[j];
            if inside == outside {
                continue;
            }
            let wire = s.add_wire(Wire::new(
                vec![
                    Oriented::forward(lo.edges[j]),
                    Oriented::forward(vertical[arc.end]),
                    Oriented::reversed(hi.edges[j]),
                    Oriented::reversed(vertical[arc.start]),
                ],
                true,
            ));
            let uv = UvRange::new(arc.span, ParamRange::try_new(0.0, zs[i + 1] - zs[i])?);
            let face = s.add_face(Face {
                surface: Arc::new(CylSurface::new(arc.c.frame(zs[i]), arc.c.r, uv)?),
                outer_wire: wire,
                inner_wires: vec![],
                orientation: if inside {
                    Orientation::Forward
                } else {
                    Orientation::Reversed
                },
                tolerance: eps,
            });
            faces.push(Oriented::forward(face));
        }
    }
    let extent = 2.0 * (a.r + b.r + d);
    let range = ParamRange::try_new(-extent, extent)?;
    for (i, level) in levels.iter().enumerate() {
        let below = if i == 0 { [false; 3] } else { cells[i - 1] };
        let above = if i == cells.len() {
            [false; 3]
        } else {
            cells[i]
        };
        let wires = [
            vec![
                Oriented::forward(level.edges[1]),
                Oriented::reversed(level.edges[2]),
            ],
            vec![
                Oriented::forward(level.edges[0]),
                Oriented::forward(level.edges[2]),
            ],
            vec![
                Oriented::forward(level.edges[3]),
                Oriented::reversed(level.edges[0]),
            ],
        ];
        for k in 0..3 {
            if below[k] == above[k] {
                continue;
            }
            let up = below[k];
            let edges = if up {
                wires[k].clone()
            } else {
                wires[k].iter().rev().map(|e| e.flipped()).collect()
            };
            let wire = s.add_wire(Wire::new(edges, true));
            let normal = if up { Dir3::Z } else { Dir3::NEG_Z };
            let frame = Ax3::from_origin_and_z(Point3::new(a.x, a.y, zs[i]), normal);
            let face = s.add_face(Face {
                surface: Arc::new(Plane::new(frame, UvRange::new(range, range))),
                outer_wire: wire,
                inner_wires: vec![],
                orientation: Orientation::Forward,
                tolerance: eps,
            });
            faces.push(Oriented::forward(face));
        }
    }
    let shell = s.add_shell(Shell::new(faces, true));
    Ok(vec![s.add_solid(Solid::new(shell, vec![]))])
}
