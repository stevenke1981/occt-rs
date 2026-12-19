//! Extrusion of two intersecting circular arcs with analytic cylinder walls.
use super::{BooleanOp, Cylinder, unsupported};
use crate::exact::blind::linear_edge;
use occt_core::{KernelResult, ParamRange, UvRange};
use occt_geom::{Circle3d, Cylinder as CylSurface, Plane};
use occt_math::{Ax3, Dir3, Point3};
use occt_topo::{BRepStore, Edge, Face, Orientation, Oriented, Shell, Solid, SolidId, Wire};
use std::{f64::consts::TAU, sync::Arc};

struct ArcSpec {
    center: Cylinder,
    start: usize,
    end: usize,
    span: ParamRange,
    reversed: bool,
}

pub(super) fn apply(
    s: &mut BRepStore,
    a: Cylinder,
    b: Cylinder,
    op: BooleanOp,
    eps: f64,
) -> KernelResult<Vec<SolidId>> {
    let d = (b.x - a.x).hypot(b.y - a.y);
    if d + a.r <= b.r - eps || d + b.r <= a.r - eps {
        let lo = a.lo.max(b.lo);
        let hi = a.hi.min(b.hi);
        if hi <= lo + eps {
            return Ok(super::disjoint(a.id, b.id, op));
        }
        let a_inner = d + a.r <= b.r - eps;
        return match op {
            BooleanOp::Common => Ok(vec![if a_inner { a } else { b }.segment(s, lo, hi)?]),
            BooleanOp::Cut if a_inner => super::remainder(s, a, lo, hi, eps),
            BooleanOp::Cut if lo <= a.lo + eps && hi >= a.hi - eps => {
                ring(s, a, b, eps).map(|id| vec![id])
            }
            BooleanOp::Fuse if a_inner && b.lo <= a.lo + eps && b.hi >= a.hi - eps => {
                Ok(vec![b.id])
            }
            BooleanOp::Fuse if !a_inner && a.lo <= b.lo + eps && a.hi >= b.hi - eps => {
                Ok(vec![a.id])
            }
            _ => Err(unsupported("partial-depth eccentric contained cylinders")),
        };
    }
    if (a.lo - b.lo).abs() > eps || (a.hi - b.hi).abs() > eps {
        return Err(unsupported(
            "eccentric cylinders require equal axial extents",
        ));
    }
    let dx = b.x - a.x;
    let dy = b.y - a.y;
    let d = dx.hypot(dy);
    if d <= (a.r - b.r).abs() + eps || d >= a.r + b.r - eps {
        return Err(unsupported(
            "eccentric cylinders require two transverse circle intersections",
        ));
    }
    let x = (a.r * a.r - b.r * b.r + d * d) / (2.0 * d);
    let y = (a.r * a.r - x * x).sqrt();
    let (ux, uy) = (dx / d, dy / d);
    let points = [
        Point3::new(a.x + ux * x - uy * y, a.y + uy * x + ux * y, a.lo),
        Point3::new(a.x + ux * x + uy * y, a.y + uy * x - ux * y, a.lo),
    ];
    let angle = |c: Cylinder, p: Point3| (p.y - c.y).atan2(p.x - c.x);
    let spec = |c: Cylinder, start: usize, end: usize, reversed: bool| -> KernelResult<ArcSpec> {
        let t = angle(c, points[start]);
        let sweep = (angle(c, points[end]) - t).rem_euclid(TAU);
        Ok(ArcSpec {
            center: c,
            start,
            end,
            span: ParamRange::try_new(t, t + sweep)?,
            reversed,
        })
    };
    // Points are upper and lower relative to the directed line from A to B.
    let arcs = match op {
        BooleanOp::Common => [spec(a, 1, 0, false)?, spec(b, 0, 1, false)?],
        BooleanOp::Fuse => [spec(a, 0, 1, false)?, spec(b, 1, 0, false)?],
        BooleanOp::Cut => [spec(a, 0, 1, false)?, spec(b, 0, 1, true)?],
    };
    let height = a.hi - a.lo;
    let bottom = points.map(|p| s.add_vertex(p, eps));
    let top = points.map(|p| s.add_vertex(Point3::new(p.x, p.y, p.z + height), eps));
    let vertical = [
        linear_edge(s, bottom[0], top[0], eps)?,
        linear_edge(s, bottom[1], top[1], eps)?,
    ];
    let mut lower = Vec::new();
    let mut upper = Vec::new();
    let mut faces = Vec::new();
    for arc in arcs {
        let f = arc.center.frame(a.lo);
        let ft = arc.center.frame(a.hi);
        let make_edge = |s: &mut BRepStore, verts: [_; 2], frame: Ax3| -> KernelResult<_> {
            Ok(s.add_edge(Edge {
                start: verts[arc.start],
                end: verts[arc.end],
                curve: Some(Arc::new(Circle3d::new(frame, arc.center.r, arc.span)?)),
                range: arc.span,
                tolerance: eps,
                is_degenerated: false,
            }))
        };
        let lo = make_edge(s, bottom, f)?;
        let hi = make_edge(s, top, ft)?;
        let orient = if arc.reversed {
            Orientation::Reversed
        } else {
            Orientation::Forward
        };
        lower.push(Oriented::new(lo, orient));
        upper.push(Oriented::new(hi, orient));
        let wire = s.add_wire(Wire::new(
            vec![
                Oriented::forward(lo),
                Oriented::forward(vertical[arc.end]),
                Oriented::reversed(hi),
                Oriented::reversed(vertical[arc.start]),
            ],
            true,
        ));
        let uv = UvRange::new(arc.span, ParamRange::try_new(0.0, height)?);
        let face = s.add_face(Face {
            surface: Arc::new(CylSurface::new(f, arc.center.r, uv)?),
            outer_wire: wire,
            inner_wires: vec![],
            orientation: orient,
            tolerance: eps,
        });
        faces.push(Oriented::forward(face));
    }
    let extent = (a.r + b.r + d) * 2.0;
    let range = ParamRange::try_new(-extent, extent)?;
    for (edges, z, normal) in [
        (
            lower.iter().rev().map(|e| e.flipped()).collect(),
            a.lo,
            Dir3::NEG_Z,
        ),
        (upper, a.hi, Dir3::Z),
    ] {
        let wire = s.add_wire(Wire::new(edges, true));
        let frame = Ax3::from_origin_and_z(Point3::new(a.x, a.y, z), normal);
        let face = s.add_face(Face {
            surface: Arc::new(Plane::new(frame, UvRange::new(range, range))),
            outer_wire: wire,
            inner_wires: vec![],
            orientation: Orientation::Forward,
            tolerance: eps,
        });
        faces.push(Oriented::forward(face));
    }
    let shell = s.add_shell(Shell::new(faces, true));
    Ok(vec![s.add_solid(Solid::new(shell, vec![]))])
}

fn ring(s: &mut BRepStore, outer: Cylinder, inner: Cylinder, eps: f64) -> KernelResult<SolidId> {
    let circle = ParamRange::try_new(0.0, TAU)?;
    let height = outer.hi - outer.lo;
    let mut rings = Vec::new();
    let mut faces = Vec::new();
    for (c, orientation) in [
        (outer, Orientation::Forward),
        (inner, Orientation::Reversed),
    ] {
        let lo = c.frame(outer.lo);
        let hi = c.frame(outer.hi);
        let v0 = s.add_vertex(lo.to_world_point(c.r, 0.0, 0.0), eps);
        let v1 = s.add_vertex(hi.to_world_point(c.r, 0.0, 0.0), eps);
        let e0 = s.add_edge(Edge {
            start: v0,
            end: v0,
            curve: Some(Arc::new(Circle3d::full(lo, c.r)?)),
            range: circle,
            tolerance: eps,
            is_degenerated: false,
        });
        let e1 = s.add_edge(Edge {
            start: v1,
            end: v1,
            curve: Some(Arc::new(Circle3d::full(hi, c.r)?)),
            range: circle,
            tolerance: eps,
            is_degenerated: false,
        });
        let seam = linear_edge(s, v0, v1, eps)?;
        let wire = s.add_wire(Wire::new(
            vec![
                Oriented::forward(e0),
                Oriented::forward(seam),
                Oriented::reversed(e1),
                Oriented::reversed(seam),
            ],
            true,
        ));
        let uv = UvRange::new(circle, ParamRange::try_new(0.0, height)?);
        let face = s.add_face(Face {
            surface: Arc::new(CylSurface::new(lo, c.r, uv)?),
            outer_wire: wire,
            inner_wires: vec![],
            orientation,
            tolerance: eps,
        });
        faces.push(Oriented::forward(face));
        rings.push((e0, e1));
    }
    let range = ParamRange::try_new(-outer.r, outer.r)?;
    for (z, normal, oe, ie) in [
        (
            outer.lo,
            Dir3::NEG_Z,
            Oriented::reversed(rings[0].0),
            Oriented::forward(rings[1].0),
        ),
        (
            outer.hi,
            Dir3::Z,
            Oriented::forward(rings[0].1),
            Oriented::reversed(rings[1].1),
        ),
    ] {
        let ow = s.add_wire(Wire::new(vec![oe], true));
        let iw = s.add_wire(Wire::new(vec![ie], true));
        let frame = Ax3::from_origin_and_z(Point3::new(outer.x, outer.y, z), normal);
        let face = s.add_face(Face {
            surface: Arc::new(Plane::new(frame, UvRange::new(range, range))),
            outer_wire: ow,
            inner_wires: vec![iw],
            orientation: Orientation::Forward,
            tolerance: eps,
        });
        faces.push(Oriented::forward(face));
    }
    let shell = s.add_shell(Shell::new(faces, true));
    Ok(s.add_solid(Solid::new(shell, vec![])))
}
