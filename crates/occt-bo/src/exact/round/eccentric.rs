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
    if (d - (a.r - b.r).abs()).abs() <= eps {
        let (inner, outer) = if a.r < b.r { (a, b) } else { (b, a) };
        let (lo, hi) = (a.lo.max(b.lo), a.hi.min(b.hi));
        if hi <= lo + eps && op != BooleanOp::Fuse {
            return Ok(super::disjoint(a.id, b.id, op));
        }
        // A tangent bore has a non-manifold contact line. Containment and
        // trimming the smaller cylinder do not need that contact as an edge.
        return match op {
            BooleanOp::Common => Ok(vec![inner.segment(s, lo, hi)?]),
            BooleanOp::Fuse if outer.lo <= inner.lo + eps && outer.hi >= inner.hi - eps => {
                Ok(vec![outer.id])
            }
            BooleanOp::Cut if a.id == inner.id => super::remainder(s, a, lo, hi, eps),
            _ => Err(unsupported(
                "internal cylinder tangency creates a singular boundary",
            )),
        };
    }
    if d + a.r <= b.r - eps || d + b.r <= a.r - eps {
        let lo = a.lo.max(b.lo);
        let hi = a.hi.min(b.hi);
        if hi <= lo + eps {
            if op == BooleanOp::Fuse && hi >= lo - eps {
                let (outer, inner) = if d + a.r < b.r { (b, a) } else { (a, b) };
                let from_top = inner.lo >= outer.hi - eps;
                return protruding_boss(s, outer, inner, from_top, eps).map(|id| vec![id]);
            }
            return Ok(super::disjoint(a.id, b.id, op));
        }
        let a_inner = d + a.r <= b.r - eps;
        return match op {
            BooleanOp::Common => Ok(vec![if a_inner { a } else { b }.segment(s, lo, hi)?]),
            BooleanOp::Cut if a_inner => super::remainder(s, a, lo, hi, eps),
            BooleanOp::Cut if lo <= a.lo + eps && hi >= a.hi - eps => {
                ring(s, a, b, eps).map(|id| vec![id])
            }
            BooleanOp::Cut if lo > a.lo + eps && hi >= a.hi - eps => {
                blind_hole(s, a, b, lo, true, eps).map(|id| vec![id])
            }
            BooleanOp::Cut if lo <= a.lo + eps && hi < a.hi - eps => {
                blind_hole(s, a, b, hi, false, eps).map(|id| vec![id])
            }
            BooleanOp::Fuse if a_inner && b.lo <= a.lo + eps && b.hi >= a.hi - eps => {
                Ok(vec![b.id])
            }
            BooleanOp::Fuse if !a_inner && a.lo <= b.lo + eps && a.hi >= b.hi - eps => {
                Ok(vec![a.id])
            }
            BooleanOp::Fuse if !a_inner && b.lo < a.lo - eps && b.hi > a.hi + eps => {
                double_boss(s, a, b, eps).map(|id| vec![id])
            }
            BooleanOp::Fuse if a_inner && a.lo < b.lo - eps && a.hi > b.hi + eps => {
                double_boss(s, b, a, eps).map(|id| vec![id])
            }
            BooleanOp::Fuse
                if !a_inner && b.lo >= a.lo - eps && b.lo < a.hi - eps && b.hi > a.hi + eps =>
            {
                protruding_boss(s, a, b, true, eps).map(|id| vec![id])
            }
            BooleanOp::Fuse
                if !a_inner && b.lo < a.lo - eps && b.hi > a.lo + eps && b.hi <= a.hi + eps =>
            {
                protruding_boss(s, a, b, false, eps).map(|id| vec![id])
            }
            BooleanOp::Fuse
                if a_inner && a.lo >= b.lo - eps && a.lo < b.hi - eps && a.hi > b.hi + eps =>
            {
                protruding_boss(s, b, a, true, eps).map(|id| vec![id])
            }
            BooleanOp::Fuse
                if a_inner && a.lo < b.lo - eps && a.hi > b.lo + eps && a.hi <= b.hi + eps =>
            {
                protruding_boss(s, b, a, false, eps).map(|id| vec![id])
            }
            BooleanOp::Cut => super::cavity(s, a.id, b.id),
            BooleanOp::Fuse => Err(unsupported("ambiguous eccentric cylinder union")),
        };
    }
    let (a, b) = if op == BooleanOp::Common {
        let lo = a.lo.max(b.lo);
        let hi = a.hi.min(b.hi);
        if hi <= lo + eps {
            return Ok(vec![]);
        }
        (Cylinder { lo, hi, ..a }, Cylinder { lo, hi, ..b })
    } else {
        (a, b)
    };
    if (a.lo - b.lo).abs() > eps || (a.hi - b.hi).abs() > eps {
        return super::layered::apply(s, a, b, op, eps);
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

fn cyl_wall(
    s: &mut BRepStore,
    c: Cylinder,
    z0: f64,
    z1: f64,
    orientation: Orientation,
    eps: f64,
) -> KernelResult<(Oriented<Face>, occt_topo::EdgeId, occt_topo::EdgeId)> {
    let circle = ParamRange::try_new(0.0, TAU)?;
    let lo = c.frame(z0);
    let hi = c.frame(z1);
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
    let uv = UvRange::new(circle, ParamRange::try_new(0.0, z1 - z0)?);
    let face = s.add_face(Face {
        surface: Arc::new(CylSurface::new(lo, c.r, uv)?),
        outer_wire: wire,
        inner_wires: vec![],
        orientation,
        tolerance: eps,
    });
    Ok((Oriented::forward(face), e0, e1))
}

fn cap_face(
    s: &mut BRepStore,
    center: Cylinder,
    z: f64,
    normal: Dir3,
    outer_edge: Oriented<Edge>,
    inner_edge: Option<Oriented<Edge>>,
    eps: f64,
) -> KernelResult<Oriented<Face>> {
    let range = ParamRange::try_new(-center.r, center.r)?;
    let ow = s.add_wire(Wire::new(vec![outer_edge], true));
    let iw = inner_edge
        .map(|ie| vec![s.add_wire(Wire::new(vec![ie], true))])
        .unwrap_or_default();
    let frame = Ax3::from_origin_and_z(Point3::new(center.x, center.y, z), normal);
    let face = s.add_face(Face {
        surface: Arc::new(Plane::new(frame, UvRange::new(range, range))),
        outer_wire: ow,
        inner_wires: iw,
        orientation: Orientation::Forward,
        tolerance: eps,
    });
    Ok(Oriented::forward(face))
}

fn ring(s: &mut BRepStore, outer: Cylinder, inner: Cylinder, eps: f64) -> KernelResult<SolidId> {
    let (f_out, o_lo, o_hi) = cyl_wall(s, outer, outer.lo, outer.hi, Orientation::Forward, eps)?;
    let (f_in, i_lo, i_hi) = cyl_wall(s, inner, outer.lo, outer.hi, Orientation::Reversed, eps)?;
    let faces = vec![
        f_out,
        f_in,
        cap_face(
            s,
            outer,
            outer.lo,
            Dir3::NEG_Z,
            Oriented::reversed(o_lo),
            Some(Oriented::forward(i_lo)),
            eps,
        )?,
        cap_face(
            s,
            outer,
            outer.hi,
            Dir3::Z,
            Oriented::forward(o_hi),
            Some(Oriented::reversed(i_hi)),
            eps,
        )?,
    ];
    let shell = s.add_shell(Shell::new(faces, true));
    Ok(s.add_solid(Solid::new(shell, vec![])))
}

fn blind_hole(
    s: &mut BRepStore,
    outer: Cylinder,
    inner: Cylinder,
    z_floor: f64,
    from_top: bool,
    eps: f64,
) -> KernelResult<SolidId> {
    let (f_out, o_lo, o_hi) = cyl_wall(s, outer, outer.lo, outer.hi, Orientation::Forward, eps)?;
    let (i_z0, i_z1) = if from_top {
        (z_floor, outer.hi)
    } else {
        (outer.lo, z_floor)
    };
    let (f_in, i_lo, i_hi) = cyl_wall(s, inner, i_z0, i_z1, Orientation::Reversed, eps)?;
    let (bot, top, floor) = if from_top {
        (
            cap_face(
                s,
                outer,
                outer.lo,
                Dir3::NEG_Z,
                Oriented::reversed(o_lo),
                None,
                eps,
            )?,
            cap_face(
                s,
                outer,
                outer.hi,
                Dir3::Z,
                Oriented::forward(o_hi),
                Some(Oriented::reversed(i_hi)),
                eps,
            )?,
            cap_face(
                s,
                inner,
                z_floor,
                Dir3::Z,
                Oriented::forward(i_lo),
                None,
                eps,
            )?,
        )
    } else {
        (
            cap_face(
                s,
                outer,
                outer.lo,
                Dir3::NEG_Z,
                Oriented::reversed(o_lo),
                Some(Oriented::forward(i_lo)),
                eps,
            )?,
            cap_face(
                s,
                outer,
                outer.hi,
                Dir3::Z,
                Oriented::forward(o_hi),
                None,
                eps,
            )?,
            cap_face(
                s,
                inner,
                z_floor,
                Dir3::NEG_Z,
                Oriented::reversed(i_hi),
                None,
                eps,
            )?,
        )
    };
    let shell = s.add_shell(Shell::new(vec![f_out, f_in, bot, top, floor], true));
    Ok(s.add_solid(Solid::new(shell, vec![])))
}

fn protruding_boss(
    s: &mut BRepStore,
    base: Cylinder,
    boss: Cylinder,
    from_top: bool,
    eps: f64,
) -> KernelResult<SolidId> {
    let (f_base, o_lo, o_hi) = cyl_wall(s, base, base.lo, base.hi, Orientation::Forward, eps)?;
    let (b_z0, b_z1) = if from_top {
        (base.hi, boss.hi)
    } else {
        (boss.lo, base.lo)
    };
    let (f_boss, b_lo, b_hi) = cyl_wall(s, boss, b_z0, b_z1, Orientation::Forward, eps)?;
    let (bot, shoulder, top) = if from_top {
        (
            cap_face(
                s,
                base,
                base.lo,
                Dir3::NEG_Z,
                Oriented::reversed(o_lo),
                None,
                eps,
            )?,
            cap_face(
                s,
                base,
                base.hi,
                Dir3::Z,
                Oriented::forward(o_hi),
                Some(Oriented::reversed(b_lo)),
                eps,
            )?,
            cap_face(
                s,
                boss,
                boss.hi,
                Dir3::Z,
                Oriented::forward(b_hi),
                None,
                eps,
            )?,
        )
    } else {
        (
            cap_face(
                s,
                boss,
                boss.lo,
                Dir3::NEG_Z,
                Oriented::reversed(b_lo),
                None,
                eps,
            )?,
            cap_face(
                s,
                base,
                base.lo,
                Dir3::NEG_Z,
                Oriented::reversed(o_lo),
                Some(Oriented::forward(b_hi)),
                eps,
            )?,
            cap_face(
                s,
                base,
                base.hi,
                Dir3::Z,
                Oriented::forward(o_hi),
                None,
                eps,
            )?,
        )
    };
    let shell = s.add_shell(Shell::new(vec![f_base, f_boss, bot, shoulder, top], true));
    Ok(s.add_solid(Solid::new(shell, vec![])))
}

fn double_boss(
    s: &mut BRepStore,
    base: Cylinder,
    boss: Cylinder,
    eps: f64,
) -> KernelResult<SolidId> {
    let (wall, o_lo, o_hi) = cyl_wall(s, base, base.lo, base.hi, Orientation::Forward, eps)?;
    let (lower, l_lo, l_hi) = cyl_wall(s, boss, boss.lo, base.lo, Orientation::Forward, eps)?;
    let (upper, u_lo, u_hi) = cyl_wall(s, boss, base.hi, boss.hi, Orientation::Forward, eps)?;
    let faces = vec![
        wall,
        lower,
        upper,
        cap_face(
            s,
            boss,
            boss.lo,
            Dir3::NEG_Z,
            Oriented::reversed(l_lo),
            None,
            eps,
        )?,
        cap_face(
            s,
            base,
            base.lo,
            Dir3::NEG_Z,
            Oriented::reversed(o_lo),
            Some(Oriented::forward(l_hi)),
            eps,
        )?,
        cap_face(
            s,
            base,
            base.hi,
            Dir3::Z,
            Oriented::forward(o_hi),
            Some(Oriented::reversed(u_lo)),
            eps,
        )?,
        cap_face(
            s,
            boss,
            boss.hi,
            Dir3::Z,
            Oriented::forward(u_hi),
            None,
            eps,
        )?,
    ];
    let shell = s.add_shell(Shell::new(faces, true));
    Ok(s.add_solid(Solid::new(shell, vec![])))
}
