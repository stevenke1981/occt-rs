//! Exact box/cylinder intersections with two transverse perimeter crossings.
use super::{BooleanOp, blind::linear_edge, unsupported};
use occt_core::{KernelResult, ParamRange, UvRange};
use occt_geom::{Circle3d, Cylinder};
use occt_math::{Ax3, BBox3, Point3};
use occt_topo::{
    BRepStore, Edge, Face, Orientation, Oriented, Shell, Solid, SolidId, Wire, make_planar_face,
};
use std::{f64::consts::TAU, sync::Arc};
mod multicommon;

struct Section {
    points: Vec<Point3>,
    split: usize,
    span: ParamRange,
    split_arc: bool,
    fuse: bool,
}

fn sections(bb: BBox3, center: Point3, r: f64, eps: f64) -> KernelResult<Vec<Section>> {
    let a = bb.min;
    let b = bb.max;
    let corners = [
        a,
        Point3::new(b.x, a.y, a.z),
        Point3::new(b.x, b.y, a.z),
        Point3::new(a.x, b.y, a.z),
    ];
    let mut points = Vec::new();
    for i in 0..4 {
        let p = corners[i];
        let v = corners[(i + 1) % 4] - p;
        let len = v.norm();
        if len <= eps {
            return Err(unsupported("short box edge"));
        }
        let d = v / len;
        let c = Point3::new(center.x, center.y, p.z);
        let t = (c - p).dot(d);
        let dist = (c - p).cross(d).norm();
        points.push(p);
        if dist > r + eps {
            continue;
        }
        if (dist - r).abs() <= eps {
            if t > eps && t < len - eps {
                return Err(unsupported("tangent cylinder at box wall"));
            }
            continue;
        }
        let half = ((r - dist) * (r + dist)).sqrt();
        for q in [t - half, t + half] {
            if q > eps && q < len - eps {
                points.push(p + d * q);
            }
        }
    }
    let inside = |p: Point3| (p.x - center.x).hypot(p.y - center.y) < r;
    let flags: Vec<bool> = (0..points.len())
        .map(|i| {
            let p = points[i];
            let q = points[(i + 1) % points.len()];
            inside(Point3::new((p.x + q.x) * 0.5, (p.y + q.y) * 0.5, p.z))
        })
        .collect();
    if points.iter().enumerate().any(|(i, p)| {
        ((p.x - center.x).hypot(p.y - center.y) - r).abs() <= eps
            && flags[(i + points.len() - 1) % points.len()] == flags[i]
    }) {
        return Err(unsupported("tangent cylinder at box vertex"));
    }
    let exits: Vec<usize> = (0..points.len())
        .filter(|&i| flags[(i + points.len() - 1) % points.len()] && !flags[i])
        .collect();
    let entries: Vec<usize> = (0..points.len())
        .filter(|&i| !flags[(i + points.len() - 1) % points.len()] && flags[i])
        .collect();
    if exits.is_empty() || exits.len() != entries.len() {
        return Err(unsupported("expected transverse cylinder crossings"));
    }
    let mut result = Vec::new();
    for exit in exits {
        let mut chain = points.clone();
        chain.rotate_left(exit);
        let split = entries
            .iter()
            .map(|entry| (entry + points.len() - exit) % points.len())
            .min()
            .ok_or_else(|| unsupported("missing entry crossing"))?;
        let angle = |p: Point3| (p.y - center.y).atan2(p.x - center.x);
        let start = angle(chain[0]);
        let end = start + (angle(chain[split]) - start).rem_euclid(TAU);
        let mid = (start + end) * 0.5;
        let x = center.x + r * mid.cos();
        let y = center.y + r * mid.sin();
        if x < a.x - eps || x > b.x + eps || y < a.y - eps || y > b.y + eps {
            return Err(unsupported("invalid cylinder arc"));
        }
        result.push(Section {
            points: chain,
            split,
            span: ParamRange::try_new(start, end)?,
            split_arc: false,
            fuse: false,
        });
    }
    Ok(result)
}

struct Rim {
    vertices: Vec<occt_topo::VertexId>,
    edges: Vec<Oriented<Edge>>,
}

fn rim(
    s: &mut BRepStore,
    sec: &Section,
    frame: Ax3,
    r: f64,
    z: f64,
    eps: f64,
) -> KernelResult<Rim> {
    let n = sec.points.len();
    let mut vertices: Vec<_> = sec
        .points
        .iter()
        .map(|p| s.add_vertex(Point3::new(p.x, p.y, z), eps))
        .collect();
    let mut edges = Vec::new();
    for i in 0..n {
        edges.push(Oriented::forward(linear_edge(
            s,
            vertices[i],
            vertices[(i + 1) % n],
            eps,
        )?));
    }
    let axis = Ax3 {
        origin: Point3::new(frame.origin.x, frame.origin.y, z),
        ..frame
    };
    let mid = (sec.span.start + sec.span.end) * 0.5;
    if sec.split_arc {
        vertices.push(s.add_vertex(
            Point3::new(
                axis.origin.x + r * mid.cos(),
                axis.origin.y + r * mid.sin(),
                z,
            ),
            eps,
        ));
    }
    let pieces = if sec.split_arc {
        vec![
            (0, n, ParamRange::try_new(sec.span.start, mid)?),
            (n, sec.split, ParamRange::try_new(mid, sec.span.end)?),
        ]
    } else {
        vec![(0, sec.split, sec.span)]
    };
    for (start, end, span) in pieces {
        let arc = s.add_edge(Edge {
            start: vertices[start],
            end: vertices[end],
            curve: Some(Arc::new(Circle3d::new(axis, r, span)?)),
            range: span,
            tolerance: eps,
            is_degenerated: false,
        });
        edges.push(Oriented::forward(arc));
    }
    if sec.fuse {
        let end = sec.span.start + TAU;
        let middle = (sec.span.end + end) * 0.5;
        vertices.push(s.add_vertex(
            Point3::new(
                axis.origin.x + r * middle.cos(),
                axis.origin.y + r * middle.sin(),
                z,
            ),
            eps,
        ));
        for (start, finish, span) in [
            (sec.split, n + 1, ParamRange::try_new(sec.span.end, middle)?),
            (n + 1, 0, ParamRange::try_new(middle, end)?),
        ] {
            let arc = s.add_edge(Edge {
                start: vertices[start],
                end: vertices[finish],
                curve: Some(Arc::new(Circle3d::new(axis, r, span)?)),
                range: span,
                tolerance: eps,
                is_degenerated: false,
            });
            edges.push(Oriented::forward(arc));
        }
    }
    Ok(Rim { vertices, edges })
}

fn loop_edges(rim: &Rim, sec: &Section, region: usize) -> Vec<Oriented<Edge>> {
    let n = sec.points.len();
    let split = sec.split;
    let end_inner = n + if sec.split_arc { 2 } else { 1 };
    if region == 2 {
        let mut out = rim.edges[split..n]
            .iter()
            .rev()
            .map(|e| e.flipped())
            .collect::<Vec<_>>();
        out.extend_from_slice(&rim.edges[end_inner..]);
        out
    } else if region == 1 {
        let mut out = rim.edges[split..n].to_vec();
        out.extend_from_slice(&rim.edges[n..end_inner]);
        out
    } else {
        let mut out = rim.edges[..split].to_vec();
        out.extend(rim.edges[n..end_inner].iter().rev().map(|e| e.flipped()));
        out
    }
}

pub(super) fn apply(
    s: &mut BRepStore,
    bb: BBox3,
    frame: Ax3,
    r: f64,
    height: f64,
    op: BooleanOp,
    eps: f64,
) -> KernelResult<Vec<SolidId>> {
    let sections = sections(bb, frame.origin, r, eps)?;
    if sections.len() > 1 && op == BooleanOp::Common {
        let lo = bb.min.z.max(frame.origin.z);
        let hi = bb.max.z.min(frame.origin.z + height);
        return Ok(vec![multicommon::common(
            s, &sections, frame, r, lo, hi, eps,
        )?]);
    }
    if sections.len() > 1
        && (op != BooleanOp::Cut
            || frame.origin.z > bb.min.z + eps
            || frame.origin.z + height < bb.max.z - eps)
    {
        return Err(unsupported("multiple cylinder arcs require a through cut"));
    }
    let mut result = Vec::with_capacity(sections.len());
    for sec in sections {
        result.push(build_section(s, bb, frame, r, height, op, eps, sec)?);
    }
    Ok(result)
}

#[allow(clippy::too_many_arguments)]
fn build_section(
    s: &mut BRepStore,
    bb: BBox3,
    frame: Ax3,
    r: f64,
    height: f64,
    op: BooleanOp,
    eps: f64,
    mut sec: Section,
) -> KernelResult<SolidId> {
    let lo = bb.min.z.max(frame.origin.z);
    let hi = bb.max.z.min(frame.origin.z + height);
    sec.fuse = op == BooleanOp::Fuse;
    sec.split_arc = sec.fuse
        || (sec.split + 1 == sec.points.len()
            && (op == BooleanOp::Common || lo > bb.min.z + eps || hi < bb.max.z - eps));
    let mut levels = match op {
        BooleanOp::Common => vec![lo, hi],
        BooleanOp::Cut => vec![bb.min.z, lo, hi, bb.max.z],
        BooleanOp::Fuse => vec![bb.min.z, bb.max.z, frame.origin.z, frame.origin.z + height],
    };
    levels.sort_by(f64::total_cmp);
    levels.dedup_by(|a, b| (*a - *b).abs() <= eps);
    if levels.len() < 2 {
        return Err(unsupported("empty side intersection"));
    }
    let rims = levels
        .iter()
        .map(|&z| rim(s, &sec, frame, r, z, eps))
        .collect::<KernelResult<Vec<_>>>()?;
    let n = sec.points.len();
    // Each slab contains the outer and/or inner portion of the box section.
    let states: Vec<[bool; 3]> = levels
        .windows(2)
        .map(|w| {
            let z = (w[0] + w[1]) * 0.5;
            let active = z > frame.origin.z && z < frame.origin.z + height;
            let in_box = z > bb.min.z && z < bb.max.z;
            match op {
                BooleanOp::Cut => [in_box, in_box && !active, false],
                BooleanOp::Common => [false, in_box && active, false],
                BooleanOp::Fuse => [in_box, in_box || active, active],
            }
        })
        .collect();
    let mut faces = Vec::new();
    for (i, rim) in rims.iter().enumerate() {
        let below = if i == 0 {
            [false, false, false]
        } else {
            states[i - 1]
        };
        let above = if i == states.len() {
            [false, false, false]
        } else {
            states[i]
        };
        for region in 0..3 {
            if below[region] == above[region] {
                continue;
            }
            let mut edges = loop_edges(rim, &sec, region);
            if above[region] {
                edges = edges.into_iter().rev().map(|e| e.flipped()).collect();
            }
            let wire = s.add_wire(Wire::new(edges, true));
            faces.push(Oriented::forward(make_planar_face(s, wire, vec![])?));
        }
    }
    for (i, state) in states.iter().enumerate() {
        let lower = &rims[i];
        let upper = &rims[i + 1];
        let vertical = (0..lower.vertices.len())
            .map(|j| linear_edge(s, lower.vertices[j], upper.vertices[j], eps))
            .collect::<KernelResult<Vec<_>>>()?;
        for j in 0..n {
            let region = usize::from(j >= sec.split);
            let outside = region == 1 && state[2];
            if state[region] == outside {
                continue;
            }
            let k = (j + 1) % n;
            let mut edges = vec![
                lower.edges[j],
                Oriented::forward(vertical[k]),
                upper.edges[j].flipped(),
                Oriented::reversed(vertical[j]),
            ];
            if outside {
                edges = edges.into_iter().rev().map(|e| e.flipped()).collect();
            }
            let wire = s.add_wire(Wire::new(edges, true));
            faces.push(Oriented::forward(make_planar_face(s, wire, vec![])?));
        }
        if state[0] != state[1] {
            let middle = (sec.span.start + sec.span.end) * 0.5;
            let parts = if sec.split_arc {
                vec![
                    (0, n, ParamRange::try_new(sec.span.start, middle)?),
                    (n, sec.split, ParamRange::try_new(middle, sec.span.end)?),
                ]
            } else {
                vec![(0, sec.split, sec.span)]
            };
            for (part, (start, end, span)) in parts.into_iter().enumerate() {
                let wire = s.add_wire(Wire::new(
                    vec![
                        lower.edges[n + part],
                        Oriented::forward(vertical[end]),
                        upper.edges[n + part].flipped(),
                        Oriented::reversed(vertical[start]),
                    ],
                    true,
                ));
                let axis = Ax3 {
                    origin: Point3::new(frame.origin.x, frame.origin.y, levels[i]),
                    ..frame
                };
                let uv = UvRange::new(span, ParamRange::try_new(0., levels[i + 1] - levels[i])?);
                let wall = s.add_face(Face {
                    surface: Arc::new(Cylinder::new(axis, r, uv)?),
                    outer_wire: wire,
                    inner_wires: vec![],
                    orientation: if state[0] {
                        Orientation::Reversed
                    } else {
                        Orientation::Forward
                    },
                    tolerance: eps,
                });
                faces.push(Oriented::forward(wall));
            }
        }
        if state[2] {
            let middle = (sec.span.end + sec.span.start + TAU) * 0.5;
            for (part, (start, end, span)) in [
                (sec.split, n + 1, ParamRange::try_new(sec.span.end, middle)?),
                (n + 1, 0, ParamRange::try_new(middle, sec.span.start + TAU)?),
            ]
            .into_iter()
            .enumerate()
            {
                let wire = s.add_wire(Wire::new(
                    vec![
                        lower.edges[n + 2 + part],
                        Oriented::forward(vertical[end]),
                        upper.edges[n + 2 + part].flipped(),
                        Oriented::reversed(vertical[start]),
                    ],
                    true,
                ));
                let axis = Ax3 {
                    origin: Point3::new(frame.origin.x, frame.origin.y, levels[i]),
                    ..frame
                };
                let uv = UvRange::new(span, ParamRange::try_new(0., levels[i + 1] - levels[i])?);
                let wall = s.add_face(Face {
                    surface: Arc::new(Cylinder::new(axis, r, uv)?),
                    outer_wire: wire,
                    inner_wires: vec![],
                    orientation: Orientation::Forward,
                    tolerance: eps,
                });
                faces.push(Oriented::forward(wall));
            }
        }
    }
    let shell = s.add_shell(Shell::new(faces, true));
    Ok(s.add_solid(Solid::new(shell, vec![])))
}
