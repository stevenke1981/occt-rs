//! Face construction: p-curve sampling, wire ordering, domain and wrapping.

use std::collections::HashMap;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

use occt_core::{KernelResult, SurfaceDescriptor};
use occt_math::Point3;
use occt_topo::{
    BRepStore, Edge, EdgeId, Face, FaceId, Orientation, Oriented, VertexId, Wire, WireId,
};

use super::build::Builder;
use super::convert::{face_surface, place_surface};
use super::geom::{CurveDef, SurfaceDef};
use super::lex::{bad, unsupported};
use super::loc::{Chain, concat};
use super::pcurve_eval::sample;
use super::shapes::{Data, Kind, Orient, PCurveRep, item};

/// One oriented edge of a wire with its trace in the surface's UV plane.
struct Use {
    edge: EdgeId,
    orientation: Orientation,
    start: VertexId,
    end: VertexId,
    uv: Vec<[f64; 2]>,
}

struct FaceRef<'a> {
    surface: usize,
    surface_chain: &'a [(u32, i32)],
    def: &'a SurfaceDef,
    mirrored: bool,
}

pub(super) fn build_face(
    b: &mut Builder<'_>,
    record: usize,
    chain: &Chain,
    orient: Orient,
) -> KernelResult<FaceId> {
    let tables = b.tables;
    let face = &tables.records[record];
    let Data::Face {
        tolerance,
        natural,
        surface,
        loc,
    } = face.data
    else {
        return Err(bad("face record expected"));
    };
    if surface == 0 {
        return Err(unsupported("face without a surface (triangulation only)"));
    }
    let surface_chain = concat(chain, b.locations.entry(loc)?)?;
    let motion = b.locations.motion(&surface_chain);
    let (def, mirrored) = place_surface(&motion, item(&tables.surfaces, surface, "surface")?);
    let target = FaceRef {
        surface,
        surface_chain: &surface_chain,
        def: &def,
        mirrored,
    };

    let mut wires: Vec<Vec<Use>> = Vec::new();
    for wire_ref in &face.subs {
        let wire = &tables.records[wire_ref.shape];
        if wire.kind != Kind::Wire || !wire_ref.orient.is_boundary() {
            continue;
        }
        let wire_chain = concat(chain, b.locations.entry(wire_ref.loc)?)?;
        let mut uses = Vec::new();
        for edge_ref in &wire.subs {
            b.spend(1)?;
            let used = edge_ref.orient.under(wire_ref.orient);
            if !used.is_boundary() {
                continue;
            }
            let edge_chain = concat(&wire_chain, b.locations.entry(edge_ref.loc)?)?;
            uses.push(edge_use(b, &target, edge_ref.shape, &edge_chain, used)?);
        }
        if !uses.is_empty() {
            wires.push(order(uses)?);
        }
    }
    if wires.is_empty() {
        wires.push(natural_wire(b, &def, natural, tolerance)?);
    }

    // The wire spanning the largest UV box bounds the face; the rest are holes.
    let area = |w: &Vec<Use>| {
        let [[u0, v0], [u1, v1]] = bounds(w.iter().flat_map(|u| &u.uv));
        (u1 - u0) * (v1 - v0)
    };
    let mut outer = 0;
    for i in 1..wires.len() {
        if area(&wires[i]) > area(&wires[outer]) {
            outer = i;
        }
    }
    wires.swap(0, outer);
    let uv = bounds(wires.iter().flatten().flat_map(|u| &u.uv));
    let planar = matches!(def, SurfaceDef::Analytic(SurfaceDescriptor::Plane { .. }));
    let rectangular = !planar && wires.len() == 1 && covers_box(&wires[0], uv);
    b.charge(surface_size(&def))?;
    let surface = face_surface(&def, uv, rectangular)?;
    let flattened = flat_boundary(b.store, &wires, &def)?;

    let mut ids = Vec::with_capacity(wires.len());
    for wire in &wires {
        let edges = wire
            .iter()
            .map(|u| Oriented::new(u.edge, u.orientation))
            .collect();
        ids.push(b.store.add_wire(Wire::new(edges, true)));
    }
    let outer_wire: WireId = ids.remove(0);
    let mut orientation = if orient == Orient::Reversed {
        Orientation::Reversed
    } else {
        Orientation::Forward
    };
    if mirrored {
        orientation = orientation.flip();
    }
    let id = b.store.add_face(Face {
        surface,
        outer_wire,
        inner_wires: ids,
        orientation,
        tolerance,
    });
    if flattened || (!planar && !rectangular && !is_flat(&def)) {
        b.unmeshable.push(id);
    }
    Ok(id)
}

fn surface_size(def: &SurfaceDef) -> usize {
    match def {
        SurfaceDef::Spline(s) => s.poles.iter().map(Vec::len).sum(),
        _ => 1,
    }
}

/// A curved free-form face bounded in one plane: the tessellator would
/// triangulate the boundary and lose the bulge.
fn flat_boundary(store: &BRepStore, wires: &[Vec<Use>], def: &SurfaceDef) -> KernelResult<bool> {
    if matches!(def, SurfaceDef::Analytic(_)) || is_flat(def) {
        return Ok(false);
    }
    let mut points = Vec::new();
    for used in wires.iter().flatten() {
        let edge = store.edge(used.edge)?;
        points.push(store.vertex(edge.start)?.point);
        if let Some(curve) = &edge.curve {
            points.extend((1..8).map(|i| curve.point(edge.range.lerp(f64::from(i) / 8.0))));
        }
    }
    Ok(coplanar(&points))
}

/// A free-form surface whose poles all lie in one plane meshes like a plane.
fn is_flat(def: &SurfaceDef) -> bool {
    let SurfaceDef::Spline(s) = def else {
        return false;
    };
    let points: Vec<Point3> = s
        .poles
        .iter()
        .flatten()
        .map(|p| Point3::new(p[0] / p[3], p[1] / p[3], p[2] / p[3]))
        .collect();
    coplanar(&points)
}

fn coplanar(points: &[Point3]) -> bool {
    let Some(&origin) = points.first() else {
        return false;
    };
    let far = points
        .iter()
        .copied()
        .max_by(|a, b| a.distance(origin).total_cmp(&b.distance(origin)))
        .unwrap_or(origin);
    let axis = far - origin;
    let normal = points
        .iter()
        .map(|&p| axis.cross(p - origin))
        .max_by(|a, b| a.norm().total_cmp(&b.norm()))
        .and_then(|n| n.try_normalize());
    normal.is_some_and(|n| {
        points
            .iter()
            .all(|&p| (p - origin).dot(n.as_vec()).abs() <= 1e-7)
    })
}

fn edge_use(
    b: &mut Builder<'_>,
    face: &FaceRef<'_>,
    record: usize,
    chain: &Chain,
    used: Orient,
) -> KernelResult<Use> {
    let tables = b.tables;
    let Data::Edge {
        degenerated,
        ref pcurves,
        ..
    } = tables.records[record].data
    else {
        return Err(bad("edge record expected"));
    };
    let rep = find_pcurve(b, face, pcurves, chain)?;
    let mut forward = used == Orient::Forward;
    let mut uv = match rep {
        Some(rep) => {
            b.charge(pcurve_size(b, rep))?;
            let index = match rep.closed {
                Some(second) if !forward => second,
                _ => rep.pcurve,
            };
            sample(
                item(&tables.curves2d, index, "p-curve")?,
                rep.first,
                rep.last,
            )?
        }
        None => Vec::new(),
    };
    let edge = b.edge(record, chain, uv.as_slice())?;
    let data: &Edge = b.store.edge(edge)?;
    let (curve, range) = (data.curve.clone(), data.range);
    let (start, end) = (data.start, data.end);
    if uv.is_empty() {
        // Planes may omit p-curves: project the spatial curve.
        let SurfaceDef::Analytic(SurfaceDescriptor::Plane { frame }) = face.def else {
            return Err(unsupported("curved face edge without a p-curve"));
        };
        let project = |p: Point3| {
            let (u, v, _) = frame.to_local_coords(p);
            [u, v]
        };
        uv = match curve {
            Some(c) => (0..=32)
                .map(|i| project(c.point(range.lerp(f64::from(i) / 32.0))))
                .collect(),
            None => vec![project(b.store.vertex(start)?.point); 2],
        };
    }
    if !forward {
        uv.reverse();
    }
    if face.mirrored {
        uv.iter_mut().for_each(|p| p[0] = -p[0]);
        uv.reverse();
        forward = !forward;
    }
    // A degenerate edge runs along increasing U (or V) when used forward.
    if degenerated {
        forward = increasing(&uv).unwrap_or(forward);
    }
    let orientation = if forward {
        Orientation::Forward
    } else {
        Orientation::Reversed
    };
    let (start, end) = if forward { (start, end) } else { (end, start) };
    Ok(Use {
        edge,
        orientation,
        start,
        end,
        uv,
    })
}

/// Whether a UV segment increases along its dominant coordinate.
fn increasing(uv: &[[f64; 2]]) -> Option<bool> {
    let (a, z) = (uv.first()?, uv.last()?);
    let dim = usize::from((z[0] - a[0]).abs() < (z[1] - a[1]).abs());
    Some(z[dim] >= a[dim])
}

fn pcurve_size(b: &Builder<'_>, rep: &PCurveRep) -> usize {
    match item(&b.tables.curves2d, rep.pcurve, "p-curve") {
        Ok(CurveDef::Spline(s)) => s.poles.len(),
        _ => 1,
    }
}

fn find_pcurve<'t>(
    b: &Builder<'_>,
    face: &FaceRef<'_>,
    pcurves: &'t [PCurveRep],
    chain: &Chain,
) -> KernelResult<Option<&'t PCurveRep>> {
    for rep in pcurves.iter().filter(|r| r.surface == face.surface) {
        if concat(chain, b.locations.entry(rep.loc)?)? == face.surface_chain {
            return Ok(Some(rep));
        }
    }
    // Equal placements may be spelled by different datum chains.
    let want = b.locations.motion(face.surface_chain);
    for rep in pcurves.iter().filter(|r| r.surface == face.surface) {
        let have = b
            .locations
            .motion(&concat(chain, b.locations.entry(rep.loc)?)?);
        let probe = Point3::new(1.0, 2.0, 3.0);
        if have.point(probe).distance(want.point(probe)) < 1e-7 {
            return Ok(Some(rep));
        }
    }
    Ok(None)
}

/// Longest wire accepted, and the most candidates compared at one vertex.
const MAX_WIRE_EDGES: usize = 20_000;
const MAX_CHOICES: usize = 64;

/// Chains the edges of a wire end to start; the file may list them in any order.
fn order(pool: Vec<Use>) -> KernelResult<Vec<Use>> {
    if pool.len() > MAX_WIRE_EDGES {
        return Err(unsupported("wire with more than 20000 edges"));
    }
    let gap = |a: &Use, b: &Use| {
        let (Some(p), Some(q)) = (a.uv.last(), b.uv.first()) else {
            return f64::INFINITY;
        };
        (p[0] - q[0]).abs() + (p[1] - q[1]).abs()
    };
    let total = pool.len();
    let mut rest = pool.into_iter();
    let mut ordered: Vec<Use> = rest.next().into_iter().collect();
    // Unused edges by start vertex, the earliest listed one last.
    let mut pool: HashMap<VertexId, Vec<Use>> = HashMap::new();
    for used in rest.rev() {
        pool.entry(used.start).or_default().push(used);
    }
    while ordered.len() < total {
        let Some(last) = ordered.last() else { break };
        let next = pool.get_mut(&last.end).and_then(|at| {
            let skip = at.len().saturating_sub(MAX_CHOICES);
            let best = (skip..at.len())
                .rev()
                .min_by(|&i, &j| gap(last, &at[i]).total_cmp(&gap(last, &at[j])))?;
            Some(at.remove(best))
        });
        match next {
            Some(used) => ordered.push(used),
            None => splice(&mut ordered, &mut pool)?,
        }
    }
    let closed = ordered
        .first()
        .zip(ordered.last())
        .is_some_and(|(a, b)| a.start == b.end);
    if !closed {
        return Err(unsupported("open wire on a face"));
    }
    Ok(ordered)
}

/// Inserts a loop that the greedy walk skipped at a vertex it passes through.
fn splice(ordered: &mut Vec<Use>, pool: &mut HashMap<VertexId, Vec<Use>>) -> KernelResult<()> {
    let disconnected = || unsupported("disconnected wire on a face");
    let (at, home) = ordered
        .iter()
        .enumerate()
        .find(|(_, u)| pool.get(&u.start).is_some_and(|v| !v.is_empty()))
        .map(|(at, u)| (at, u.start))
        .ok_or_else(disconnected)?;
    let mut cycle = Vec::new();
    let mut vertex = home;
    loop {
        let used = pool
            .get_mut(&vertex)
            .and_then(Vec::pop)
            .ok_or_else(disconnected)?;
        vertex = used.end;
        cycle.push(used);
        if vertex == home {
            break;
        }
    }
    ordered.splice(at..at, cycle);
    Ok(())
}

fn bounds<'a>(points: impl Iterator<Item = &'a [f64; 2]>) -> [[f64; 2]; 2] {
    let mut out = [[f64::INFINITY; 2], [f64::NEG_INFINITY; 2]];
    for p in points {
        for d in 0..2 {
            out[0][d] = out[0][d].min(p[d]);
            out[1][d] = out[1][d].max(p[d]);
        }
    }
    out
}

/// Whether the loop is the boundary of its UV bounding box.
fn covers_box(wire: &[Use], [[u0, v0], [u1, v1]]: [[f64; 2]; 2]) -> bool {
    let (du, dv) = (u1 - u0, v1 - v0);
    if du <= 0.0 || dv <= 0.0 {
        return false;
    }
    let points: Vec<[f64; 2]> = wire.iter().flat_map(|u| u.uv.iter().copied()).collect();
    let on_edge = |p: &[f64; 2]| {
        let eu = (p[0] - u0).abs().min((u1 - p[0]).abs()) / du;
        let ev = (p[1] - v0).abs().min((v1 - p[1]).abs()) / dv;
        eu.min(ev) <= 1e-6
    };
    let mut twice = 0.0;
    for (i, p) in points.iter().enumerate() {
        let q = points[(i + 1) % points.len()];
        twice += (p[0] - u0) * (q[1] - v0) - (q[0] - u0) * (p[1] - v0);
    }
    points.iter().all(on_edge) && (0.5 * twice.abs() / (du * dv) - 1.0).abs() <= 1e-5
}

/// A full sphere or torus written without any wire: build its seams.
fn natural_wire(
    b: &mut Builder<'_>,
    def: &SurfaceDef,
    natural: bool,
    tolerance: f64,
) -> KernelResult<Vec<Use>> {
    use occt_core::{CurveDescriptor, DescriptorCurve, ParamRange};
    use occt_math::Ax3;
    use std::sync::Arc;

    let missing = || unsupported("face without wires on this surface type");
    let SurfaceDef::Analytic(descriptor) = def else {
        return Err(missing());
    };
    if !natural {
        return Err(bad("face without wires is not a natural restriction"));
    }
    let tol = tolerance.max(1e-7);
    let add = |b: &mut Builder<'_>,
               ends: (VertexId, VertexId),
               circle: Option<(Ax3, f64)>,
               range: ParamRange| {
        b.store.add_edge(Edge {
            start: ends.0,
            end: ends.1,
            curve: circle.map(|(frame, radius)| {
                Arc::new(DescriptorCurve::new(
                    CurveDescriptor::Circle { frame, radius },
                    range,
                )) as _
            }),
            range,
            tolerance: tol,
            is_degenerated: circle.is_none(),
        })
    };
    let full = ParamRange::try_new(0.0, TAU)?;
    let edge = |edge, forward: bool, start, end, a: [f64; 2], z: [f64; 2]| Use {
        edge,
        orientation: if forward {
            Orientation::Forward
        } else {
            Orientation::Reversed
        },
        start,
        end,
        uv: vec![a, z],
    };
    match *descriptor {
        SurfaceDescriptor::Sphere { frame, radius } => {
            let meridian = Ax3::try_from_origin_z_x(frame.origin, -frame.y_dir, frame.x_dir)
                .ok_or_else(missing)?;
            let south = b
                .store
                .add_vertex(frame.to_world_point(0.0, 0.0, -radius), tol);
            let north = b
                .store
                .add_vertex(frame.to_world_point(0.0, 0.0, radius), tol);
            let half = ParamRange::try_new(-FRAC_PI_2, FRAC_PI_2)?;
            let seam = add(b, (south, north), Some((meridian, radius)), half);
            let low = add(b, (south, south), None, full);
            let high = add(b, (north, north), None, full);
            let (b0, b1) = (-FRAC_PI_2, FRAC_PI_2);
            Ok(vec![
                edge(low, true, south, south, [0.0, b0], [TAU, b0]),
                edge(seam, true, south, north, [TAU, b0], [TAU, b1]),
                edge(high, false, north, north, [TAU, b1], [0.0, b1]),
                edge(seam, false, north, south, [0.0, b1], [0.0, b0]),
            ])
        }
        SurfaceDescriptor::Torus {
            frame,
            major_radius,
            minor_radius,
        } => {
            let outer = frame.to_world_point(major_radius + minor_radius, 0.0, 0.0);
            let v = b.store.add_vertex(outer, tol);
            let center = frame.to_world_point(major_radius, 0.0, 0.0);
            let tube =
                Ax3::try_from_origin_z_x(center, -frame.y_dir, frame.x_dir).ok_or_else(missing)?;
            let around = add(b, (v, v), Some((frame, major_radius + minor_radius)), full);
            let across = add(b, (v, v), Some((tube, minor_radius)), full);
            let t = 2.0 * PI;
            Ok(vec![
                edge(around, true, v, v, [0.0, 0.0], [t, 0.0]),
                edge(across, true, v, v, [t, 0.0], [t, t]),
                edge(around, false, v, v, [t, t], [0.0, t]),
                edge(across, false, v, v, [0.0, t], [0.0, 0.0]),
            ])
        }
        _ => Err(missing()),
    }
}
