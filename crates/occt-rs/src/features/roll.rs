//! Rolling-ball fillets along closed edge loops between any two surfaces
//! (saddle and ellipse edges, free-form faces): a B-spline blend within a
//! stated tolerance.

use std::collections::{HashMap, HashSet};
use std::sync::Arc;

use occt_core::{Curve3d, KernelResult, ParamRange, Surface};
use occt_geom::{BSplineCurve3d, BSplineSurface};
use occt_math::{Point3, Vec3};
use occt_topo::{BRepStore, EdgeId, FaceId, Orientation, Oriented, SolidId, VertexId};

use super::adjacency::{Topology, normal};
use super::carrier::Carrier;
use super::framed::Framed;
use super::junction::Plan;
use super::rebuild::{Builder, TOLERANCE};
use super::spine::{DEGREE, Skin, Spine};
use super::{too_large, unsupported};

/// A closed chain of edges between two faces.
#[derive(Debug)]
struct Loop {
    /// Edges in order, with whether the loop runs along the edge.
    edges: Vec<(EdgeId, bool)>,
    /// The face that traverses the loop in its own direction, then the other.
    faces: [FaceId; 2],
}

/// Point, unit tangent and end vertex of an edge use.
fn sample(store: &BRepStore, edge: EdgeId, t: f64) -> KernelResult<(Point3, Vec3)> {
    let data = store.edge(edge)?;
    let (p, d) = match &data.curve {
        Some(curve) => {
            let t = data.range.lerp(t);
            (curve.point(t), curve.d1(t))
        }
        None => {
            let a = store.vertex(data.start)?.point;
            let b = store.vertex(data.end)?.point;
            (a + (b - a) * t, b - a)
        }
    };
    let d = d
        .try_normalize()
        .ok_or_else(|| unsupported("an edge stops along its length"))?;
    Ok((p, d.as_vec()))
}

/// The two faces of a crease, the one using the edge forward first.
fn crease(store: &BRepStore, topo: &Topology, edge: EdgeId) -> KernelResult<Option<[FaceId; 2]>> {
    let uses = &topo.uses[&edge];
    let (Some(a), Some(b)) = (
        uses.iter().find(|u| u.forward),
        uses.iter().find(|u| !u.forward),
    ) else {
        return Err(unsupported(
            "the faces at an edge are inconsistently oriented",
        ));
    };
    if a.face == b.face {
        return Ok(None);
    }
    let (p, _) = sample(store, edge, 0.5)?;
    let n = normal_of(store, topo, a.face, p)?;
    let m = normal_of(store, topo, b.face, p)?;
    Ok(((n - m).norm() > 1e-6).then_some([a.face, b.face]))
}

fn normal_of(store: &BRepStore, topo: &Topology, face: FaceId, p: Point3) -> KernelResult<Vec3> {
    if store.face(face)?.surface.descriptor().is_some() {
        return normal(store, topo, face, p);
    }
    let carrier = Carrier::new(store, topo, face)?;
    let mut hint = carrier.locate(p);
    Ok(carrier.distance(p, &mut hint)?.1)
}

/// Follows tangent creases from `first` until the chain closes.
fn chain(store: &BRepStore, topo: &Topology, first: EdgeId) -> KernelResult<Loop> {
    let faces = crease(store, topo, first)?
        .ok_or_else(|| unsupported("a selected edge is already smooth"))?;
    let mut edges = vec![(first, true)];
    loop {
        let (edge, along) = edges[edges.len() - 1];
        let data = store.edge(edge)?;
        let at = if along { data.end } else { data.start };
        let (_, d) = sample(store, edge, if along { 1.0 } else { 0.0 })?;
        let leaving = if along { d } else { -d };
        let mut next = None;
        for &(other, end) in &topo.at[&at] {
            let (_, e) = sample(store, other, end as f64)?;
            let onward = if end == 0 { e } else { -e };
            let same_end = other == edge && end == usize::from(along);
            if same_end || onward.dot(leaving) < 1.0 - 1e-6 || crease(store, topo, other)?.is_none()
            {
                continue;
            }
            if next.is_some() {
                return Err(unsupported("a loop of edges branches"));
            }
            next = Some((other, end == 0));
        }
        let Some((other, onward)) = next else {
            return Err(unsupported(
                "a rolling blend needs a closed tangent loop of edges",
            ));
        };
        if other == first && onward {
            break;
        }
        if edges.iter().any(|e| e.0 == other) {
            return Err(unsupported("a loop of edges branches"));
        }
        edges.push((other, onward));
    }
    for &(edge, along) in &edges {
        let found =
            crease(store, topo, edge)?.ok_or_else(|| unsupported("a loop of edges branches"))?;
        let ordered = if along { found } else { [found[1], found[0]] };
        if ordered != faces {
            return Err(unsupported("a loop of edges passing several faces"));
        }
    }
    Ok(Loop { edges, faces })
}

/// Where the contact on `side` crosses the edge `seam`, starting at its `end`:
/// travel along the path and the point.
fn crossing(
    store: &BRepStore,
    spine: &Spine<'_>,
    side: usize,
    seam: EdgeId,
    end: usize,
) -> KernelResult<(f64, Point3)> {
    let data = store.edge(seam)?;
    let vertex = store
        .vertex(if end == 0 { data.start } else { data.end })?
        .point;
    let ends = [
        store.vertex(data.start)?.point,
        store.vertex(data.end)?.point,
    ];
    let at = |t: f64| match &data.curve {
        Some(curve) => (curve.point(t), curve.d1(t)),
        None => (ends[0] + (ends[1] - ends[0]) * t, ends[1] - ends[0]),
    };
    let mut t = match &data.curve {
        Some(_) => [data.range.start, data.range.end][end],
        None => end as f64,
    };
    let mut s = spine.nearest(side, vertex);
    let h = 1e-5 * spine.radius();
    for _ in 0..50 {
        let p = spine.at(s)?.contact[side];
        let slope = (spine.at(s + h)?.contact[side] - spine.at(s - h)?.contact[side]) / (2.0 * h);
        let (q, d) = at(t);
        let r = p - q;
        if r.norm() < 1e-10 {
            let (low, high) = match &data.curve {
                Some(_) => (data.range.start, data.range.end),
                None => (0.0, 1.0),
            };
            if !(low..=high).contains(&t) {
                return Err(too_large(
                    "the blend runs past the end of a neighbouring edge",
                ));
            }
            return Ok((s, p));
        }
        // Least squares step of the two parameters.
        let (a, b, c) = (slope.dot(slope), -slope.dot(d), d.dot(d));
        let det = a * c - b * b;
        if det.abs() < 1e-20 {
            break;
        }
        let (g, k) = (slope.dot(r), -d.dot(r));
        s -= (c * g - b * k) / det;
        t -= (a * k - b * g) / det;
    }
    Err(too_large("the blend misses a neighbouring edge"))
}

/// The contact edges of one loop.
struct Rolled {
    faces: [FaceId; 2],
    /// Loop edges with their direction.
    along: HashMap<EdgeId, bool>,
    /// Contact pieces on each face, in loop order.
    pieces: [Vec<EdgeId>; 2],
    /// Piece that starts where the side edge of an old vertex crosses.
    starts: [HashMap<VertexId, usize>; 2],
}

/// An edge of a rewritten wire: an old use to keep, or a new one.
pub(super) enum Item {
    Keep(Oriented<occt_topo::Edge>),
    New(Oriented<occt_topo::Edge>),
}

impl Rolled {
    /// Replaces the runs of loop edges in one wire of the face on `side`.
    fn rewrite(
        &self,
        store: &BRepStore,
        side: usize,
        wire: &[Oriented<occt_topo::Edge>],
    ) -> KernelResult<Vec<Item>> {
        let count = self.pieces[side].len();
        let piece = |k: usize, forward: bool| {
            let id = self.pieces[side][k % count];
            Item::New(if forward {
                Oriented::forward(id)
            } else {
                Oriented::reversed(id)
            })
        };
        let forward = wire
            .iter()
            .find_map(|oe| {
                let along = *self.along.get(&oe.id)?;
                Some((oe.orientation == Orientation::Forward) == along)
            })
            .unwrap_or(true);
        let Some(first) = wire.iter().position(|oe| !self.along.contains_key(&oe.id)) else {
            return Ok((0..count)
                .map(|k| piece(if forward { k } else { count - 1 - k }, forward))
                .collect());
        };
        let turned: Vec<_> = wire[first..]
            .iter()
            .chain(&wire[..first])
            .copied()
            .collect();
        let mut out = Vec::new();
        let mut i = 0;
        while i < turned.len() {
            if !self.along.contains_key(&turned[i].id) {
                out.push(Item::Keep(turned[i]));
                i += 1;
                continue;
            }
            let run = turned[i..]
                .iter()
                .take_while(|oe| self.along.contains_key(&oe.id))
                .count();
            let vertex = |oe: Oriented<occt_topo::Edge>, end: bool| -> KernelResult<VertexId> {
                let edge = store.edge(oe.id)?;
                Ok(if end {
                    edge.oriented_end(oe.orientation)
                } else {
                    edge.oriented_start(oe.orientation)
                })
            };
            let at = |v: VertexId| {
                self.starts[side]
                    .get(&v)
                    .copied()
                    .ok_or_else(|| unsupported("a face boundary leaves the loop without a seam"))
            };
            let from = at(vertex(turned[i], false)?)?;
            let to = at(vertex(turned[i + run - 1], true)?)?;
            let span = if forward {
                (to + count - from) % count
            } else {
                (from + count - to) % count
            };
            let span = if span == 0 { count } else { span };
            for k in 0..span {
                let index = if forward {
                    from + k
                } else {
                    from + count - 1 - k
                };
                out.push(piece(index, forward));
            }
            i += run;
        }
        Ok(out)
    }
}

/// A side edge of one face ending on the loop, and where the contact on that
/// face crosses it.
struct Crossing {
    travel: f64,
    point: Point3,
    vertex: VertexId,
    edge: EdgeId,
    end: usize,
}

/// Everything about one loop that does not depend on the new topology.
struct Traced {
    path: Loop,
    skin: Skin,
    convex: bool,
    /// Vertex parameters of each contact with their plan points.
    stations: [Vec<(f64, usize)>; 2],
    starts: [HashMap<VertexId, usize>; 2],
    /// Plan points at the seam of the blend.
    seam: [usize; 2],
    centre: Point3,
}

fn trace(
    store: &BRepStore,
    topo: &Topology,
    path: Loop,
    radius: f64,
    plan: &mut Plan,
) -> KernelResult<Traced> {
    let carriers = [
        Carrier::new(store, topo, path.faces[0])?,
        Carrier::new(store, topo, path.faces[1])?,
    ];
    let (first, along) = path.edges[0];
    let (start, d) = sample(store, first, 0.5)?;
    let forward = if along { d } else { -d };
    let n0 = normal_of(store, topo, path.faces[0], start)?;
    let n1 = normal_of(store, topo, path.faces[1], start)?;
    // The second face runs the other way, with its material on its left.
    let into = n1.cross(-forward);
    let convex = into.dot(n0) < 0.0;
    let offset = if convex { -radius } else { radius };
    let mut around = 0.0;
    for &(edge, _) in &path.edges {
        let mut previous = sample(store, edge, 0.0)?.0;
        for k in 1..=256 {
            let next = sample(store, edge, f64::from(k) / 256.0)?.0;
            around += previous.distance(next);
            previous = next;
        }
    }
    let spine = Spine::trace(&carriers, offset, start, forward, around)?;

    // Seams and other edges of one face that end on the loop.
    let loop_edges: HashSet<EdgeId> = path.edges.iter().map(|e| e.0).collect();
    let mut found: [Vec<Crossing>; 2] = [Vec::new(), Vec::new()];
    for &(edge, along) in &path.edges {
        let data = store.edge(edge)?;
        let v = if along { data.start } else { data.end };
        for &(side_edge, end) in &topo.at[&v] {
            if loop_edges.contains(&side_edge) {
                continue;
            }
            let faces = topo.faces(side_edge);
            let side = (0..2)
                .find(|&i| faces == [path.faces[i]; 2])
                .ok_or_else(|| unsupported("a further face meets the blended loop"))?;
            let (travel, point) = crossing(store, &spine, side, side_edge, end)?;
            found[side].push(Crossing {
                travel,
                point,
                vertex: v,
                edge: side_edge,
                end,
            });
        }
    }
    let origin = found[0].first().map_or(0.0, |f| f.travel);
    let skin = Skin::new(&spine, origin)?;
    let at_seam = spine.at(origin)?;
    let seam = [
        plan.point(at_seam.contact[0]),
        plan.point(at_seam.contact[1]),
    ];
    let mut stations = [Vec::new(), Vec::new()];
    let mut starts = [HashMap::new(), HashMap::new()];
    for side in 0..2 {
        let mut list: Vec<(f64, usize)> = vec![(0.0, seam[side])];
        let mut at_vertex = Vec::new();
        for c in &found[side] {
            let u = ((c.travel - origin) / spine.length).rem_euclid(1.0);
            let near = list
                .iter()
                .find(|x| (x.0 - u).abs() < 1e-7 || (x.0 - u).abs() > 1.0 - 1e-7);
            let point = match near {
                Some(x) => x.1,
                None => {
                    let point = plan.point(c.point);
                    list.push((u, point));
                    point
                }
            };
            plan.moved.insert((c.edge, c.end), point);
            at_vertex.push((c.vertex, point));
        }
        list.sort_by(|a, b| a.0.total_cmp(&b.0));
        for (v, point) in at_vertex {
            if let Some(k) = list.iter().position(|x| x.1 == point) {
                starts[side].insert(v, k);
            }
        }
        stations[side] = list;
    }
    Ok(Traced {
        path,
        convex,
        stations,
        starts,
        seam,
        centre: at_seam.centre,
        skin,
    })
}

pub(super) fn fillet(
    store: &mut BRepStore,
    topo: &Topology,
    edges: &[EdgeId],
    radius: f64,
) -> KernelResult<(SolidId, f64)> {
    let mut plan = Plan::default();
    let mut traced = Vec::new();
    let mut taken = HashSet::new();
    for &edge in edges {
        if taken.contains(&edge) {
            continue;
        }
        let path = chain(store, topo, edge)?;
        if path.edges.iter().any(|e| !taken.insert(e.0)) {
            return Err(unsupported("two loops of edges share an edge"));
        }
        traced.push(trace(store, topo, path, radius, &mut plan)?);
    }
    let deviation = traced
        .iter()
        .fold(0.0_f64, |worst, t| worst.max(t.skin.deviation));
    let mut builder = Builder::new(store, &plan);
    let tolerance = deviation.max(TOLERANCE);
    let mut rolled = Vec::new();
    let mut faces = Vec::new();
    for t in &traced {
        let mut pieces = [Vec::new(), Vec::new()];
        for (side, on_side) in pieces.iter_mut().enumerate() {
            let (points, weights) = t.skin.column(2 * side);
            let curve: Arc<dyn Curve3d> = Arc::new(BSplineCurve3d::new(
                DEGREE,
                t.skin.knots.clone(),
                points,
                weights,
            )?);
            let list = &t.stations[side];
            for (k, &(u, point)) in list.iter().enumerate() {
                let (next, end) = list.get(k + 1).copied().unwrap_or((1.0, list[0].1));
                let range = ParamRange::try_new(u, next)?;
                on_side.push(builder.edge(
                    builder.points[point],
                    builder.points[end],
                    Some(curve.clone()),
                    range,
                    tolerance,
                    false,
                ));
            }
        }
        // The exact arc across the blend at parameter zero.
        let columns = [t.skin.column(0), t.skin.column(1), t.skin.column(2)];
        let arc = BSplineCurve3d::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            columns.iter().map(|c| c.0[0]).collect(),
            columns.iter().map(|c| c.1[0]).collect(),
        )?;
        let cross = builder.edge(
            builder.points[t.seam[0]],
            builder.points[t.seam[1]],
            Some(Arc::new(arc)),
            ParamRange::try_new(0.0, 1.0)?,
            tolerance,
            false,
        );
        let count = columns[0].0.len();
        let surface = BSplineSurface::new(
            DEGREE,
            2,
            t.skin.knots.clone(),
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            (0..count)
                .map(|k| columns.iter().map(|c| c.0[k]).collect())
                .collect(),
            (0..count)
                .map(|k| columns.iter().map(|c| c.1[k]).collect())
                .collect(),
        )?;
        let (du, dv) = surface.d1(0.0, 0.5);
        let out = surface.point(0.0, 0.5) - t.centre;
        let natural = du.cross(dv).dot(if t.convex { out } else { -out }) > 0.0;
        let mut uses: Vec<_> = pieces[0].iter().map(|&e| Oriented::forward(e)).collect();
        uses.push(Oriented::forward(cross));
        uses.extend(pieces[1].iter().rev().map(|&e| Oriented::reversed(e)));
        uses.push(Oriented::reversed(cross));
        let face = builder.face_with(Framed::wrap(Arc::new(surface)), uses, natural, tolerance);
        faces.push((t.path.faces[0], face));
        rolled.push(Rolled {
            faces: t.path.faces,
            along: t.path.edges.iter().copied().collect(),
            pieces,
            starts: t.starts.clone(),
        });
    }
    let solid = builder.assemble(topo, &plan, faces, |builder, face, wire| {
        let mut items: Vec<Item> = wire.iter().map(|&oe| Item::Keep(oe)).collect();
        for r in &rolled {
            let Some(side) = r.faces.iter().position(|&f| f == face) else {
                continue;
            };
            if wire.iter().any(|oe| r.along.contains_key(&oe.id)) {
                items = r.rewrite(builder.store, side, wire)?;
            }
        }
        Ok(items)
    })?;
    Ok((solid, deviation))
}
