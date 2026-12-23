//! Repairs of sewn faces: loop directions, missing seam edges, overlapping
//! faces, and the measured distance the boundaries moved.

use std::collections::{HashMap, HashSet};
use std::sync::Arc;

use occt_core::{CurveDescriptor, DescriptorCurve, KernelResult, ParamRange, SurfaceDescriptor};
use occt_math::{BBox3, Dir3, Point3};

use crate::curve_match::Segment;
use crate::face_uv::{FaceUv, surface_distance};
use crate::store::BRepStore;
use crate::types::{Edge, EdgeId, Face, FaceId, Oriented, Wire, WireId};

/// Boundary samples per edge used to measure movement.
const PROBES: u32 = 8;

fn wire_ids(face: &Face) -> impl Iterator<Item = WireId> + '_ {
    std::iter::once(face.outer_wire).chain(face.inner_wires.iter().copied())
}

fn segment_of(store: &BRepStore, id: EdgeId) -> KernelResult<Segment> {
    let edge = store.edge(id)?;
    let ends = [
        store.vertex(edge.start)?.point,
        store.vertex(edge.end)?.point,
    ];
    Ok(Segment::new(edge.curve.clone(), edge.range, ends))
}

/// The edges of a face that have a length, each once.
fn face_edges(store: &BRepStore, id: FaceId) -> KernelResult<Vec<EdgeId>> {
    let face = store.face(id)?;
    let mut seen = HashSet::new();
    let mut out = Vec::new();
    for wire in wire_ids(face) {
        for oe in &store.wire(wire)?.edges {
            if !store.edge(oe.id)?.is_degenerated && seen.insert(oe.id) {
                out.push(oe.id);
            }
        }
    }
    Ok(out)
}

fn has_seam(wire: &Wire) -> bool {
    let mut seen = HashSet::new();
    wire.edges.iter().any(|oe| !seen.insert(oe.id))
}

fn band_surface(face: &Face) -> bool {
    matches!(
        face.surface.descriptor(),
        Some(SurfaceDescriptor::Cylinder { .. } | SurfaceDescriptor::Cone { .. })
    )
}

fn reversed_wire(wire: &Wire) -> Wire {
    Wire::new(
        wire.edges.iter().rev().map(|oe| oe.flipped()).collect(),
        wire.is_closed,
    )
}

/// Makes outer loops counter-clockwise about the surface normal and holes
/// clockwise, where that is unambiguous: flat or aperiodic surfaces, loops
/// closed through a seam, and the two rings of a cylinder or cone band.
/// Returns the face to use and the number of wires turned around.
pub(crate) fn orient_loops(
    store: &mut BRepStore,
    id: FaceId,
    tol: f64,
) -> KernelResult<(FaceId, usize)> {
    let face = store.face(id)?.clone();
    let shapes = match FaceUv::new(store, &face, tol)? {
        Some(uv) => uv.loop_shapes(),
        None => return Ok((id, 0)),
    };
    let mut wires: Vec<WireId> = wire_ids(&face).collect();
    let domain = face.surface.domain();
    let tiny = 1e-9 * (domain.u.length() * domain.v.length()).min(1.0);
    let mut turn = vec![false; wires.len()];
    let mut outer = 0;
    let rings: Vec<usize> = (0..shapes.len())
        .filter(|&i| shapes[i].winding != 0)
        .collect();
    if rings.is_empty() {
        let periodic = face.surface.is_u_periodic() || face.surface.is_v_periodic();
        for i in 1..shapes.len() {
            if shapes[i].area.abs() > shapes[outer].area.abs() {
                outer = i;
            }
        }
        if periodic && !has_seam(store.wire(wires[outer])?) {
            return Ok((id, 0));
        }
        for (i, shape) in shapes.iter().enumerate() {
            let wanted = if i == outer { 1.0 } else { -1.0 };
            turn[i] = shape.area.abs() > tiny && shape.area * wanted < 0.0;
        }
    } else if band_surface(&face)
        && rings.len() == 2
        && rings.iter().all(|&i| shapes[i].winding.abs() == 1)
    {
        let (mut low, mut high) = (rings[0], rings[1]);
        if shapes[low].level > shapes[high].level {
            std::mem::swap(&mut low, &mut high);
        }
        turn[low] = shapes[low].winding != 1;
        turn[high] = shapes[high].winding != -1;
        for (i, shape) in shapes.iter().enumerate() {
            if shape.winding == 0 {
                turn[i] = shape.area > tiny;
            }
        }
    }
    let turned = turn.iter().filter(|&&t| t).count();
    if turned == 0 && outer == 0 {
        return Ok((id, 0));
    }
    for (wire, turn) in wires.iter_mut().zip(turn) {
        if turn {
            let reversed = reversed_wire(store.wire(*wire)?);
            *wire = store.add_wire(reversed);
        }
    }
    let outer_wire = wires.remove(outer);
    let face = store.add_face(Face {
        outer_wire,
        inner_wires: wires,
        ..face
    });
    Ok((face, turned))
}

/// The fraction of an edge closest to the line `origin + t * along`, and that
/// distance.
fn nearest_to_line(segment: &Segment, origin: Point3, along: Dir3) -> (f64, f64) {
    let distance = |s: f64| {
        let d = segment.point(s) - origin;
        let t = d.dot(along.as_vec());
        // Only the half line on the side of the other ring.
        (d - along.as_vec() * t.max(0.0)).norm()
    };
    let mut best = (0.0, distance(0.0));
    for i in 1..=64 {
        let s = f64::from(i) / 64.0;
        let d = distance(s);
        if d < best.1 {
            best = (s, d);
        }
    }
    let mut step = 1.0 / 64.0;
    while step > 1e-15 {
        let found = [best.0 - step, best.0 + step]
            .into_iter()
            .map(|s| s.clamp(0.0, 1.0))
            .map(|s| (s, distance(s)))
            .find(|found| found.1 < best.1);
        match found {
            Some(better) => best = better,
            None => step *= 0.5,
        }
    }
    best
}

/// Cuts edge `id` at `fraction` and rewrites the wires of all `faces`.
/// Returns the new vertex.
fn split_edge(
    store: &mut BRepStore,
    faces: &mut [FaceId],
    id: EdgeId,
    fraction: f64,
) -> KernelResult<crate::types::VertexId> {
    let edge = store.edge(id)?.clone();
    let point = segment_of(store, id)?.point(fraction);
    let middle = store.add_vertex(point, edge.tolerance);
    let at = edge.range.lerp(fraction);
    let first = store.add_edge(Edge {
        end: middle,
        range: ParamRange {
            start: edge.range.start,
            end: at,
        },
        ..edge.clone()
    });
    let second = store.add_edge(Edge {
        start: middle,
        range: ParamRange {
            start: at,
            end: edge.range.end,
        },
        ..edge
    });
    for slot in faces.iter_mut() {
        let face = store.face(*slot)?.clone();
        let mut wires: Vec<WireId> = wire_ids(&face).collect();
        let mut changed = false;
        for wire in &mut wires {
            let old = store.wire(*wire)?.clone();
            if old.edges.iter().all(|oe| oe.id != id) {
                continue;
            }
            let mut edges = Vec::with_capacity(old.edges.len() + 1);
            for oe in old.edges {
                if oe.id != id {
                    edges.push(oe);
                } else if oe.orientation.is_reversed() {
                    edges.push(Oriented::reversed(second));
                    edges.push(Oriented::reversed(first));
                } else {
                    edges.push(Oriented::forward(first));
                    edges.push(Oriented::forward(second));
                }
            }
            *wire = store.add_wire(Wire::new(edges, old.is_closed));
            changed = true;
        }
        if changed {
            let outer_wire = wires.remove(0);
            *slot = store.add_face(Face {
                outer_wire,
                inner_wires: wires,
                ..face
            });
        }
    }
    Ok(middle)
}

/// Joins the two rings of every cylinder or cone band by a seam edge, cutting
/// the far ring where the ruling from the near one meets it. Expects loops
/// oriented by [`orient_loops`]. Returns the added edges.
pub(crate) fn add_seams(
    store: &mut BRepStore,
    faces: &mut [FaceId],
    tol: f64,
) -> KernelResult<Vec<EdgeId>> {
    let mut added = Vec::new();
    for index in 0..faces.len() {
        let face = store.face(faces[index])?.clone();
        if !band_surface(&face) || face.inner_wires.is_empty() {
            continue;
        }
        let shapes = match FaceUv::new(store, &face, tol)? {
            Some(uv) => uv.loop_shapes(),
            None => continue,
        };
        let rings: Vec<usize> = (0..shapes.len())
            .filter(|&i| shapes[i].winding != 0)
            .collect();
        if rings.len() != 2 {
            continue;
        }
        let (low, high) = match (shapes[rings[0]].winding, shapes[rings[1]].winding) {
            (1, -1) => (rings[0], rings[1]),
            (-1, 1) => (rings[1], rings[0]),
            _ => continue,
        };
        let wires: Vec<WireId> = wire_ids(&face).collect();
        let Some(&first) = store.wire(wires[low])?.edges.first() else {
            continue;
        };
        let start = store.edge(first.id)?.oriented_start(first.orientation);
        let origin = store.vertex(start)?.point;
        let mut hint = None;
        surface_distance(face.surface.as_ref(), origin, &mut hint, tol);
        let Some((u, v)) = hint else {
            continue;
        };
        let ruling = face.surface.d1(u, v).1;
        // Towards the other ring.
        let ruling = if shapes[high].level < v {
            -ruling
        } else {
            ruling
        };
        let Some(along) = Dir3::try_from_vec(ruling) else {
            continue;
        };
        let mut nearest: Option<(EdgeId, f64, f64)> = None;
        for oe in &store.wire(wires[high])?.edges {
            let (s, d) = nearest_to_line(&segment_of(store, oe.id)?, origin, along);
            if nearest.is_none_or(|n| d < n.2) {
                nearest = Some((oe.id, s, d));
            }
        }
        let Some((edge, fraction, miss)) = nearest.filter(|n| n.2 <= tol) else {
            continue;
        };
        let segment = segment_of(store, edge)?;
        let target = segment.point(fraction);
        let far = if target.distance(segment.point(0.0)) <= tol {
            store.edge(edge)?.start
        } else if target.distance(segment.point(1.0)) <= tol {
            store.edge(edge)?.end
        } else {
            split_edge(store, faces, edge, fraction)?
        };
        let end = store.vertex(far)?.point;
        let Some(dir) = Dir3::try_from_vec(end - origin) else {
            continue;
        };
        let range = ParamRange::try_new(0.0, origin.distance(end))?;
        let line = CurveDescriptor::Line { origin, dir };
        let seam = store.add_edge(Edge {
            start,
            end: far,
            curve: Some(Arc::new(DescriptorCurve::new(line, range))),
            range,
            tolerance: miss.max(1e-7),
            is_degenerated: false,
        });
        // The split may have replaced this face and its wires.
        let face = store.face(faces[index])?.clone();
        let wires: Vec<WireId> = wire_ids(&face).collect();
        let mut edges = store.wire(wires[low])?.edges.clone();
        edges.push(Oriented::forward(seam));
        let mut other = store.wire(wires[high])?.edges.clone();
        let Some(turn) = other.iter().position(|oe| {
            store
                .edge(oe.id)
                .is_ok_and(|e| e.oriented_start(oe.orientation) == far)
        }) else {
            continue;
        };
        other.rotate_left(turn);
        edges.append(&mut other);
        edges.push(Oriented::reversed(seam));
        let outer_wire = store.add_wire(Wire::new(edges, true));
        let inner_wires = wires
            .iter()
            .enumerate()
            .filter(|&(i, _)| i != low && i != high)
            .map(|(_, &w)| w)
            .collect();
        faces[index] = store.add_face(Face {
            outer_wire,
            inner_wires,
            ..face
        });
        added.push(seam);
    }
    Ok(added)
}

/// Edges with their boxes, for nearest-distance queries.
pub(crate) struct Outline {
    edges: Vec<(EdgeId, BBox3, Segment)>,
}

impl Outline {
    pub(crate) fn new(
        store: &BRepStore,
        faces: &[FaceId],
        skip: &HashSet<EdgeId>,
    ) -> KernelResult<Self> {
        let mut seen = HashSet::new();
        let mut edges = Vec::new();
        for &face in faces {
            for id in face_edges(store, face)? {
                if !skip.contains(&id) && seen.insert(id) {
                    let segment = segment_of(store, id)?;
                    edges.push((id, segment.bounds(0.0), segment));
                }
            }
        }
        Ok(Self { edges })
    }

    fn distance(&self, p: Point3, enough: f64) -> f64 {
        let mut best = f64::INFINITY;
        for (_, bbox, segment) in &self.edges {
            let outside = |x: f64, low: f64, high: f64| (low - x).max(x - high).max(0.0);
            let gap = outside(p.x, bbox.min.x, bbox.max.x)
                .max(outside(p.y, bbox.min.y, bbox.max.y))
                .max(outside(p.z, bbox.min.z, bbox.max.z));
            if gap < best {
                best = best.min(segment.project(p).1);
                if best <= enough {
                    break;
                }
            }
        }
        best
    }

    /// Largest distance from a point of these edges to `other`. Edges both
    /// outlines hold on the same curve are not sampled.
    pub(crate) fn farthest_from(&self, store: &BRepStore, other: &Self) -> KernelResult<f64> {
        let mut same = HashMap::new();
        for (id, _, _) in &other.edges {
            let edge = store.edge(*id)?;
            if let Some(curve) = &edge.curve {
                same.insert(
                    (Arc::as_ptr(curve).cast::<()>(), edge.range.start.to_bits()),
                    edge.range.end.to_bits(),
                );
            }
        }
        let mut largest: f64 = 0.0;
        for (id, _, segment) in &self.edges {
            let edge = store.edge(*id)?;
            let kept = edge.curve.as_ref().is_some_and(|curve| {
                same.get(&(Arc::as_ptr(curve).cast::<()>(), edge.range.start.to_bits()))
                    == Some(&edge.range.end.to_bits())
            });
            if kept {
                continue;
            }
            for i in 0..=PROBES {
                let p = segment.point(f64::from(i) / f64::from(PROBES));
                largest = largest.max(other.distance(p, largest));
            }
        }
        Ok(largest)
    }
}

/// Largest distance of the face boundaries from their surfaces.
pub(crate) fn surface_gap(store: &BRepStore, faces: &[FaceId], tol: f64) -> KernelResult<f64> {
    let mut largest: f64 = 0.0;
    for &id in faces {
        let surface = Arc::clone(&store.face(id)?.surface);
        for edge in face_edges(store, id)? {
            let segment = segment_of(store, edge)?;
            let mut hint = None;
            for i in 0..=PROBES {
                let p = segment.point(f64::from(i) / f64::from(PROBES));
                largest = largest.max(surface_distance(surface.as_ref(), p, &mut hint, tol));
            }
        }
    }
    Ok(largest)
}

/// Pairs of faces that share a piece of area.
pub(crate) fn overlaps(
    store: &BRepStore,
    faces: &[FaceId],
    tol: f64,
) -> KernelResult<Vec<(FaceId, FaceId)>> {
    struct Region<'a> {
        id: FaceId,
        uv: FaceUv<'a>,
        outline: Outline,
        bbox: BBox3,
        inside: Vec<Point3>,
    }
    let owned = faces
        .iter()
        .map(|&id| Ok((id, store.face(id)?.clone())))
        .collect::<KernelResult<Vec<_>>>()?;
    let mut regions = Vec::with_capacity(owned.len());
    for (id, face) in &owned {
        let Some(uv) = FaceUv::new(store, face, tol)? else {
            continue;
        };
        let outline = Outline::new(store, &[*id], &HashSet::new())?;
        let inside = uv.interior_points(5);
        let mut boxes = outline.edges.iter().map(|e| e.1);
        let Some(mut bbox) = boxes.next() else {
            continue;
        };
        for other in boxes {
            bbox.expand_point(other.min);
            bbox.expand_point(other.max);
        }
        // A curved face reaches beyond the box of its boundary.
        for &p in &inside {
            bbox.expand_point(p);
        }
        regions.push(Region {
            id: *id,
            uv,
            outline,
            bbox,
            inside,
        });
    }
    let mut order: Vec<usize> = (0..regions.len()).collect();
    order.sort_by(|&a, &b| regions[a].bbox.min.x.total_cmp(&regions[b].bbox.min.x));
    let near = 4.0 * tol;
    let covers = |a: &Region<'_>, b: &Region<'_>| {
        a.inside.iter().any(|&p| {
            b.bbox.contains_point(p, near)
                && a.outline.distance(p, near) > near
                && b.uv.contains_point(p, tol)
                && b.outline.distance(p, near) > near
        })
    };
    let mut out = Vec::new();
    for (k, &i) in order.iter().enumerate() {
        for &j in &order[k + 1..] {
            let (a, b) = (&regions[i], &regions[j]);
            if b.bbox.min.x > a.bbox.max.x + near {
                break;
            }
            if covers(a, b) || covers(b, a) {
                out.push((a.id, b.id));
            }
        }
    }
    Ok(out)
}
