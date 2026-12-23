//! Geometric validity beyond topology: edges and vertices on their surfaces,
//! wires that cross, faces that pierce each other away from shared edges,
//! shell orientation and cavity placement.

use std::collections::{HashMap, HashSet};
use std::sync::Arc;

use occt_core::{KernelResult, ParamRange, Surface, SurfaceDescriptor, UvRange};
use occt_geom::intersect_surfaces_traced;
use occt_math::{Point3, Tolerance, Vec3};
use occt_topo::{BRepStore, EdgeId, FaceId, ShellId, SolidId, VertexId, WireId};

use super::cell::Cell;
use super::classify::inside;
use super::model::{FaceModel, Item, Model, bounds_distance, edge_curve, open_direction};
use super::param::Carrier;
use super::search::{Entity, entity, meetings};
use super::trim::Place;
use super::{CONTACT, Shape};

/// Slack allowed beyond stored tolerances.
const SLACK: f64 = 1e-6;
/// Intersections closer than this to shared geometry belong to it.
const SHARED: f64 = 2e-5;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ProblemKind {
    /// A shell of a solid has an edge not used twice in opposite directions.
    NotClosed,
    /// An edge curve ends away from its vertex.
    EdgeOffVertex,
    /// A vertex lies off a face that uses it.
    VertexOffSurface,
    /// An edge curve leaves its face's surface.
    EdgeOffSurface,
    /// A wire meets itself away from its vertices.
    SelfIntersectingWire,
    /// Two wires of one face meet.
    CrossingWires,
    /// An inner wire lies outside the outer wire.
    HoleOutside,
    /// Two faces meet away from their shared edges and vertices.
    IntersectingFaces,
    /// A face or whole shell points into the material.
    WrongOrientation,
    /// A cavity is not inside the outer shell.
    CavityOutside,
}

#[derive(Debug, Clone)]
pub struct Problem {
    pub kind: ProblemKind,
    pub faces: Vec<FaceId>,
    pub edges: Vec<EdgeId>,
    pub vertices: Vec<VertexId>,
    /// Where it was seen, when it has a place.
    pub point: Option<Point3>,
}

#[derive(Debug, Clone, Default)]
pub struct CheckReport {
    pub problems: Vec<Problem>,
    /// Tests that could not be completed; the shape is not certified there.
    pub unchecked: Vec<String>,
}

impl CheckReport {
    /// Nothing wrong was found and every test ran.
    #[must_use]
    pub fn is_valid(&self) -> bool {
        self.problems.is_empty() && self.unchecked.is_empty()
    }

    fn add(&mut self, kind: ProblemKind, faces: &[FaceId], edges: &[EdgeId], at: Option<Point3>) {
        self.problems.push(Problem {
            kind,
            faces: faces.to_vec(),
            edges: edges.to_vec(),
            vertices: Vec::new(),
            point: at,
        });
    }
}

/// A face with the edges and vertices of its wires.
struct Boundary {
    wires: Vec<WireId>,
    edges: HashMap<EdgeId, usize>,
    vertices: HashSet<VertexId>,
}

fn boundary(store: &BRepStore, face: FaceId) -> KernelResult<Boundary> {
    let face = store.face(face)?;
    let wires: Vec<WireId> = std::iter::once(face.outer_wire)
        .chain(face.inner_wires.iter().copied())
        .collect();
    let mut edges = HashMap::new();
    let mut vertices = HashSet::new();
    for (w, &wire) in wires.iter().enumerate() {
        for oe in &store.wire(wire)?.edges {
            let edge = store.edge(oe.id)?;
            vertices.insert(edge.start);
            vertices.insert(edge.end);
            if !edge.is_degenerated {
                edges.insert(oe.id, w);
            }
        }
    }
    Ok(Boundary {
        wires,
        edges,
        vertices,
    })
}

fn closure(store: &BRepStore, shell: ShellId, out: &mut CheckReport) -> KernelResult<bool> {
    let mut uses: HashMap<EdgeId, (i32, usize, Vec<FaceId>)> = HashMap::new();
    for of in &store.shell(shell)?.faces {
        let face = store.face(of.id)?;
        let sense = of.orientation.compose(face.orientation);
        for &wire in std::iter::once(&face.outer_wire).chain(&face.inner_wires) {
            for oe in &store.wire(wire)?.edges {
                if store.edge(oe.id)?.is_degenerated {
                    continue;
                }
                let entry = uses.entry(oe.id).or_default();
                entry.0 += if sense.compose(oe.orientation).is_forward() {
                    1
                } else {
                    -1
                };
                entry.1 += 1;
                entry.2.push(of.id);
            }
        }
    }
    let mut closed = true;
    for (edge, (balance, count, faces)) in uses {
        if balance != 0 || count != 2 {
            closed = false;
            out.add(ProblemKind::NotClosed, &faces, &[edge], None);
        }
    }
    Ok(closed)
}

/// Edge ends on vertices, edges and vertices on surfaces.
fn placement(store: &BRepStore, model: &Model, out: &mut CheckReport) -> KernelResult<()> {
    for e in &model.edges {
        for (t, id) in [(e.range[0], e.ends[0]), (e.range[1], e.ends[1])] {
            let vertex = store.vertex(id)?;
            let allowed = vertex.tolerance.max(e.tolerance).max(CONTACT) + SLACK;
            let p = e.curve.point(t);
            if p.distance(vertex.point) > allowed {
                out.problems.push(Problem {
                    kind: ProblemKind::EdgeOffVertex,
                    faces: Vec::new(),
                    edges: vec![e.id],
                    vertices: vec![id],
                    point: Some(vertex.point),
                });
            }
        }
    }
    for face in &model.faces {
        let off = |p: Point3| face.carrier.point(face.carrier.invert(p, None)).distance(p);
        let border = boundary(store, face.id)?;
        for &id in &border.vertices {
            let vertex = store.vertex(id)?;
            let allowed = vertex.tolerance.max(face.tolerance).max(CONTACT) + SLACK;
            if off(vertex.point) > allowed {
                out.problems.push(Problem {
                    kind: ProblemKind::VertexOffSurface,
                    faces: vec![face.id],
                    edges: Vec::new(),
                    vertices: vec![id],
                    point: Some(vertex.point),
                });
            }
        }
        for &id in border.edges.keys() {
            let edge = store.edge(id)?;
            let (curve, range) = edge_curve(store, id)?;
            let allowed = edge.tolerance.max(face.tolerance).max(CONTACT) + SLACK;
            let worst = (0..=12)
                .map(|i| curve.point(range[0] + (range[1] - range[0]) * f64::from(i) / 12.0))
                .find(|&p| off(p) > allowed);
            if let Some(p) = worst {
                out.add(ProblemKind::EdgeOffSurface, &[face.id], &[id], Some(p));
            }
        }
    }
    Ok(())
}

fn edge_index(model: &Model) -> HashMap<EdgeId, usize> {
    model
        .edges
        .iter()
        .enumerate()
        .map(|(i, e)| (e.id, i))
        .collect()
}

/// Radius around a shared vertex in which two curves may run together.
fn junction(length: f64) -> f64 {
    3.0 * (2.0 * CONTACT * length).sqrt() + SLACK
}

fn length(model: &Model, i: usize) -> f64 {
    let e = &model.edges[i];
    let at = |k: u32| {
        e.curve
            .point(e.range[0] + (e.range[1] - e.range[0]) * f64::from(k) / 16.0)
    };
    (0..16).map(|k| at(k).distance(at(k + 1))).sum()
}

/// A single curve meeting itself.
fn knotted(model: &Model, i: usize) -> Option<Point3> {
    let e = &model.edges[i];
    if matches!(
        e.curve.descriptor(),
        Some(
            occt_core::CurveDescriptor::Line { .. }
                | occt_core::CurveDescriptor::Circle { .. }
                | occt_core::CurveDescriptor::Ellipse { .. }
        )
    ) {
        return None;
    }
    let mut pieces = e.cells.clone();
    while pieces.len() < 16 {
        let next: Vec<Cell> = pieces
            .iter()
            .flat_map(|c| e.geometry.split(c, None).into_iter().flatten())
            .collect();
        if next.len() <= pieces.len() {
            break;
        }
        pieces = next;
    }
    let whole = length(model, i);
    let ends = [e.curve.point(e.range[0]), e.curve.point(e.range[1])];
    let closed = ends[0].distance(ends[1]) <= SLACK;
    for x in 0..pieces.len() {
        for y in x + 2..pieces.len() {
            let mut a = entity(model, Item::Edge(i));
            let mut b = entity(model, Item::Edge(i));
            a.cells = vec![pieces[x].clone()];
            b.cells = vec![pieces[y].clone()];
            let (found, _) = meetings(&a, &b, CONTACT, SLACK);
            let real = found.iter().find(|m| {
                (m.a[0] - m.b[0]).abs() > 1e-6 * (e.range[1] - e.range[0])
                    && !(closed && m.point.distance(ends[0]) <= junction(whole))
                    && e.curve.point(0.5 * (m.a[0] + m.b[0])).distance(m.point) > junction(whole)
            });
            if let Some(m) = real {
                return Some(m.point);
            }
        }
    }
    None
}

/// Wires of each face crossing themselves or each other, and misplaced holes.
fn wires(store: &BRepStore, model: &Model, out: &mut CheckReport) -> KernelResult<()> {
    let index = edge_index(model);
    let mut seen = HashSet::new();
    for face in &model.faces {
        let border = boundary(store, face.id)?;
        let mut edges: Vec<(EdgeId, usize)> = border.edges.iter().map(|(&e, &w)| (e, w)).collect();
        edges.sort_by_key(|(e, _)| e.index());
        for (k, &(x, wx)) in edges.iter().enumerate() {
            let Some(&i) = index.get(&x) else {
                continue;
            };
            if seen.insert(x) {
                if let Some(p) = knotted(model, i) {
                    out.add(ProblemKind::SelfIntersectingWire, &[face.id], &[x], Some(p));
                }
            }
            for &(y, wy) in &edges[k + 1..] {
                let Some(&j) = index.get(&y) else {
                    continue;
                };
                let (a, b) = (&model.edges[i], &model.edges[j]);
                if bounds_distance(&a.bounds, &b.bounds) > CONTACT {
                    continue;
                }
                let shared: Vec<Point3> = model
                    .vertices
                    .iter()
                    .filter(|v| {
                        a.ends.contains(&v.id)
                            && b.ends.iter().any(|&w| {
                                w == v.id
                                    || store
                                        .vertex(w)
                                        .is_ok_and(|o| o.point.distance(v.point) <= SLACK)
                            })
                    })
                    .map(|v| v.point)
                    .collect();
                let radius = junction(length(model, i).min(length(model, j)));
                let (found, _) = meetings(
                    &entity(model, Item::Edge(i)),
                    &entity(model, Item::Edge(j)),
                    CONTACT,
                    radius,
                );
                let hit = found
                    .iter()
                    .find(|m| shared.iter().all(|v| v.distance(m.point) > radius));
                if let Some(m) = hit {
                    let kind = if wx == wy {
                        ProblemKind::SelfIntersectingWire
                    } else {
                        ProblemKind::CrossingWires
                    };
                    out.add(kind, &[face.id], &[x, y], Some(m.point));
                }
            }
        }
        holes(face, &border, out);
    }
    Ok(())
}

/// Inner wires of faces on surfaces with an outside must lie in the outer one.
fn holes(face: &FaceModel, border: &Boundary, out: &mut CheckReport) {
    let Some(direction) = open_direction(&face.carrier) else {
        return;
    };
    let winds = |l: usize| {
        face.carrier.period[0].is_some_and(|period| {
            let change: f64 = face
                .trim
                .sides
                .iter()
                .filter(|s| s.loop_index == l)
                .flat_map(|s| s.uv.windows(2).map(|w| w[1][0] - w[0][0]))
                .sum();
            change.abs() > 0.5 * period
        })
    };
    if winds(0) {
        return;
    }
    for l in 1..border.wires.len() {
        let Some(side) = face.trim.sides.iter().find(|s| s.loop_index == l) else {
            continue;
        };
        if winds(l) {
            continue;
        }
        let middle = side.uv[side.uv.len() / 2];
        if !face.trim.parity(&face.carrier, middle, direction, Some(0)) {
            let point = face.carrier.point(middle);
            let edges: Vec<EdgeId> = face
                .trim
                .sides
                .iter()
                .filter(|s| s.loop_index == l)
                .map(|s| s.edge)
                .collect();
            out.add(ProblemKind::HoleOutside, &[face.id], &edges, Some(point));
        }
    }
}

/// The surface of a face restricted to its parameter box, for intersection.
#[derive(Debug)]
struct Patch {
    surface: Arc<dyn Surface>,
    domain: UvRange,
}

impl Patch {
    fn new(face: &FaceModel) -> Self {
        let natural = face.carrier.surface.domain();
        let range = |k: usize, r: ParamRange| {
            let [lo, hi] = face.uv[k];
            // Spline evaluators do not wrap, so a seam-crossing box takes all.
            if face.carrier.is_spline() {
                if lo >= r.start && hi <= r.end {
                    ParamRange { start: lo, end: hi }
                } else {
                    r
                }
            } else {
                ParamRange { start: lo, end: hi }
            }
        };
        Self {
            surface: face.carrier.surface.clone(),
            domain: UvRange::new(range(0, natural.u), range(1, natural.v)),
        }
    }
}

impl Surface for Patch {
    fn domain(&self) -> UvRange {
        self.domain
    }
    fn point(&self, u: f64, v: f64) -> Point3 {
        self.surface.point(u, v)
    }
    fn d1(&self, u: f64, v: f64) -> (Vec3, Vec3) {
        self.surface.d1(u, v)
    }
    fn normal(&self, u: f64, v: f64) -> Option<occt_math::Dir3> {
        self.surface.normal(u, v)
    }
    fn is_u_periodic(&self) -> bool {
        self.surface.is_u_periodic()
    }
    fn is_v_periodic(&self) -> bool {
        self.surface.is_v_periodic()
    }
    fn descriptor(&self) -> Option<SurfaceDescriptor> {
        self.surface.descriptor()
    }
    fn nurbs_surface_data(&self) -> Option<occt_core::NurbsSurfaceData> {
        self.surface.nurbs_surface_data()
    }
}

/// Parameters strictly inside the trim and on the surface, if `p` is there.
fn strictly_inside(face: &FaceModel, p: Point3, tolerance: f64) -> bool {
    let uv = face.carrier.invert(p, None);
    face.carrier.point(uv).distance(p) <= tolerance
        && face.trim.place(&face.carrier, p, uv, SLACK) == Place::In
}

/// Whether the two carriers are one surface near the sample.
fn same_carrier(a: &Carrier, b: &Carrier, samples: &[Point3]) -> bool {
    !samples.is_empty()
        && samples
            .iter()
            .all(|&p| b.point(b.invert(p, None)).distance(p) <= CONTACT)
        && !a.is_spline()
}

struct Pair<'a> {
    model: &'a Model,
    faces: [usize; 2],
    /// Curves and points both faces own.
    shared_edges: Vec<usize>,
    shared_points: Vec<Point3>,
    clearance: f64,
}

impl Pair<'_> {
    fn shared(&self, p: Point3) -> bool {
        self.shared_points
            .iter()
            .any(|v| v.distance(p) <= self.clearance)
            || self.shared_edges.iter().any(|&i| {
                let e = &self.model.edges[i];
                let geometry = super::cell::Geometry::Point(p);
                (0..=4).any(|k| {
                    let seed = e.range[0] + (e.range[1] - e.range[0]) * f64::from(k) / 4.0;
                    super::solve::minimise(
                        (&geometry, &[[0.0; 2]; 2]),
                        (&e.geometry, &e.limits),
                        [0.0; 2],
                        [seed, 0.0],
                    )
                    .distance
                        <= self.clearance
                })
            })
    }

    fn piercing(&self, p: Point3) -> bool {
        let [a, b] = self.faces.map(|f| &self.model.faces[f]);
        strictly_inside(a, p, 10.0 * CONTACT)
            && strictly_inside(b, p, 10.0 * CONTACT)
            && !self.shared(p)
    }

    /// A point of an intersection, if the faces pierce or overlap.
    fn find(&self, unchecked: &mut Vec<String>) -> Option<Point3> {
        let [a, b] = self.faces.map(|f| &self.model.faces[f]);
        let index = edge_index(self.model);
        // Edges of one face reaching the inside of the other.
        let mut contacts: Vec<Point3> = Vec::new();
        for (from, onto) in [(0, 1), (1, 0)] {
            let face = &self.model.faces[self.faces[from]];
            let other = self.faces[onto];
            for side in &face.trim.sides {
                let Some(&i) = index.get(&side.edge) else {
                    continue;
                };
                if self.shared_edges.contains(&i) {
                    continue;
                }
                let edge: Entity<'_> = entity(self.model, Item::Edge(i));
                let target = entity(self.model, Item::Face(other));
                if bounds_distance(&self.model.edges[i].bounds, &self.model.faces[other].bounds)
                    > CONTACT
                {
                    continue;
                }
                let (found, _) = meetings(&edge, &target, CONTACT, 10.0 * self.clearance);
                for m in found {
                    if self.shared(m.point) {
                        continue;
                    }
                    if strictly_inside(&self.model.faces[other], m.point, 10.0 * CONTACT) {
                        return Some(m.point);
                    }
                    contacts.push(m.point);
                }
            }
        }
        // A segment between two boundary contacts crossing both interiors.
        for (i, &p) in contacts.iter().enumerate() {
            for &q in &contacts[i + 1..] {
                let middle = p.midpoint(q);
                let uv = a.carrier.invert(middle, None);
                let mut on = a.carrier.point(uv);
                on = b.carrier.point(b.carrier.invert(on, None));
                if on.distance(middle) <= 0.5 * p.distance(q) && self.piercing(on) {
                    return Some(on);
                }
            }
        }
        let planes = |f: &FaceModel| {
            matches!(
                f.carrier.surface.descriptor(),
                Some(SurfaceDescriptor::Plane { .. })
            )
        };
        // One surface twice: any common interior is an overlap.
        let samples: Vec<Point3> = interior_samples(a);
        let coincident = same_carrier(&a.carrier, &b.carrier, &samples);
        if coincident || (planes(a) && planes(b)) {
            return samples
                .into_iter()
                .chain(interior_samples(b))
                .find(|&p| self.piercing(p));
        }
        // Closed curves inside both faces only show up on the surfaces. Faces
        // joined along an edge are left to the edge tests above, and carriers
        // that cannot cross have no such curve.
        let full = |f: &FaceModel| super::analytic::full(&f.geometry, None);
        let (x, y) = (full(a), full(b));
        if !self.shared_edges.is_empty()
            || super::analytic::lower_bound(x, y) > CONTACT
            || super::analytic::only_touching(x, y)
        {
            return None;
        }
        let (first, second) = (Patch::new(a), Patch::new(b));
        match intersect_surfaces_traced(&first, &second, Tolerance::STANDARD) {
            Ok(traced) => {
                if !traced.complete {
                    unchecked.push(format!("intersection of {:?} and {:?}", a.id, b.id));
                }
                traced
                    .branches
                    .iter()
                    .flat_map(|branch| branch.samples.iter().step_by(branch.samples.len() / 48 + 1))
                    .map(|s| s.point)
                    .find(|&p| self.piercing(p))
            }
            Err(error) => {
                unchecked.push(format!(
                    "intersection of {:?} and {:?}: {error}",
                    a.id, b.id
                ));
                None
            }
        }
    }
}

fn interior_samples(face: &FaceModel) -> Vec<Point3> {
    const N: usize = 5;
    let mut out = Vec::new();
    for i in 0..N {
        for j in 0..N {
            let at = |k: usize, i: usize| {
                face.uv[k][0] + (face.uv[k][1] - face.uv[k][0]) * (i as f64 + 0.487) / N as f64
            };
            let uv = [at(0, i), at(1, j)];
            let p = face.carrier.point(uv);
            if face.place(p, uv) == Place::In {
                out.push(p);
            }
        }
    }
    if out.is_empty() {
        out.extend(face.interior().map(|uv| face.carrier.point(uv)));
    }
    out
}

fn intersections(store: &BRepStore, model: &Model, out: &mut CheckReport) -> KernelResult<()> {
    let index = edge_index(model);
    let borders: Vec<Boundary> = model
        .faces
        .iter()
        .map(|f| boundary(store, f.id))
        .collect::<KernelResult<_>>()?;
    for i in 0..model.faces.len() {
        for j in i + 1..model.faces.len() {
            let (a, b) = (&model.faces[i], &model.faces[j]);
            if bounds_distance(&a.bounds, &b.bounds) > CONTACT {
                continue;
            }
            let shared_edges: Vec<usize> = borders[i]
                .edges
                .keys()
                .filter(|e| borders[j].edges.contains_key(e))
                .filter_map(|e| index.get(e).copied())
                .collect();
            let shared_points: Vec<Point3> = model
                .vertices
                .iter()
                .filter(|v| {
                    borders[i].vertices.contains(&v.id) && borders[j].vertices.contains(&v.id)
                })
                .map(|v| v.point)
                .collect();
            let pair = Pair {
                model,
                faces: [i, j],
                shared_edges,
                shared_points,
                clearance: SHARED.max(a.tolerance.max(b.tolerance) * 10.0),
            };
            if let Some(p) = pair.find(&mut out.unchecked) {
                out.add(ProblemKind::IntersectingFaces, &[a.id, b.id], &[], Some(p));
            }
        }
    }
    Ok(())
}

/// Normals out of the material and cavities inside the outer shell.
fn orientation(store: &BRepStore, solid: SolidId, out: &mut CheckReport) -> KernelResult<()> {
    let solid = store.solid(solid)?;
    let shells: Vec<ShellId> = std::iter::once(solid.outer_shell)
        .chain(solid.inner_shells.iter().copied())
        .collect();
    let mut outer: Option<Model> = None;
    for (k, &shell) in shells.iter().enumerate() {
        let model = Model::build(store, Shape::Shell(shell))?;
        let [lo, hi] = [0, 1].map(|side| {
            let b = model.bounds();
            let pick = |r: (f64, f64)| if side == 0 { r.0 } else { r.1 };
            Point3::new(pick(b[0]), pick(b[1]), pick(b[2]))
        });
        let step = 1e-5 * lo.distance(hi).max(1e-3);
        let cavity = k > 0;
        let mut wrong = Vec::new();
        let mut judged = 0;
        for face in &model.faces {
            let Some(uv) = face.interior() else {
                continue;
            };
            let Some(n) = face.outward_normal(uv) else {
                continue;
            };
            let p = face.carrier.point(uv);
            // Beyond a cavity's face, away from the material, is the cavity.
            let beyond = inside(&model, p + n * step);
            let behind = inside(&model, p + n * -step);
            match (beyond, behind) {
                (Ok(x), Ok(y)) => {
                    judged += 1;
                    if x != cavity && y == cavity {
                        wrong.push(face.id);
                    }
                }
                _ => out.unchecked.push(format!("orientation of {:?}", face.id)),
            }
        }
        if !wrong.is_empty() {
            if wrong.len() == judged {
                out.add(ProblemKind::WrongOrientation, &wrong, &[], None);
            } else {
                for face in wrong {
                    out.add(ProblemKind::WrongOrientation, &[face], &[], None);
                }
            }
        }
        if let Some(outer) = &outer {
            let probe = model.faces.iter().find_map(|f| {
                let uv = f.interior()?;
                Some((f.id, f.carrier.point(uv)))
            });
            if let Some((face, p)) = probe {
                if !inside(outer, p)? {
                    out.add(ProblemKind::CavityOutside, &[face], &[], Some(p));
                }
            }
        } else {
            outer = Some(model);
        }
    }
    Ok(())
}

/// Checks a solid, shell or face. Other shapes have nothing to check.
pub fn check_shape(store: &BRepStore, shape: Shape) -> KernelResult<CheckReport> {
    let mut out = CheckReport::default();
    let shells = match shape {
        Shape::Solid(id) => {
            let solid = store.solid(id)?;
            std::iter::once(solid.outer_shell)
                .chain(solid.inner_shells.iter().copied())
                .collect()
        }
        _ => Vec::new(),
    };
    let mut closed = true;
    for shell in shells {
        closed &= closure(store, shell, &mut out)?;
    }
    let model = Model::build(store, shape)?;
    placement(store, &model, &mut out)?;
    wires(store, &model, &mut out)?;
    intersections(store, &model, &mut out)?;
    if let Shape::Solid(id) = shape {
        if closed {
            orientation(store, id, &mut out)?;
        }
    }
    Ok(out)
}
