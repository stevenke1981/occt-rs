//! A shape prepared for exact queries: faces with oriented trims, edges and
//! vertices, each with root cells that contain it.

use std::collections::{HashMap, HashSet};
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use occt_core::{Curve3d, KernelResult, Surface, SurfaceDescriptor};
use occt_geom::{BSplineSurface, Line3d};
use occt_math::{Point3, Vec3};
use occt_topo::{BRepStore, EdgeId, FaceId, Orientation, Oriented, VertexId};

use super::bezier::{curve_pieces, surface_patches};
use super::cell::{Cell, CurveForm, Geometry, spline_curve_cells};
use super::param::{Carrier, curve_form};
use super::solve::Limits;
use super::trim::{Place, Side, Trim};
use super::{Shape, unsupported};

/// Boundary tolerance of the trim tests.
pub(super) const ON_TRIM: f64 = 1e-8;

pub(super) type Bounds = [(f64, f64); 3];

pub(super) fn empty_bounds() -> Bounds {
    [(f64::INFINITY, f64::NEG_INFINITY); 3]
}

pub(super) fn merge(a: &mut Bounds, b: &Bounds) {
    for k in 0..3 {
        a[k] = (a[k].0.min(b[k].0), a[k].1.max(b[k].1));
    }
}

pub(super) fn bounds_distance(a: &Bounds, b: &Bounds) -> f64 {
    (0..3)
        .map(|k| (b[k].0 - a[k].1).max(a[k].0 - b[k].1).max(0.0).powi(2))
        .sum::<f64>()
        .sqrt()
}

#[derive(Debug)]
pub(super) struct FaceModel {
    pub id: FaceId,
    pub carrier: Carrier,
    pub geometry: Geometry,
    pub trim: Trim,
    /// The outward normal of the material equals `du x dv`.
    pub outward: bool,
    pub uv: [[f64; 2]; 2],
    pub limits: Limits,
    pub cells: Vec<Cell>,
    pub bounds: Bounds,
    pub tolerance: f64,
}

#[derive(Debug)]
pub(super) struct EdgeModel {
    pub id: EdgeId,
    pub curve: Arc<dyn Curve3d>,
    pub geometry: Geometry,
    pub range: [f64; 2],
    pub limits: Limits,
    pub cells: Vec<Cell>,
    pub bounds: Bounds,
    pub ends: [VertexId; 2],
    pub tolerance: f64,
}

#[derive(Debug)]
pub(super) struct VertexModel {
    pub id: VertexId,
    pub point: Point3,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Item {
    Vertex(usize),
    Edge(usize),
    Face(usize),
}

#[derive(Debug)]
pub(super) struct Node {
    pub bounds: Bounds,
    /// `Ok` is a leaf item, `Err` two child nodes.
    pub content: Result<Item, [usize; 2]>,
}

#[derive(Debug, Default)]
pub(super) struct Model {
    pub faces: Vec<FaceModel>,
    pub edges: Vec<EdgeModel>,
    pub vertices: Vec<VertexModel>,
    pub nodes: Vec<Node>,
}

impl FaceModel {
    pub fn place(&self, p: Point3, uv: [f64; 2]) -> Place {
        self.trim.place(&self.carrier, p, uv, ON_TRIM)
    }

    /// Whether the rectangle is certainly outside the trim.
    pub fn outside(&self, u: [f64; 2], v: [f64; 2]) -> bool {
        if self.trim.sides.is_empty() || self.trim.crosses(&self.carrier, u, v) {
            return false;
        }
        let uv = [0.5 * (u[0] + u[1]), 0.5 * (v[0] + v[1])];
        self.place(self.carrier.point(uv), uv) == Place::Out
    }

    /// Unit normal pointing out of the material.
    pub fn outward_normal(&self, uv: [f64; 2]) -> Option<Vec3> {
        let (du, dv) = self.carrier.surface.d1(uv[0], uv[1]);
        let mut n = du.cross(dv);
        let length = n.norm();
        if length > 1e-9 * du.norm() * dv.norm() && length > 0.0 {
            n = n / length;
        } else {
            let natural = self.carrier.surface.normal(uv[0], uv[1])?.as_vec();
            n = natural * handedness(self.carrier.surface.as_ref());
        }
        Some(if self.outward { n } else { -n })
    }

    /// A point strictly inside the trim.
    pub fn interior(&self) -> Option<[f64; 2]> {
        for n in [3usize, 7, 17, 41] {
            for i in 0..n {
                for j in 0..n {
                    let uv = [
                        self.uv[0][0]
                            + (self.uv[0][1] - self.uv[0][0]) * (i as f64 + 0.481) / n as f64,
                        self.uv[1][0]
                            + (self.uv[1][1] - self.uv[1][0]) * (j as f64 + 0.517) / n as f64,
                    ];
                    if self.place(self.carrier.point(uv), uv) == Place::In {
                        return Some(uv);
                    }
                }
            }
        }
        None
    }
}

/// Sign of `surface.normal` against `du x dv`, negative for mirrored planes.
fn handedness(surface: &dyn Surface) -> f64 {
    let d = surface.domain();
    let (u, v) = (d.u.lerp(0.37), d.v.lerp(0.53));
    let (du, dv) = surface.d1(u, v);
    match surface.normal(u, v) {
        Some(n) if n.as_vec().dot(du.cross(dv)) < 0.0 => -1.0,
        _ => 1.0,
    }
}

pub(super) fn edge_curve(
    store: &BRepStore,
    id: EdgeId,
) -> KernelResult<(Arc<dyn Curve3d>, [f64; 2])> {
    let edge = store.edge(id)?;
    if let Some(curve) = &edge.curve {
        return Ok((curve.clone(), [edge.range.start, edge.range.end]));
    }
    let line = Line3d::from_points(
        store.vertex(edge.start)?.point,
        store.vertex(edge.end)?.point,
    )?;
    let r = line.domain();
    Ok((Arc::new(line), [r.start, r.end]))
}

/// Surface of a face in a form that can be bounded: analytic or NURBS.
fn carrier_of(face: &occt_topo::Face) -> KernelResult<Carrier> {
    let surface = face.surface.clone();
    if surface.descriptor().is_some() || surface.nurbs_surface_data().is_some() {
        return Ok(Carrier::new(surface));
    }
    if let Some(data) = surface.spline_form() {
        let spline = BSplineSurface::new(
            data.degree_u,
            data.degree_v,
            data.knots_u,
            data.knots_v,
            data.control_grid,
            data.weights,
        )?;
        return Ok(Carrier::new(Arc::new(spline)));
    }
    Err(unsupported(
        "a face surface is neither analytic nor a NURBS surface",
    ))
}

fn face_trim(store: &BRepStore, face: &occt_topo::Face, carrier: &Carrier) -> KernelResult<Trim> {
    let wires: Vec<_> = std::iter::once(face.outer_wire)
        .chain(face.inner_wires.iter().copied())
        .collect();
    let mut uses: HashMap<EdgeId, [usize; 2]> = HashMap::new();
    for &wire in &wires {
        for oe in &store.wire(wire)?.edges {
            uses.entry(oe.id).or_default()[usize::from(oe.orientation.is_reversed())] += 1;
        }
    }
    let mut trim = Trim::default();
    for (loop_index, &wire) in wires.iter().enumerate() {
        let mut near = None;
        for oe in &store.wire(wire)?.edges {
            let edge = store.edge(oe.id)?;
            // Seams run through the face and pole edges are single points.
            if edge.is_degenerated || uses[&oe.id] == [1, 1] {
                continue;
            }
            let (curve, range) = edge_curve(store, oe.id)?;
            let side = Side::new(
                carrier,
                oe.id,
                curve,
                range,
                loop_index,
                oe.orientation == Orientation::Forward,
                near,
            );
            near = side.uv.last().copied();
            trim.sides.push(side);
        }
    }
    Ok(trim)
}

/// The `v` direction leading out of every face of this surface, if one exists.
pub(super) fn open_direction(carrier: &Carrier) -> Option<f64> {
    match carrier.surface.descriptor() {
        Some(SurfaceDescriptor::Plane { .. } | SurfaceDescriptor::Cylinder { .. }) => Some(1.0),
        Some(SurfaceDescriptor::Cone { semi_angle, .. }) => Some(semi_angle.signum()),
        Some(_) => None,
        None => {
            if carrier.period[1].is_some() {
                return None;
            }
            let end = carrier.surface.domain().v.end;
            let top = carrier.poles.contains(&end);
            match (top, carrier.poles.len()) {
                (false, _) => Some(1.0),
                (true, 1) => Some(-1.0),
                _ => None,
            }
        }
    }
}

/// Directs every loop so that its face lies on the left of `du x dv`.
/// Faces of surfaces without an outside follow their neighbours.
fn orient(faces: &mut [FaceModel]) {
    let loops = |f: &FaceModel| {
        let mut out: Vec<usize> = f.trim.sides.iter().map(|s| s.loop_index).collect();
        out.dedup();
        out
    };
    let mut known: Vec<HashSet<usize>> = vec![HashSet::new(); faces.len()];
    let reverse = |face: &mut FaceModel, l: usize| {
        for side in face.trim.sides.iter_mut().filter(|s| s.loop_index == l) {
            side.reverse();
        }
    };
    for (f, face) in faces.iter_mut().enumerate() {
        let Some(direction) = open_direction(&face.carrier) else {
            continue;
        };
        for l in loops(face) {
            if !face.trim.left_is_inside(&face.carrier, l, direction) {
                reverse(face, l);
            }
            known[f].insert(l);
        }
    }
    let mut owners: HashMap<EdgeId, Vec<(usize, usize, bool)>> = HashMap::new();
    for (f, face) in faces.iter().enumerate() {
        for side in &face.trim.sides {
            owners.entry(side.edge).or_default().push((
                f,
                side.loop_index,
                side.forward == face.outward,
            ));
        }
    }
    let mut flipped: HashSet<(usize, usize)> = HashSet::new();
    loop {
        let mut progress = false;
        for f in 0..faces.len() {
            for l in loops(&faces[f]) {
                if known[f].contains(&l) {
                    continue;
                }
                let agrees = faces[f]
                    .trim
                    .sides
                    .iter()
                    .filter(|s| s.loop_index == l)
                    .find_map(|s| {
                        let other = owners[&s.edge]
                            .iter()
                            .find(|&&(g, m, _)| g != f && known[g].contains(&m))?;
                        let theirs = other.2 != flipped.contains(&(other.0, other.1));
                        Some((s.forward == faces[f].outward) != theirs)
                    });
                if let Some(agrees) = agrees {
                    if !agrees {
                        reverse(&mut faces[f], l);
                        flipped.insert((f, l));
                    }
                    known[f].insert(l);
                    progress = true;
                }
            }
        }
        if progress {
            continue;
        }
        // No oriented neighbour: trust the stored direction of one loop.
        let next = (0..faces.len()).find_map(|f| {
            loops(&faces[f])
                .into_iter()
                .find(|l| !known[f].contains(l))
                .map(|l| (f, l))
        });
        let Some((f, l)) = next else {
            break;
        };
        known[f].insert(l);
    }
}

/// Smallest parameter rectangle holding the trimmed region.
fn uv_box(face: &FaceModel) -> KernelResult<[[f64; 2]; 2]> {
    let carrier = &face.carrier;
    let domain = carrier.surface.domain();
    let natural: [[f64; 2]; 2] = match carrier.surface.descriptor() {
        Some(SurfaceDescriptor::Plane { .. }) => [[-1e300, 1e300]; 2],
        Some(SurfaceDescriptor::Cylinder { .. } | SurfaceDescriptor::Cone { .. }) => {
            [[-PI, PI], [-1e300, 1e300]]
        }
        Some(SurfaceDescriptor::Sphere { .. }) => [[-PI, PI], [-FRAC_PI_2, FRAC_PI_2]],
        Some(SurfaceDescriptor::Torus { .. }) => [[-PI, PI]; 2],
        _ => [
            [domain.u.start, domain.u.end],
            [domain.v.start, domain.v.end],
        ],
    };
    let sides = &face.trim.sides;
    if sides.is_empty() {
        if natural.iter().flatten().any(|v| v.abs() > 1e299) {
            return Err(unsupported("an unbounded face has no boundary"));
        }
        return Ok(natural);
    }
    let mut out = [[0.0; 2]; 2];
    for k in 0..2 {
        let values = sides.iter().flat_map(|s| s.uv.iter().map(|p| p[k]));
        match carrier.period[k] {
            None => {
                let (lo, hi) = values.fold((f64::INFINITY, f64::NEG_INFINITY), |m, v| {
                    (m.0.min(v), m.1.max(v))
                });
                let pad = 2e-3 * (hi - lo) + 1e-7;
                out[k] = [(lo - pad).max(natural[k][0]), (hi + pad).min(natural[k][1])];
            }
            Some(period) => {
                let mut loops: HashMap<usize, f64> = HashMap::new();
                for s in sides {
                    let change: f64 = s.uv.windows(2).map(|w| w[1][k] - w[0][k]).sum();
                    *loops.entry(s.loop_index).or_default() += change;
                }
                let winds = loops.values().any(|c| c.abs() > 0.5 * period);
                let start = natural[k][0];
                let mut wrapped: Vec<f64> =
                    values.map(|v| (v - start).rem_euclid(period)).collect();
                wrapped.sort_by(f64::total_cmp);
                let mut gap = (wrapped[0] + period - wrapped[wrapped.len() - 1], wrapped[0]);
                for w in wrapped.windows(2) {
                    if w[1] - w[0] > gap.0 {
                        gap = (w[1] - w[0], w[1]);
                    }
                }
                let width = period - gap.0;
                out[k] = if winds || width > 0.97 * period {
                    natural[k]
                } else {
                    let pad = 2e-3 * width + 1e-7;
                    [start + gap.1 - pad, start + gap.1 + width + pad]
                };
            }
        }
    }
    // Poles and apices inside the face, and regions beyond its boundary box.
    let mid_u = 0.5 * (out[0][0] + out[0][1]);
    for &pole in &carrier.poles {
        let uv = [mid_u, pole];
        let place = face.place(carrier.point(uv), uv);
        if place == Place::In {
            out[0] = natural[0];
        }
        if place != Place::Out {
            out[1] = [out[1][0].min(pole), out[1][1].max(pole)];
        }
    }
    let closed = carrier.period.iter().all(Option::is_some)
        || matches!(
            carrier.surface.descriptor(),
            Some(SurfaceDescriptor::Sphere { .. })
        );
    if closed {
        const N: usize = 13;
        let outside_box = |uv: [f64; 2]| {
            (0..2).any(|k| {
                let mut v = uv[k];
                if let Some(period) = carrier.period[k] {
                    v = out[k][0] + (v - out[k][0]).rem_euclid(period);
                }
                v < out[k][0] || v > out[k][1]
            })
        };
        let beyond = (0..N * N).any(|i| {
            let at = |k: usize, i: usize| {
                natural[k][0] + (natural[k][1] - natural[k][0]) * (i as f64 + 0.47) / N as f64
            };
            let uv = [at(0, i / N), at(1, i % N)];
            outside_box(uv) && face.place(carrier.point(uv), uv) == Place::In
        });
        if beyond {
            return Ok(natural);
        }
    }
    Ok(out)
}

/// Pieces of `[a, b]` no wider than `width`.
fn cuts(a: f64, b: f64, width: f64) -> Vec<[f64; 2]> {
    let n = ((b - a) / width).ceil().clamp(1.0, 16.0) as usize;
    let at = |i: usize| {
        if i == n {
            b
        } else {
            a + (b - a) * i as f64 / n as f64
        }
    };
    (0..n).map(|i| [at(i), at(i + 1)]).collect()
}

/// The range `[a, b]` of a periodic parameter as parts of the spline domain.
fn wrapped(range: [f64; 2], domain: [f64; 2], period: Option<f64>) -> Vec<[f64; 2]> {
    let Some(period) = period else {
        return vec![range];
    };
    if range[1] - range[0] >= period - 1e-9 {
        return vec![domain];
    }
    let start = domain[0] + (range[0] - domain[0]).rem_euclid(period);
    let end = start + (range[1] - range[0]);
    if end <= domain[1] {
        vec![[start, end]]
    } else {
        vec![[start, domain[1]], [domain[0], end - period]]
    }
}

fn face_cells(face: &FaceModel) -> KernelResult<Vec<Cell>> {
    let carrier = &face.carrier;
    let uv = face.uv;
    let mut cells = Vec::new();
    if carrier.is_spline() {
        let data = carrier
            .surface
            .nurbs_surface_data()
            .ok_or_else(|| unsupported("a spline face without spline data"))?;
        let d = carrier.surface.domain();
        let u_parts = wrapped(uv[0], [d.u.start, d.u.end], carrier.period[0]);
        let v_parts = wrapped(uv[1], [d.v.start, d.v.end], carrier.period[1]);
        for patch in surface_patches(&data)? {
            for &u in &u_parts {
                for &v in &v_parts {
                    if let Some(p) = patch.clip(u, v) {
                        cells.push(Cell::Surface {
                            u: p.u,
                            v: p.v,
                            hull: Some(Arc::new(p)),
                        });
                    }
                }
            }
        }
    } else {
        let width = |k: usize| {
            if carrier.period[k].is_some()
                || (k == 1
                    && matches!(
                        carrier.surface.descriptor(),
                        Some(SurfaceDescriptor::Sphere { .. })
                    ))
            {
                FRAC_PI_2
            } else {
                f64::INFINITY
            }
        };
        for u in cuts(uv[0][0], uv[0][1], width(0)) {
            for v in cuts(uv[1][0], uv[1][1], width(1)) {
                cells.push(Cell::Surface { u, v, hull: None });
            }
        }
    }
    cells.retain(|c| match c {
        Cell::Surface { u, v, .. } => !face.outside(*u, *v),
        _ => true,
    });
    Ok(cells)
}

fn bounds_of(geometry: &Geometry, cells: &[Cell]) -> Bounds {
    let mut out = empty_bounds();
    for c in cells {
        merge(&mut out, &geometry.bounds(c));
    }
    out
}

impl Model {
    pub fn build(store: &BRepStore, shape: Shape) -> KernelResult<Self> {
        let mut model = Self::default();
        let faces: Vec<Oriented<occt_topo::Face>> = match shape {
            Shape::Solid(id) => store.solid_faces(id)?,
            Shape::Shell(id) => store.shell(id)?.faces.clone(),
            Shape::Face(id) => vec![Oriented::forward(id)],
            Shape::Edge(id) => {
                model.add_edge(store, id)?;
                Vec::new()
            }
            Shape::Vertex(id) => {
                model.add_vertex(store, id)?;
                Vec::new()
            }
        };
        model.add_faces(store, &faces)?;
        model.build_tree();
        if model.nodes.is_empty() {
            return Err(unsupported("the shape has no geometry"));
        }
        Ok(model)
    }

    fn add_vertex(&mut self, store: &BRepStore, id: VertexId) -> KernelResult<()> {
        if self.vertices.iter().all(|v| v.id != id) {
            let point = store.vertex(id)?.point;
            self.vertices.push(VertexModel { id, point });
        }
        Ok(())
    }

    fn add_edge(&mut self, store: &BRepStore, id: EdgeId) -> KernelResult<()> {
        let edge = store.edge(id)?;
        self.add_vertex(store, edge.start)?;
        self.add_vertex(store, edge.end)?;
        if edge.is_degenerated || self.edges.iter().any(|e| e.id == id) {
            return Ok(());
        }
        let (curve, range) = edge_curve(store, id)?;
        let form = curve_form(curve.as_ref(), range);
        let cells = match form {
            CurveForm::Spline => {
                let data = curve
                    .nurbs_curve_data()
                    .ok_or_else(|| unsupported("a spline edge without spline data"))?;
                spline_curve_cells(&curve_pieces(&data)?, range[0], range[1])
            }
            _ => {
                let width = match form {
                    CurveForm::Conic { .. } => PI / 4.0,
                    CurveForm::Line => f64::INFINITY,
                    _ => (range[1] - range[0]) / 16.0,
                };
                cuts(range[0], range[1], width.min(TAU))
                    .into_iter()
                    .map(|t| Cell::Curve { t, hull: None })
                    .collect()
            }
        };
        let geometry = Geometry::Curve {
            curve: curve.clone(),
            form,
        };
        let mut bounds = bounds_of(&geometry, &cells);
        if cells.is_empty() {
            return Ok(());
        }
        // Spline hulls clipped to the range are exact; rounding pads the rest.
        for b in &mut bounds {
            *b = (b.0 - 1e-12, b.1 + 1e-12);
        }
        self.edges.push(EdgeModel {
            id,
            curve,
            geometry,
            range,
            limits: [range, [0.0; 2]],
            cells,
            bounds,
            ends: [edge.start, edge.end],
            tolerance: edge.tolerance,
        });
        Ok(())
    }

    fn add_faces(
        &mut self,
        store: &BRepStore,
        faces: &[Oriented<occt_topo::Face>],
    ) -> KernelResult<()> {
        let first = self.faces.len();
        for oriented in faces {
            let face = store.face(oriented.id)?;
            let carrier = carrier_of(face)?;
            let trim = face_trim(store, face, &carrier)?;
            let sense = oriented.orientation.compose(face.orientation) == Orientation::Forward;
            let outward = sense == (handedness(carrier.surface.as_ref()) > 0.0);
            for &wire in std::iter::once(&face.outer_wire).chain(&face.inner_wires) {
                for oe in &store.wire(wire)?.edges {
                    self.add_edge(store, oe.id)?;
                }
            }
            self.faces.push(FaceModel {
                id: oriented.id,
                geometry: carrier.geometry(),
                carrier,
                trim,
                outward,
                uv: [[0.0; 2]; 2],
                limits: [[0.0; 2]; 2],
                cells: Vec::new(),
                bounds: empty_bounds(),
                tolerance: face.tolerance,
            });
        }
        orient(&mut self.faces[first..]);
        for face in &mut self.faces[first..] {
            face.uv = uv_box(face)?;
            face.limits = std::array::from_fn(|k| match face.carrier.period[k] {
                // A spline evaluator does not wrap, so it keeps its domain.
                Some(_) if face.carrier.is_spline() => {
                    let d = face.carrier.surface.domain();
                    let r = if k == 0 { d.u } else { d.v };
                    [r.start, r.end]
                }
                Some(_) => [f64::NEG_INFINITY, f64::INFINITY],
                None => face.uv[k],
            });
            face.cells = face_cells(face)?;
            face.bounds = bounds_of(&face.geometry, &face.cells);
            for b in &mut face.bounds {
                *b = (b.0 - 1e-12, b.1 + 1e-12);
            }
        }
        Ok(())
    }

    pub fn build_tree(&mut self) {
        let mut items: Vec<(Item, Bounds)> = Vec::new();
        for (i, v) in self.vertices.iter().enumerate() {
            let p = v.point;
            items.push((Item::Vertex(i), [(p.x, p.x), (p.y, p.y), (p.z, p.z)]));
        }
        items.extend(
            self.edges
                .iter()
                .enumerate()
                .map(|(i, e)| (Item::Edge(i), e.bounds)),
        );
        items.extend(
            self.faces
                .iter()
                .enumerate()
                .filter(|(_, f)| !f.cells.is_empty())
                .map(|(i, f)| (Item::Face(i), f.bounds)),
        );
        self.nodes.clear();
        if !items.is_empty() {
            grow(&mut self.nodes, &mut items);
        }
    }

    /// Bounding box of everything, containing the geometry.
    pub fn bounds(&self) -> Bounds {
        self.nodes.first().map_or_else(empty_bounds, |n| n.bounds)
    }
}

/// Median split; the root ends up at index 0.
fn grow(nodes: &mut Vec<Node>, items: &mut [(Item, Bounds)]) -> usize {
    let mut bounds = empty_bounds();
    for (_, b) in items.iter() {
        merge(&mut bounds, b);
    }
    let index = nodes.len();
    nodes.push(Node {
        bounds,
        content: Ok(items[0].0),
    });
    if items.len() > 1 {
        let axis = (0..3)
            .max_by(|&a, &b| (bounds[a].1 - bounds[a].0).total_cmp(&(bounds[b].1 - bounds[b].0)))
            .unwrap_or(0);
        let key = |b: &Bounds| b[axis].0 + b[axis].1;
        items.sort_by(|a, b| key(&a.1).total_cmp(&key(&b.1)));
        let (left, right) = items.split_at_mut(items.len() / 2);
        let left = grow(nodes, left);
        let right = grow(nodes, right);
        nodes[index].content = Err([left, right]);
    }
    index
}
