//! Serialisation in format version 1.

use std::collections::HashMap;
use std::fmt::Write as _;
use std::sync::Arc;

use occt_core::{
    Curve3d, CurveDescriptor, KernelResult, NurbsCurveData, NurbsSurfaceData, RawNurbsSurface,
    Surface, SurfaceDescriptor, encode_knot_multiplicities,
};
use occt_math::{Ax3, Dir3, Vec3};
use occt_topo::{
    BRepStore, Compound, EdgeId, Face, FaceId, Orientation, ShellId, SolidId, VertexId, WireId,
};

use super::lex::unsupported;
use super::project::{PCurve, Target};
use super::walk::{EdgeRef, Placed, WireEdge, place, signed_area};

const CONFUSION: f64 = 1e-7;

struct Record {
    kind: &'static str,
    data: String,
    flags: &'static str,
    subs: Vec<(char, usize)>,
}

#[derive(Default)]
struct EdgePlan {
    tolerance: f64,
    representations: String,
    /// Parameter range of a degenerate edge, taken from its p-curve.
    range: Option<(f64, f64)>,
}

#[derive(Clone)]
struct FacePlan {
    id: FaceId,
    surface: usize,
    /// Edge uses in wire order with their orientation.
    wires: Vec<Vec<(EdgeRef, bool)>>,
}

struct PoleEdge {
    vertex: VertexId,
    data: String,
}

#[derive(Default)]
struct Writer {
    curves2d: Vec<String>,
    curves: Vec<String>,
    surfaces: Vec<String>,
    records: Vec<Record>,
    edges: HashMap<EdgeId, EdgePlan>,
    vertex_tolerance: HashMap<VertexId, f64>,
    vertices: HashMap<VertexId, usize>,
    edge_records: HashMap<EdgeId, usize>,
    face_records: HashMap<FaceId, usize>,
    face_plans: HashMap<FaceId, FacePlan>,
    /// Added pole edges, taken in the order their faces are written.
    poles: HashMap<FaceId, Vec<PoleEdge>>,
}

fn sign(orientation: Orientation) -> char {
    match orientation {
        Orientation::Forward => '+',
        Orientation::Reversed => '-',
    }
}

fn numbers(out: &mut String, values: &[f64]) {
    for v in values {
        let _ = write!(out, "{v:?} ");
    }
}

fn xyz(out: &mut String, p: occt_math::Point3) {
    numbers(out, &[p.x, p.y, p.z]);
}

fn direction(out: &mut String, v: Vec3) {
    numbers(out, &[v.x, v.y, v.z]);
}

/// Origin, main direction, X and Y.
fn frame(out: &mut String, f: Ax3, normal: Vec3, y: Vec3) {
    xyz(out, f.origin);
    direction(out, normal);
    direction(out, f.x_dir.as_vec());
    direction(out, y);
}

fn type_name(value: &dyn std::fmt::Debug) -> String {
    let text = format!("{value:?}");
    text.chars()
        .take_while(|c| c.is_ascii_alphanumeric() || *c == '_')
        .collect()
}

fn knot_table(out: &mut String, knots: &[f64], mults: &[usize]) {
    for (k, m) in knots.iter().zip(mults) {
        let _ = write!(out, " {k:?} {m}");
    }
}

/// Distinct knots, rejecting multiplicities OCCT does not accept.
fn knots(flat: &[f64], degree: usize) -> KernelResult<(Vec<f64>, Vec<usize>)> {
    let (knots, mults) = encode_knot_multiplicities(flat);
    let interior = mults
        .get(1..mults.len().saturating_sub(1))
        .unwrap_or_default();
    if knots.len() < 2
        || mults.iter().any(|&m| m > degree + 1)
        || interior.iter().any(|&m| m > degree)
    {
        return Err(unsupported("B-spline with a discontinuous knot vector"));
    }
    Ok((knots, mults))
}

fn spline_curve(data: &NurbsCurveData) -> KernelResult<String> {
    let rational = data.is_rational();
    let (k, m) = knots(&data.knots, data.degree)?;
    let mut out = format!(
        "7 {} 0 {} {} {}  ",
        u8::from(rational),
        data.degree,
        data.control_points.len(),
        k.len()
    );
    for (p, &w) in data.control_points.iter().zip(&data.weights) {
        xyz(&mut out, *p);
        if rational {
            numbers(&mut out, &[w]);
        }
    }
    out.push('\n');
    knot_table(&mut out, &k, &m);
    Ok(out)
}

fn spline_surface(data: &NurbsSurfaceData) -> KernelResult<String> {
    let rational = u8::from(data.is_rational());
    let (ku, mu) = knots(&data.knots_u, data.degree_u)?;
    let (kv, mv) = knots(&data.knots_v, data.degree_v)?;
    let nv = data.control_grid.first().map_or(0, Vec::len);
    let mut out = format!(
        "9 {rational} {rational} 0 0 {} {} {} {nv} {} {} ",
        data.degree_u,
        data.degree_v,
        data.control_grid.len(),
        ku.len(),
        kv.len()
    );
    for (row, weights) in data.control_grid.iter().zip(&data.weights) {
        for (p, &w) in row.iter().zip(weights) {
            xyz(&mut out, *p);
            if rational == 1 {
                numbers(&mut out, &[w]);
            }
        }
        out.push('\n');
    }
    knot_table(&mut out, &ku, &mu);
    out.push('\n');
    knot_table(&mut out, &kv, &mv);
    Ok(out)
}

fn analytic_surface(d: SurfaceDescriptor) -> KernelResult<String> {
    let mut out = String::new();
    let mut put = |kind: u8, f: Ax3, values: &[f64]| {
        let _ = write!(out, "{kind} ");
        frame(&mut out, f, f.z_dir.as_vec(), f.y_dir.as_vec());
        numbers(&mut out, values);
    };
    match d {
        SurfaceDescriptor::Plane { frame: f } => {
            let _ = write!(out, "1 ");
            frame(&mut out, f, f.z_dir.as_vec(), f.z_dir.cross(f.x_dir));
        }
        SurfaceDescriptor::Cylinder { frame, radius } => put(2, frame, &[radius]),
        SurfaceDescriptor::Cone {
            frame,
            ref_radius,
            semi_angle,
        } => put(3, frame, &[ref_radius, semi_angle]),
        SurfaceDescriptor::Sphere { frame, radius } => put(4, frame, &[radius]),
        SurfaceDescriptor::Torus {
            frame,
            major_radius,
            minor_radius,
        } => put(5, frame, &[major_radius, minor_radius]),
        _ => return Err(unsupported("unknown analytic surface")),
    }
    Ok(out)
}

/// A plane through a surface whose samples all lie in one.
fn detect_plane(surface: &dyn Surface) -> Option<SurfaceDescriptor> {
    let d = surface.domain();
    let at = |i: u8, j: u8| (d.u.lerp(f64::from(i) / 4.0), d.v.lerp(f64::from(j) / 4.0));
    let (u, v) = at(2, 2);
    let origin = surface.point(u, v);
    let normal = surface.normal(u, v)?;
    for i in 0..=4 {
        for j in 0..=4 {
            let (u, v) = at(i, j);
            let off = (surface.point(u, v) - origin).dot(normal.as_vec()).abs();
            let turned = surface
                .normal(u, v)
                .is_some_and(|n| n.cross(normal).norm() > 1e-9 || n.dot(normal) < 0.0);
            if off.is_nan() || off > CONFUSION || turned {
                return None;
            }
        }
    }
    let x = Dir3::try_from_vec(surface.d1(u, v).0)?;
    Some(SurfaceDescriptor::Plane {
        frame: Ax3::try_from_origin_z_x(origin, normal, x)?,
    })
}

fn classify_surface(surface: &Arc<dyn Surface>) -> KernelResult<(Target, String)> {
    if let Some(descriptor) = surface.descriptor() {
        let d = surface.domain();
        let (u, v) = (d.u.lerp(0.3), d.v.lerp(0.7));
        let planar = matches!(descriptor, SurfaceDescriptor::Plane { .. });
        if !planar && descriptor.point(u, v).distance(surface.point(u, v)) > CONFUSION {
            return Err(unsupported("surface parameters differ from its descriptor"));
        }
        return Ok((Target::Analytic(descriptor), analytic_surface(descriptor)?));
    }
    if let Some(data) = surface.nurbs_surface_data() {
        return Ok((Target::free(Arc::clone(surface)), spline_surface(&data)?));
    }
    // A swept surface counts its parameters differently from its spline form,
    // and the p-curves have to follow what is written.
    if let Some(data) = surface.spline_form() {
        let written: Arc<dyn Surface> = Arc::new(RawNurbsSurface::try_new(data.clone())?);
        return Ok((Target::free(written), spline_surface(&data)?));
    }
    let plane = detect_plane(surface.as_ref()).ok_or_else(|| {
        unsupported(format!(
            "cannot export surface type {}",
            type_name(surface.as_ref())
        ))
    })?;
    Ok((Target::Analytic(plane), analytic_surface(plane)?))
}

fn curve_text(curve: &dyn Curve3d, at: f64) -> KernelResult<String> {
    let descriptor = curve
        .descriptor()
        .filter(|d| d.point(at).distance(curve.point(at)) <= CONFUSION);
    let mut out = String::new();
    match descriptor {
        Some(CurveDescriptor::Line { origin, dir }) => {
            out.push_str("1 ");
            xyz(&mut out, origin);
            direction(&mut out, dir.as_vec());
        }
        Some(CurveDescriptor::Circle { frame: f, radius }) => {
            out.push_str("2 ");
            frame(&mut out, f, f.x_dir.cross(f.y_dir), f.y_dir.as_vec());
            numbers(&mut out, &[radius]);
        }
        Some(CurveDescriptor::Ellipse {
            frame: f,
            major_radius,
            minor_radius,
        }) => {
            out.push_str("3 ");
            frame(&mut out, f, f.x_dir.cross(f.y_dir), f.y_dir.as_vec());
            numbers(&mut out, &[major_radius, minor_radius]);
        }
        _ => {
            let data = curve.nurbs_curve_data().ok_or_else(|| {
                unsupported(format!("cannot export curve type {}", type_name(curve)))
            })?;
            return spline_curve(&data);
        }
    }
    Ok(out)
}

fn pcurve_text(curve: &PCurve) -> String {
    let mut out = String::new();
    match curve {
        PCurve::Line { origin, dir } => {
            out.push_str("1 ");
            numbers(&mut out, origin);
            numbers(&mut out, dir);
        }
        PCurve::Spline {
            degree,
            knots,
            mults,
            poles,
        } => {
            let _ = write!(out, "7 0 0 {degree} {} {}  ", poles.len(), knots.len());
            poles.iter().for_each(|p| numbers(&mut out, p));
            out.push('\n');
            knot_table(&mut out, knots, mults);
        }
    }
    out
}

impl Writer {
    fn wire_edges(&self, store: &BRepStore, id: WireId) -> KernelResult<Vec<WireEdge>> {
        store
            .wire(id)?
            .edges
            .iter()
            .map(|oe| {
                let edge = store.edge(oe.id)?;
                let curve = if edge.is_degenerated {
                    None
                } else {
                    Some(
                        edge.curve
                            .clone()
                            .ok_or_else(|| unsupported("non-degenerate edge without a 3D curve"))?,
                    )
                };
                Ok(WireEdge {
                    edge: oe.id,
                    end: edge.oriented_end(oe.orientation),
                    forward: oe.orientation == Orientation::Forward,
                    curve,
                    range: edge.range,
                    tolerance: edge.tolerance,
                })
            })
            .collect()
    }

    /// Writes the face's surface and the p-curves its edges need.
    fn plan_face(&mut self, store: &BRepStore, id: FaceId) -> KernelResult<FacePlan> {
        if let Some(plan) = self.face_plans.get(&id) {
            return Ok(plan.clone());
        }
        let face: &Face = store.face(id)?;
        let (target, text) = classify_surface(&face.surface)?;
        self.surfaces.push(text);
        let surface = self.surfaces.len();

        let ids = std::iter::once(face.outer_wire).chain(face.inner_wires.iter().copied());
        let wires: Vec<Vec<WireEdge>> = ids
            .map(|w| self.wire_edges(store, w))
            .collect::<KernelResult<_>>()?;
        for item in wires.iter().flatten() {
            let plan = self.edges.entry(item.edge).or_default();
            plan.tolerance = plan
                .tolerance
                .max(item.tolerance)
                .max(face.tolerance)
                .max(CONFUSION);
        }
        // Planes need no p-curves: OCCT projects the 3D curves itself.
        let uses = if let Target::Analytic(SurfaceDescriptor::Plane { frame }) = target {
            plane_wires(frame, &wires)?
        } else {
            let placed = place(&target, &wires)?;
            // Group the uses by edge, keeping the order of first appearance.
            let mut groups: Vec<Vec<&Placed>> = Vec::new();
            let mut index = HashMap::new();
            for used in placed.iter().flatten() {
                let at = *index.entry(used.edge).or_insert(groups.len());
                if at == groups.len() {
                    groups.push(Vec::new());
                }
                groups[at].push(used);
            }
            for same in groups {
                match same[0].edge {
                    EdgeRef::Stored(edge) => {
                        self.add_representation(store, &target, surface, edge, &same)?;
                    }
                    EdgeRef::Pole(_) => {
                        for used in same {
                            self.add_pole(id, &target, surface, store, used)?;
                        }
                    }
                }
            }
            placed
                .iter()
                .map(|wire| wire.iter().map(|p| (p.edge, p.forward)).collect())
                .collect()
        };
        let plan = FacePlan {
            id,
            surface,
            wires: uses,
        };
        self.face_plans.insert(id, plan.clone());
        Ok(plan)
    }

    fn add_pole(
        &mut self,
        face: FaceId,
        target: &Target,
        surface: usize,
        store: &BRepStore,
        used: &Placed,
    ) -> KernelResult<()> {
        let EdgeRef::Pole(vertex) = used.edge else {
            return Ok(());
        };
        let point = store.vertex(vertex)?.point;
        let gap = target.point(used.pcurve.point(used.first)).distance(point);
        if gap > 1e-3 {
            return Err(unsupported("surface pole away from the wire's vertex"));
        }
        let tolerance = self.vertex_tolerance.entry(vertex).or_default();
        *tolerance = tolerance.max(gap * 1.2).max(CONFUSION);
        self.curves2d.push(pcurve_text(&used.pcurve));
        let data = format!(
            " {CONFUSION:?} 1 1 1\n2  {} {surface} 0 {:?} {:?}\n0\n",
            self.curves2d.len(),
            used.first,
            used.last
        );
        self.poles
            .entry(face)
            .or_default()
            .push(PoleEdge { vertex, data });
        Ok(())
    }

    fn add_representation(
        &mut self,
        store: &BRepStore,
        target: &Target,
        surface: usize,
        id: EdgeId,
        uses: &[&Placed],
    ) -> KernelResult<()> {
        let edge = store.edge(id)?;
        for used in uses {
            for (vertex, t) in [(edge.start, used.first), (edge.end, used.last)] {
                let point = store.vertex(vertex)?.point;
                let gap = target.point(used.pcurve.point(t)).distance(point);
                if gap > 1e-3 {
                    return Err(unsupported("p-curve ends away from its vertex"));
                }
                let tolerance = self.vertex_tolerance.entry(vertex).or_default();
                *tolerance = tolerance.max(gap * 1.2);
            }
        }
        let text = |w: &mut Self, p: &Placed| {
            w.curves2d.push(pcurve_text(&p.pcurve));
            w.curves2d.len()
        };
        let line = match uses {
            [only] => {
                let c = text(self, only);
                format!("2  {c} {surface} 0 {:?} {:?}\n", only.first, only.last)
            }
            [a, b] if a.forward != b.forward => {
                let (forward, reversed) = if a.forward { (a, b) } else { (b, a) };
                let (c, d) = (text(self, forward), text(self, reversed));
                format!(
                    "3  {c} {d}C0 {surface} 0 {:?} {:?}\n",
                    forward.first, forward.last
                )
            }
            _ => return Err(unsupported("edge used more than twice by one face")),
        };
        let plan = self.edges.entry(id).or_default();
        for used in uses {
            plan.tolerance = plan.tolerance.max(used.error * 1.2);
        }
        if edge.is_degenerated {
            plan.range = Some((uses[0].first, uses[0].last));
        }
        plan.representations.push_str(&line);
        Ok(())
    }

    fn push(&mut self, record: Record) -> usize {
        self.records.push(record);
        self.records.len() - 1
    }

    fn vertex(&mut self, store: &BRepStore, id: VertexId) -> KernelResult<usize> {
        if let Some(&at) = self.vertices.get(&id) {
            return Ok(at);
        }
        let vertex = store.vertex(id)?;
        let tolerance = self
            .vertex_tolerance
            .get(&id)
            .copied()
            .unwrap_or(0.0)
            .max(vertex.tolerance)
            .max(CONFUSION);
        let p = vertex.point;
        let at = self.push(Record {
            kind: "Ve",
            data: format!("{tolerance:?}\n{:?} {:?} {:?}\n0 0\n", p.x, p.y, p.z),
            flags: "0101101",
            subs: Vec::new(),
        });
        self.vertices.insert(id, at);
        Ok(at)
    }

    /// Vertex tolerances must cover every incident edge before any is written.
    fn cover_vertices(&mut self, store: &BRepStore) -> KernelResult<()> {
        for (&id, plan) in &self.edges {
            let edge = store.edge(id)?;
            for (vertex, t) in [(edge.start, edge.range.start), (edge.end, edge.range.end)] {
                let gap = match &edge.curve {
                    Some(c) if !edge.is_degenerated => {
                        c.point(t).distance(store.vertex(vertex)?.point)
                    }
                    _ => 0.0,
                };
                if gap > 1e-3 {
                    return Err(unsupported("edge curve ends away from its vertex"));
                }
                let tolerance = self.vertex_tolerance.entry(vertex).or_default();
                *tolerance = tolerance.max(plan.tolerance).max(gap * 1.2);
            }
        }
        Ok(())
    }

    fn edge(&mut self, store: &BRepStore, id: EdgeId) -> KernelResult<usize> {
        if let Some(&at) = self.edge_records.get(&id) {
            return Ok(at);
        }
        let edge = store.edge(id)?;
        let start = self.vertex(store, edge.start)?;
        let end = self.vertex(store, edge.end)?;
        let plan = self.edges.remove(&id).unwrap_or_default();
        let degenerate = edge.is_degenerated;
        let mut data = format!(
            " {:?} 1 1 {}\n",
            plan.tolerance.max(CONFUSION),
            u8::from(degenerate)
        );
        if let Some(curve) = edge.curve.as_ref().filter(|_| !degenerate) {
            let text = curve_text(curve.as_ref(), edge.range.lerp(0.37))?;
            self.curves.push(text);
            let (first, last) = (edge.range.start, edge.range.end);
            let _ = writeln!(data, "1  {} 0 {first:?} {last:?}", self.curves.len());
        }
        data.push_str(&plan.representations);
        data.push_str("0\n");
        let at = self.push(Record {
            kind: "Ed",
            data,
            flags: "0101000",
            subs: vec![('+', start), ('-', end)],
        });
        self.edge_records.insert(id, at);
        Ok(at)
    }

    fn face(&mut self, store: &BRepStore, plan: &FacePlan) -> KernelResult<usize> {
        if let Some(&at) = self.face_records.get(&plan.id) {
            return Ok(at);
        }
        let face = store.face(plan.id)?;
        let mut poles = self.poles.remove(&plan.id).unwrap_or_default().into_iter();
        let mut wires = Vec::new();
        for uses in &plan.wires {
            let mut subs = Vec::new();
            for &(edge, forward) in uses {
                let at = match edge {
                    EdgeRef::Stored(id) => self.edge(store, id)?,
                    EdgeRef::Pole(_) => {
                        let pole = poles
                            .next()
                            .ok_or_else(|| unsupported("lost track of a pole edge"))?;
                        let vertex = self.vertex(store, pole.vertex)?;
                        self.push(Record {
                            kind: "Ed",
                            data: pole.data,
                            flags: "0101000",
                            subs: vec![('+', vertex), ('-', vertex)],
                        })
                    }
                };
                subs.push((if forward { '+' } else { '-' }, at));
            }
            let at = self.push(Record {
                kind: "Wi",
                data: String::new(),
                flags: "0101100",
                subs,
            });
            wires.push(('+', at));
        }
        let tolerance = face.tolerance.max(CONFUSION);
        let at = self.push(Record {
            kind: "Fa",
            data: format!("0  {tolerance:?} {} 0\n", plan.surface),
            flags: "0101000",
            subs: wires,
        });
        self.face_records.insert(plan.id, at);
        Ok(at)
    }

    fn document(self) -> String {
        let mut out = String::from(
            "DBRep_DrawableShape\n\nCASCADE Topology V1, (c) Matra-Datavision\nLocations 0\n",
        );
        let section = |out: &mut String, name: &str, items: &[String]| {
            let _ = writeln!(out, "{name} {}", items.len());
            for item in items {
                out.push_str(item);
                out.push('\n');
            }
        };
        section(&mut out, "Curve2ds", &self.curves2d);
        section(&mut out, "Curves", &self.curves);
        out.push_str("Polygon3D 0\nPolygonOnTriangulations 0\n");
        section(&mut out, "Surfaces", &self.surfaces);
        out.push_str("Triangulations 0\n");
        let total = self.records.len();
        let _ = writeln!(out, "\nTShapes {total}");
        for record in &self.records {
            let _ = write!(out, "{}\n{}\n{}\n", record.kind, record.data, record.flags);
            for &(orientation, at) in &record.subs {
                let _ = write!(out, "{orientation}{} 0 ", total - at);
            }
            out.push_str("*\n");
        }
        // The root is always the last record.
        out.push_str(if total == 0 { "*\n" } else { "\n+1 0\n" });
        out
    }
}

/// Edge uses of a planar face, wound for OCCT.
fn plane_wires(frame: Ax3, wires: &[Vec<WireEdge>]) -> KernelResult<Vec<Vec<(EdgeRef, bool)>>> {
    // The V axis as written: a right-handed frame about the plane normal.
    let v_axis = frame.z_dir.cross(frame.x_dir);
    wires
        .iter()
        .enumerate()
        .map(|(index, wire)| {
            let mut points = Vec::new();
            for item in wire {
                let curve = item
                    .curve
                    .as_ref()
                    .ok_or_else(|| unsupported("degenerate edge on a plane"))?;
                for i in 0..16 {
                    let s = f64::from(i) / 16.0;
                    let s = if item.forward { s } else { 1.0 - s };
                    let p = curve.point(item.range.lerp(s)) - frame.origin;
                    points.push([p.dot(frame.x_dir.as_vec()), p.dot(v_axis)]);
                }
            }
            let area = signed_area(&points);
            let flip = (index == 0 && area < 0.0) || (index > 0 && area > 0.0);
            let mut uses: Vec<(EdgeRef, bool)> = wire
                .iter()
                .map(|e| (EdgeRef::Stored(e.edge), e.forward != flip))
                .collect();
            if flip {
                uses.reverse();
            }
            Ok(uses)
        })
        .collect()
}

fn shell_faces(store: &BRepStore, id: ShellId) -> KernelResult<Vec<(FaceId, Orientation)>> {
    store
        .shell(id)?
        .faces
        .iter()
        .map(|of| {
            let own = store.face(of.id)?.orientation;
            Ok((of.id, of.orientation.compose(own)))
        })
        .collect()
}

pub(super) fn write(store: &BRepStore, shapes: &Compound) -> KernelResult<String> {
    let mut writer = Writer::default();
    // Plan every face first: p-curves and tolerances belong to shared edges.
    let mut shells: Vec<ShellId> = shapes.shells.clone();
    for &solid in &shapes.solids {
        let solid = store.solid(solid)?;
        shells.push(solid.outer_shell);
        shells.extend(&solid.inner_shells);
    }
    let mut plans = HashMap::new();
    let mut faces: Vec<FaceId> = shapes.faces.clone();
    for &shell in &shells {
        faces.extend(store.shell(shell)?.faces.iter().map(|f| f.id));
    }
    for &face in &faces {
        let plan = writer.plan_face(store, face)?;
        plans.insert(face, plan);
    }
    writer.cover_vertices(store)?;

    let shell_record = |w: &mut Writer, id: ShellId| -> KernelResult<usize> {
        let mut subs = Vec::new();
        for (face, orientation) in shell_faces(store, id)? {
            if let Some(plan) = plans.get(&face) {
                subs.push((sign(orientation), w.face(store, plan)?));
            }
        }
        let closed = store.shell(id)?.is_closed;
        Ok(w.push(Record {
            kind: "Sh",
            data: String::new(),
            flags: if closed { "0101100" } else { "0101000" },
            subs,
        }))
    };
    let mut roots = Vec::new();
    for &id in &shapes.solids {
        let solid = store.solid(id)?;
        let mut subs = Vec::new();
        for &shell in std::iter::once(&solid.outer_shell).chain(&solid.inner_shells) {
            subs.push(('+', shell_record(&mut writer, shell)?));
        }
        roots.push((
            '+',
            writer.push(Record {
                kind: "So",
                data: String::new(),
                flags: "1100000",
                subs,
            }),
        ));
    }
    for &id in &shapes.shells {
        roots.push(('+', shell_record(&mut writer, id)?));
    }
    for &id in &shapes.faces {
        if let Some(plan) = plans.get(&id) {
            let orientation = store.face(id)?.orientation;
            roots.push((sign(orientation), writer.face(store, plan)?));
        }
    }
    let single = roots.len() == 1 && roots[0] == ('+', writer.records.len() - 1);
    if !single {
        writer.push(Record {
            kind: "Co",
            data: String::new(),
            flags: "1100000",
            subs: roots,
        });
    }
    Ok(writer.document())
}

/// Every solid the writer was asked for.
pub(super) fn solids_compound(solids: &[SolidId]) -> Compound {
    Compound {
        solids: solids.to_vec(),
        ..Compound::default()
    }
}
