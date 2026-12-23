//! ISO 10303-21 STEP B-Rep reader for AP203, AP214 and AP242: solids, surface models
//! and assemblies are loaded into a `BRepStore` in millimetres.

use std::cell::OnceCell;
use std::collections::HashMap;
use std::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use occt_core::{
    Curve3d, CurveDescriptor, DescriptorSurface, KernelError, KernelResult, ParamRange, Surface,
    SurfaceDescriptor, UvRange,
};
use occt_math::{Ax3, Dir3, Point3, Tolerance};
use occt_topo::{
    BRepStore, Edge, EdgeId, Face, FaceId, Orientation, Oriented, Shell, ShellId, Solid, SolidId,
    VertexId, Wire, WireId, validate_solid,
};

mod args;
mod attrs;
mod csg;
mod curves;
pub(crate) mod lexer;
mod meta;
mod orient;
mod scene;
mod shapes;
mod span;
mod splines;
mod surfaces;
mod tess;
mod tree;
mod wire;
use args::{Args, entity_name, expected_err};
pub(crate) use args::{
    parse_f64, parse_f64_list, parse_ref, parse_ref_list, parse_vec3_tuple, split_top_level_args,
};
use span::cylinder_span;
use surfaces::Shape;

use crate::imported::ImportedSurface;
use crate::step::{StepDocument, StepEntity};
use crate::step_units::{Contexts, Units, invalid};
pub use csg::{StepBooleanOp, StepCsg, StepProfile};
pub use meta::StepValidation;
pub use shapes::{
    StepCsgSolid, StepInfo, StepLayer, StepMesh, StepOccurrence, StepShapes, StepValidationCheck,
    read_step_shapes,
};
pub use tree::{
    LayerItems, StepAssemblyAttributes, StepMaterial, read_step_assembly,
    read_step_assembly_with_attributes,
};

/// Parses one B-Rep solid (`MANIFOLD_SOLID_BREP` or `BREP_WITH_VOIDS`) into `store`.
pub fn read_step_solid(input: &str, store: &mut BRepStore) -> KernelResult<SolidId> {
    let doc = lexer::parse_exchange(input)?;
    if doc.is_assembly() || doc.has_mapped_items() {
        return doc
            .load_solids(store)?
            .into_iter()
            .next()
            .ok_or_else(|| no_solids(&doc));
    }
    load_solids(&doc, store, true)?
        .into_iter()
        .next()
        .ok_or_else(|| no_solids(&doc))
}

/// Loads explicit solids or placed assembly occurrences in millimetres.
/// On a load error the store may contain entities created before the error.
pub fn read_step_solids(input: &str, store: &mut BRepStore) -> KernelResult<Vec<SolidId>> {
    lexer::parse_exchange(input)?.load_solids(store)
}

fn no_solids(doc: &StepDocument) -> KernelError {
    // Name the representation the file does use, so the gap is actionable.
    let csg = doc.entities.iter().find(|e| scene::is_csg_item(e));
    let other = doc.entities.iter().find(|e| {
        matches!(
            e.entity_type.as_str(),
            "SHELL_BASED_SURFACE_MODEL"
                | "TESSELLATED_SOLID"
                | "TESSELLATED_SHELL"
                | "SWEPT_AREA_SOLID"
                | "SOLID_REPLICA"
                | "GEOMETRIC_CURVE_SET"
                | "GEOMETRIC_SET"
                | "EDGE_BASED_WIREFRAME_MODEL"
        )
    });
    let hint = match other {
        Some(e) if e.entity_type == "SHELL_BASED_SURFACE_MODEL" => {
            format!("; #{} is a surface model, use read_step_shapes", e.id)
        }
        Some(e) => format!("; unsupported entity {} (#{})", entity_name(e), e.id),
        None => match csg {
            Some(e) => format!(
                "; #{} is a {} solid, which occt_rs::exchange::load_bytes can build",
                e.id,
                entity_name(e)
            ),
            None => String::new(),
        },
    };
    invalid(format!(
        "no MANIFOLD_SOLID_BREP or BREP_WITH_VOIDS entity found{hint}"
    ))
}

impl StepDocument {
    /// As [`read_step_solids`], reusing a parsed document.
    pub fn load_solids(&self, store: &mut BRepStore) -> KernelResult<Vec<SolidId>> {
        let surfaces = self.entities.iter().any(scene::is_surface_item);
        let solids = if self.is_assembly() && !surfaces {
            let asm = self.load_assembly(store)?;
            let (_, placed) = asm.build_compound(store)?;
            placed.into_iter().map(|part| part.solid).collect()
        } else if self.has_mapped_items() || (self.is_assembly() && surfaces) {
            shapes::placed_solids(self, store)?
        } else {
            load_solids(self, store, false)?
        };
        if solids.is_empty() {
            return Err(no_solids(self));
        }
        Ok(solids)
    }
}

fn is_solid(e: &StepEntity) -> bool {
    matches!(
        e.entity_type.as_str(),
        "MANIFOLD_SOLID_BREP" | "BREP_WITH_VOIDS"
    )
}

fn load_solids(
    doc: &StepDocument,
    store: &mut BRepStore,
    first_only: bool,
) -> KernelResult<Vec<SolidId>> {
    let mut loader = StepLoader::new(doc)?;
    let mut solids = Vec::new();
    for ent in doc.entities.iter().filter(|e| is_solid(e)) {
        solids.push(loader.load_solid(ent, store)?);
        if first_only {
            break;
        }
    }
    Ok(solids)
}

struct StepLoader<'a> {
    entities: HashMap<u64, &'a StepEntity>,
    contexts: Contexts,
    units: Units,
    vertices: HashMap<u64, VertexId>,
    edges: HashMap<u64, EdgeId>,
    legacy_bounds: bool,
    /// Written by occt-rs: analytic faces keep the historical parameter domains.
    native: bool,
    /// Written by occt-rs 0.1, whose void shells and early bounds broke the
    /// standard orientation rules.
    legacy: bool,
    wires: HashMap<(u64, bool), WireId>,
    faces: HashMap<u64, FaceId>,
    shells: HashMap<u64, ShellId>,
    extent: OnceCell<f64>,
}

impl<'a> StepLoader<'a> {
    fn new(doc: &'a StepDocument) -> KernelResult<Self> {
        if doc.entities.iter().any(|e| e.entity_type == "FACETED_BREP") {
            return Err(invalid("cannot combine faceted and analytic STEP solids"));
        }
        let entities: HashMap<_, _> = doc.entities.iter().map(|e| (e.id, e)).collect();
        if entities.len() != doc.entities.len() {
            return Err(invalid("duplicate STEP entity number"));
        }
        let native = doc.header_description.contains("occt-rs");
        let legacy = native && doc.header_name.contains("'occt-rs 0.1'");
        Ok(Self {
            contexts: Contexts::resolve(doc, &entities)?,
            units: Units::default(),
            entities,
            vertices: HashMap::new(),
            edges: HashMap::new(),
            // Older occt-rs files wrote every bound as forward even when the
            // stored loop was relative to a reversed surface.
            legacy_bounds: legacy
                && !doc.entities.iter().any(|e| {
                    matches!(e.entity_type.as_str(), "FACE_BOUND" | "FACE_OUTER_BOUND")
                        && e.params.ends_with(".F.")
                }),
            native,
            legacy,
            wires: HashMap::new(),
            faces: HashMap::new(),
            shells: HashMap::new(),
            extent: OnceCell::new(),
        })
    }
    fn use_units(&mut self, units: Units) {
        if units != self.units {
            self.vertices.clear();
            self.edges.clear();
            self.wires.clear();
            self.faces.clear();
            self.shells.clear();
            self.extent = OnceCell::new();
            self.units = units;
        }
    }
    fn face_ids(&self) -> impl Iterator<Item = (u64, FaceId)> + '_ {
        self.faces.iter().map(|(&k, &v)| (k, v))
    }

    /// Generous bound on model coordinates for otherwise unbounded parameters.
    fn extent(&self) -> f64 {
        *self.extent.get_or_init(|| {
            let largest = self
                .entities
                .values()
                .filter(|e| e.entity_type == "CARTESIAN_POINT")
                .filter_map(|e| parse_vec3_tuple(&e.params).ok())
                .flatten()
                .fold(0.0_f64, |a, x| a.max(x.abs()));
            (4.0 * largest * self.units.mm).clamp(1.0, 1e12)
        })
    }

    fn use_solid_units(&mut self, id: u64) {
        self.use_units(
            self.contexts
                .solids
                .get(&id)
                .copied()
                .or(self.contexts.fallback)
                .unwrap_or_default(),
        );
    }

    fn load_solid(&mut self, solid: &StepEntity, store: &mut BRepStore) -> KernelResult<SolidId> {
        self.use_solid_units(solid.id);
        let args = Args::of(solid);
        let outer_shell = self.load_shell(args.id_at(1)?, store, 0)?;
        let mut inner_shells = Vec::new();
        if solid.entity_type == "BREP_WITH_VOIDS" {
            for mut r in args.ids(2)? {
                // occt-rs 0.1 stored void faces already pointing into the cavity
                // and still flagged the shell reversed.
                let ent = self.entity(r)?;
                if self.legacy && ent.entity_type == "ORIENTED_CLOSED_SHELL" {
                    r = Args::of(ent).id_at(2)?;
                }
                inner_shells.push(self.load_shell(r, store, 0)?);
            }
        }
        let solid_id = store.add_solid(Solid::new(outer_shell, inner_shells));
        if !self.native {
            let open = validate_solid(store, solid_id)?.open_edges;
            if open > 0 {
                return Err(KernelError::InvalidTopology {
                    detail: format!("STEP solid #{} is not closed: {open} free edges", solid.id),
                });
            }
        }
        Ok(solid_id)
    }

    fn entity(&self, id: u64) -> KernelResult<&'a StepEntity> {
        self.entities
            .get(&id)
            .copied()
            .ok_or_else(|| invalid(format!("unresolved entity reference #{id}")))
    }

    fn load_point(&self, id: u64) -> KernelResult<Point3> {
        let ent = self.entity(id)?;
        if ent.entity_type != "CARTESIAN_POINT" {
            return Err(expected_err("CARTESIAN_POINT", &ent.entity_type, id));
        }
        let t = parse_vec3_tuple(&ent.params)?;
        let p = Point3::new(
            t[0] * self.units.mm,
            t[1] * self.units.mm,
            t[2] * self.units.mm,
        );
        if !p.is_finite() {
            return Err(invalid("non-finite converted point"));
        }
        Ok(p)
    }

    fn load_dir(&self, id: u64) -> KernelResult<Dir3> {
        let ent = self.entity(id)?;
        if ent.entity_type != "DIRECTION" {
            return Err(expected_err("DIRECTION", &ent.entity_type, id));
        }
        let t = parse_vec3_tuple(&ent.params)?;
        Dir3::try_new(t[0], t[1], t[2])
            .ok_or_else(|| invalid(format!("zero-length DIRECTION #{id}")))
    }

    fn load_axis2(&self, id: u64) -> KernelResult<Ax3> {
        let ent = self.entity(id)?;
        if ent.entity_type != "AXIS2_PLACEMENT_3D" {
            return Err(expected_err("AXIS2_PLACEMENT_3D", &ent.entity_type, id));
        }
        let args = split_top_level_args(&ent.params);
        let origin = self.load_point(parse_ref(args.get(1).copied().unwrap_or(""))?)?;
        let z_dir = match args.get(2).copied().map(str::trim) {
            Some(s) if s != "$" && !s.is_empty() => self.load_dir(parse_ref(s)?)?,
            _ => Dir3::Z,
        };
        let x_opt = match args.get(3).copied().map(str::trim) {
            Some(s) if s != "$" && !s.is_empty() => Some(self.load_dir(parse_ref(s)?)?),
            _ => None,
        };
        let x = x_opt.unwrap_or_else(|| {
            if z_dir.cross(Dir3::X).norm() <= 1e-12 {
                Dir3::Y
            } else {
                Dir3::X
            }
        });
        Ax3::try_from_origin_z_x(origin, z_dir, x)
            .ok_or_else(|| invalid(format!("collinear placement axes #{id}")))
    }

    fn load_vertex(&mut self, id: u64, store: &mut BRepStore) -> KernelResult<VertexId> {
        if let Some(&vid) = self.vertices.get(&id) {
            return Ok(vid);
        }
        let ent = self.entity(id)?;
        if ent.entity_type != "VERTEX_POINT" {
            return Err(expected_err("VERTEX_POINT", &ent.entity_type, id));
        }
        let pt = self.load_point(Args::of(ent).id_at(1)?)?;
        let vid = store.add_vertex(pt, self.units.tol);
        self.vertices.insert(id, vid);
        Ok(vid)
    }

    fn load_edge(&mut self, id: u64, store: &mut BRepStore) -> KernelResult<EdgeId> {
        if let Some(&eid) = self.edges.get(&id) {
            return Ok(eid);
        }
        let ent = self.entity(id)?;
        if ent.entity_type != "EDGE_CURVE" {
            return Err(expected_err("EDGE_CURVE", &ent.entity_type, id));
        }
        let args = Args::of(ent);
        let (first, last) = (args.id_at(1)?, args.id_at(2)?);
        let v_start = self.load_vertex(first, store)?;
        let v_end = self.load_vertex(last, store)?;
        let p_start = store.vertex(v_start)?.point;
        let p_end = store.vertex(v_end)?.point;
        // Only the 3D curve of SURFACE_CURVE / SEAM_CURVE is used.
        let (curve, range): (Arc<dyn Curve3d>, ParamRange) =
            self.edge_geometry(args.id_at(3)?, p_start, p_end, args.flag(4), first == last)?;
        let gap = curve
            .point(range.start)
            .distance(p_start)
            .max(curve.point(range.end).distance(p_end));
        if gap.is_nan() || gap > (1000.0 * self.units.tol).max(1e-3) {
            return Err(invalid(format!(
                "vertices of edge #{id} are {gap:.3e} mm off its curve"
            )));
        }
        let eid = store.add_edge(Edge {
            start: v_start,
            end: v_end,
            curve: Some(curve),
            range,
            tolerance: self.units.tol.max(gap),
            is_degenerated: false,
        });
        self.edges.insert(id, eid);
        Ok(eid)
    }

    fn load_loop(
        &mut self,
        id: u64,
        reverse: bool,
        store: &mut BRepStore,
    ) -> KernelResult<(WireId, bool)> {
        let ent = self.entity(id)?;
        let vertex_only = ent.entity_type == "VERTEX_LOOP";
        if let Some(&wid) = self.wires.get(&(id, reverse)) {
            return Ok((wid, vertex_only));
        }
        let args = Args::of(ent);
        let mut edges = Vec::new();
        if vertex_only {
            // A pole or apex: a degenerate edge keeps the vertex in the face.
            let vertex = self.load_vertex(args.id_at(1)?, store)?;
            let edge = store.add_edge(Edge {
                start: vertex,
                end: vertex,
                curve: None,
                range: ParamRange::try_new(0.0, 0.0)?,
                tolerance: self.units.tol,
                is_degenerated: true,
            });
            edges.push(Oriented::forward(edge));
        } else if ent.entity_type == "EDGE_LOOP" {
            for r in args.ids(1)? {
                let oe = self.entity(r)?;
                if oe.entity_type != "ORIENTED_EDGE" {
                    return Err(expected_err("ORIENTED_EDGE", &oe.entity_type, r));
                }
                let oriented = Args::of(oe);
                let orient = if oriented.flag(4) {
                    Orientation::Forward
                } else {
                    Orientation::Reversed
                };
                let eid = self.load_edge(oriented.id_at(3)?, store)?;
                edges.push(Oriented::new(eid, orient));
            }
        } else {
            return Err(expected_err("EDGE_LOOP", &entity_name(ent), id));
        }
        if reverse {
            edges.reverse();
            for edge in &mut edges {
                edge.orientation = edge.orientation.flip();
            }
        }
        let count = edges.len();
        for i in 0..count {
            let (a, b) = (edges[i], edges[(i + 1) % count]);
            let end = store.edge(a.id)?.oriented_end(a.orientation);
            if end != store.edge(b.id)?.oriented_start(b.orientation) {
                return Err(invalid(format!("loop #{id} is not closed")));
            }
        }
        if count == 0 {
            return Err(invalid(format!("loop #{id} has no edges")));
        }
        let wid = store.add_wire(Wire::new(edges, true));
        self.wires.insert((id, reverse), wid);
        Ok((wid, vertex_only))
    }

    /// Loads a face and the orientation a wrapping `ORIENTED_FACE` gives it.
    fn load_face(
        &mut self,
        id: u64,
        store: &mut BRepStore,
        depth: u8,
    ) -> KernelResult<Oriented<Face>> {
        if let Some(&fid) = self.faces.get(&id) {
            return Ok(Oriented::forward(fid));
        }
        let ent = self.entity(id)?;
        let args = Args::of(ent);
        if ent.entity_type == "ORIENTED_FACE" && depth < curves::MAX_NESTING {
            let face = self.load_face(args.id_at(2)?, store, depth + 1)?;
            return Ok(if args.flag(3) { face } else { face.flipped() });
        }
        if !matches!(ent.entity_type.as_str(), "ADVANCED_FACE" | "FACE_SURFACE") {
            return Err(expected_err("ADVANCED_FACE", &entity_name(ent), id));
        }
        let bound_refs = args.ids(1)?;
        let surf_ref = args.id_at(2)?;
        let same_sense = args.flag(3);

        let mut outer_wire = None;
        let mut others = Vec::new();
        for br in bound_refs {
            let bound = Args::of(self.entity(br)?);
            // STEP bounds orient the loop relative to the face. Our validator
            // composes the face orientation later, so factor that out here.
            let reverse = !self.legacy_bounds && bound.flag(2) != same_sense;
            let (wid, vertex_only) = self.load_loop(bound.id_at(1)?, reverse, store)?;
            if self.entity(br)?.entity_type == "FACE_OUTER_BOUND"
                && outer_wire.is_none()
                && !vertex_only
            {
                outer_wire = Some(wid);
            } else {
                others.push((wid, vertex_only));
            }
        }
        let mut inner_wires = others;
        let outer_wire = match outer_wire {
            Some(wire) => wire,
            None if inner_wires.is_empty() => {
                return Err(invalid(format!("face #{id} has no face bounds")));
            }
            None => {
                let at = inner_wires.iter().position(|w| !w.1).unwrap_or(0);
                inner_wires.remove(at).0
            }
        };
        let inner_wires: Vec<WireId> = inner_wires.into_iter().map(|w| w.0).collect();

        let loaded = self.surface(surf_ref, 0)?;
        let trim = loaded.trim;
        let imported = !self.native || matches!(loaded.shape, Shape::Free(_));
        let mut surf: Arc<dyn Surface> = match loaded.shape {
            Shape::Free(surface) => surface,
            Shape::Analytic(desc) => {
                let domain = match infer_surface_uv(store, desc, outer_wire, &inner_wires) {
                    Ok(domain) => domain,
                    Err(_) if imported => trim.natural,
                    Err(error) => return Err(error),
                };
                Arc::new(DescriptorSurface::new(desc, domain))
            }
        };
        if imported {
            surf = Arc::new(ImportedSurface::new(surf, trim));
        }
        let fid = store.add_face(Face {
            surface: surf,
            outer_wire,
            inner_wires,
            orientation: if same_sense {
                Orientation::Forward
            } else {
                Orientation::Reversed
            },
            tolerance: self.units.tol,
        });
        self.faces.insert(id, fid);
        Ok(Oriented::forward(fid))
    }

    fn load_shell(&mut self, id: u64, store: &mut BRepStore, depth: u8) -> KernelResult<ShellId> {
        if let Some(&sid) = self.shells.get(&id) {
            return Ok(sid);
        }
        let ent = self.entity(id)?;
        let args = Args::of(ent);
        let sid = match ent.entity_type.as_str() {
            "ORIENTED_CLOSED_SHELL" | "ORIENTED_OPEN_SHELL" if depth < curves::MAX_NESTING => {
                let base = self.load_shell(args.id_at(2)?, store, depth + 1)?;
                if args.flag(3) {
                    base
                } else {
                    let shell = store.shell(base)?;
                    let closed = shell.is_closed;
                    let faces = shell.faces.iter().map(|f| f.flipped()).collect();
                    store.add_shell(Shell::new(faces, closed))
                }
            }
            kind @ ("CLOSED_SHELL" | "OPEN_SHELL") => {
                let face_refs = args.ids(1)?;
                if face_refs.is_empty() {
                    return Err(invalid(format!("shell #{id} has no faces")));
                }
                let mut faces = Vec::with_capacity(face_refs.len());
                for fr in face_refs {
                    faces.push(self.load_face(fr, store, 0)?);
                }
                if !self.native {
                    for (old, new) in orient::repair_loops(store, &mut faces)? {
                        for face in self.faces.values_mut().filter(|f| **f == old) {
                            *face = new;
                        }
                    }
                }
                store.add_shell(Shell::new(faces, kind == "CLOSED_SHELL"))
            }
            other => return Err(expected_err("CLOSED_SHELL", other, id)),
        };
        self.shells.insert(id, sid);
        Ok(sid)
    }
}

fn infer_surface_uv(
    store: &BRepStore,
    desc: SurfaceDescriptor,
    outer_wire: WireId,
    inner_wires: &[WireId],
) -> KernelResult<UvRange> {
    let mut pts = Vec::new();
    for wid in std::iter::once(&outer_wire).chain(inner_wires) {
        for oe in &store.wire(*wid)?.edges {
            let e = store.edge(oe.id)?;
            pts.push(store.vertex(e.start)?.point);
            pts.push(store.vertex(e.end)?.point);
        }
    }
    match desc {
        SurfaceDescriptor::Plane { frame } => {
            let (mut u0, mut u1) = (f64::INFINITY, f64::NEG_INFINITY);
            let (mut v0, mut v1) = (f64::INFINITY, f64::NEG_INFINITY);
            for p in pts {
                let (u, v, _) = frame.to_local_coords(p);
                u0 = u0.min(u);
                u1 = u1.max(u);
                v0 = v0.min(v);
                v1 = v1.max(v);
            }
            Ok(UvRange::new(
                ParamRange::try_new(u0, u1.max(u0 + 1e-9))?,
                ParamRange::try_new(v0, v1.max(v0 + 1e-9))?,
            ))
        }
        SurfaceDescriptor::Cylinder { frame, .. } => {
            // Semi-elliptic Steinmetz trims reach their axial extrema halfway
            // between their endpoints. At the poles the axial span is zero.
            for oe in &store.wire(outer_wire)?.edges {
                let edge = store.edge(oe.id)?;
                if let Some(curve) = edge
                    .curve
                    .as_ref()
                    .filter(|c| matches!(c.descriptor(), Some(CurveDescriptor::Ellipse { .. })))
                {
                    pts.push(curve.point(edge.range.lerp(0.5)));
                }
            }
            let (mut v0, mut v1) = (f64::INFINITY, f64::NEG_INFINITY);
            for p in pts {
                let (_, _, z) = frame.to_local_coords(p);
                v0 = v0.min(z);
                v1 = v1.max(z);
            }
            Ok(UvRange::new(
                cylinder_span(store, outer_wire, frame)?,
                ParamRange::try_new(v0, v1.max(v0 + 1e-9))?,
            ))
        }
        SurfaceDescriptor::Cone {
            frame, semi_angle, ..
        } => {
            let ca = semi_angle.cos();
            let (mut v0, mut v1) = (f64::INFINITY, f64::NEG_INFINITY);
            for p in pts {
                let (_, _, z) = frame.to_local_coords(p);
                let v = z / ca;
                v0 = v0.min(v);
                v1 = v1.max(v);
            }
            Ok(UvRange::new(
                ParamRange::try_new(0.0, TAU)?,
                ParamRange::try_new(v0, v1.max(v0 + 1e-9))?,
            ))
        }
        SurfaceDescriptor::Sphere { frame, radius } => {
            let (mut v0, mut v1) = (f64::INFINITY, f64::NEG_INFINITY);
            for p in pts {
                let (_, _, z) = frame.to_local_coords(p);
                let lat = (z / radius).clamp(-1.0, 1.0).asin();
                v0 = v0.min(lat);
                v1 = v1.max(lat);
            }
            if v1 - v0 < 1e-6 {
                v0 = -FRAC_PI_2;
                v1 = FRAC_PI_2;
            }
            Ok(UvRange::new(
                ParamRange::try_new(0.0, TAU)?,
                ParamRange::try_new(v0, v1)?,
            ))
        }
        SurfaceDescriptor::Torus { .. } => Ok(UvRange::new(
            ParamRange::try_new(0.0, TAU)?,
            ParamRange::try_new(0.0, TAU)?,
        )),
        _ => Err(KernelError::UnsupportedOperation {
            detail: "unsupported surface descriptor during STEP UV inference".to_owned(),
        }),
    }
}
