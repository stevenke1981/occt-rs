//! Analytic ISO 10303-21 STEP AP214 B-Rep reader (`MANIFOLD_SOLID_BREP` / `BREP_WITH_VOIDS` → `BRepStore`).

use std::collections::HashMap;
use std::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use occt_core::{
    Curve3d, CurveDescriptor, DescriptorCurve, DescriptorSurface, KernelError, KernelResult,
    ParamRange, RawNurbsCurve3d, RawNurbsSurface, Surface, SurfaceDescriptor, UvRange,
};
use occt_math::{Ax3, Dir3, Point3, Tolerance};
use occt_topo::{
    BRepStore, Edge, EdgeId, Face, FaceId, Orientation, Oriented, Shell, ShellId, Solid, SolidId,
    VertexId, Wire, WireId,
};

mod attrs;
mod tree;
use crate::step::{StepDocument, StepEntity, parse_step};
use crate::step_units::{Contexts, Units, invalid};
pub use tree::{
    LayerItems, StepAssemblyAttributes, StepMaterial, read_step_assembly,
    read_step_assembly_with_attributes,
};

/// Parses an analytic ISO 10303-21 STEP AP214 B-Rep solid (`MANIFOLD_SOLID_BREP` or `BREP_WITH_VOIDS`)
/// directly into a `BRepStore` using descriptor-backed evaluatable curves and surfaces.
pub fn read_step_solid(input: &str, store: &mut BRepStore) -> KernelResult<SolidId> {
    let doc = parse_step(input)?;
    if doc.is_assembly() {
        return doc
            .load_solids(store)?
            .into_iter()
            .next()
            .ok_or_else(no_solids);
    }
    load_solids(&doc, store, true)?
        .into_iter()
        .next()
        .ok_or_else(no_solids)
}

/// Loads explicit analytic solids or placed assembly occurrences in millimetres.
/// On a load error the store may contain entities created before the error.
pub fn read_step_solids(input: &str, store: &mut BRepStore) -> KernelResult<Vec<SolidId>> {
    parse_step(input)?.load_solids(store)
}

fn no_solids() -> KernelError {
    KernelError::IoFormatError {
        format: "STEP",
        detail: "no MANIFOLD_SOLID_BREP or BREP_WITH_VOIDS entity found".to_owned(),
    }
}

impl StepDocument {
    /// As [`read_step_solids`], reusing a parsed document.
    pub fn load_solids(&self, store: &mut BRepStore) -> KernelResult<Vec<SolidId>> {
        if self.is_assembly() {
            let asm = self.load_assembly(store)?;
            let (_, placed) = asm.build_compound(store)?;
            return Ok(placed.into_iter().map(|part| part.solid).collect());
        }
        let solids = load_solids(self, store, false)?;
        if solids.is_empty() {
            return Err(no_solids());
        }
        Ok(solids)
    }
}

fn load_solids(
    doc: &StepDocument,
    store: &mut BRepStore,
    first_only: bool,
) -> KernelResult<Vec<SolidId>> {
    let mut loader = StepLoader::new(doc)?;
    let mut solids = Vec::new();
    for ent in &doc.entities {
        if matches!(
            ent.entity_type.as_str(),
            "MANIFOLD_SOLID_BREP" | "BREP_WITH_VOIDS"
        ) {
            solids.push(loader.load_solid(ent, store)?);
            if first_only {
                break;
            }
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
    wires: HashMap<(u64, bool), WireId>,
    faces: HashMap<u64, FaceId>,
    shells: HashMap<u64, ShellId>,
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
        Ok(Self {
            contexts: Contexts::resolve(doc, &entities)?,
            units: Units::default(),
            entities,
            vertices: HashMap::new(),
            edges: HashMap::new(),
            // Older occt-rs files wrote every bound as forward even when the
            // stored loop was relative to a reversed surface.
            legacy_bounds: doc.header_description.contains("occt-rs")
                && !doc.entities.iter().any(|e| {
                    matches!(e.entity_type.as_str(), "FACE_BOUND" | "FACE_OUTER_BOUND")
                        && e.params.ends_with(".F.")
                }),
            wires: HashMap::new(),
            faces: HashMap::new(),
            shells: HashMap::new(),
        })
    }
    fn use_units(&mut self, units: Units) {
        if units != self.units {
            self.vertices.clear();
            self.edges.clear();
            self.wires.clear();
            self.faces.clear();
            self.shells.clear();
            self.units = units;
        }
    }
    fn face_ids(&self) -> impl Iterator<Item = (u64, FaceId)> + '_ {
        self.faces.iter().map(|(&k, &v)| (k, v))
    }

    fn load_solid(&mut self, solid: &StepEntity, store: &mut BRepStore) -> KernelResult<SolidId> {
        self.use_units(
            self.contexts
                .solids
                .get(&solid.id)
                .copied()
                .or(self.contexts.fallback)
                .unwrap_or_default(),
        );
        let args = split_top_level_args(&solid.params);
        let outer_ref = parse_ref(args.get(1).copied().unwrap_or(""))?;
        let outer_shell = self.load_shell(outer_ref, store)?;
        let mut inner_shells = Vec::new();
        if solid.entity_type == "BREP_WITH_VOIDS"
            && let Some(void_list) = args.get(2)
        {
            for r in parse_ref_list(void_list)? {
                let ent = self.entity(r)?;
                if ent.entity_type == "ORIENTED_CLOSED_SHELL" {
                    let o_args = split_top_level_args(&ent.params);
                    let shell_ref = parse_ref(o_args.get(2).copied().unwrap_or(""))?;
                    inner_shells.push(self.load_shell(shell_ref, store)?);
                } else {
                    inner_shells.push(self.load_shell(r, store)?);
                }
            }
        }
        Ok(store.add_solid(Solid::new(outer_shell, inner_shells)))
    }

    fn entity(&self, id: u64) -> KernelResult<&'a StepEntity> {
        self.entities
            .get(&id)
            .copied()
            .ok_or_else(|| KernelError::IoFormatError {
                format: "STEP",
                detail: format!("unresolved entity reference #{id}"),
            })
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
        Dir3::try_new(t[0], t[1], t[2]).ok_or_else(|| KernelError::IoFormatError {
            format: "STEP",
            detail: format!("zero-length DIRECTION #{id}"),
        })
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
        let args = split_top_level_args(&ent.params);
        let pt = self.load_point(parse_ref(args.get(1).copied().unwrap_or(""))?)?;
        let vid = store.add_vertex(pt, Tolerance::STANDARD.confusion);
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
        let args = split_top_level_args(&ent.params);
        let v_start = self.load_vertex(parse_ref(args.get(1).copied().unwrap_or(""))?, store)?;
        let v_end = self.load_vertex(parse_ref(args.get(2).copied().unwrap_or(""))?, store)?;
        let geom_ref = parse_ref(args.get(3).copied().unwrap_or(""))?;
        // OCCT normally wraps the spatial curve with one or more surface
        // pcurves. Our edges use only the explicit 3D geometry (second field).
        let geom = self.entity(geom_ref)?;
        let geom_ref = match geom.entity_type.as_str() {
            "SURFACE_CURVE" | "SEAM_CURVE" => {
                let fields = split_top_level_args(&geom.params);
                parse_ref(fields.get(1).copied().unwrap_or(""))?
            }
            _ => geom_ref,
        };
        let same_sense = args.get(4).is_none_or(|s| parse_bool(s));
        let p_start = store.vertex(v_start)?.point;
        let p_end = store.vertex(v_end)?.point;

        let (curve, range): (Arc<dyn Curve3d>, ParamRange) = if let Some(mut nurbs) =
            crate::step_nurbs::try_parse_nurbs_curve(self.entity(geom_ref)?, &self.entities)?
        {
            for p in &mut nurbs.control_points {
                *p = occt_math::Trsf::uniform_scale(self.units.mm).apply_point(*p);
            }
            let c = RawNurbsCurve3d::try_new(nurbs)?;
            let r = c.domain();
            (Arc::new(c), r)
        } else {
            let (desc, r) = self.load_edge_curve_geom(geom_ref, p_start, p_end, same_sense)?;
            (Arc::new(DescriptorCurve::new(desc, r)), r)
        };
        let eid = store.add_edge(Edge {
            start: v_start,
            end: v_end,
            curve: Some(curve),
            range,
            tolerance: Tolerance::STANDARD.confusion,
            is_degenerated: false,
        });
        self.edges.insert(id, eid);
        Ok(eid)
    }

    fn load_edge_curve_geom(
        &self,
        id: u64,
        p_start: Point3,
        p_end: Point3,
        same_sense: bool,
    ) -> KernelResult<(CurveDescriptor, ParamRange)> {
        let ent = self.entity(id)?;
        let args = split_top_level_args(&ent.params);
        match ent.entity_type.as_str() {
            "LINE" => {
                let origin = self.load_point(parse_ref(args.get(1).copied().unwrap_or(""))?)?;
                let vec_ent = self.entity(parse_ref(args.get(2).copied().unwrap_or(""))?)?;
                let v_args = split_top_level_args(&vec_ent.params);
                let mut dir = self.load_dir(parse_ref(v_args.get(1).copied().unwrap_or(""))?)?;
                let mut t0 = (p_start - origin).dot(dir.as_vec());
                let mut t1 = (p_end - origin).dot(dir.as_vec());
                if t1 < t0 {
                    dir = -dir;
                    t0 = (p_start - origin).dot(dir.as_vec());
                    t1 = (p_end - origin).dot(dir.as_vec());
                }
                Ok((
                    CurveDescriptor::Line { origin, dir },
                    ParamRange::try_new(t0, t1)?,
                ))
            }
            "CIRCLE" => {
                let mut frame = self.load_axis2(parse_ref(args.get(1).copied().unwrap_or(""))?)?;
                if !same_sense {
                    frame.y_dir = -frame.y_dir;
                    frame.z_dir = -frame.z_dir;
                }
                let radius =
                    parse_f64(args.get(2).copied().unwrap_or(""), "CIRCLE radius")? * self.units.mm;
                let range = conic_param_range(&frame, p_start, p_end, radius, radius)?;
                Ok((CurveDescriptor::Circle { frame, radius }, range))
            }
            "ELLIPSE" => {
                let mut frame = self.load_axis2(parse_ref(args.get(1).copied().unwrap_or(""))?)?;
                if !same_sense {
                    frame.y_dir = -frame.y_dir;
                    frame.z_dir = -frame.z_dir;
                }
                let major =
                    parse_f64(args.get(2).copied().unwrap_or(""), "ELLIPSE major")? * self.units.mm;
                let minor =
                    parse_f64(args.get(3).copied().unwrap_or(""), "ELLIPSE minor")? * self.units.mm;
                let range = conic_param_range(&frame, p_start, p_end, major, minor)?;
                Ok((
                    CurveDescriptor::Ellipse {
                        frame,
                        major_radius: major,
                        minor_radius: minor,
                    },
                    range,
                ))
            }
            other => Err(KernelError::UnsupportedOperation {
                detail: format!("unsupported STEP edge curve entity '{other}' (#{id})"),
            }),
        }
    }

    fn load_edge_loop(
        &mut self,
        id: u64,
        reverse: bool,
        store: &mut BRepStore,
    ) -> KernelResult<WireId> {
        if let Some(&wid) = self.wires.get(&(id, reverse)) {
            return Ok(wid);
        }
        let ent = self.entity(id)?;
        if ent.entity_type != "EDGE_LOOP" {
            return Err(expected_err("EDGE_LOOP", &ent.entity_type, id));
        }
        let args = split_top_level_args(&ent.params);
        let refs = parse_ref_list(args.get(1).copied().unwrap_or(""))?;
        let mut edges = Vec::with_capacity(refs.len());
        for r in refs {
            let oe = self.entity(r)?;
            if oe.entity_type != "ORIENTED_EDGE" {
                return Err(expected_err("ORIENTED_EDGE", &oe.entity_type, r));
            }
            let o_args = split_top_level_args(&oe.params);
            let ec_ref = parse_ref(o_args.get(3).copied().unwrap_or(""))?;
            let orient = if o_args.get(4).is_none_or(|s| parse_bool(s)) {
                Orientation::Forward
            } else {
                Orientation::Reversed
            };
            let eid = self.load_edge(ec_ref, store)?;
            edges.push(Oriented::new(eid, orient));
        }
        if reverse {
            edges.reverse();
            for edge in &mut edges {
                edge.orientation = edge.orientation.flip();
            }
        }
        let wid = store.add_wire(Wire::new(edges, true));
        self.wires.insert((id, reverse), wid);
        Ok(wid)
    }

    fn load_surface_desc(&self, id: u64) -> KernelResult<SurfaceDescriptor> {
        let ent = self.entity(id)?;
        let args = split_top_level_args(&ent.params);
        let frame = self.load_axis2(parse_ref(args.get(1).copied().unwrap_or(""))?)?;
        match ent.entity_type.as_str() {
            "PLANE" => Ok(SurfaceDescriptor::Plane { frame }),
            "CYLINDRICAL_SURFACE" => Ok(SurfaceDescriptor::Cylinder {
                frame,
                radius: parse_f64(args.get(2).copied().unwrap_or(""), "CYLINDER radius")?
                    * self.units.mm,
            }),
            "CONICAL_SURFACE" => Ok(SurfaceDescriptor::Cone {
                frame,
                ref_radius: parse_f64(args.get(2).copied().unwrap_or(""), "CONE ref_radius")?
                    * self.units.mm,
                semi_angle: parse_f64(args.get(3).copied().unwrap_or(""), "CONE semi_angle")?
                    * self.units.rad,
            }),
            "SPHERICAL_SURFACE" => Ok(SurfaceDescriptor::Sphere {
                frame,
                radius: parse_f64(args.get(2).copied().unwrap_or(""), "SPHERE radius")?
                    * self.units.mm,
            }),
            "TOROIDAL_SURFACE" => Ok(SurfaceDescriptor::Torus {
                frame,
                major_radius: parse_f64(args.get(2).copied().unwrap_or(""), "TORUS major")?
                    * self.units.mm,
                minor_radius: parse_f64(args.get(3).copied().unwrap_or(""), "TORUS minor")?
                    * self.units.mm,
            }),
            other => Err(KernelError::UnsupportedOperation {
                detail: format!("unsupported STEP surface entity '{other}' (#{id})"),
            }),
        }
    }

    fn load_face(&mut self, id: u64, store: &mut BRepStore) -> KernelResult<FaceId> {
        if let Some(&fid) = self.faces.get(&id) {
            return Ok(fid);
        }
        let ent = self.entity(id)?;
        if ent.entity_type != "ADVANCED_FACE" {
            return Err(expected_err("ADVANCED_FACE", &ent.entity_type, id));
        }
        let args = split_top_level_args(&ent.params);
        let bound_refs = parse_ref_list(args.get(1).copied().unwrap_or(""))?;
        let surf_ref = parse_ref(args.get(2).copied().unwrap_or(""))?;
        let same_sense = args.get(3).is_none_or(|s| parse_bool(s));

        let mut outer_wire = None;
        let mut inner_wires = Vec::new();
        for br in bound_refs {
            let b_ent = self.entity(br)?;
            let b_args = split_top_level_args(&b_ent.params);
            let loop_ref = parse_ref(b_args.get(1).copied().unwrap_or(""))?;
            // STEP bounds orient the loop relative to the face. Our validator
            // composes the face orientation later, so factor that out here.
            let bound_sense = b_args.get(2).is_none_or(|s| parse_bool(s));
            let reverse = !self.legacy_bounds && bound_sense != same_sense;
            let wid = self.load_edge_loop(loop_ref, reverse, store)?;
            if b_ent.entity_type == "FACE_OUTER_BOUND" && outer_wire.is_none() {
                outer_wire = Some(wid);
            } else {
                inner_wires.push(wid);
            }
        }
        let outer_wire = outer_wire
            .or_else(|| (!inner_wires.is_empty()).then(|| inner_wires.remove(0)))
            .ok_or_else(|| KernelError::IoFormatError {
                format: "STEP",
                detail: format!("ADVANCED_FACE #{id} has no face bounds"),
            })?;

        let surf: Arc<dyn Surface> = if let Some(mut nurbs) =
            crate::step_nurbs::try_parse_nurbs_surface(self.entity(surf_ref)?, &self.entities)?
        {
            for p in nurbs.control_grid.iter_mut().flatten() {
                *p = occt_math::Trsf::uniform_scale(self.units.mm).apply_point(*p);
            }
            Arc::new(RawNurbsSurface::try_new(nurbs)?)
        } else {
            let desc = self.load_surface_desc(surf_ref)?;
            let domain = infer_surface_uv(store, desc, outer_wire, &inner_wires)?;
            Arc::new(DescriptorSurface::new(desc, domain))
        };
        let fid = store.add_face(Face {
            surface: surf,
            outer_wire,
            inner_wires,
            orientation: if same_sense {
                Orientation::Forward
            } else {
                Orientation::Reversed
            },
            tolerance: Tolerance::STANDARD.confusion,
        });
        self.faces.insert(id, fid);
        Ok(fid)
    }

    fn load_shell(&mut self, id: u64, store: &mut BRepStore) -> KernelResult<ShellId> {
        if let Some(&sid) = self.shells.get(&id) {
            return Ok(sid);
        }
        let ent = self.entity(id)?;
        let is_closed = match ent.entity_type.as_str() {
            "CLOSED_SHELL" => true,
            "OPEN_SHELL" => false,
            other => return Err(expected_err("CLOSED_SHELL", other, id)),
        };
        let args = split_top_level_args(&ent.params);
        let face_refs = parse_ref_list(args.get(1).copied().unwrap_or(""))?;
        let mut faces = Vec::with_capacity(face_refs.len());
        for fr in face_refs {
            faces.push(Oriented::forward(self.load_face(fr, store)?));
        }
        let sid = store.add_shell(Shell::new(faces, is_closed));
        self.shells.insert(id, sid);
        Ok(sid)
    }
}

fn conic_param_range(
    frame: &Ax3,
    p_start: Point3,
    p_end: Point3,
    major: f64,
    minor: f64,
) -> KernelResult<ParamRange> {
    let (x0, y0, _) = frame.to_local_coords(p_start);
    let a0 = (y0 / minor).atan2(x0 / major);
    if p_start.is_equal(p_end, Tolerance::STANDARD) {
        return ParamRange::try_new(a0, a0 + TAU);
    }
    let (x1, y1, _) = frame.to_local_coords(p_end);
    let mut a1 = (y1 / minor).atan2(x1 / major);
    if a1 <= a0 {
        a1 += TAU;
    }
    ParamRange::try_new(a0, a1)
}

// A cylindrical wall bounded by two corresponding circular arcs spans only
// their sweep. Project the midpoints to avoid ambiguity across the atan2 seam.
// Split circular rims on full cylinders need the full domain.
fn cylinder_span(store: &BRepStore, wire: WireId, frame: Ax3) -> KernelResult<ParamRange> {
    let full = ParamRange::try_new(0.0, TAU)?;
    let mut arcs = Vec::new();
    for oe in &store.wire(wire)?.edges {
        let edge = store.edge(oe.id)?;
        let Some(curve) = &edge.curve else {
            continue;
        };
        if let Some(CurveDescriptor::Circle { frame: circle, .. }) = curve.descriptor() {
            if edge.start == edge.end
                || circle.z_dir.dot(frame.z_dir).abs() < 1.0 - Tolerance::STANDARD.angular
            {
                return Ok(full);
            }
            let (x, y, z) = frame.to_local_coords(curve.point(edge.range.lerp(0.5)));
            arcs.push((y.atan2(x), z, edge.range.length()));
        }
    }
    if let [(a, z0, sweep), (b, z1, other)] = arcs.as_slice() {
        let tol = Tolerance::STANDARD.confusion;
        if (z0 - z1).abs() > tol
            && (sweep - other).abs() < tol
            && (a - b).abs().min(TAU - (a - b).abs()) < tol
        {
            return ParamRange::try_new(a - 0.5 * sweep, a + 0.5 * sweep);
        }
    }
    Ok(full)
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

pub(crate) fn split_top_level_args(s: &str) -> Vec<&str> {
    let mut out = Vec::new();
    let mut depth = 0usize;
    let mut in_quote = false;
    let mut start = 0usize;
    for (i, ch) in s.char_indices() {
        match ch {
            '\'' => in_quote = !in_quote,
            '(' if !in_quote => depth += 1,
            ')' if !in_quote => depth = depth.saturating_sub(1),
            ',' if !in_quote && depth == 0 => {
                out.push(s[start..i].trim());
                start = i + 1;
            }
            _ => {}
        }
    }
    let tail = s[start..].trim();
    if !tail.is_empty() {
        out.push(tail);
    }
    out
}

pub(crate) fn parse_ref(s: &str) -> KernelResult<u64> {
    let t = s.trim();
    let num = t
        .strip_prefix('#')
        .ok_or_else(|| KernelError::IoFormatError {
            format: "STEP",
            detail: format!("expected entity ref '#id', got '{t}'"),
        })?;
    num.trim()
        .parse::<u64>()
        .map_err(|_| KernelError::IoFormatError {
            format: "STEP",
            detail: format!("invalid entity ref '{t}'"),
        })
}

pub(crate) fn parse_ref_list(s: &str) -> KernelResult<Vec<u64>> {
    let t = s.trim();
    let inner = t
        .strip_prefix('(')
        .and_then(|r| r.strip_suffix(')'))
        .ok_or_else(|| KernelError::IoFormatError {
            format: "STEP",
            detail: format!("expected reference list '(...)', got '{t}'"),
        })?;
    if inner.trim().is_empty() {
        return Ok(Vec::new());
    }
    inner.split(',').map(parse_ref).collect()
}

pub(crate) fn parse_vec3_tuple(params: &str) -> KernelResult<[f64; 3]> {
    let args = split_top_level_args(params);
    let tuple = args
        .get(1)
        .copied()
        .ok_or_else(|| KernelError::IoFormatError {
            format: "STEP",
            detail: format!("missing coordinate tuple in '{params}'"),
        })?;
    let vals = parse_f64_list(tuple)?;
    if vals.len() != 3 || vals.iter().any(|v| !v.is_finite()) {
        return Err(KernelError::IoFormatError {
            format: "STEP",
            detail: format!("expected 3 finite coordinates in '{tuple}'"),
        });
    }
    Ok([vals[0], vals[1], vals[2]])
}

pub(crate) fn parse_f64_list(s: &str) -> KernelResult<Vec<f64>> {
    let t = s.trim();
    let inner = t
        .strip_prefix('(')
        .and_then(|r| r.strip_suffix(')'))
        .ok_or_else(|| KernelError::IoFormatError {
            format: "STEP",
            detail: format!("expected numeric list '(...)', got '{t}'"),
        })?;
    if inner.trim().is_empty() {
        return Ok(Vec::new());
    }
    inner
        .split(',')
        .map(|tok| parse_f64(tok, "STEP float list"))
        .collect()
}

pub(crate) fn parse_f64(s: &str, ctx: &str) -> KernelResult<f64> {
    let v = s
        .trim()
        .parse::<f64>()
        .map_err(|_| KernelError::IoFormatError {
            format: "STEP",
            detail: format!("invalid float '{s}' in {ctx}"),
        })?;
    if !v.is_finite() {
        return Err(KernelError::IoFormatError {
            format: "STEP",
            detail: format!("non-finite float in {ctx}"),
        });
    }
    Ok(v)
}

fn parse_bool(s: &str) -> bool {
    matches!(s.trim(), ".T." | "T" | "true")
}

fn expected_err(expected: &str, actual: &str, id: u64) -> KernelError {
    KernelError::IoFormatError {
        format: "STEP",
        detail: format!("expected {expected} for #{id}, got {actual}"),
    }
}
