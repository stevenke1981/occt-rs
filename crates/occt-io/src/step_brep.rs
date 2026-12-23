//! Analytic ISO 10303-21 STEP B-Rep writer (`MANIFOLD_SOLID_BREP` / `ADVANCED_FACE`)
//! for AP203/AP214/AP242 and faceted `POLY_LOOP` mesh reader.

use std::collections::HashMap;
use std::fmt::Write as _;

use occt_core::{CurveDescriptor, KernelError, KernelResult, SurfaceDescriptor, TriangleMesh};
use occt_math::{Ax3, Dir3, Point3, Vec3};
use occt_topo::{BRepStore, EdgeId, FaceId, Orientation, Shell, SolidId, VertexId, WireId};

use crate::step::{
    StepProtocol, escape_step_string, extract_cartesian_points, parse_step, write_step_header,
};
use crate::step_nurbs::{format_nurbs_curve_entity, format_nurbs_surface_entity};

use crate::StepLengthUnit;
mod pcurve;

#[derive(Clone, Copy)]
pub(crate) struct StepContext {
    product_ctx: u64,
    def_ctx: u64,
    pub context: u64,
}

#[derive(Clone, Copy)]
pub(crate) struct Product {
    pub definition: u64,
    pub rep: u64,
}

pub(crate) struct StepEmitter {
    unit: StepLengthUnit,
    pub(crate) protocol: StepProtocol,
    pub(crate) managed: crate::step_product::Managed,
    next_id: u64,
    pub(crate) data: String,
    vertices: HashMap<VertexId, u64>,
    edges: HashMap<EdgeId, u64>,
    pcurves: HashMap<EdgeId, Vec<u64>>,
    seams: HashMap<EdgeId, [u64; 2]>,
    pub(crate) faces: HashMap<FaceId, u64>,
}

impl StepEmitter {
    pub(crate) fn with_protocol(unit: StepLengthUnit, protocol: StepProtocol) -> Self {
        Self {
            unit,
            protocol,
            managed: Default::default(),
            next_id: 1,
            data: String::new(),
            vertices: HashMap::new(),
            edges: HashMap::new(),
            pcurves: HashMap::new(),
            seams: HashMap::new(),
            faces: HashMap::new(),
        }
    }

    pub(crate) fn next_id(&self) -> u64 {
        self.next_id
    }

    /// Continues after entities numbered below `next_id`.
    pub(crate) fn resume(&mut self, entities: &str, next_id: u64) {
        self.data.push_str(entities);
        self.next_id = next_id;
    }

    pub(crate) fn emit_args(&mut self, args: std::fmt::Arguments<'_>) -> u64 {
        let id = self.next_id;
        self.next_id += 1;
        let _ = writeln!(self.data, "#{id} = {args};");
        id
    }

    pub(crate) fn emit(&mut self, entity: &str) -> u64 {
        self.emit_args(format_args!("{entity}"))
    }

    pub(crate) fn context(&mut self) -> StepContext {
        self.context_with_accuracy(1e-7)
    }

    pub(crate) fn context_with_accuracy(&mut self, accuracy_mm: f64) -> StepContext {
        let (product_ctx, def_ctx) = self.application();

        let length = match self.unit {
            StepLengthUnit::Millimetre => {
                self.emit("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))")
            }
            StepLengthUnit::Centimetre => {
                self.emit("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.CENTI.,.METRE.))")
            }
            StepLengthUnit::Metre => self.emit("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT($,.METRE.))"),
            u => {
                let name = if u == StepLengthUnit::Inch {
                    "INCH"
                } else {
                    "FOOT"
                };
                let base = self.emit("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))");
                let factor = self.emit(&format!(
                    "LENGTH_MEASURE_WITH_UNIT({},#{base})",
                    u.millimetres()
                ));
                let dims = self.emit("DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.)");
                self.emit(&format!(
                    "(CONVERSION_BASED_UNIT('{name}',#{factor}) LENGTH_UNIT() NAMED_UNIT(#{dims}))"
                ))
            }
        };
        let accuracy = accuracy_mm / self.unit.millimetres();
        let angle = self.emit("(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.))");
        let solid_angle = self.emit("(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT())");
        let uncertainty = self.emit(&format!("UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({accuracy:.16E}),#{length},'distance_accuracy_value','')"));
        let context = self.emit(&format!("(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{uncertainty})) GLOBAL_UNIT_ASSIGNED_CONTEXT((#{length},#{angle},#{solid_angle})) REPRESENTATION_CONTEXT('','3D'))"));

        StepContext {
            product_ctx,
            def_ctx,
            context,
        }
    }

    pub(crate) fn product(
        &mut self,
        ctx: StepContext,
        name: &str,
        items: &str,
        part: bool,
    ) -> Product {
        let kind = if part {
            "ADVANCED_BREP_SHAPE_REPRESENTATION"
        } else {
            "SHAPE_REPRESENTATION"
        };
        self.product_with_representation(ctx, name, items, kind, part)
    }

    pub(crate) fn surface_product(&mut self, ctx: StepContext, name: &str, items: &str) {
        let kind = "MANIFOLD_SURFACE_SHAPE_REPRESENTATION";
        self.product_with_representation(ctx, name, items, kind, true);
    }

    pub(crate) fn product_with_representation(
        &mut self,
        ctx: StepContext,
        name: &str,
        items: &str,
        kind: &str,
        part: bool,
    ) -> Product {
        let StepContext {
            product_ctx,
            def_ctx,
            context,
        } = ctx;
        let definition = self.product_definition(name, part, product_ctx, def_ctx);
        let shape = self.emit(&format!("PRODUCT_DEFINITION_SHAPE('','',#{definition})"));
        let rep = self.emit(&format!("{kind}('',({items}),#{context})"));
        self.emit(&format!("SHAPE_DEFINITION_REPRESENTATION(#{shape},#{rep})"));
        Product { definition, rep }
    }

    pub(crate) fn emit_solid(
        &mut self,
        store: &BRepStore,
        solid_id: SolidId,
        escaped_name: &str,
    ) -> KernelResult<u64> {
        let solid = store.solid(solid_id)?;
        let outer_id = self.shell(store, store.shell(solid.outer_shell)?, false)?;
        if solid.inner_shells.is_empty() {
            Ok(self.emit(&format!(
                "MANIFOLD_SOLID_BREP('{escaped_name}',#{outer_id})"
            )))
        } else {
            let mut voids = Vec::with_capacity(solid.inner_shells.len());
            for &inner in &solid.inner_shells {
                // The void shell is written facing out of the void, as Open
                // CASCADE does, and the oriented shell turns it around.
                let sid = self.shell(store, store.shell(inner)?, true)?;
                let os = self.emit(&format!("ORIENTED_CLOSED_SHELL('',*,#{sid},.F.)"));
                voids.push(format!("#{os}"));
            }
            Ok(self.emit(&format!(
                "BREP_WITH_VOIDS('{escaped_name}',#{outer_id},({}))",
                voids.join(",")
            )))
        }
    }

    pub(crate) fn cartesian_point(&mut self, p: Point3) -> u64 {
        let mm = self.unit.millimetres();
        self.emit_args(format_args!(
            "CARTESIAN_POINT('',({:.16E},{:.16E},{:.16E}))",
            p.x / mm,
            p.y / mm,
            p.z / mm
        ))
    }

    fn direction(&mut self, d: Dir3) -> u64 {
        let v = d.as_vec();
        self.emit_args(format_args!(
            "DIRECTION('',({:.16E},{:.16E},{:.16E}))",
            v.x, v.y, v.z
        ))
    }

    pub(crate) fn axis2_placement(&mut self, frame: Ax3) -> u64 {
        let pt = self.cartesian_point(frame.origin);
        let z = self.direction(frame.z_dir);
        let x = self.direction(frame.x_dir);
        self.emit_args(format_args!("AXIS2_PLACEMENT_3D('',#{pt},#{z},#{x})"))
    }

    fn vertex_point(&mut self, store: &BRepStore, vid: VertexId) -> KernelResult<u64> {
        if let Some(&id) = self.vertices.get(&vid) {
            return Ok(id);
        }
        let pt = store.vertex(vid)?.point;
        let cp = self.cartesian_point(pt);
        let vp = self.emit(&format!("VERTEX_POINT('',#{cp})"));
        self.vertices.insert(vid, vp);
        Ok(vp)
    }

    pub(crate) fn edge_curve(
        &mut self,
        store: &BRepStore,
        eid: EdgeId,
    ) -> KernelResult<Option<u64>> {
        let edge = store.edge(eid)?;
        if edge.is_degenerated {
            return Ok(None);
        }
        if let Some(&id) = self.edges.get(&eid) {
            return Ok(Some(id));
        }
        let v_start = self.vertex_point(store, edge.start)?;
        let v_end = self.vertex_point(store, edge.end)?;
        let curve = edge
            .curve
            .as_ref()
            .ok_or_else(|| KernelError::UnsupportedOperation {
                detail: format!(
                    "non-degenerate edge {eid:?} has no analytic curve for STEP export"
                ),
            })?;
        let geom_id = match curve.descriptor() {
            Some(CurveDescriptor::Line { origin, dir }) => {
                let pt = self.cartesian_point(origin);
                let d = self.direction(dir);
                let vec = self.emit(&format!("VECTOR('',#{d},1.0)"));
                self.emit(&format!("LINE('',#{pt},#{vec})"))
            }
            Some(CurveDescriptor::Circle { frame, radius }) => {
                let ax = self.axis2_placement(frame);
                let radius = radius / self.unit.millimetres();
                self.emit(&format!("CIRCLE('',#{ax},{radius:.16E})"))
            }
            Some(CurveDescriptor::Ellipse {
                frame,
                major_radius,
                minor_radius,
            }) => {
                let ax = self.axis2_placement(frame);
                let major_radius = major_radius / self.unit.millimetres();
                let minor_radius = minor_radius / self.unit.millimetres();
                self.emit(&format!(
                    "ELLIPSE('',#{ax},{major_radius:.16E},{minor_radius:.16E})"
                ))
            }
            _ => {
                if let Some(nurbs) = curve.nurbs_curve_data() {
                    let cp_ids: Vec<u64> = nurbs
                        .control_points
                        .iter()
                        .map(|&p| self.cartesian_point(p))
                        .collect();
                    let body = format_nurbs_curve_entity(&nurbs, &cp_ids);
                    self.emit(&body)
                } else {
                    return Err(KernelError::UnsupportedOperation {
                        detail: format!(
                            "edge {eid:?} uses a curve without an analytic or NURBS STEP AP214 representation"
                        ),
                    });
                }
            }
        };
        if let Some([first, second]) = self.seams.remove(&eid) {
            let seam = self.emit(&format!(
                "SEAM_CURVE('',#{geom_id},(#{first},#{second}),.CURVE_3D.)"
            ));
            let ec = self.emit(&format!("EDGE_CURVE('',#{v_start},#{v_end},#{seam},.T.)"));
            self.edges.insert(eid, ec);
            return Ok(Some(ec));
        }
        let geom_id = match self.pcurves.remove(&eid) {
            Some(pcurves) if !pcurves.is_empty() => {
                let refs: Vec<String> = pcurves.iter().map(|id| format!("#{id}")).collect();
                self.emit(&format!(
                    "SURFACE_CURVE('',#{geom_id},({}),.CURVE_3D.)",
                    refs.join(",")
                ))
            }
            _ => geom_id,
        };
        let ec = self.emit(&format!(
            "EDGE_CURVE('',#{v_start},#{v_end},#{geom_id},.T.)"
        ));
        self.edges.insert(eid, ec);
        Ok(Some(ec))
    }

    fn edge_loop(&mut self, store: &BRepStore, wid: WireId) -> KernelResult<u64> {
        let wire = store.wire(wid)?;
        let mut refs = Vec::with_capacity(wire.edges.len());
        for oe in &wire.edges {
            let Some(ec_id) = self.edge_curve(store, oe.id)? else {
                continue;
            };
            let flag = if oe.orientation == Orientation::Forward {
                ".T."
            } else {
                ".F."
            };
            let oe_id = self.emit(&format!("ORIENTED_EDGE('',*,*,#{ec_id},{flag})"));
            refs.push(format!("#{oe_id}"));
        }
        if refs.is_empty() {
            // A loop that is only a pole or an apex, as on a whole sphere.
            let edge = wire
                .edges
                .first()
                .ok_or_else(|| KernelError::InvalidTopology {
                    detail: format!("wire {wid:?} has no edges for STEP export"),
                })?;
            let vertex = self.vertex_point(store, store.edge(edge.id)?.start)?;
            return Ok(self.emit(&format!("VERTEX_LOOP('',#{vertex})")));
        }
        Ok(self.emit(&format!("EDGE_LOOP('',({}))", refs.join(","))))
    }

    fn surface(&mut self, desc: SurfaceDescriptor) -> KernelResult<u64> {
        let id = match desc {
            SurfaceDescriptor::Plane { frame } => {
                let ax = self.axis2_placement(frame);
                self.emit(&format!("PLANE('',#{ax})"))
            }
            SurfaceDescriptor::Cylinder { frame, radius } => {
                let ax = self.axis2_placement(frame);
                let radius = radius / self.unit.millimetres();
                self.emit(&format!("CYLINDRICAL_SURFACE('',#{ax},{radius:.16E})"))
            }
            SurfaceDescriptor::Cone {
                mut frame,
                ref_radius,
                mut semi_angle,
            } => {
                // STEP requires a positive angle. Reversing the axis and y keeps
                // the same surface and the same du x dv normal.
                if semi_angle < 0.0 {
                    frame.y_dir = -frame.y_dir;
                    frame.z_dir = -frame.z_dir;
                    semi_angle = -semi_angle;
                }
                let ax = self.axis2_placement(frame);
                let ref_radius = ref_radius / self.unit.millimetres();
                self.emit(&format!(
                    "CONICAL_SURFACE('',#{ax},{ref_radius:.16E},{semi_angle:.16E})"
                ))
            }
            SurfaceDescriptor::Sphere { frame, radius } => {
                let ax = self.axis2_placement(frame);
                let radius = radius / self.unit.millimetres();
                self.emit(&format!("SPHERICAL_SURFACE('',#{ax},{radius:.16E})"))
            }
            SurfaceDescriptor::Torus {
                frame,
                major_radius,
                minor_radius,
            } => {
                let ax = self.axis2_placement(frame);
                let major_radius = major_radius / self.unit.millimetres();
                let minor_radius = minor_radius / self.unit.millimetres();
                self.emit(&format!(
                    "TOROIDAL_SURFACE('',#{ax},{major_radius:.16E},{minor_radius:.16E})"
                ))
            }
            _ => {
                return Err(KernelError::UnsupportedOperation {
                    detail: "unsupported analytic surface descriptor for STEP export".to_owned(),
                });
            }
        };
        Ok(id)
    }

    /// `turned` writes every face with the opposite sense.
    pub(crate) fn shell(
        &mut self,
        store: &BRepStore,
        shell: &Shell,
        turned: bool,
    ) -> KernelResult<u64> {
        let mut surfaces = self.ellipse_pcurves(store, shell)?;
        self.sphere_seams(store, shell, &mut surfaces)?;
        let mut face_refs = Vec::with_capacity(shell.faces.len());
        for of in &shell.faces {
            let face = store.face(of.id)?;
            // Turning a face reverses its normal and its loops together.
            let sense = of.orientation.compose(face.orientation);
            let same_sense = match (sense, turned) {
                (Orientation::Forward, false) | (Orientation::Reversed, true) => ".T.",
                _ => ".F.",
            };
            let outer_loop = self.edge_loop(store, face.outer_wire)?;
            let mut bounds = vec![format!(
                "#{}",
                self.emit(&format!("FACE_OUTER_BOUND('',#{outer_loop},{same_sense})"))
            )];
            for &iw in &face.inner_wires {
                let inner_loop = self.edge_loop(store, iw)?;
                bounds.push(format!(
                    "#{}",
                    self.emit(&format!("FACE_BOUND('',#{inner_loop},{same_sense})"))
                ));
            }
            let surf_id = if let Some(&id) = surfaces.get(&of.id) {
                id
            } else if let Some(desc) = face.surface.descriptor() {
                self.surface(desc)?
            } else if let Some(nurbs) = face.surface.spline_form() {
                let grid_ids: Vec<Vec<u64>> = nurbs
                    .control_grid
                    .iter()
                    .map(|row| row.iter().map(|&p| self.cartesian_point(p)).collect())
                    .collect();
                let body = format_nurbs_surface_entity(&nurbs, &grid_ids);
                self.emit(&body)
            } else {
                return Err(KernelError::UnsupportedOperation {
                    detail: format!(
                        "face {:?} uses a surface without an analytic or NURBS STEP AP214 representation",
                        of.id
                    ),
                });
            };
            let fid = self.emit(&format!(
                "ADVANCED_FACE('',({}),#{surf_id},{same_sense})",
                bounds.join(",")
            ));
            self.faces.insert(of.id, fid);
            face_refs.push(format!("#{fid}"));
        }
        let kind = if shell.is_closed {
            "CLOSED_SHELL"
        } else {
            "OPEN_SHELL"
        };
        Ok(self.emit(&format!("{kind}('',({}))", face_refs.join(","))))
    }
}

/// Exports an analytic B-Rep solid as a STEP AP214 `MANIFOLD_SOLID_BREP`
/// (or `BREP_WITH_VOIDS` when the solid contains inner cavity shells).
pub fn write_step_solid(
    store: &BRepStore,
    solid_id: SolidId,
    model_name: &str,
) -> KernelResult<String> {
    write_step_solid_with_protocol(store, solid_id, model_name, StepProtocol::DEFAULT)
}

/// Exports an analytic B-Rep solid using the requested STEP protocol.
pub fn write_step_solid_with_protocol(
    store: &BRepStore,
    solid_id: SolidId,
    model_name: &str,
    protocol: StepProtocol,
) -> KernelResult<String> {
    write_step_solids_with_protocol(store, &[solid_id], model_name, protocol)
}

/// Writes explicit world-space solids in order without assembly metadata.
pub fn write_step_solids(
    store: &BRepStore,
    solids: &[SolidId],
    model_name: &str,
) -> KernelResult<String> {
    write_step_solids_in_unit(store, solids, model_name, StepLengthUnit::Millimetre)
}

/// Writes explicit world-space solids using the requested STEP protocol.
pub fn write_step_solids_with_protocol(
    store: &BRepStore,
    solids: &[SolidId],
    model_name: &str,
    protocol: StepProtocol,
) -> KernelResult<String> {
    write_step_solids_in_unit_with_protocol(
        store,
        solids,
        model_name,
        StepLengthUnit::Millimetre,
        protocol,
    )
}

/// Converts kernel millimetres to the requested STEP length unit.
pub fn write_step_solids_in_unit(
    store: &BRepStore,
    solids: &[SolidId],
    model_name: &str,
    unit: StepLengthUnit,
) -> KernelResult<String> {
    write_step_solids_in_unit_with_protocol(store, solids, model_name, unit, StepProtocol::DEFAULT)
}

/// Converts kernel millimetres to the requested unit and STEP protocol.
pub fn write_step_solids_in_unit_with_protocol(
    store: &BRepStore,
    solids: &[SolidId],
    model_name: &str,
    unit: StepLengthUnit,
    protocol: StepProtocol,
) -> KernelResult<String> {
    if solids.is_empty() {
        return Err(KernelError::InvalidParameter {
            context: "write_step_solids",
            detail: "at least one solid is required".into(),
        });
    }
    let name = if model_name.trim().is_empty() {
        "occt_rs_solid".to_owned()
    } else {
        escape_step_string(model_name.trim())
    };
    let mut emitter = StepEmitter::with_protocol(unit, protocol);
    let mut roots = Vec::with_capacity(solids.len());
    for &solid_id in solids {
        roots.push(emitter.emit_solid(store, solid_id, &name)?);
    }
    let context = emitter.context();
    for id in roots {
        emitter.product(context, &name, &format!("#{id}"), true);
    }
    Ok(finish(emitter, &name))
}

pub(crate) fn finish(mut emitter: StepEmitter, name: &str) -> String {
    emitter.product_management();
    let protocol = emitter.protocol;
    let description = format!("occt-rs analytic B-Rep STEP {protocol} export");
    let mut out = String::new();
    write_step_header(&mut out, name, &description, protocol);
    out.push_str(&emitter.data);
    let _ = writeln!(out, "ENDSEC;");
    let _ = writeln!(out, "END-ISO-10303-21;");
    out
}

/// Parses faceted `CARTESIAN_POINT` + `POLY_LOOP` entities from a STEP document into a `TriangleMesh`.
pub fn read_step_faceted_mesh(input: &str) -> KernelResult<TriangleMesh> {
    let doc = parse_step(input)?;
    let index = doc.entities.iter().map(|e| (e.id, e)).collect();
    let contexts = crate::step_units::Contexts::resolve(&doc, &index)?;
    if contexts.fallback.is_none() && contexts.reps.values().any(|u| u.mm != 1.) {
        return Err(crate::step_units::invalid(
            "mixed-unit faceted STEP is unsupported",
        ));
    }
    let mm = contexts.fallback.unwrap_or_default().mm;
    let mut point_map: HashMap<u64, Point3> = HashMap::new();
    for ent in &doc.entities {
        if ent.entity_type != "CARTESIAN_POINT" {
            continue;
        }
        if let Some((open, close)) = ent
            .params
            .rfind('(')
            .zip(ent.params.rfind(')'))
            .filter(|(a, b)| a < b)
        {
            let coords: Vec<f64> = ent.params[open + 1..close]
                .split(',')
                .filter_map(|v| v.trim().parse::<f64>().ok())
                .collect();
            if coords.len() == 3 && coords.iter().all(|v| v.is_finite()) {
                point_map.insert(
                    ent.id,
                    Point3::new(coords[0] * mm, coords[1] * mm, coords[2] * mm),
                );
            }
        }
    }

    let mut positions = Vec::new();
    let mut normals = Vec::new();
    let mut indices = Vec::new();

    for ent in &doc.entities {
        if ent.entity_type != "POLY_LOOP" {
            continue;
        }
        let (Some(open), Some(close)) = (ent.params.rfind('('), ent.params.rfind(')')) else {
            continue;
        };
        if open >= close {
            continue;
        }
        let mut loop_pts = Vec::new();
        for tok in ent.params[open + 1..close].split(',') {
            let trimmed = tok.trim();
            if let Some(id_str) = trimmed.strip_prefix('#') {
                let id = id_str
                    .parse::<u64>()
                    .map_err(|_| KernelError::IoFormatError {
                        format: "STEP",
                        detail: format!("invalid POLY_LOOP point ref '{trimmed}'"),
                    })?;
                let pt = point_map
                    .get(&id)
                    .copied()
                    .ok_or_else(|| KernelError::IoFormatError {
                        format: "STEP",
                        detail: format!("unresolved CARTESIAN_POINT #{id}"),
                    })?;
                loop_pts.push(pt);
            }
        }
        if loop_pts.len() < 3 {
            continue;
        }
        let base = u32::try_from(positions.len()).map_err(|_| KernelError::IoFormatError {
            format: "STEP",
            detail: "vertex count exceeds u32::MAX".to_owned(),
        })?;
        let n = Dir3::try_from_vec((loop_pts[1] - loop_pts[0]).cross(loop_pts[2] - loop_pts[0]))
            .map(Dir3::as_vec)
            .unwrap_or(Vec3::Z);
        for p in &loop_pts {
            positions.push(*p);
            normals.push(n);
        }
        for k in 1..(loop_pts.len() - 1) {
            indices.push([base, base + k as u32, base + k as u32 + 1]);
        }
    }

    if indices.is_empty() && !extract_cartesian_points(&doc).is_empty() {
        return Err(KernelError::IoFormatError {
            format: "STEP",
            detail: "no POLY_LOOP entities found for faceted mesh import".to_owned(),
        });
    }

    Ok(TriangleMesh {
        positions,
        normals,
        indices,
    })
}
