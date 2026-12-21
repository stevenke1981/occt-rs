use super::{
    StepNurbsFace, checked_ring, checked_surface, emit_pcurve, emit_surface, finite, lift,
};
use crate::{
    StepLengthUnit,
    step::escape_step_string,
    step_brep::{StepEmitter, finish},
    step_nurbs::format_nurbs_curve_entity,
};
use occt_core::{Curve3d, KernelError, KernelResult, NurbsCurveData, RawNurbsCurve3d, Surface};
use occt_math::{Ax3, BBox3, Tolerance, Vec3};
use occt_topo::{
    BRepStore, Edge, EdgeId, Face, FaceId, Orientation, Oriented, Shell, Solid, SolidId, VertexId,
    Wire, WireId, sew_faces, validate_solid, validate_solid_geometry,
};
use std::{
    collections::{HashMap, HashSet},
    sync::Arc,
};

mod volume;

fn invalid(detail: &str) -> KernelError {
    KernelError::InvalidTopology {
        detail: detail.into(),
    }
}

#[derive(Debug)]
struct Use<'a> {
    face: usize,
    uv: &'a NurbsCurveData,
    orientation: Orientation,
}

/// A single oriented, sewn NURBS shell with both parameter curves on each edge.
#[derive(Debug)]
pub struct SewnNurbsSolid<'a> {
    store: BRepStore,
    solid: SolidId,
    uses: HashMap<EdgeId, [Use<'a>; 2]>,
    volume: f64,
    accuracy: f64,
}

/// Sews 4–64 single-span, positive-weight surfaces with explicit UV trim rings.
/// Ring chains must be simple, nested and correctly wound, as for [StepNurbsFace].
/// Corresponding spans must match under an affine parameter map (possibly reversed).
/// Sampled normals must stay in a common hemisphere. Face pairs without
/// a shared vertex must have disjoint control-net boxes.
/// Adjacent faces must meet only on their common boundaries, and each input face
/// must be embedded. This function does not solve surface intersections.
pub fn sew_trimmed_nurbs_solid(
    faces: &[StepNurbsFace],
    tol: Tolerance,
) -> KernelResult<SewnNurbsSolid<'_>> {
    let eps = tol.confusion;
    if !(4..=64).contains(&faces.len()) || !eps.is_finite() || eps < 1e-9 {
        return Err(invalid(
            "expected 4–64 faces and a finite tolerance >= 1e-9 mm",
        ));
    }

    let mut store = BRepStore::new();
    let independent = faces
        .iter()
        .map(|face| add_face(&mut store, face, eps))
        .collect::<KernelResult<Vec<_>>>()?;
    let sewn = sew_faces(&mut store, &independent, tol)?;
    if !sewn.is_closed_manifold {
        return Err(invalid("trimmed faces have open or non-manifold edges"));
    }

    let shell = store.shell(sewn.shell)?;
    let mut matching: HashMap<EdgeId, Vec<(Use<'_>, EdgeId)>> = HashMap::new();
    let mut corners: HashMap<VertexId, Vec<(EdgeId, EdgeId)>> = HashMap::new();
    let mut vertices = vec![HashSet::new(); faces.len()];
    for (i, ((input, &source), sewn_face)) in
        faces.iter().zip(&independent).zip(&shell.faces).enumerate()
    {
        let old = store.face(source)?;
        let face = store.face(sewn_face.id)?;
        let source_wires = std::iter::once(old.outer_wire).chain(old.inner_wires.iter().copied());
        for ((wire, source_wire), ring) in wires(face).zip(source_wires).zip(rings(input)) {
            let edges = &store.wire(wire)?.edges;
            let original = &store.wire(source_wire)?.edges;
            for (j, ((edge, source_edge), uv)) in edges.iter().zip(original).zip(ring).enumerate() {
                let canonical = store.edge(edge.id)?;
                if canonical.start == canonical.end {
                    return Err(invalid("a trimmed seam collapsed to one vertex"));
                }
                let start = canonical.oriented_start(edge.orientation);
                let previous = edges[(j + edges.len() - 1) % edges.len()].id;
                corners.entry(start).or_default().push((previous, edge.id));
                vertices[i].insert(start);
                matching.entry(edge.id).or_default().push((
                    Use {
                        face: i,
                        uv,
                        orientation: edge.orientation,
                    },
                    source_edge.id,
                ));
            }
        }
    }

    let mut neighbors = vec![Vec::new(); faces.len()];
    let mut uses = HashMap::with_capacity(matching.len());
    for (edge, group) in matching {
        let [(a, x), (b, y)]: [_; 2] = group
            .try_into()
            .map_err(|_| invalid("each trimmed seam requires exactly two uses"))?;
        let relative = a.orientation.compose(b.orientation);
        let x = spatial(&store, x)?;
        let y = spatial(&store, y)?;
        if a.face == b.face || !compatible(&x, &y, relative == Orientation::Reversed, eps) {
            return Err(invalid(
                "paired trims do not match over their full spatial curves",
            ));
        }
        neighbors[a.face].push((b.face, relative.flip()));
        neighbors[b.face].push((a.face, relative.flip()));
        uses.insert(edge, [a, b]);
    }
    for corner in corners.values() {
        validate_link(corner)?;
    }
    validate_boxes(faces, &vertices, eps)?;
    let orientation = orient(&neighbors)?;

    let origin = faces[0].surface.control_grid[0][0];
    let mut signed = 0.0;
    for (of, (input, orientation)) in shell.faces.iter().zip(faces.iter().zip(&orientation)) {
        let face = store.face(of.id)?;
        let flux = volume::flux(face.surface.as_ref(), input, origin)?;
        signed += if *orientation == Orientation::Forward {
            flux
        } else {
            -flux
        };
    }
    if !signed.is_finite() || signed.abs() <= eps.powi(3) {
        return Err(invalid(
            "trimmed shell enclosure has zero or unresolved volume",
        ));
    }
    let ordered = shell
        .faces
        .iter()
        .zip(&orientation)
        .map(|(of, &orientation)| {
            Oriented::new(
                of.id,
                if signed > 0.0 {
                    orientation
                } else {
                    orientation.flip()
                },
            )
        })
        .collect();
    let outer = store.add_shell(Shell::new(ordered, true));
    let solid = store.add_solid(Solid::new(outer, Vec::new()));
    if !validate_solid(&store, solid)?.is_closed_manifold {
        return Err(invalid("trimmed shell is not consistently oriented"));
    }
    validate_solid_geometry(&store, solid, tol)?;
    Ok(SewnNurbsSolid {
        store,
        solid,
        uses,
        volume: signed.abs(),
        accuracy: eps,
    })
}

fn rings(face: &StepNurbsFace) -> impl Iterator<Item = &Vec<NurbsCurveData>> {
    std::iter::once(&face.outer).chain(&face.holes)
}

fn wires(face: &Face) -> impl Iterator<Item = WireId> + '_ {
    std::iter::once(face.outer_wire).chain(face.inner_wires.iter().copied())
}

fn normalized(data: &NurbsCurveData, reverse: bool) -> NurbsCurveData {
    let mut data = data.clone();
    let start = data.knots[0];
    let end = data.knots[data.knots.len() - 1];
    data.knots
        .iter_mut()
        .for_each(|t| *t = (*t - start) / (end - start));
    if reverse {
        data.knots.reverse();
        data.knots.iter_mut().for_each(|t| *t = 1.0 - *t);
        data.control_points.reverse();
        data.weights.reverse();
    }
    data
}

fn add_face(store: &mut BRepStore, face: &StepNurbsFace, eps: f64) -> KernelResult<FaceId> {
    let surface = checked_surface(face)?;
    check_sampled_normals(&surface)?;
    let mut wire_ids = Vec::with_capacity(face.holes.len() + 1);
    for ring in rings(face) {
        if ring.len() < 2 {
            return Err(invalid("closed solids require two or more spans per ring"));
        }
        let checked = checked_ring(ring, &surface)?;
        let mut vertices = Vec::with_capacity(ring.len());
        let mut curves = Vec::with_capacity(ring.len());
        for (uv, uv_curve) in ring.iter().zip(checked) {
            let spatial = lift::exact_curve(&face.surface, &surface, uv)
                .ok_or_else(|| invalid("a solid trim requires an exact single-span surface and UV lift of degree <= 25"))?;
            let p = uv_curve.point(uv_curve.domain().start);
            let p = surface.point(p.x, p.y);
            if !finite(p) {
                return Err(invalid("cannot evaluate trimmed shell vertex"));
            }
            vertices.push(store.add_vertex(p, eps));
            curves.push(RawNurbsCurve3d::try_new(normalized(&spatial, false))?);
        }
        let edges = curves
            .into_iter()
            .enumerate()
            .map(|(i, curve)| {
                Oriented::forward(store.add_edge(Edge {
                    start: vertices[i],
                    end: vertices[(i + 1) % vertices.len()],
                    range: curve.domain(),
                    curve: Some(Arc::new(curve)),
                    tolerance: eps,
                    is_degenerated: false,
                }))
            })
            .collect();
        wire_ids.push(store.add_wire(Wire::new(edges, true)));
    }
    let mut wire_ids = wire_ids.into_iter();
    let outer_wire = wire_ids
        .next()
        .ok_or_else(|| invalid("missing outer boundary"))?;
    Ok(store.add_face(Face {
        surface: Arc::new(surface),
        outer_wire,
        inner_wires: wire_ids.collect(),
        orientation: Orientation::Forward,
        tolerance: eps,
    }))
}

fn check_sampled_normals(surface: &impl Surface) -> KernelResult<()> {
    let range = surface.domain();
    let normal = |a, b| {
        let (u, v) = surface.d1(range.u.lerp(a), range.v.lerp(b));
        u.cross(v)
    };
    let reference = normal(0.5, 0.5);
    for i in 0..=8 {
        for j in 0..=8 {
            let candidate = normal(f64::from(i) / 8.0, f64::from(j) / 8.0);
            if !candidate.is_finite() || candidate.dot(reference) <= 0.0 {
                return Err(invalid(
                    "a trimmed surface has a sampled fold or singular normal",
                ));
            }
        }
    }
    Ok(())
}

fn spatial(store: &BRepStore, edge: EdgeId) -> KernelResult<NurbsCurveData> {
    store
        .edge(edge)?
        .curve
        .as_ref()
        .and_then(|curve| curve.nurbs_curve_data())
        .ok_or_else(|| invalid("missing lifted NURBS edge"))
}

fn compatible(a: &NurbsCurveData, b: &NurbsCurveData, reverse: bool, eps: f64) -> bool {
    let max = |v: &[f64]| v.iter().copied().fold(0.0, f64::max);
    let (aw, bw) = (max(&a.weights), max(&b.weights));
    let (m, n) = (a.degree, b.degree);
    // Multiply the homogeneous Bernstein numerators by the opposite weights.
    // After division by the product weights the difference is enclosed by the
    // convex hull of these normalized coefficients, even for differing degrees.
    (0..=m + n).all(|k| {
        let mut delta = Vec3::ZERO;
        let mut weight = 0.0;
        for i in k.saturating_sub(n)..=m.min(k) {
            let j = k - i;
            let q = if reverse { n - j } else { j };
            let w = lift::binomial(m, i)
                * lift::binomial(n, j)
                * (a.weights[i] / aw)
                * (b.weights[q] / bw);
            weight += w;
            delta = delta + (a.control_points[i] - b.control_points[q]) * w;
        }
        weight > 0.0 && (delta / weight).norm() <= eps
    })
}

fn validate_link(corners: &[(EdgeId, EdgeId)]) -> KernelResult<()> {
    let mut links: HashMap<EdgeId, Vec<EdgeId>> = HashMap::new();
    for &(a, b) in corners {
        links.entry(a).or_default().push(b);
        links.entry(b).or_default().push(a);
    }
    let mut visited = HashSet::new();
    let mut pending = vec![corners[0].0];
    while let Some(edge) = pending.pop() {
        if visited.insert(edge) {
            pending.extend(links[&edge].iter().copied());
        }
    }
    if visited.len() != links.len() || links.values().any(|adjacent| adjacent.len() != 2) {
        return Err(invalid("trimmed shell has a pinched vertex"));
    }
    Ok(())
}

fn validate_boxes(
    faces: &[StepNurbsFace],
    vertices: &[HashSet<VertexId>],
    eps: f64,
) -> KernelResult<()> {
    let bounds: Vec<_> = faces
        .iter()
        .map(|face| {
            let points = &face.surface.control_grid;
            let mut bounds = BBox3::from_point(points[0][0]);
            for &point in points.iter().flatten() {
                bounds.expand_point(point);
            }
            bounds
        })
        .collect();
    for (i, a) in bounds.iter().enumerate() {
        for (j, b) in bounds.iter().enumerate().skip(i + 1) {
            if vertices[i].is_disjoint(&vertices[j]) && a.overlaps(b, eps) {
                return Err(KernelError::InvalidTopology {
                    detail: format!(
                        "control nets of non-adjacent trimmed faces {} and {} cannot be separated",
                        i + 1,
                        j + 1
                    ),
                });
            }
        }
    }
    Ok(())
}

fn orient(neighbors: &[Vec<(usize, Orientation)>]) -> KernelResult<Vec<Orientation>> {
    let mut orientations = vec![None; neighbors.len()];
    orientations[0] = Some(Orientation::Forward);
    let mut pending = vec![(0, Orientation::Forward)];
    while let Some((i, orientation)) = pending.pop() {
        for &(j, relative) in &neighbors[i] {
            let next = orientation.compose(relative);
            match orientations[j] {
                Some(previous) if previous != next => {
                    return Err(invalid("trimmed shell is not orientable"));
                }
                Some(_) => (),
                None => {
                    orientations[j] = Some(next);
                    pending.push((j, next));
                }
            }
        }
    }
    orientations
        .into_iter()
        .collect::<Option<_>>()
        .ok_or_else(|| invalid("trimmed shell is disconnected"))
}

impl SewnNurbsSolid<'_> {
    /// Gauss quadrature estimate of volume in cubic millimetres.
    pub fn volume(&self) -> f64 {
        self.volume
    }

    /// Exports a STEP AP214 solid with one 3D edge shared by its two oriented
    /// uses. Each edge carries the original two surface parameter curves.
    pub fn write_step(&self, name: &str) -> KernelResult<String> {
        let name = escape_step_string(name);
        let mut out = StepEmitter::new(StepLengthUnit::Millimetre);
        let context = out.context_with_accuracy(self.accuracy);
        let uv_context = out.emit("(GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT() REPRESENTATION_CONTEXT('2D SPACE',''))");
        let origin = out.axis2_placement(Ax3::STANDARD);
        let shell = self
            .store
            .shell(self.store.solid(self.solid)?.outer_shell)?;
        let surfaces = shell
            .faces
            .iter()
            .map(|of| {
                let data = self
                    .store
                    .face(of.id)?
                    .surface
                    .nurbs_surface_data()
                    .ok_or_else(|| invalid("missing NURBS surface"))?;
                Ok(emit_surface(&mut out, &data))
            })
            .collect::<KernelResult<Vec<_>>>()?;
        let mut vertices = HashMap::new();
        let mut edges = HashMap::new();
        for edge_id in self.store.solid_edges(self.solid)? {
            let edge = self.store.edge(edge_id)?;
            for id in [edge.start, edge.end] {
                if let std::collections::hash_map::Entry::Vacant(item) = vertices.entry(id) {
                    let point = out.cartesian_point(self.store.vertex(id)?.point);
                    item.insert(out.emit_args(format_args!("VERTEX_POINT('',#{point})")));
                }
            }
            let spatial = spatial(&self.store, edge_id)?;
            let poles: Vec<_> = spatial
                .control_points
                .iter()
                .map(|&p| out.cartesian_point(p))
                .collect();
            let spatial = out.emit(&format_nurbs_curve_entity(&spatial, &poles));
            let [a, b] = self.uses[&edge_id].each_ref().map(|usage| {
                let uv = normalized(usage.uv, usage.orientation == Orientation::Reversed);
                emit_pcurve(&mut out, &uv, surfaces[usage.face], uv_context)
            });
            let geometry = out.emit_args(format_args!(
                "SURFACE_CURVE('',#{spatial},(#{a},#{b}),.CURVE_3D.)"
            ));
            let (start, end) = (vertices[&edge.start], vertices[&edge.end]);
            let id = out.emit_args(format_args!(
                "EDGE_CURVE('',#{start},#{end},#{geometry},.T.)"
            ));
            edges.insert(edge_id, id);
        }
        let mut faces = Vec::with_capacity(shell.faces.len());
        for (of, surface) in shell.faces.iter().zip(surfaces) {
            let face = self.store.face(of.id)?;
            let same_sense = sense(of.orientation);
            let mut bounds = Vec::new();
            for (i, wire) in wires(face).enumerate() {
                let mut oriented = Vec::new();
                for oe in &self.store.wire(wire)?.edges {
                    let edge = edges[&oe.id];
                    let orientation = sense(oe.orientation);
                    let se =
                        out.emit_args(format_args!("ORIENTED_EDGE('',*,*,#{edge},{orientation})"));
                    oriented.push(format!("#{se}"));
                }
                let edge_loop =
                    out.emit_args(format_args!("EDGE_LOOP('',({}))", oriented.join(",")));
                let kind = if i == 0 {
                    "FACE_OUTER_BOUND"
                } else {
                    "FACE_BOUND"
                };
                let bound = out.emit_args(format_args!("{kind}('',#{edge_loop},{same_sense})"));
                bounds.push(format!("#{bound}"));
            }
            let face = out.emit_args(format_args!(
                "ADVANCED_FACE('',({}),#{surface},{same_sense})",
                bounds.join(",")
            ));
            faces.push(format!("#{face}"));
        }
        let shell = out.emit_args(format_args!("CLOSED_SHELL('',({}))", faces.join(",")));
        let solid = out.emit_args(format_args!("MANIFOLD_SOLID_BREP('{name}',#{shell})"));
        out.product(context, &name, &format!("#{origin},#{solid}"), true);
        Ok(finish(out, &name))
    }
}

fn sense(orientation: Orientation) -> &'static str {
    if orientation == Orientation::Forward {
        ".T."
    } else {
        ".F."
    }
}
