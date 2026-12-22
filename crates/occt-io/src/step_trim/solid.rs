use super::bezier::{HCurve, KNOT_TOL, SurfaceBezierGrid, subcurve_bezier};
use super::{
    StepNurbsFace, checked_ring, checked_surface, emit_pcurve, emit_surface, finite, lift,
    valid_weight,
};
use crate::{
    StepLengthUnit,
    step::{StepProtocol, escape_step_string},
    step_brep::{StepEmitter, finish},
    step_nurbs::format_nurbs_curve_entity,
};
use occt_core::{Curve3d, KernelError, KernelResult, NurbsCurveData, RawNurbsCurve3d, Surface};
use occt_math::{Ax3, Tolerance, Vec3};
use occt_topo::{
    BRepStore, Edge, EdgeId, Face, FaceId, Orientation, Oriented, Shell, Solid, SolidId, VertexId,
    Wire, WireId, sew_faces, validate_solid, validate_solid_geometry,
};
use std::{
    collections::{HashMap, HashSet},
    sync::Arc,
};

mod intersect;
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
    adjacent_intersections_checked: bool,
}

/// Sews 4–64 single-span or multi-span, positive-weight surfaces with explicit UV trim rings.
/// Ring chains must be simple, nested and correctly wound, as for [StepNurbsFace].
/// Corresponding seam curves must match across `[0, 1]` (possibly reversed), even when their
/// underlying surface knot partitions or lifted degrees differ.
/// Whole-surface and active subdivided Bézier sub-patch normals must stay in a common hemisphere.
/// Subdivided active control hulls guard against non-adjacent overlap, non-local self-intersection,
/// and adjacent face intersections away from shared seam collars.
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
    let mut grids = Vec::with_capacity(faces.len());
    let mut independent = Vec::with_capacity(faces.len());
    for face in faces {
        let surface = checked_surface(face)?;
        let grid = SurfaceBezierGrid::from_nurbs(&face.surface)?;
        let face_id = add_face(&mut store, face, surface, &grid, eps)?;
        grids.push(grid);
        independent.push(face_id);
    }
    let sewn = sew_faces(&mut store, &independent, tol)?;
    if !sewn.is_closed_manifold {
        return Err(invalid("trimmed faces have open or non-manifold edges"));
    }

    let shell = store.shell(sewn.shell)?;
    let mut matching: HashMap<EdgeId, Vec<(Use<'_>, EdgeId)>> = HashMap::new();
    let mut corners: HashMap<VertexId, Vec<(EdgeId, EdgeId)>> = HashMap::new();
    let mut vertices = vec![HashSet::new(); faces.len()];
    let mut face_edges: Vec<Vec<intersect::TrimEdgeRef<'_>>> =
        (0..faces.len()).map(|_| Vec::new()).collect();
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
                let end = canonical.oriented_end(edge.orientation);
                let previous = edges[(j + edges.len() - 1) % edges.len()].id;
                corners.entry(start).or_default().push((previous, edge.id));
                vertices[i].insert(start);
                face_edges[i].push(intersect::TrimEdgeRef {
                    edge: edge.id,
                    start,
                    end,
                    uv,
                });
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
    intersect::validate(&grids, &face_edges, &vertices, eps)?;
    let orientation = orient(&neighbors)?;

    let origin = faces[0].surface.control_grid[0][0];
    let mut signed = 0.0;
    for (input, (grid, orientation)) in faces.iter().zip(grids.iter().zip(&orientation)) {
        let flux = volume::flux(grid, input, origin)?;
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
        adjacent_intersections_checked: true,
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

fn add_face(
    store: &mut BRepStore,
    face: &StepNurbsFace,
    surface: occt_core::RawNurbsSurface,
    grid: &SurfaceBezierGrid,
    eps: f64,
) -> KernelResult<FaceId> {
    let mut wire_ids = Vec::with_capacity(face.holes.len() + 1);
    for ring in rings(face) {
        if ring.len() < 2 {
            return Err(invalid("closed solids require two or more spans per ring"));
        }
        let checked = checked_ring(ring, &surface)?;
        let mut vertices = Vec::with_capacity(ring.len());
        let mut curves = Vec::with_capacity(ring.len());
        for (uv, uv_curve) in ring.iter().zip(checked) {
            let spatial = lift::exact_multispan(grid, &face.surface, uv, eps)?;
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

fn spatial(store: &BRepStore, edge: EdgeId) -> KernelResult<NurbsCurveData> {
    store
        .edge(edge)?
        .curve
        .as_ref()
        .and_then(|curve| curve.nurbs_curve_data())
        .ok_or_else(|| invalid("missing lifted NURBS edge"))
}

fn compatible(a: &NurbsCurveData, b: &NurbsCurveData, reverse: bool, eps: f64) -> bool {
    // Fast zero-allocation path when both edges are single-span Bézier curves.
    if a.control_points.len() == a.degree + 1 && b.control_points.len() == b.degree + 1 {
        let max = |v: &[f64]| v.iter().copied().fold(0.0, f64::max);
        let (aw, bw) = (max(&a.weights), max(&b.weights));
        let (m, n) = (a.degree, b.degree);
        return (0..=m + n).all(|k| {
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
        });
    }

    // General multi-span compatibility: map both curves to [0, 1], form the
    // sorted union of internal knots, extract matching Bézier sub-curves, and
    // verify the homogeneous Bernstein difference bound on every sub-interval.
    let an = normalized(a, false);
    let bn = normalized(b, reverse);
    let aw = an.weights.iter().copied().fold(0.0_f64, f64::max);
    let bw = bn.weights.iter().copied().fold(0.0_f64, f64::max);
    if !valid_weight(aw) || !valid_weight(bw) {
        return false;
    }
    let mut cuts = vec![0.0, 1.0];
    for &t in an.knots.iter().chain(&bn.knots) {
        if t > 0.0 && t < 1.0 {
            cuts.push(t);
        }
    }
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let mut merged = Vec::with_capacity(cuts.len());
    for t in cuts {
        if let Some(&prev) = merged.last() {
            if t - prev <= KNOT_TOL {
                continue;
            }
        }
        merged.push(t);
    }
    if merged.last().copied() != Some(1.0) {
        if let Some(slot) = merged.last_mut() {
            *slot = 1.0;
        }
    }
    for window in merged.windows(2) {
        let (s0, s1) = (window[0], window[1]);
        if s1 <= s0 {
            continue;
        }
        let (Ok(ca), Ok(cb)) = (
            subcurve_bezier(&an, s0, s1, aw),
            subcurve_bezier(&bn, s0, s1, bw),
        ) else {
            return false;
        };
        if !bezier_pair_close(&ca, &cb, eps, 0) {
            return false;
        }
    }
    true
}

fn bezier_pair_close(a: &HCurve, b: &HCurve, eps: f64, depth: u8) -> bool {
    let aw = a.as_slice().iter().map(|p| p.w).fold(0.0_f64, f64::max);
    let bw = b.as_slice().iter().map(|p| p.w).fold(0.0_f64, f64::max);
    if !valid_weight(aw) || !valid_weight(bw) {
        return false;
    }
    let (m, n) = (a.degree, b.degree);
    let hull_ok = (0..=m + n).all(|k| {
        let mut delta = Vec3::ZERO;
        let mut weight = 0.0;
        for (i, &hp_a) in a
            .poles
            .iter()
            .enumerate()
            .take(m.min(k) + 1)
            .skip(k.saturating_sub(n))
        {
            let j = k - i;
            let pa = hp_a.project_unchecked();
            let pb = b.poles[j].project_unchecked();
            let w =
                lift::binomial(m, i) * lift::binomial(n, j) * (hp_a.w / aw) * (b.poles[j].w / bw);
            weight += w;
            delta = delta + (pa - pb) * w;
        }
        weight > 0.0 && (delta / weight).norm() <= eps
    });
    if hull_ok {
        return true;
    }
    // Reject promptly if any endpoint or midpoint already violates eps;
    // otherwise bisect to tighten a conservative Bernstein difference hull.
    let mid = a.start.midpoint(a.end);
    for t in [a.start, mid, a.end] {
        let (Some(pa), Some(pb)) = (a.eval_point(t), b.eval_point(t)) else {
            return false;
        };
        if pa.distance(pb) > eps {
            return false;
        }
    }
    if depth >= 6 {
        return false;
    }
    let (al, ar) = a.split_half();
    let (bl, br) = b.split_half();
    bezier_pair_close(&al, &bl, eps, depth + 1) && bezier_pair_close(&ar, &br, eps, depth + 1)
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

    /// True when subdivided Bézier control-hull guards checked adjacent faces
    /// for intersections away from shared seam collars.
    pub fn adjacent_intersections_checked(&self) -> bool {
        self.adjacent_intersections_checked
    }

    /// Exports a STEP AP214 solid with one 3D edge shared by its two oriented
    /// uses. Each edge carries the original two surface parameter curves.
    pub fn write_step(&self, name: &str) -> KernelResult<String> {
        self.write_step_with_protocol(name, StepProtocol::DEFAULT)
    }

    /// Exports the same NURBS solid using the requested STEP protocol.
    pub fn write_step_with_protocol(
        &self,
        name: &str,
        protocol: StepProtocol,
    ) -> KernelResult<String> {
        let name = escape_step_string(name);
        let mut out = StepEmitter::with_protocol(StepLengthUnit::Millimetre, protocol);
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

#[cfg(test)]
mod tests;
