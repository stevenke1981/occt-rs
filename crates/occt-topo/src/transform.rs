//! Rigid, similarity, and affine B-Rep solid transformation (`BRepBuilderAPI_Transform`).

use std::collections::HashMap;
use std::sync::Arc;

use occt_core::{KernelError, KernelResult, TransformedCurve3d, TransformedSurface};
use occt_math::Trsf;

use crate::store::BRepStore;
use crate::types::{
    Edge, EdgeId, Face, FaceId, Oriented, Shell, ShellId, Solid, SolidId, VertexId, Wire, WireId,
};

struct TransformCtx<'a> {
    trsf: &'a Trsf,
    scale_bound: f64,
    flip_face_orient: bool,
    v_map: HashMap<VertexId, VertexId>,
    e_map: HashMap<EdgeId, EdgeId>,
    w_map: HashMap<WireId, WireId>,
    f_map: HashMap<FaceId, FaceId>,
}

/// Creates a new transformed copy of `solid_id` without mutating the original topology.
///
/// Rejects singular or non-finite transforms. When `trsf.determinant() < 0` (mirror/reflection),
/// every face orientation is flipped so the shell remains outward-oriented.
pub fn transform_solid(
    store: &mut BRepStore,
    solid_id: SolidId,
    trsf: &Trsf,
) -> KernelResult<SolidId> {
    if !trsf.is_finite() {
        return Err(KernelError::InvalidParameter {
            context: "transform_solid",
            detail: "transform contains non-finite entries".to_owned(),
        });
    }
    let det = trsf.determinant();
    if !det.is_finite() || det.abs() <= 1e-15 {
        return Err(KernelError::DegenerateGeometry {
            context: "transform_solid(singular transform)",
        });
    }
    let scale_bound = trsf
        .apply_vec(occt_math::Vec3::X)
        .norm()
        .max(trsf.apply_vec(occt_math::Vec3::Y).norm())
        .max(trsf.apply_vec(occt_math::Vec3::Z).norm())
        .max(1e-12);

    let solid = store.solid(solid_id)?.clone();
    let mut ctx = TransformCtx {
        trsf,
        scale_bound,
        flip_face_orient: det < 0.0,
        v_map: HashMap::new(),
        e_map: HashMap::new(),
        w_map: HashMap::new(),
        f_map: HashMap::new(),
    };

    let new_outer = transform_shell(store, solid.outer_shell, &mut ctx)?;
    let mut new_inners = Vec::with_capacity(solid.inner_shells.len());
    for inner_id in solid.inner_shells {
        new_inners.push(transform_shell(store, inner_id, &mut ctx)?);
    }

    Ok(store.add_solid(Solid::new(new_outer, new_inners)))
}

/// Returns a new shell with every face's orientation flipped, preserving exact underlying
/// surface and curve descriptors (e.g., for constructing cavity `inner_shells`).
pub fn reverse_shell_orientation(
    store: &mut BRepStore,
    shell_id: ShellId,
) -> KernelResult<ShellId> {
    let shell = store.shell(shell_id)?.clone();
    let mut new_faces = Vec::with_capacity(shell.faces.len());
    for of in shell.faces {
        let mut face = store.face(of.id)?.clone();
        face.orientation = face.orientation.flip();
        let fid = store.add_face(face);
        new_faces.push(Oriented::new(fid, of.orientation));
    }
    Ok(store.add_shell(Shell::new(new_faces, shell.is_closed)))
}

fn transform_shell(
    store: &mut BRepStore,
    shell_id: ShellId,
    ctx: &mut TransformCtx<'_>,
) -> KernelResult<ShellId> {
    let shell = store.shell(shell_id)?.clone();
    let mut new_faces = Vec::with_capacity(shell.faces.len());
    for of in shell.faces {
        let new_fid = if let Some(&cached) = ctx.f_map.get(&of.id) {
            cached
        } else {
            let face = store.face(of.id)?.clone();
            let outer_wire = transform_wire(store, face.outer_wire, ctx)?;
            let mut inner_wires = Vec::with_capacity(face.inner_wires.len());
            for iw in face.inner_wires {
                inner_wires.push(transform_wire(store, iw, ctx)?);
            }
            let new_orient = if ctx.flip_face_orient {
                face.orientation.flip()
            } else {
                face.orientation
            };
            let created = store.add_face(Face {
                surface: Arc::new(TransformedSurface::new(face.surface, *ctx.trsf)),
                outer_wire,
                inner_wires,
                orientation: new_orient,
                tolerance: face.tolerance * ctx.scale_bound,
            });
            ctx.f_map.insert(of.id, created);
            created
        };
        new_faces.push(Oriented::new(new_fid, of.orientation));
    }
    Ok(store.add_shell(Shell::new(new_faces, shell.is_closed)))
}

fn transform_wire(
    store: &mut BRepStore,
    wire_id: WireId,
    ctx: &mut TransformCtx<'_>,
) -> KernelResult<WireId> {
    if let Some(&cached) = ctx.w_map.get(&wire_id) {
        return Ok(cached);
    }
    let wire = store.wire(wire_id)?.clone();
    let mut new_edges = Vec::with_capacity(wire.edges.len());
    for oe in wire.edges {
        let new_eid = if let Some(&cached) = ctx.e_map.get(&oe.id) {
            cached
        } else {
            let edge = store.edge(oe.id)?.clone();
            let start = map_vertex(store, edge.start, ctx)?;
            let end = map_vertex(store, edge.end, ctx)?;
            let curve = edge.curve.map(|c| {
                Arc::new(TransformedCurve3d::new(c, *ctx.trsf)) as Arc<dyn occt_core::Curve3d>
            });
            let created = store.add_edge(Edge {
                start,
                end,
                curve,
                range: edge.range,
                tolerance: edge.tolerance * ctx.scale_bound,
                is_degenerated: edge.is_degenerated,
            });
            ctx.e_map.insert(oe.id, created);
            created
        };
        new_edges.push(Oriented::new(new_eid, oe.orientation));
    }
    let created = store.add_wire(Wire::new(new_edges, wire.is_closed));
    ctx.w_map.insert(wire_id, created);
    Ok(created)
}

fn map_vertex(
    store: &mut BRepStore,
    vid: VertexId,
    ctx: &mut TransformCtx<'_>,
) -> KernelResult<VertexId> {
    if let Some(&cached) = ctx.v_map.get(&vid) {
        return Ok(cached);
    }
    let v = *store.vertex(vid)?;
    let created = store.add_vertex(ctx.trsf.apply_point(v.point), v.tolerance * ctx.scale_bound);
    ctx.v_map.insert(vid, created);
    Ok(created)
}
