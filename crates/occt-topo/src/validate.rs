//! Topological consistency and manifold validation (`BRepCheck_*` equivalent).

use std::collections::{HashMap, HashSet};

use occt_core::{KernelError, KernelResult};
use occt_math::Tolerance;

use crate::store::BRepStore;
use crate::types::{EdgeId, Orientation, ShellId, SolidId, VertexId, WireId};

/// Summary produced by [`validate_solid`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TopologyReport {
    pub vertex_count: usize,
    pub edge_count: usize,
    pub face_count: usize,
    pub euler_characteristic: i64,
    pub is_closed_manifold: bool,
    pub open_edges: usize,
    pub non_manifold_edges: usize,
}

/// Validates wire closure, manifold edge pairing, and Euler-Poincaré characteristic `V - E + F`
/// across both the outer shell and any inner cavity shells.
pub fn validate_solid(store: &BRepStore, solid_id: SolidId) -> KernelResult<TopologyReport> {
    let solid = store.solid(solid_id)?;
    let mut vertices: HashSet<VertexId> = HashSet::new();
    let mut non_degen_edges: HashSet<EdgeId> = HashSet::new();
    let mut edge_uses: HashMap<EdgeId, (usize, usize)> = HashMap::new();
    let mut face_count = 0usize;
    let mut all_closed = true;

    let outer = validate_shell_into(
        store,
        solid.outer_shell,
        &mut vertices,
        &mut non_degen_edges,
        &mut edge_uses,
    )?;
    face_count += outer.0;
    all_closed &= outer.1;

    for &inner_shell_id in &solid.inner_shells {
        let inner = validate_shell_into(
            store,
            inner_shell_id,
            &mut vertices,
            &mut non_degen_edges,
            &mut edge_uses,
        )?;
        face_count += inner.0;
        all_closed &= inner.1;
    }

    let mut open_edges = 0usize;
    let mut non_manifold_edges = 0usize;
    for &(fwd, rev) in edge_uses.values() {
        let total = fwd + rev;
        if total == 1 {
            open_edges += 1;
        } else if !(total == 2 && fwd == 1 && rev == 1) {
            non_manifold_edges += 1;
        }
    }

    let vertex_count = vertices.len();
    let edge_count = non_degen_edges.len();
    let euler_characteristic = vertex_count as i64 - edge_count as i64 + face_count as i64;
    let is_closed_manifold = all_closed && open_edges == 0 && non_manifold_edges == 0;

    Ok(TopologyReport {
        vertex_count,
        edge_count,
        face_count,
        euler_characteristic,
        is_closed_manifold,
        open_edges,
        non_manifold_edges,
    })
}

/// Checks that every non-degenerate edge with a 3D curve matches its start/end vertices within `tol`.
pub fn validate_solid_geometry(
    store: &BRepStore,
    solid_id: SolidId,
    tol: Tolerance,
) -> KernelResult<()> {
    for edge_id in store.solid_edges(solid_id)? {
        let edge = store.edge(edge_id)?;
        if edge.is_degenerated {
            continue;
        }
        let Some(curve) = &edge.curve else {
            continue;
        };
        let p_start = store.vertex(edge.start)?.point;
        let p_end = store.vertex(edge.end)?.point;
        let c_start = curve.point(edge.range.start);
        let c_end = curve.point(edge.range.end);
        let max_tol = tol.confusion.max(edge.tolerance);
        if c_start.distance(p_start) > max_tol || c_end.distance(p_end) > max_tol {
            return Err(KernelError::InvalidTopology {
                detail: format!(
                    "edge {:?} curve endpoints diverge from vertices (start_err={:.3e}, end_err={:.3e}, tol={:.3e})",
                    edge_id,
                    c_start.distance(p_start),
                    c_end.distance(p_end),
                    max_tol,
                ),
            });
        }
    }
    Ok(())
}

fn validate_shell_into(
    store: &BRepStore,
    shell_id: ShellId,
    vertices: &mut HashSet<VertexId>,
    non_degen_edges: &mut HashSet<EdgeId>,
    edge_uses: &mut HashMap<EdgeId, (usize, usize)>,
) -> KernelResult<(usize, bool)> {
    let shell = store.shell(shell_id)?;
    for oriented_face in &shell.faces {
        let face = store.face(oriented_face.id)?;
        let face_orientation = oriented_face.orientation.compose(face.orientation);
        validate_wire(
            store,
            face.outer_wire,
            face_orientation,
            vertices,
            non_degen_edges,
            edge_uses,
        )?;
        for &inner_wire in &face.inner_wires {
            validate_wire(
                store,
                inner_wire,
                face_orientation,
                vertices,
                non_degen_edges,
                edge_uses,
            )?;
        }
    }
    Ok((shell.faces.len(), shell.is_closed))
}

fn validate_wire(
    store: &BRepStore,
    wire_id: WireId,
    face_orientation: Orientation,
    vertices: &mut HashSet<VertexId>,
    non_degen_edges: &mut HashSet<EdgeId>,
    edge_uses: &mut HashMap<EdgeId, (usize, usize)>,
) -> KernelResult<()> {
    let wire = store.wire(wire_id)?;
    if wire.edges.is_empty() {
        return Err(KernelError::InvalidTopology {
            detail: "wire contains no edges".to_owned(),
        });
    }

    let count = wire.edges.len();
    for i in 0..count {
        let curr_ref = wire.edges[i];
        let curr_edge = store.edge(curr_ref.id)?;
        let curr_start = curr_edge.oriented_start(curr_ref.orientation);
        let curr_end = curr_edge.oriented_end(curr_ref.orientation);

        vertices.insert(curr_start);
        vertices.insert(curr_end);

        if wire.is_closed {
            let next_ref = wire.edges[(i + 1) % count];
            let next_edge = store.edge(next_ref.id)?;
            if curr_end != next_edge.oriented_start(next_ref.orientation) {
                return Err(KernelError::InvalidTopology {
                    detail: format!(
                        "wire is not closed between edge index {i} and {}",
                        (i + 1) % count
                    ),
                });
            }
        }

        if !curr_edge.is_degenerated {
            non_degen_edges.insert(curr_ref.id);
            let effective = curr_ref.orientation.compose(face_orientation);
            let entry = edge_uses.entry(curr_ref.id).or_insert((0, 0));
            match effective {
                Orientation::Forward => entry.0 += 1,
                Orientation::Reversed => entry.1 += 1,
            }
        }
    }
    Ok(())
}
