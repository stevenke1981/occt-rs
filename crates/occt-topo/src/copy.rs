//! Deep topological solid copy (`BRepBuilderAPI_Copy`).

use std::collections::HashMap;

use occt_core::KernelResult;

use crate::store::BRepStore;
use crate::types::{
    Edge, EdgeId, Face, FaceId, Oriented, Shell, ShellId, Solid, SolidId, VertexId, Wire, WireId,
};

/// Deep-copies all topology entities of `solid_id` into fresh handles in `store`.
pub fn clone_solid(store: &mut BRepStore, solid_id: SolidId) -> KernelResult<SolidId> {
    let solid = store.solid(solid_id)?.clone();
    let mut v_map = HashMap::new();
    let mut e_map = HashMap::new();
    let mut w_map = HashMap::new();
    let mut f_map = HashMap::new();

    let new_outer = clone_shell(
        store,
        solid.outer_shell,
        &mut v_map,
        &mut e_map,
        &mut w_map,
        &mut f_map,
    )?;
    let mut new_inners = Vec::with_capacity(solid.inner_shells.len());
    for is in solid.inner_shells {
        new_inners.push(clone_shell(
            store, is, &mut v_map, &mut e_map, &mut w_map, &mut f_map,
        )?);
    }
    Ok(store.add_solid(Solid::new(new_outer, new_inners)))
}

fn clone_shell(
    store: &mut BRepStore,
    shell_id: ShellId,
    v_map: &mut HashMap<VertexId, VertexId>,
    e_map: &mut HashMap<EdgeId, EdgeId>,
    w_map: &mut HashMap<WireId, WireId>,
    f_map: &mut HashMap<FaceId, FaceId>,
) -> KernelResult<ShellId> {
    let shell = store.shell(shell_id)?.clone();
    let mut new_faces = Vec::with_capacity(shell.faces.len());
    for of in shell.faces {
        let fid = if let Some(&cached) = f_map.get(&of.id) {
            cached
        } else {
            let face = store.face(of.id)?.clone();
            let ow = clone_wire(store, face.outer_wire, v_map, e_map, w_map)?;
            let mut iws = Vec::with_capacity(face.inner_wires.len());
            for iw in face.inner_wires {
                iws.push(clone_wire(store, iw, v_map, e_map, w_map)?);
            }
            let nfid = store.add_face(Face {
                surface: face.surface,
                outer_wire: ow,
                inner_wires: iws,
                orientation: face.orientation,
                tolerance: face.tolerance,
            });
            f_map.insert(of.id, nfid);
            nfid
        };
        new_faces.push(Oriented::new(fid, of.orientation));
    }
    Ok(store.add_shell(Shell::new(new_faces, shell.is_closed)))
}

fn clone_wire(
    store: &mut BRepStore,
    wire_id: WireId,
    v_map: &mut HashMap<VertexId, VertexId>,
    e_map: &mut HashMap<EdgeId, EdgeId>,
    w_map: &mut HashMap<WireId, WireId>,
) -> KernelResult<WireId> {
    if let Some(&cached) = w_map.get(&wire_id) {
        return Ok(cached);
    }
    let wire = store.wire(wire_id)?.clone();
    let mut edges = Vec::with_capacity(wire.edges.len());
    for oe in wire.edges {
        let eid = if let Some(&cached) = e_map.get(&oe.id) {
            cached
        } else {
            let edge = store.edge(oe.id)?.clone();
            let s = clone_vertex(store, edge.start, v_map)?;
            let e = clone_vertex(store, edge.end, v_map)?;
            let neid = store.add_edge(Edge {
                start: s,
                end: e,
                curve: edge.curve,
                range: edge.range,
                tolerance: edge.tolerance,
                is_degenerated: edge.is_degenerated,
            });
            e_map.insert(oe.id, neid);
            neid
        };
        edges.push(Oriented::new(eid, oe.orientation));
    }
    let nwid = store.add_wire(Wire::new(edges, wire.is_closed));
    w_map.insert(wire_id, nwid);
    Ok(nwid)
}

fn clone_vertex(
    store: &mut BRepStore,
    vid: VertexId,
    v_map: &mut HashMap<VertexId, VertexId>,
) -> KernelResult<VertexId> {
    if let Some(&cached) = v_map.get(&vid) {
        return Ok(cached);
    }
    let v = *store.vertex(vid)?;
    let nvid = store.add_vertex(v.point, v.tolerance);
    v_map.insert(vid, nvid);
    Ok(nvid)
}
