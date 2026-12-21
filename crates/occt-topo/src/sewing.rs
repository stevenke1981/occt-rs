//! Face sewing (`BRepBuilderAPI_Sewing`) and deep topological solid cloning (`BRepBuilderAPI_Copy`).

use std::collections::HashMap;

use occt_core::{KernelError, KernelResult};
use occt_math::{Point3, Tolerance};

use crate::store::BRepStore;
use crate::types::{
    Edge, EdgeId, Face, FaceId, Oriented, Shell, ShellId, Solid, SolidId, VertexId, Wire, WireId,
};

struct CanonicalEdge {
    id: EdgeId,
    start: VertexId,
    end: VertexId,
    interior: [Point3; 7],
}

type EdgeBuckets = HashMap<(VertexId, VertexId), Vec<CanonicalEdge>>;

/// Result of sewing independent faces into a shared-topology shell.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SewResult {
    pub shell: ShellId,
    pub is_closed_manifold: bool,
    pub welded_vertices: usize,
    pub merged_edges: usize,
    pub free_edges: usize,
}

/// Welds coincident vertices and merges duplicate shared edges across `face_ids`,
/// returning a new immutable `ShellId` without mutating the input faces.
pub fn sew_faces(
    store: &mut BRepStore,
    face_ids: &[FaceId],
    tol: Tolerance,
) -> KernelResult<SewResult> {
    if face_ids.is_empty() {
        return Err(KernelError::InvalidParameter {
            context: "sew_faces",
            detail: "face_ids must be non-empty".to_owned(),
        });
    }
    let eps = tol.confusion.max(1e-9);
    // Use half-open cells twice the weld radius. Points within the radius
    // stay in adjacent cells even across zero or a floating-point boundary.
    let inv_cell_width = 0.5 / eps;
    let eps_sq = eps * eps;

    let mut v_cells: HashMap<[i64; 3], Vec<(Point3, VertexId)>> = HashMap::new();
    let mut v_remap: HashMap<VertexId, VertexId> = HashMap::new();
    let mut welded_vertices = 0usize;

    let mut e_buckets: EdgeBuckets = HashMap::new();
    let mut e_remap: HashMap<EdgeId, (EdgeId, bool)> = HashMap::new();
    let mut merged_edges = 0usize;

    let mut new_faces = Vec::with_capacity(face_ids.len());
    let mut edge_use_count: HashMap<EdgeId, usize> = HashMap::new();

    for &fid in face_ids {
        let face = store.face(fid)?.clone();
        let new_outer = sew_wire(
            store,
            face.outer_wire,
            eps_sq,
            inv_cell_width,
            &mut v_cells,
            &mut v_remap,
            &mut welded_vertices,
            &mut e_buckets,
            &mut e_remap,
            &mut merged_edges,
            &mut edge_use_count,
        )?;
        let mut new_inners = Vec::with_capacity(face.inner_wires.len());
        for iw in face.inner_wires {
            new_inners.push(sew_wire(
                store,
                iw,
                eps_sq,
                inv_cell_width,
                &mut v_cells,
                &mut v_remap,
                &mut welded_vertices,
                &mut e_buckets,
                &mut e_remap,
                &mut merged_edges,
                &mut edge_use_count,
            )?);
        }
        let new_fid = store.add_face(Face {
            surface: face.surface,
            outer_wire: new_outer,
            inner_wires: new_inners,
            orientation: face.orientation,
            tolerance: face.tolerance.max(eps),
        });
        new_faces.push(Oriented::forward(new_fid));
    }

    let free_edges = edge_use_count.values().filter(|&&c| c == 1).count();
    let non_manifold = edge_use_count.values().filter(|&&c| c > 2).count();
    let is_closed_manifold = free_edges == 0 && non_manifold == 0;
    let shell = store.add_shell(Shell::new(new_faces, is_closed_manifold));

    Ok(SewResult {
        shell,
        is_closed_manifold,
        welded_vertices,
        merged_edges,
        free_edges,
    })
}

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

#[allow(clippy::too_many_arguments)]
fn sew_wire(
    store: &mut BRepStore,
    wire_id: WireId,
    eps_sq: f64,
    inv_cell_width: f64,
    v_cells: &mut HashMap<[i64; 3], Vec<(Point3, VertexId)>>,
    v_remap: &mut HashMap<VertexId, VertexId>,
    welded_vertices: &mut usize,
    e_buckets: &mut EdgeBuckets,
    e_remap: &mut HashMap<EdgeId, (EdgeId, bool)>,
    merged_edges: &mut usize,
    edge_use_count: &mut HashMap<EdgeId, usize>,
) -> KernelResult<WireId> {
    let wire = store.wire(wire_id)?.clone();
    let mut new_edges = Vec::with_capacity(wire.edges.len());

    for oe in wire.edges {
        let (canonical_e, flip) = if let Some(&cached) = e_remap.get(&oe.id) {
            cached
        } else {
            let edge = store.edge(oe.id)?.clone();
            let s_new = weld_vertex(
                store,
                edge.start,
                eps_sq,
                inv_cell_width,
                v_cells,
                v_remap,
                welded_vertices,
            )?;
            let e_new = weld_vertex(
                store,
                edge.end,
                eps_sq,
                inv_cell_width,
                v_cells,
                v_remap,
                welded_vertices,
            )?;
            let ps = store.vertex(s_new)?.point;
            let pe = store.vertex(e_new)?.point;
            let interior = std::array::from_fn(|i| {
                let t = (i + 1) as f64 / 8.0;
                edge.curve.as_ref().map_or_else(
                    || ps + (pe - ps) * t,
                    |curve| curve.point(edge.range.lerp(t)),
                )
            });
            let key = if s_new.index() <= e_new.index() {
                (s_new, e_new)
            } else {
                (e_new, s_new)
            };
            let entry = e_buckets.entry(key).or_default();
            let found = if edge.is_degenerated {
                None
            } else {
                entry.iter().find_map(|c| {
                    let matches = |reverse: bool| {
                        interior.iter().enumerate().all(|(i, &p)| {
                            let j = if reverse { interior.len() - 1 - i } else { i };
                            c.interior[j].distance_squared(p) <= eps_sq * 4.0
                        })
                    };
                    if c.start == s_new && c.end == e_new && matches(false) {
                        Some((c.id, false))
                    } else if c.start == e_new && c.end == s_new && matches(true) {
                        Some((c.id, true))
                    } else {
                        None
                    }
                })
            };
            let pair = if let Some(hit) = found {
                *merged_edges += 1;
                hit
            } else {
                let new_eid = store.add_edge(Edge {
                    start: s_new,
                    end: e_new,
                    curve: edge.curve,
                    range: edge.range,
                    tolerance: edge.tolerance,
                    is_degenerated: edge.is_degenerated,
                });
                if !edge.is_degenerated {
                    entry.push(CanonicalEdge {
                        id: new_eid,
                        start: s_new,
                        end: e_new,
                        interior,
                    });
                }
                (new_eid, false)
            };
            e_remap.insert(oe.id, pair);
            pair
        };

        let orient = if flip {
            oe.orientation.flip()
        } else {
            oe.orientation
        };
        *edge_use_count.entry(canonical_e).or_insert(0) += 1;
        new_edges.push(Oriented::new(canonical_e, orient));
    }

    Ok(store.add_wire(Wire::new(new_edges, wire.is_closed)))
}

fn weld_vertex(
    store: &mut BRepStore,
    vid: VertexId,
    eps_sq: f64,
    inv_cell_width: f64,
    cells: &mut HashMap<[i64; 3], Vec<(Point3, VertexId)>>,
    remap: &mut HashMap<VertexId, VertexId>,
    welded: &mut usize,
) -> KernelResult<VertexId> {
    if let Some(&cached) = remap.get(&vid) {
        return Ok(cached);
    }
    let v = *store.vertex(vid)?;
    let p = v.point;
    let base = p
        .to_array()
        .map(|x| ((x * inv_cell_width).floor() as i64).clamp(i64::MIN + 1, i64::MAX - 1));
    for dx in -1..=1 {
        for dy in -1..=1 {
            for dz in -1..=1 {
                if let Some(bucket) = cells.get(&[base[0] + dx, base[1] + dy, base[2] + dz]) {
                    for &(cp, cid) in bucket {
                        if cp.distance_squared(p) <= eps_sq {
                            remap.insert(vid, cid);
                            *welded += 1;
                            return Ok(cid);
                        }
                    }
                }
            }
        }
    }
    let new_vid = store.add_vertex(p, v.tolerance);
    cells.entry(base).or_default().push((p, new_vid));
    remap.insert(vid, new_vid);
    Ok(new_vid)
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
