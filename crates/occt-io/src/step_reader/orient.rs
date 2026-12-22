//! Repairs contradictory `FACE_BOUND` orientation flags, as Open CASCADE's
//! `ShapeFix_Face` does: Open CASCADE itself writes such flags on some mirrored
//! (left-handed) torus faces. Two faces sharing an edge must traverse it in
//! opposite directions.

use std::collections::HashMap;

use occt_core::KernelResult;
use occt_topo::{BRepStore, EdgeId, Face, FaceId, Orientation, Oriented, Wire, WireId};

/// Effective direction of every use of each edge: `(face index, forward)`.
type Uses = HashMap<EdgeId, Vec<(usize, bool)>>;

fn edge_uses(store: &BRepStore, faces: &[Oriented<Face>]) -> KernelResult<Uses> {
    let mut uses = Uses::new();
    for (index, oriented) in faces.iter().enumerate() {
        let face = store.face(oriented.id)?;
        let sense = oriented.orientation.compose(face.orientation);
        for wire in std::iter::once(face.outer_wire).chain(face.inner_wires.iter().copied()) {
            for edge in &store.wire(wire)?.edges {
                if !store.edge(edge.id)?.is_degenerated {
                    let forward = edge.orientation.compose(sense) == Orientation::Forward;
                    uses.entry(edge.id).or_default().push((index, forward));
                }
            }
        }
    }
    Ok(uses)
}

/// Faces whose loops run against their neighbours: the smaller side of each
/// connected component. Non-orientable components are left alone.
fn misdirected(uses: &Uses, count: usize) -> Vec<usize> {
    let mut links: Vec<Vec<(usize, bool)>> = vec![Vec::new(); count];
    for pair in uses.values() {
        match pair[..] {
            [(a, x), (b, y)] if a != b => {
                links[a].push((b, x == y));
                links[b].push((a, x == y));
            }
            _ => {}
        }
    }
    let mut parity: Vec<Option<bool>> = vec![None; count];
    let mut flipped = Vec::new();
    for root in 0..count {
        if parity[root].is_some() {
            continue;
        }
        parity[root] = Some(false);
        let mut component = vec![root];
        let mut consistent = true;
        let mut next = 0;
        while next < component.len() {
            let face = component[next];
            next += 1;
            let own = parity[face] == Some(true);
            for &(other, differ) in &links[face] {
                match parity[other] {
                    None => {
                        parity[other] = Some(own != differ);
                        component.push(other);
                    }
                    Some(value) => consistent &= value == (own != differ),
                }
            }
        }
        if consistent {
            let odd = component
                .iter()
                .filter(|&&f| parity[f] == Some(true))
                .count();
            let minority = odd * 2 <= component.len();
            flipped.extend(
                component
                    .into_iter()
                    .filter(|&f| (parity[f] == Some(true)) == minority),
            );
        }
    }
    flipped
}

fn reversed(store: &mut BRepStore, wire: WireId) -> KernelResult<WireId> {
    let source = store.wire(wire)?;
    let closed = source.is_closed;
    let edges = source.edges.iter().rev().map(|e| e.flipped()).collect();
    Ok(store.add_wire(Wire::new(edges, closed)))
}

/// Replaces misdirected faces by copies with reversed wires; returns old and new ids.
pub(super) fn repair_loops(
    store: &mut BRepStore,
    faces: &mut [Oriented<Face>],
) -> KernelResult<Vec<(FaceId, FaceId)>> {
    let uses = edge_uses(store, faces)?;
    let mut replaced = Vec::new();
    for index in misdirected(&uses, faces.len()) {
        let old = faces[index].id;
        let mut face = store.face(old)?.clone();
        face.outer_wire = reversed(store, face.outer_wire)?;
        for wire in &mut face.inner_wires {
            *wire = reversed(store, *wire)?;
        }
        faces[index].id = store.add_face(face);
        replaced.push((old, faces[index].id));
    }
    Ok(replaced)
}
