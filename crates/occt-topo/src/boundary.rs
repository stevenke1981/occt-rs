//! Manifold diagnostics and free boundary loops of shells
//! (`ShapeAnalysis_FreeBounds`).

use std::collections::HashMap;

use occt_core::KernelResult;

use crate::store::BRepStore;
use crate::types::{Edge, EdgeId, Face, Orientation, Oriented, ShellId, VertexId};

/// A chain of edges used by only one face.
#[derive(Debug, Clone, PartialEq)]
pub struct FreeBoundary {
    /// Edges in traversal order, oriented as their single face uses them.
    pub edges: Vec<Oriented<Edge>>,
    /// Whether the chain returns to its first vertex.
    pub is_closed: bool,
}

#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct ShellDiagnostics {
    pub(crate) free_edges: usize,
    pub(crate) non_manifold_edges: usize,
    pub(crate) inconsistent_edges: usize,
    /// Wires marked closed whose consecutive edges do not connect.
    pub(crate) open_wires: usize,
}

impl ShellDiagnostics {
    pub(crate) fn is_closed_manifold(self) -> bool {
        self.free_edges == 0
            && self.non_manifold_edges == 0
            && self.inconsistent_edges == 0
            && self.open_wires == 0
    }
}

type Uses = (Vec<EdgeId>, HashMap<EdgeId, (usize, usize)>, usize);

/// Forward and reversed use counts of every non-degenerate edge, with the edges
/// in first-use order and the number of broken wires.
fn edge_uses(store: &BRepStore, faces: &[Oriented<Face>]) -> KernelResult<Uses> {
    let mut order = Vec::new();
    let mut uses: HashMap<EdgeId, (usize, usize)> = HashMap::new();
    let mut open_wires = 0;
    for of in faces {
        let face = store.face(of.id)?;
        let effective = of.orientation.compose(face.orientation);
        for wire_id in std::iter::once(face.outer_wire).chain(face.inner_wires.iter().copied()) {
            let wire = store.wire(wire_id)?;
            let mut broken = false;
            for (i, oe) in wire.edges.iter().enumerate() {
                let edge = store.edge(oe.id)?;
                let next = wire.edges[(i + 1) % wire.edges.len()];
                let next_start = store.edge(next.id)?.oriented_start(next.orientation);
                broken |= wire.is_closed && edge.oriented_end(oe.orientation) != next_start;
                if edge.is_degenerated {
                    continue;
                }
                let count = uses.entry(oe.id).or_insert_with(|| {
                    order.push(oe.id);
                    (0, 0)
                });
                match oe.orientation.compose(effective) {
                    Orientation::Forward => count.0 += 1,
                    Orientation::Reversed => count.1 += 1,
                }
            }
            open_wires += usize::from(broken);
        }
    }
    Ok((order, uses, open_wires))
}

pub(crate) fn shell_diagnostics(
    store: &BRepStore,
    faces: &[Oriented<Face>],
) -> KernelResult<ShellDiagnostics> {
    let (_, uses, open_wires) = edge_uses(store, faces)?;
    let mut diagnostics = ShellDiagnostics {
        open_wires,
        ..ShellDiagnostics::default()
    };
    for &(forward, reversed) in uses.values() {
        match forward + reversed {
            1 => diagnostics.free_edges += 1,
            2 if forward != 1 => diagnostics.inconsistent_edges += 1,
            2 => {}
            _ => diagnostics.non_manifold_edges += 1,
        }
    }
    Ok(diagnostics)
}

/// Chains the free edges of `shell_id` into boundary loops.
pub fn free_boundaries(store: &BRepStore, shell_id: ShellId) -> KernelResult<Vec<FreeBoundary>> {
    boundaries_of(store, &store.shell(shell_id)?.faces)
}

pub(crate) fn boundaries_of(
    store: &BRepStore,
    faces: &[Oriented<Face>],
) -> KernelResult<Vec<FreeBoundary>> {
    let (order, uses, _) = edge_uses(store, faces)?;
    let mut free = Vec::new();
    for id in order {
        let (forward, reversed) = uses[&id];
        if forward + reversed != 1 {
            continue;
        }
        let orientation = if forward == 1 {
            Orientation::Forward
        } else {
            Orientation::Reversed
        };
        let edge = store.edge(id)?;
        free.push((
            Oriented::new(id, orientation),
            edge.oriented_start(orientation),
            edge.oriented_end(orientation),
        ));
    }
    let mut by_vertex: HashMap<VertexId, Vec<usize>> = HashMap::new();
    for (i, &(_, start, end)) in free.iter().enumerate() {
        by_vertex.entry(start).or_default().push(i);
        if end != start {
            by_vertex.entry(end).or_default().push(i);
        }
    }
    let mut used = vec![false; free.len()];
    let mut loops = Vec::new();
    for first in 0..free.len() {
        if used[first] {
            continue;
        }
        used[first] = true;
        let (edge, origin, mut tip) = free[first];
        let mut edges = vec![edge];
        while tip != origin {
            // Prefer edges leaving the tip; faces need not be consistently oriented.
            let candidates = by_vertex.get(&tip).map_or(&[][..], Vec::as_slice);
            let next = candidates
                .iter()
                .copied()
                .find(|&i| !used[i] && free[i].1 == tip)
                .or_else(|| candidates.iter().copied().find(|&i| !used[i]));
            let Some(i) = next else {
                break;
            };
            used[i] = true;
            let (edge, start, end) = free[i];
            if start == tip {
                edges.push(edge);
                tip = end;
            } else {
                edges.push(edge.flipped());
                tip = start;
            }
        }
        loops.push(FreeBoundary {
            edges,
            is_closed: tip == origin,
        });
    }
    Ok(loops)
}
