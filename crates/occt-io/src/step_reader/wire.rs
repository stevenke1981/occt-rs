//! Curve-only geometry: `GEOMETRIC_CURVE_SET` and `EDGE_BASED_WIREFRAME_MODEL`
//! items as wires.

use std::sync::Arc;

use occt_core::{Curve3d, KernelResult, ParamRange, TransformedCurve3d};
use occt_math::Trsf;
use occt_topo::{BRepStore, Edge, EdgeId, Oriented, VertexId, Wire, WireId};

use super::args::{Args, unsupported};
use super::curves::MAX_NESTING;
use super::{StepEntity, StepLoader};
use crate::step_units::invalid;

pub(super) fn is_wire_item(e: &StepEntity) -> bool {
    matches!(
        e.entity_type.as_str(),
        "GEOMETRIC_CURVE_SET"
            | "GEOMETRIC_SET"
            | "EDGE_BASED_WIREFRAME_MODEL"
            | "SHELL_BASED_WIREFRAME_MODEL"
    )
}

/// A run along a curve, backwards when `from > to`.
type Piece = (Arc<dyn Curve3d>, f64, f64);

/// Builds wires, sharing the vertex where one edge continues the last.
struct Chain<'a> {
    store: &'a mut BRepStore,
    weld: f64,
    edges: Vec<Oriented<occt_topo::Edge>>,
    ends: Option<(VertexId, VertexId)>,
    wires: Vec<WireId>,
}

impl Chain<'_> {
    fn point(&self, vertex: VertexId) -> KernelResult<occt_math::Point3> {
        Ok(self.store.vertex(vertex)?.point)
    }

    /// The end of the current wire and the vertex closing back to its start.
    fn join(
        &mut self,
        start: occt_math::Point3,
        end: occt_math::Point3,
    ) -> KernelResult<(VertexId, VertexId)> {
        if let Some((_, last)) = self.ends {
            if self.point(last)?.distance(start) > self.weld {
                self.close();
            }
        }
        let from = match self.ends {
            Some((_, last)) => last,
            None => self.store.add_vertex(start, 1e-7),
        };
        let first = self.ends.map_or(from, |(first, _)| first);
        let to = if self.point(first)?.distance(end) <= self.weld {
            first
        } else {
            self.store.add_vertex(end, 1e-7)
        };
        self.ends = Some((first, to));
        Ok((from, to))
    }

    fn close(&mut self) {
        if let Some((first, last)) = self.ends.take() {
            let edges = std::mem::take(&mut self.edges);
            self.wires
                .push(self.store.add_wire(Wire::new(edges, first == last)));
        }
    }

    fn piece(&mut self, (curve, from, to): Piece) -> KernelResult<()> {
        let (start, end) = (curve.point(from), curve.point(to));
        if !start.is_finite() || !end.is_finite() {
            return Err(invalid("a curve has non-finite ends"));
        }
        let (a, b) = self.join(start, end)?;
        let forward = from < to;
        let (first, last) = if forward { (a, b) } else { (b, a) };
        let id = self.store.add_edge(Edge {
            start: first,
            end: last,
            curve: Some(curve),
            range: ParamRange::try_new(from.min(to), from.max(to))?,
            tolerance: 1e-7,
            is_degenerated: false,
        });
        self.edges.push(if forward {
            Oriented::forward(id)
        } else {
            Oriented::reversed(id)
        });
        Ok(())
    }
}

impl StepLoader<'_> {
    /// The pieces of one bounded curve, composites taken apart.
    fn pieces(&self, id: u64, depth: u8, out: &mut Vec<Piece>) -> KernelResult<()> {
        if depth > MAX_NESTING || out.len() > 10_000 {
            return Err(invalid(format!("cyclic or oversized curve #{id}")));
        }
        let e = self.entity(id)?;
        match e.entity_type.as_str() {
            "SURFACE_CURVE" | "SEAM_CURVE" | "INTERSECTION_CURVE" => {
                self.pieces(Args::of(e).id_at(1)?, depth + 1, out)
            }
            "COMPOSITE_CURVE" => {
                for segment in Args::of(e).ids(1)? {
                    let segment = self.entity(segment)?;
                    if segment.entity_type != "COMPOSITE_CURVE_SEGMENT" {
                        return Err(unsupported("composite segment", segment));
                    }
                    let segment = Args::of(segment);
                    let first = out.len();
                    self.pieces(segment.id_at(2)?, depth + 1, out)?;
                    if !segment.flag(1) {
                        out[first..].reverse();
                        for piece in &mut out[first..] {
                            std::mem::swap(&mut piece.1, &mut piece.2);
                        }
                    }
                }
                Ok(())
            }
            "LINE" | "PARABOLA" | "HYPERBOLA" => Err(unsupported("unbounded curve", e)),
            _ => {
                let curve = self.bounded_curve(id, depth)?;
                out.push((curve.curve, curve.from, curve.to));
                Ok(())
            }
        }
    }

    /// Connected edges of one set, chained head to tail.
    fn edge_set(&mut self, id: u64, store: &mut BRepStore) -> KernelResult<Vec<WireId>> {
        let e = self.entity(id)?;
        if e.entity_type != "CONNECTED_EDGE_SET" {
            return Err(unsupported("edge set", e));
        }
        let mut edges: Vec<(EdgeId, bool)> = Vec::new();
        for item in Args::of(e).ids(1)? {
            let entity = self.entity(item)?;
            edges.push(match entity.entity_type.as_str() {
                "ORIENTED_EDGE" => {
                    let args = Args::of(entity);
                    (self.load_edge(args.id_at(3)?, store)?, args.flag(4))
                }
                _ => (self.load_edge(item, store)?, true),
            });
        }
        let weld = (10.0 * self.units.tol).max(1e-6);
        let mut ends = Vec::with_capacity(edges.len());
        for &(edge, forward) in &edges {
            let edge = store.edge(edge)?;
            let (a, b) = (
                store.vertex(edge.start)?.point,
                store.vertex(edge.end)?.point,
            );
            ends.push(if forward { (a, b) } else { (b, a) });
        }
        if edges.len() > 10_000 {
            return Err(invalid("oversized edge set"));
        }
        let mut used = vec![false; edges.len()];
        let mut wires = Vec::new();
        for seed in 0..edges.len() {
            if used[seed] {
                continue;
            }
            used[seed] = true;
            let mut chain = std::collections::VecDeque::from([(seed, false)]);
            let (mut head, mut tail) = ends[seed];
            // Extend at the tail, then at the head.
            for at_head in [false, true] {
                loop {
                    if head.distance(tail) <= weld && !chain.is_empty() {
                        break;
                    }
                    let open = if at_head { head } else { tail };
                    let next = (0..edges.len()).filter(|&i| !used[i]).find_map(|i| {
                        let (a, b) = ends[i];
                        let (near, far) = if at_head { (b, a) } else { (a, b) };
                        if near.distance(open) <= weld {
                            Some((i, false, far))
                        } else if far.distance(open) <= weld {
                            Some((i, true, near))
                        } else {
                            None
                        }
                    });
                    let Some((index, flipped, far)) = next else {
                        break;
                    };
                    used[index] = true;
                    if at_head {
                        head = far;
                        chain.push_front((index, flipped));
                    } else {
                        tail = far;
                        chain.push_back((index, flipped));
                    }
                }
            }
            let oriented = chain
                .into_iter()
                .map(|(i, flipped)| {
                    let (edge, forward) = edges[i];
                    if forward != flipped {
                        Oriented::forward(edge)
                    } else {
                        Oriented::reversed(edge)
                    }
                })
                .collect();
            let closed = head.distance(tail) <= weld;
            wires.push(store.add_wire(Wire::new(oriented, closed)));
        }
        Ok(wires)
    }

    /// The wires of one curve set or wireframe model. Points and surfaces of a
    /// geometric set are not wires and are passed over.
    pub(super) fn wire_item(
        &mut self,
        e: &StepEntity,
        store: &mut BRepStore,
    ) -> KernelResult<Vec<WireId>> {
        match e.entity_type.as_str() {
            "GEOMETRIC_CURVE_SET" | "GEOMETRIC_SET" => {
                let mut wires = Vec::new();
                for item in Args::of(e).ids(1)? {
                    let kind = &self.entity(item)?.entity_type;
                    if kind.contains("POINT") || kind.contains("SURFACE") && kind != "SURFACE_CURVE"
                    {
                        continue;
                    }
                    let mut pieces = Vec::new();
                    self.pieces(item, 0, &mut pieces)?;
                    let mut chain = Chain {
                        store: &mut *store,
                        weld: (10.0 * self.units.tol).max(1e-6),
                        edges: Vec::new(),
                        ends: None,
                        wires: Vec::new(),
                    };
                    for piece in pieces {
                        chain.piece(piece)?;
                    }
                    chain.close();
                    wires.append(&mut chain.wires);
                }
                Ok(wires)
            }
            "EDGE_BASED_WIREFRAME_MODEL" => {
                let mut wires = Vec::new();
                for set in Args::of(e).ids(1)? {
                    wires.extend(self.edge_set(set, store)?);
                }
                Ok(wires)
            }
            _ => Err(unsupported("wireframe model", e)),
        }
    }
}

/// A placed copy of a wire.
pub(super) fn moved_wire(store: &mut BRepStore, id: WireId, trsf: Trsf) -> KernelResult<WireId> {
    let wire = store.wire(id)?.clone();
    let mut vertices: Vec<(VertexId, VertexId)> = Vec::new();
    let mut edges = Vec::with_capacity(wire.edges.len());
    for oriented in wire.edges {
        let mut edge = store.edge(oriented.id)?.clone();
        for vertex in [&mut edge.start, &mut edge.end] {
            *vertex = match vertices.iter().find(|(old, _)| old == vertex) {
                Some(&(_, new)) => new,
                None => {
                    let v = *store.vertex(*vertex)?;
                    let new = store.add_vertex(trsf.apply_point(v.point), v.tolerance);
                    vertices.push((*vertex, new));
                    new
                }
            };
        }
        edge.curve = edge
            .curve
            .map(|c| Arc::new(TransformedCurve3d::new(c, trsf)) as Arc<dyn Curve3d>);
        edges.push(Oriented {
            id: store.add_edge(edge),
            ..oriented
        });
    }
    Ok(store.add_wire(Wire::new(edges, wire.is_closed)))
}
