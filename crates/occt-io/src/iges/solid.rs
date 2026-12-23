//! The B-Rep entities 186, 514, 510, 508, 504 and 502: topology shared by index.

use std::collections::HashMap;
use std::sync::Arc;

use occt_core::{Curve3d, KernelError, KernelResult, ParamRange};
use occt_math::{Point3, Trsf};
use occt_topo::{
    BRepStore, Edge, EdgeId, FaceId, Orientation, Oriented, Shell, ShellId, Solid, SolidId,
    VertexId, Wire, WireId, sew_faces,
};

use super::curve::{Geo, Source};
use super::parse::{Entry, bad};
use super::surface::surface;
use super::topology::{Orient, Tolerances, add_edge, add_face};
use crate::swept::CompositeCurve;
use crate::trim_props::shell_properties;

/// The closed shell with its normals leaving the enclosed volume, judged by the
/// exact flux through its trimmed faces.
pub(super) fn oriented_outward(store: &mut BRepStore, shell: ShellId) -> KernelResult<ShellId> {
    let volume = shell_properties(store, shell)?.volume;
    if volume.is_nan() || volume == 0.0 {
        return Err(KernelError::InvalidTopology {
            detail: "closed IGES shell encloses no volume".into(),
        });
    }
    if volume > 0.0 {
        return Ok(shell);
    }
    let faces = store
        .shell(shell)?
        .faces
        .iter()
        .map(|f| f.flipped())
        .collect();
    Ok(store.add_shell(Shell::new(faces, true)))
}

/// Loads one solid or shell instance; vertices and edges are shared by their
/// list index.
pub(super) struct SolidLoader<'a, 's> {
    src: &'s Source<'a>,
    store: &'s mut BRepStore,
    tol: Tolerances,
    vertices: HashMap<(usize, usize), VertexId>,
    /// Edge and whether it runs against the direction of its list entry.
    edges: HashMap<(usize, usize), (EdgeId, bool)>,
}

/// Position of the 1-based item `index` in a list of `width` parameter records.
fn record(e: &Entry, index: i64, width: usize) -> KernelResult<usize> {
    let count = e.count(1, width)?;
    let index = usize::try_from(index).unwrap_or(0);
    if !(1..=count).contains(&index) {
        return Err(e.error(format_args!("list index {index} out of range")));
    }
    Ok(2 + width * (index - 1))
}

impl<'a, 's> SolidLoader<'a, 's> {
    pub fn new(src: &'s Source<'a>, store: &'s mut BRepStore, tol: Tolerances) -> Self {
        Self {
            src,
            store,
            tol,
            vertices: HashMap::new(),
            edges: HashMap::new(),
        }
    }

    fn vertex(&mut self, list: usize, index: i64, m: &Trsf) -> KernelResult<VertexId> {
        let e = self.src.typed(list, 502)?;
        let at = record(e, index, 3)?;
        let key = (list, at);
        if let Some(&id) = self.vertices.get(&key) {
            return Ok(id);
        }
        let point = self.src.placed(e, m)?.apply_point(e.point(at)?);
        let id = self.store.add_vertex(point, 1e-7);
        self.vertices.insert(key, id);
        Ok(id)
    }

    fn edge(&mut self, list: usize, index: i64, m: &Trsf) -> KernelResult<(EdgeId, bool)> {
        let e = self.src.typed(list, 504)?;
        let at = record(e, index, 5)?;
        let key = (list, at);
        if let Some(&found) = self.edges.get(&key) {
            return Ok(found);
        }
        let placed = self.src.placed(e, m)?;
        let pieces = self.src.curve(e.pointer(at)?, &placed)?;
        let start = self.vertex(e.pointer(at + 1)?, e.int(at + 2)?, m)?;
        let end = self.vertex(e.pointer(at + 3)?, e.int(at + 4)?, m)?;
        let s = self.store.vertex(start)?.point;
        let t = self.store.vertex(end)?.point;
        let found = match pieces.as_slice() {
            [geo] => self.simple_edge(e, geo, (start, s), (end, t))?,
            [] => return Err(e.error("edge without a curve")),
            _ => (self.composite_edge(&pieces, (start, s), (end, t))?, false),
        };
        self.edges.insert(key, found);
        Ok(found)
    }

    fn simple_edge(
        &mut self,
        e: &Entry,
        geo: &Geo,
        (start, s): (VertexId, Point3),
        (end, t): (VertexId, Point3),
    ) -> KernelResult<(EdgeId, bool)> {
        let tol = self.tol.weld;
        let (a, b) = (geo.start()?, geo.end()?);
        let joins = |p: Point3, q: Point3| a.distance(p) <= tol && b.distance(q) <= tol;
        if joins(s, t) {
            Ok((add_edge(self.store, geo, start, end)?, false))
        } else if joins(t, s) {
            Ok((add_edge(self.store, geo, end, start)?, true))
        } else {
            let trimmed = geo.trim_to(s, t, tol).map_err(|error| e.error(error))?;
            Ok((add_edge(self.store, &trimmed, start, end)?, false))
        }
    }

    fn composite_edge(
        &mut self,
        pieces: &[Geo],
        (start, s): (VertexId, Point3),
        (end, t): (VertexId, Point3),
    ) -> KernelResult<EdgeId> {
        let mut parts: Vec<(Arc<dyn Curve3d>, f64, f64)> = Vec::with_capacity(pieces.len());
        for geo in pieces {
            let (curve, range) = geo.curve()?;
            parts.push((curve, range.start, range.end));
        }
        let curve = CompositeCurve { pieces: parts };
        let range = ParamRange::try_new(0.0, pieces.len() as f64)?;
        if curve.point(range.start).distance(s) > self.tol.weld
            || curve.point(range.end).distance(t) > self.tol.weld
        {
            return Err(bad("composite edge curve does not join its vertices"));
        }
        Ok(self.store.add_edge(Edge {
            start,
            end,
            curve: Some(Arc::new(curve)),
            range,
            tolerance: self.tol.sew,
            is_degenerated: false,
        }))
    }

    /// A type 508 loop and whether it consists of poles only.
    fn wire(&mut self, pointer: usize, m: &Trsf) -> KernelResult<(WireId, bool)> {
        let e = self.src.typed(pointer, 508)?;
        let n = e.count(1, 5)?;
        let m = self.src.placed(e, m)?;
        let mut edges = Vec::with_capacity(n);
        let mut poles_only = true;
        let mut at = 2;
        for _ in 0..n {
            let kind = e.int(at)?;
            let (list, index) = (e.pointer(at + 1)?, e.int(at + 2)?);
            let forward = e.int(at + 3)? != 0;
            // Parameter curves are not needed: they follow from the 3D curves.
            let curves = e.count(at + 4, 2)?;
            at += 5 + 2 * curves;
            if kind == 1 {
                let vertex = self.vertex(list, index, &m)?;
                let pole = self.store.add_edge(Edge {
                    start: vertex,
                    end: vertex,
                    curve: None,
                    range: ParamRange::try_new(0.0, 0.0)?,
                    tolerance: 1e-7,
                    is_degenerated: true,
                });
                edges.push(Oriented::forward(pole));
            } else {
                poles_only = false;
                let (edge, flipped) = self.edge(list, index, &m)?;
                let orientation = if forward != flipped {
                    Orientation::Forward
                } else {
                    Orientation::Reversed
                };
                edges.push(Oriented::new(edge, orientation));
            }
        }
        if edges.is_empty() {
            return Err(e.error("loop without edges"));
        }
        for (i, &a) in edges.iter().enumerate() {
            let b = edges[(i + 1) % edges.len()];
            let tail = self.store.edge(a.id)?.oriented_end(a.orientation);
            let head = self.store.edge(b.id)?.oriented_start(b.orientation);
            let gap = self
                .store
                .vertex(tail)?
                .point
                .distance(self.store.vertex(head)?.point);
            if tail != head && (gap.is_nan() || gap > self.tol.weld) {
                return Err(e.error("loop is not closed"));
            }
        }
        Ok((self.store.add_wire(Wire::new(edges, true)), poles_only))
    }

    pub(super) fn face(
        &mut self,
        pointer: usize,
        agrees: bool,
        given: bool,
        m: &Trsf,
    ) -> KernelResult<FaceId> {
        let e = self.src.typed(pointer, 510)?;
        let n = e.count(2, 1)?;
        let m = self.src.placed(e, m)?;
        let surf = surface(self.src, e.pointer(1)?, &m)?;
        let mut wires = Vec::with_capacity(n);
        let mut poles = Vec::new();
        for i in 0..n {
            let (wire, only) = self.wire(e.pointer(4 + i)?, &m)?;
            if only {
                poles.push(wire);
            } else {
                wires.push(wire);
            }
        }
        wires.extend(poles);
        let orient = if given {
            Orient::Given { agrees }
        } else {
            Orient::Parameters {
                outer_first: e.int(3)? == 1,
            }
        };
        add_face(self.store, &surf, wires, orient, self.tol)
    }

    /// The faces of a type 514 shell, with loop directions as given or recomputed.
    fn faces(
        &mut self,
        pointer: usize,
        forward: bool,
        given: bool,
        m: &Trsf,
    ) -> KernelResult<Vec<FaceId>> {
        let e = self.src.typed(pointer, 514)?;
        let n = e.count(1, 2)?;
        if n == 0 {
            return Err(e.error("shell without faces"));
        }
        let m = self.src.placed(e, m)?;
        (0..n)
            .map(|i| {
                let agrees = (e.int(3 + 2 * i)? != 0) == forward;
                self.face(e.pointer(2 + 2 * i)?, agrees, given, &m)
            })
            .collect()
    }

    /// Edges used once, and edges whose uses do not oppose each other.
    fn mismatches(&self, faces: &[FaceId]) -> KernelResult<(usize, usize)> {
        let mut uses: HashMap<EdgeId, (usize, usize)> = HashMap::new();
        for &id in faces {
            let face = self.store.face(id)?;
            for wire in std::iter::once(face.outer_wire).chain(face.inner_wires.iter().copied()) {
                for edge in &self.store.wire(wire)?.edges {
                    if self.store.edge(edge.id)?.is_degenerated {
                        continue;
                    }
                    let slot = uses.entry(edge.id).or_default();
                    match edge.orientation.compose(face.orientation) {
                        Orientation::Forward => slot.0 += 1,
                        Orientation::Reversed => slot.1 += 1,
                    }
                }
            }
        }
        let open = uses.values().filter(|u| u.0 + u.1 == 1).count();
        let wrong = uses.values().filter(|u| **u != (1, 1)).count();
        Ok((open, wrong - open))
    }

    /// A closed shell whose normals leave the enclosed volume.
    fn closed_shell(&mut self, pointer: usize, forward: bool, m: &Trsf) -> KernelResult<ShellId> {
        let mut faces = self.faces(pointer, forward, true, m)?;
        let (open, wrong) = self.mismatches(&faces)?;
        if open > 0 {
            return Err(KernelError::InvalidTopology {
                detail: format!("IGES shell (DE {pointer}) is not closed: {open} free edges"),
            });
        }
        let shell = if wrong == 0 {
            let oriented = faces.into_iter().map(Oriented::forward).collect();
            self.store.add_shell(Shell::new(oriented, true))
        } else {
            // Contradictory flags: take the loops from the surfaces instead and
            // let neighbours settle the face senses.
            faces = self.faces(pointer, forward, false, m)?;
            let sewn = sew_faces(
                self.store,
                &faces,
                occt_math::Tolerance {
                    confusion: self.tol.sew,
                    ..occt_math::Tolerance::STANDARD
                },
            )?;
            if !sewn.is_closed_manifold {
                return Err(KernelError::InvalidTopology {
                    detail: format!("IGES shell (DE {pointer}) has inconsistent orientations"),
                });
            }
            sewn.shell
        };
        oriented_outward(self.store, shell)
    }

    /// Type 186 under the placement `outer`.
    pub fn solid(&mut self, e: &Entry, outer: &Trsf) -> KernelResult<SolidId> {
        let m = self.src.placed(e, outer)?;
        let shell = self.closed_shell(e.pointer(1)?, e.int(2)? != 0, &m)?;
        let n = e.count(3, 2)?;
        let mut voids = Vec::with_capacity(n);
        for i in 0..n {
            let void = self.closed_shell(e.pointer(4 + 2 * i)?, e.int(5 + 2 * i)? != 0, &m)?;
            let faces = self.store.shell(void)?.faces.iter().map(|f| f.flipped());
            let faces = faces.collect();
            voids.push(self.store.add_shell(Shell::new(faces, true)));
        }
        Ok(self.store.add_solid(Solid::new(shell, voids)))
    }

    /// A type 514 shell that belongs to no solid.
    pub fn shell(&mut self, pointer: usize, outer: &Trsf) -> KernelResult<ShellId> {
        let faces = self.faces(pointer, true, true, outer)?;
        let closed = self.mismatches(&faces)? == (0, 0);
        let oriented = faces.into_iter().map(Oriented::forward).collect();
        Ok(self.store.add_shell(Shell::new(oriented, closed)))
    }
}
