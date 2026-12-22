//! Arena-backed storage and topological queries for B-Rep entities.

use std::collections::HashSet;
use std::fmt;

use occt_core::{Arena, KernelError, KernelResult};
use occt_math::{BBox3, Point3};

use crate::types::{
    Compound, CompoundId, Edge, EdgeId, Face, FaceId, Oriented, Shell, ShellId, Solid, SolidId,
    Vertex, VertexId, Wire, WireId,
};

const CURVE_BBOX_SAMPLES: usize = 16;

/// Central generational arena store owning all B-Rep topological entities.
pub struct BRepStore {
    vertices: Arena<Vertex>,
    edges: Arena<Edge>,
    wires: Arena<Wire>,
    faces: Arena<Face>,
    shells: Arena<Shell>,
    solids: Arena<Solid>,
    compounds: Arena<Compound>,
}

impl Default for BRepStore {
    fn default() -> Self {
        Self::new()
    }
}

impl fmt::Debug for BRepStore {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("BRepStore")
            .field("vertices", &self.vertices.len())
            .field("edges", &self.edges.len())
            .field("wires", &self.wires.len())
            .field("faces", &self.faces.len())
            .field("shells", &self.shells.len())
            .field("solids", &self.solids.len())
            .field("compounds", &self.compounds.len())
            .finish()
    }
}

impl BRepStore {
    #[must_use]
    pub const fn new() -> Self {
        Self {
            vertices: Arena::new(),
            edges: Arena::new(),
            wires: Arena::new(),
            faces: Arena::new(),
            shells: Arena::new(),
            solids: Arena::new(),
            compounds: Arena::new(),
        }
    }

    pub fn add_vertex(&mut self, point: Point3, tolerance: f64) -> VertexId {
        self.vertices.insert(Vertex::new(point, tolerance))
    }

    /// Replaces a vertex created by the current operation and not yet shared.
    pub(crate) fn set_vertex_tolerance(
        &mut self,
        id: VertexId,
        point: Point3,
        tolerance: f64,
    ) -> KernelResult<()> {
        let vertex = self
            .vertices
            .get_mut(id)
            .ok_or(KernelError::EntityNotFound {
                kind: "Vertex",
                index: id.index(),
            })?;
        *vertex = Vertex::new(point, tolerance);
        Ok(())
    }

    pub fn add_edge(&mut self, edge: Edge) -> EdgeId {
        self.edges.insert(edge)
    }

    pub fn add_wire(&mut self, wire: Wire) -> WireId {
        self.wires.insert(wire)
    }

    pub fn add_face(&mut self, face: Face) -> FaceId {
        self.faces.insert(face)
    }

    pub fn add_shell(&mut self, shell: Shell) -> ShellId {
        self.shells.insert(shell)
    }

    pub fn add_solid(&mut self, solid: Solid) -> SolidId {
        self.solids.insert(solid)
    }

    pub fn add_compound(&mut self, compound: Compound) -> CompoundId {
        self.compounds.insert(compound)
    }

    pub fn vertex(&self, id: VertexId) -> KernelResult<&Vertex> {
        self.vertices.get(id).ok_or(KernelError::EntityNotFound {
            kind: "Vertex",
            index: id.index(),
        })
    }

    pub fn edge(&self, id: EdgeId) -> KernelResult<&Edge> {
        self.edges.get(id).ok_or(KernelError::EntityNotFound {
            kind: "Edge",
            index: id.index(),
        })
    }

    pub fn wire(&self, id: WireId) -> KernelResult<&Wire> {
        self.wires.get(id).ok_or(KernelError::EntityNotFound {
            kind: "Wire",
            index: id.index(),
        })
    }

    pub fn face(&self, id: FaceId) -> KernelResult<&Face> {
        self.faces.get(id).ok_or(KernelError::EntityNotFound {
            kind: "Face",
            index: id.index(),
        })
    }

    pub fn shell(&self, id: ShellId) -> KernelResult<&Shell> {
        self.shells.get(id).ok_or(KernelError::EntityNotFound {
            kind: "Shell",
            index: id.index(),
        })
    }

    pub fn solid(&self, id: SolidId) -> KernelResult<&Solid> {
        self.solids.get(id).ok_or(KernelError::EntityNotFound {
            kind: "Solid",
            index: id.index(),
        })
    }

    pub fn compound(&self, id: CompoundId) -> KernelResult<&Compound> {
        self.compounds.get(id).ok_or(KernelError::EntityNotFound {
            kind: "Compound",
            index: id.index(),
        })
    }

    pub fn solid_faces(&self, solid_id: SolidId) -> KernelResult<Vec<Oriented<Face>>> {
        let solid = self.solid(solid_id)?;
        let mut faces = Vec::new();
        faces.extend(self.shell(solid.outer_shell)?.faces.iter().copied());
        for &inner_id in &solid.inner_shells {
            faces.extend(self.shell(inner_id)?.faces.iter().copied());
        }
        Ok(faces)
    }

    pub fn solid_edges(&self, solid_id: SolidId) -> KernelResult<Vec<EdgeId>> {
        let faces = self.solid_faces(solid_id)?;
        let mut seen = HashSet::new();
        let mut result = Vec::new();
        for of in faces {
            let face = self.face(of.id)?;
            self.collect_wire_edges(face.outer_wire, &mut seen, &mut result)?;
            for &inner_wire in &face.inner_wires {
                self.collect_wire_edges(inner_wire, &mut seen, &mut result)?;
            }
        }
        Ok(result)
    }

    pub fn solid_vertices(&self, solid_id: SolidId) -> KernelResult<Vec<VertexId>> {
        let edges = self.solid_edges(solid_id)?;
        let mut seen = HashSet::new();
        let mut result = Vec::new();
        for edge_id in edges {
            let edge = self.edge(edge_id)?;
            if seen.insert(edge.start) {
                result.push(edge.start);
            }
            if seen.insert(edge.end) {
                result.push(edge.end);
            }
        }
        Ok(result)
    }

    /// Returns all faces of `solid_id` that reference `edge_id` in their outer or inner wires.
    pub fn edge_faces(&self, solid_id: SolidId, edge_id: EdgeId) -> KernelResult<Vec<FaceId>> {
        let mut out = Vec::new();
        for of in self.solid_faces(solid_id)? {
            let face = self.face(of.id)?;
            let mut found = self
                .wire(face.outer_wire)?
                .edges
                .iter()
                .any(|oe| oe.id == edge_id);
            if !found {
                for &iw in &face.inner_wires {
                    if self.wire(iw)?.edges.iter().any(|oe| oe.id == edge_id) {
                        found = true;
                        break;
                    }
                }
            }
            if found {
                out.push(of.id);
            }
        }
        Ok(out)
    }

    /// Returns all unique edges of `solid_id` incident to `vertex_id`.
    pub fn vertex_edges(
        &self,
        solid_id: SolidId,
        vertex_id: VertexId,
    ) -> KernelResult<Vec<EdgeId>> {
        let mut out = Vec::new();
        for eid in self.solid_edges(solid_id)? {
            let edge = self.edge(eid)?;
            if edge.start == vertex_id || edge.end == vertex_id {
                out.push(eid);
            }
        }
        Ok(out)
    }

    pub fn solid_bbox(&self, solid_id: SolidId) -> KernelResult<BBox3> {
        let vertices = self.solid_vertices(solid_id)?;
        let Some(&first_vid) = vertices.first() else {
            return Err(KernelError::InvalidTopology {
                detail: "solid has no vertices".to_owned(),
            });
        };
        let mut bbox = BBox3::from_point(self.vertex(first_vid)?.point);
        for &vid in &vertices[1..] {
            bbox.expand_point(self.vertex(vid)?.point);
        }
        for edge_id in self.solid_edges(solid_id)? {
            let edge = self.edge(edge_id)?;
            if edge.is_degenerated {
                continue;
            }
            if let Some(curve) = &edge.curve {
                for i in 1..CURVE_BBOX_SAMPLES {
                    let pt = curve.point(edge.range.lerp(i as f64 / CURVE_BBOX_SAMPLES as f64));
                    if pt.is_finite() {
                        bbox.expand_point(pt);
                    }
                }
            }
        }
        Ok(bbox)
    }

    fn collect_wire_edges(
        &self,
        wire_id: WireId,
        seen: &mut HashSet<EdgeId>,
        out: &mut Vec<EdgeId>,
    ) -> KernelResult<()> {
        let wire = self.wire(wire_id)?;
        for oe in &wire.edges {
            if seen.insert(oe.id) {
                out.push(oe.id);
            }
        }
        Ok(())
    }
}
