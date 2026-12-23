//! Edge and vertex adjacency of one solid, and outward face normals.

use std::collections::HashMap;
use std::f64::consts::TAU;

use occt_core::{KernelResult, SurfaceDescriptor};
use occt_math::{Point3, Vec3};
use occt_topo::{BRepStore, EdgeId, Face, FaceId, Orientation, Oriented, SolidId, VertexId};

use super::curves::Path;
use super::unsupported;

#[derive(Debug, Clone, Copy)]
pub(super) struct Use {
    pub face: FaceId,
    /// Traversal of the edge with the outward face normal up.
    pub forward: bool,
}

#[derive(Debug, Default)]
pub(super) struct Topology {
    /// Faces of each shell, outer shell first.
    pub shells: Vec<Vec<Oriented<Face>>>,
    /// Outward normal equals the natural surface normal.
    pub sense: HashMap<FaceId, bool>,
    pub uses: HashMap<EdgeId, Vec<Use>>,
    /// Edges at a vertex with the end that touches it; a closed edge twice.
    pub at: HashMap<VertexId, Vec<(EdgeId, usize)>>,
    /// Vertices carrying a degenerate edge.
    pub degenerate: Vec<VertexId>,
}

impl Topology {
    pub fn new(store: &BRepStore, solid: SolidId) -> KernelResult<Self> {
        if !occt_topo::validate_solid(store, solid)?.is_closed_manifold {
            return Err(unsupported("the input solid is not a closed manifold"));
        }
        let data = store.solid(solid)?;
        let mut out = Self::default();
        for shell in std::iter::once(data.outer_shell).chain(data.inner_shells.iter().copied()) {
            let mut faces = Vec::new();
            for oriented in &store.shell(shell)?.faces {
                let face = store.face(oriented.id)?;
                let sense = oriented.orientation.compose(face.orientation);
                out.sense.insert(oriented.id, sense == Orientation::Forward);
                faces.push(*oriented);
                for wire in std::iter::once(face.outer_wire).chain(face.inner_wires.clone()) {
                    for oe in &store.wire(wire)?.edges {
                        let edge = store.edge(oe.id)?;
                        if edge.is_degenerated {
                            out.degenerate.push(edge.start);
                            continue;
                        }
                        let uses = out.uses.entry(oe.id).or_default();
                        if uses.is_empty() {
                            out.at.entry(edge.start).or_default().push((oe.id, 0));
                            out.at.entry(edge.end).or_default().push((oe.id, 1));
                        }
                        uses.push(Use {
                            face: oriented.id,
                            forward: oe.orientation.compose(sense) == Orientation::Forward,
                        });
                    }
                }
            }
            out.shells.push(faces);
        }
        Ok(out)
    }

    /// The two faces of an edge; a seam gives the same face twice.
    pub fn faces(&self, edge: EdgeId) -> [FaceId; 2] {
        let uses = &self.uses[&edge];
        [uses[0].face, uses[uses.len() - 1].face]
    }
}

/// Analytic surface of a face.
pub(super) fn surface(store: &BRepStore, face: FaceId) -> KernelResult<SurfaceDescriptor> {
    store
        .face(face)?
        .surface
        .descriptor()
        .ok_or_else(|| unsupported("a face next to the blend is not an analytic surface"))
}

/// Parameters of a point on an analytic surface; `u` in `(-pi, pi]`.
pub(super) fn invert(surface: SurfaceDescriptor, p: Point3) -> [f64; 2] {
    match surface {
        SurfaceDescriptor::Plane { frame } => {
            let (x, y, _) = frame.to_local_coords(p);
            [x, y]
        }
        SurfaceDescriptor::Cylinder { frame, .. } => {
            let (x, y, z) = frame.to_local_coords(p);
            [y.atan2(x), z]
        }
        SurfaceDescriptor::Cone {
            frame,
            ref_radius,
            semi_angle,
        } => {
            let (x, y, z) = frame.to_local_coords(p);
            let (s, c) = semi_angle.sin_cos();
            [y.atan2(x), (x.hypot(y) - ref_radius) * s + z * c]
        }
        SurfaceDescriptor::Sphere { frame, .. } => {
            let (x, y, z) = frame.to_local_coords(p);
            [y.atan2(x), z.atan2(x.hypot(y))]
        }
        SurfaceDescriptor::Torus {
            frame,
            major_radius,
            ..
        } => {
            let (x, y, z) = frame.to_local_coords(p);
            [
                y.atan2(x),
                z.atan2(x.hypot(y) - major_radius).rem_euclid(TAU),
            ]
        }
        _ => [0.0, 0.0],
    }
}

/// Outward unit normal of a face at a point on it.
pub(super) fn normal(
    store: &BRepStore,
    topo: &Topology,
    face: FaceId,
    p: Point3,
) -> KernelResult<Vec3> {
    let surface = surface(store, face)?;
    let uv = invert(surface, p);
    if surface.point(uv[0], uv[1]).distance(p) > 1e-6 {
        return Err(unsupported("an edge does not lie on its face"));
    }
    let (du, dv) = surface.d1(uv[0], uv[1]);
    let n = du
        .cross(dv)
        .try_normalize()
        .ok_or_else(|| unsupported("a face is singular on an edge to be blended"))?
        .as_vec();
    Ok(if topo.sense[&face] { n } else { -n })
}

/// Unit tangent of a path at one of its ends, in the direction of the edge.
pub(super) fn tangent(path: &Path, end: usize) -> Vec3 {
    match *path {
        Path::Line { dir, .. } => dir.as_vec(),
        Path::Circle { frame, sweep, .. } => {
            let t = if end == 0 { 0.0 } else { sweep };
            let (s, c) = t.sin_cos();
            frame.y_dir * c - frame.x_dir * s
        }
    }
}
