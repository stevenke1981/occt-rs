//! Edge and vertex adjacency of one solid, and outward face normals.

use std::collections::HashMap;
use std::f64::consts::TAU;

use crate::analysis::{PreparedShape, Shape};
use occt_core::{KernelResult, SurfaceDescriptor};
use occt_math::{Point3, Vec3};
use occt_topo::{BRepStore, Edge, EdgeId, Face, FaceId, Orientation, Oriented, SolidId, VertexId};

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
    /// Wires of each face, outer first, running with the face on the left of
    /// the stored surface normal.
    pub wires: HashMap<FaceId, Vec<Vec<Oriented<Edge>>>>,
    /// Outward normal equals the natural surface normal.
    pub sense: HashMap<FaceId, bool>,
    pub uses: HashMap<EdgeId, Vec<Use>>,
    /// Edges at a vertex with the end that touches it; a closed edge twice.
    pub at: HashMap<VertexId, Vec<(EdgeId, usize)>>,
    /// Vertices carrying a degenerate edge.
    pub degenerate: Vec<VertexId>,
}

impl Topology {
    pub fn new(store: &mut BRepStore, solid: SolidId) -> KernelResult<Self> {
        if !occt_topo::validate_solid(store, solid)?.is_closed_manifold {
            return Err(unsupported("the input solid is not a closed manifold"));
        }
        let data = store.solid(solid)?.clone();
        let mut out = Self::default();
        for shell in std::iter::once(data.outer_shell).chain(data.inner_shells.iter().copied()) {
            let faces = store.shell(shell)?.faces.clone();
            for oriented in &faces {
                let face = store.face(oriented.id)?.clone();
                let sense = oriented.orientation.compose(face.orientation);
                out.sense.insert(oriented.id, sense == Orientation::Forward);
                let mut wires = Vec::new();
                for wire in std::iter::once(face.outer_wire).chain(face.inner_wires.clone()) {
                    wires.push(store.wire(wire)?.edges.clone());
                }
                out.orient(store, oriented.id, &mut wires)?;
                for wire in &wires {
                    for oe in wire {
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
                out.wires.insert(oriented.id, wires);
            }
            out.shells.push(faces);
        }
        Ok(out)
    }

    /// Producers disagree about the direction of wires on reversed faces and
    /// of holes bounded by a closed edge, so it is found on the face itself.
    fn orient(
        &self,
        store: &mut BRepStore,
        face: FaceId,
        wires: &mut [Vec<Oriented<Edge>>],
    ) -> KernelResult<()> {
        if store.face(face)?.surface.descriptor().is_none() {
            return Ok(());
        }
        let carrier = surface(store, face)?;
        let mut region = None;
        let uses: Vec<EdgeId> = wires.iter().flatten().map(|oe| oe.id).collect();
        for wire in wires {
            let mut probe = None;
            for oe in wire.iter() {
                let edge = store.edge(oe.id)?;
                if edge.is_degenerated || uses.iter().filter(|&&e| e == oe.id).count() > 1 {
                    continue;
                }
                let (middle, along) = match &edge.curve {
                    Some(curve) => {
                        let t = edge.range.lerp(0.5);
                        (curve.point(t), curve.d1(t))
                    }
                    None => {
                        let a = store.vertex(edge.start)?.point;
                        let b = store.vertex(edge.end)?.point;
                        (a.midpoint(b), b - a)
                    }
                };
                let along = if oe.orientation == Orientation::Forward {
                    along
                } else {
                    -along
                };
                probe = along.try_normalize().map(|d| (middle, d.as_vec()));
                break;
            }
            let Some((middle, along)) = probe else {
                continue;
            };
            let along = if self.sense[&face] { along } else { -along };
            // Left of the travel, seen from outside the material.
            let left = normal(store, self, face, middle)?.cross(along);
            if region.is_none() {
                region = Some(PreparedShape::new(store, Shape::Face(face))?);
            }
            let Some(region) = &region else {
                continue;
            };
            let lies = |store: &mut BRepStore, side: Vec3, step: f64| -> KernelResult<bool> {
                let uv = invert(carrier, middle + side * step);
                let vertex = store.add_vertex(carrier.point(uv[0], uv[1]), 1e-7);
                let vertex = PreparedShape::new(store, Shape::Vertex(vertex))?;
                Ok(region.distance(&vertex)?.distance < 0.1 * step)
            };
            for step in [1e-4, 1e-6] {
                if lies(store, left, step)? {
                    break;
                }
                if lies(store, -left, step)? {
                    wire.reverse();
                    for oe in wire.iter_mut() {
                        *oe = oe.flipped();
                    }
                    break;
                }
            }
        }
        Ok(())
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
