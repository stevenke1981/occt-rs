//! Assembles a closed solid from a tube of four-sided faces: section edges
//! run along `s`, rails along `t`, with planar caps unless the tube is closed.

use std::sync::Arc;

use occt_core::{Curve3d, KernelResult, ParamRange, Surface, UvRange};
use occt_geom::Plane;
use occt_math::{Ax3, Dir3, Point3, Tolerance};
use occt_topo::{
    BRepStore, Edge, EdgeId, Face, Orientation, Oriented, Shell, Solid, SolidId, VertexId, Wire,
    validate_solid, validate_solid_geometry,
};

use super::check::{self, Mesh};
use super::profile::newell;
use super::{TOL, invalid};

#[derive(Debug, Clone)]
pub(super) struct EdgeSpec {
    pub curve: Arc<dyn Curve3d>,
    pub range: ParamRange,
}

impl EdgeSpec {
    pub fn new(curve: Arc<dyn Curve3d>, range: ParamRange) -> Self {
        Self { curve, range }
    }

    pub fn point(&self, f: f64) -> Point3 {
        self.curve.point(self.range.lerp(f))
    }
}

pub(super) struct Patch {
    pub surface: Arc<dyn Surface>,
    /// The natural normal equals `section tangent x rail tangent`.
    pub same: bool,
    /// `samples[s][t]`; neighbouring patches must share boundary points.
    pub samples: Vec<Vec<Point3>>,
}

/// Indices are `[station or segment][profile edge]`.
pub(super) struct Grid {
    pub corners: Vec<Vec<Point3>>,
    pub sections: Vec<Vec<EdgeSpec>>,
    /// Rail of corner `i` across a segment; `None` when the corner stays put.
    pub rails: Vec<Vec<Option<EdgeSpec>>>,
    /// `None` when the whole section edge stays put (it lies on an axis).
    pub patches: Vec<Vec<Option<Patch>>>,
    /// The last segment returns to the first station, so there are no caps.
    pub periodic: bool,
}

struct Builder<'a> {
    store: &'a mut BRepStore,
}

impl Builder<'_> {
    fn edge(&mut self, spec: &EdgeSpec, start: VertexId, end: VertexId) -> EdgeId {
        self.store.add_edge(Edge {
            start,
            end,
            curve: Some(spec.curve.clone()),
            range: spec.range,
            tolerance: TOL,
            is_degenerated: false,
        })
    }

    fn pole(&mut self, vertex: VertexId) -> EdgeId {
        self.store.add_edge(Edge {
            start: vertex,
            end: vertex,
            curve: None,
            range: ParamRange {
                start: 0.0,
                end: std::f64::consts::TAU,
            },
            tolerance: TOL,
            is_degenerated: true,
        })
    }

    /// A face bounded by `loops`, the outer one first.
    fn face(
        &mut self,
        surface: Arc<dyn Surface>,
        loops: Vec<Vec<Oriented<Edge>>>,
        forward: bool,
    ) -> Oriented<Face> {
        let mut wires: Vec<_> = loops
            .into_iter()
            .map(|edges| self.store.add_wire(Wire::new(edges, true)))
            .collect();
        let outer_wire = wires.remove(0);
        let inner_wires = wires;
        Oriented::forward(self.store.add_face(Face {
            surface,
            outer_wire,
            inner_wires,
            orientation: if forward {
                Orientation::Forward
            } else {
                Orientation::Reversed
            },
            tolerance: TOL,
        }))
    }
}

/// Approximate length, to tell the outer of two concentric circles.
fn length(spec: &EdgeSpec) -> f64 {
    (0..16)
        .map(|i| {
            spec.point(f64::from(i) / 16.0)
                .distance(spec.point(f64::from(i + 1) / 16.0))
        })
        .sum()
}

struct Cap {
    plane: Plane,
    polygon: Vec<Point3>,
}

/// The planar face bounded by `polygon`, with the normal it winds around.
fn cap(polygon: Vec<Point3>) -> KernelResult<Cap> {
    let normal = Dir3::try_from_vec(newell(&polygon))
        .ok_or_else(|| invalid("an end section encloses no area"))?;
    let origin = polygon[0];
    let size = polygon
        .iter()
        .map(|p| p.distance(origin))
        .fold(1.0_f64, f64::max);
    if polygon
        .iter()
        .any(|&p| (p - origin).dot(normal.as_vec()).abs() > 1e-7 * size)
    {
        return Err(invalid("an end section is not planar"));
    }
    let x = normal.any_orthogonal();
    let y = Dir3::try_from_vec(normal.cross(x)).ok_or_else(|| invalid("degenerate cap"))?;
    let frame = Ax3 {
        origin,
        x_dir: x,
        y_dir: y,
        z_dir: normal,
    };
    let range = ParamRange::try_new(-2.0 * size, 2.0 * size)?;
    Ok(Cap {
        plane: Plane::new(frame, UvRange::new(range, range)),
        polygon,
    })
}

impl Grid {
    /// Samples along section `i` at the `t = 0` or `t = 1` side of a segment.
    fn boundary(&self, segment: usize, station: usize, i: usize, end: bool) -> Vec<Point3> {
        match &self.patches[segment][i] {
            Some(patch) => patch
                .samples
                .iter()
                .map(|row| row[if end { row.len() - 1 } else { 0 }])
                .collect(),
            None => {
                let edge = &self.sections[station][i];
                vec![edge.point(0.0), edge.point(1.0)]
            }
        }
    }

    fn loop_points(&self, segment: usize, station: usize, end: bool) -> Vec<Point3> {
        let mut out = Vec::new();
        for i in 0..self.patches[segment].len() {
            let edge = self.boundary(segment, station, i, end);
            out.extend_from_slice(&edge[..edge.len() - 1]);
        }
        out
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SolidId> {
        let segments = self.patches.len();
        let n = self.sections[0].len();
        let stations = if self.periodic {
            segments
        } else {
            segments + 1
        };
        let caps = if self.periodic {
            Vec::new()
        } else {
            let mut bottom = self.loop_points(0, 0, false);
            bottom.reverse();
            vec![
                cap(bottom)?,
                cap(self.loop_points(segments - 1, segments, true))?,
            ]
        };
        let mut mesh = Mesh::default();
        for patch in self.patches.iter().flatten().flatten() {
            mesh.add_grid(&patch.samples);
        }
        for cap in &caps {
            mesh.add_polygon(&cap.polygon, cap.plane.frame().z_dir)?;
        }
        check::self_intersection(&mesh)?;
        let volume = mesh.signed_volume();
        if !volume.is_finite() || volume.abs() <= 1e-12 {
            return Err(invalid("the swept region has no volume"));
        }
        let flip = volume < 0.0;

        let mut b = Builder { store };
        let mut vertices: Vec<Vec<VertexId>> = Vec::with_capacity(stations);
        for j in 0..stations {
            let ring = (0..n)
                .map(|i| match j {
                    0 => b.store.add_vertex(self.corners[0][i], TOL),
                    _ if self.rails[j - 1][i].is_none() => vertices[j - 1][i],
                    _ => b.store.add_vertex(self.corners[j][i], TOL),
                })
                .collect();
            vertices.push(ring);
        }
        let fixed: Vec<bool> = (0..n)
            .map(|i| self.patches.iter().all(|row| row[i].is_none()))
            .collect();
        let mut sections: Vec<Vec<EdgeId>> = Vec::with_capacity(stations);
        for (j, (specs, ends)) in self.sections.iter().zip(&vertices).enumerate() {
            let ring = (0..n)
                .map(|i| {
                    if j > 0 && fixed[i] {
                        sections[0][i]
                    } else {
                        b.edge(&specs[i], ends[i], ends[(i + 1) % n])
                    }
                })
                .collect();
            sections.push(ring);
        }
        let mut faces = Vec::new();
        for (j, row) in self.patches.into_iter().enumerate() {
            let next = (j + 1) % stations;
            let rails: Vec<(EdgeId, bool)> = (0..n)
                .map(|i| match &self.rails[j][i] {
                    Some(spec) => (b.edge(spec, vertices[j][i], vertices[next][i]), false),
                    None => (b.pole(vertices[j][i]), true),
                })
                .collect();
            for (i, patch) in row.into_iter().enumerate() {
                let Some(patch) = patch else { continue };
                let plane = matches!(
                    patch.surface.descriptor(),
                    Some(occt_core::SurfaceDescriptor::Plane { .. })
                );
                let after = rails[(i + 1) % n];
                let mut loops = if plane && self.periodic && segments == 1 {
                    // No seam edge on a plane: each circle is its own wire,
                    // the longer one outside.
                    let mut circles: Vec<(f64, Oriented<Edge>)> = [(i + 1, true), (i, false)]
                        .into_iter()
                        .filter_map(|(k, ahead)| {
                            let k = k % n;
                            let spec = self.rails[j][k].as_ref()?;
                            let edge = rails[k].0;
                            let edge = if ahead {
                                Oriented::forward(edge)
                            } else {
                                Oriented::reversed(edge)
                            };
                            Some((length(spec), edge))
                        })
                        .collect();
                    circles.sort_by(|a, b| b.0.total_cmp(&a.0));
                    circles.into_iter().map(|(_, edge)| vec![edge]).collect()
                } else {
                    let mut wire = vec![Oriented::forward(sections[j][i])];
                    if !(plane && after.1) {
                        wire.push(Oriented::forward(after.0));
                    }
                    wire.push(Oriented::reversed(sections[next][i]));
                    if !(plane && rails[i].1) {
                        wire.push(Oriented::reversed(rails[i].0));
                    }
                    vec![wire]
                };
                if !patch.same {
                    for wire in &mut loops {
                        wire.reverse();
                        for edge in wire.iter_mut() {
                            *edge = edge.flipped();
                        }
                    }
                }
                faces.push(b.face(patch.surface, loops, patch.same != flip));
            }
        }
        for (k, cap) in caps.into_iter().enumerate() {
            let wire = if k == 0 {
                (0..n)
                    .rev()
                    .map(|i| Oriented::reversed(sections[0][i]))
                    .collect()
            } else {
                (0..n)
                    .map(|i| Oriented::forward(sections[stations - 1][i]))
                    .collect()
            };
            faces.push(b.face(Arc::new(cap.plane), vec![wire], !flip));
        }
        let shell = b.store.add_shell(Shell::new(faces, true));
        let solid = b.store.add_solid(Solid::new(shell, Vec::new()));
        let report = validate_solid(b.store, solid)?;
        if !report.is_closed_manifold {
            return Err(invalid(&format!(
                "the sweep did not close: {} open and {} non-manifold edges",
                report.open_edges, report.non_manifold_edges
            )));
        }
        validate_solid_geometry(b.store, solid, Tolerance::STANDARD)?;
        Ok(solid)
    }
}
