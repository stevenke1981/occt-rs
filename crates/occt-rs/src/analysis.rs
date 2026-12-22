//! Exact queries on trimmed B-Reps: minimum distance with witnesses (in place
//! of `BRepExtrema_DistShapeShape`), point classification
//! (`BRepClass3d_SolidClassifier`), geometric validity checks
//! (`BRepCheck_Analyzer`) and interference audits.
//!
//! Faces may lie on planes, cylinders, cones, spheres, tori, NURBS surfaces and
//! spline sweeps; anything else is refused. Nothing is tessellated.

mod analytic;
mod bezier;
mod cell;
mod check;
mod classify;
mod interference;
mod model;
mod param;
mod poly;
mod search;
mod solve;
mod trim;

pub use check::{CheckReport, Problem, ProblemKind, check_shape};
pub use classify::PointState;
pub use interference::{Audit, Interference, InterferenceStatus, interference_audit};

use occt_core::{KernelError, KernelResult};
use occt_math::Point3;
use occt_topo::{BRepStore, EdgeId, FaceId, ShellId, SolidId, VertexId};

use model::{Item, Model};
use search::{Closest, Search};

/// Separations up to this are contact, as `Precision::Confusion`.
pub const CONTACT: f64 = 1e-7;

fn unsupported(detail: &str) -> KernelError {
    KernelError::UnsupportedOperation {
        detail: format!("exact analysis: {detail}"),
    }
}

/// What a query is about.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Shape {
    Solid(SolidId),
    Shell(ShellId),
    Face(FaceId),
    Edge(EdgeId),
    Vertex(VertexId),
}

/// The entity a witness point lies on.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Support {
    Vertex(VertexId),
    Edge { edge: EdgeId, t: f64 },
    Face { face: FaceId, u: f64, v: f64 },
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Witness {
    pub point: Point3,
    pub support: Support,
}

/// One shape lies inside the material of the other without touching its
/// boundary.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Containment {
    FirstInSecond,
    SecondInFirst,
}

/// Minimum distance between two shapes. As in Open CASCADE, a solid holding the
/// other shape is at distance zero, with both witnesses at one inner point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Distance {
    pub distance: f64,
    pub a: Witness,
    pub b: Witness,
    pub containment: Option<Containment>,
}

impl Distance {
    /// The shapes touch or overlap.
    #[must_use]
    pub fn contact(&self) -> bool {
        self.distance <= CONTACT
    }
}

/// A shape prepared once for repeated queries.
#[derive(Debug)]
pub struct PreparedShape {
    model: Model,
    solid: bool,
    /// A point of every shell, to find a shape enclosed by another.
    probes: Vec<Witness>,
}

fn probes(store: &BRepStore, shape: Shape, model: &Model) -> KernelResult<Vec<Witness>> {
    let shells = match shape {
        Shape::Solid(id) => {
            let solid = store.solid(id)?;
            std::iter::once(solid.outer_shell)
                .chain(solid.inner_shells.iter().copied())
                .collect()
        }
        Shape::Shell(id) => vec![id],
        _ => Vec::new(),
    };
    let vertex = |v: &model::VertexModel| Witness {
        point: v.point,
        support: Support::Vertex(v.id),
    };
    if shells.is_empty() {
        return Ok(model.vertices.first().map(vertex).into_iter().collect());
    }
    let mut out = Vec::new();
    for shell in shells {
        let Some(first) = store.shell(shell)?.faces.first() else {
            continue;
        };
        let face = store.face(first.id)?;
        let edge = store.wire(face.outer_wire)?.edges.first();
        if let Some(edge) = edge {
            let start = store.edge(edge.id)?.start;
            out.extend(model.vertices.iter().find(|v| v.id == start).map(vertex));
        } else if let Some(f) = model.faces.iter().find(|f| f.id == first.id) {
            out.extend(f.interior().map(|uv| Witness {
                point: f.carrier.point(uv),
                support: Support::Face {
                    face: f.id,
                    u: uv[0],
                    v: uv[1],
                },
            }));
        }
    }
    Ok(out)
}

/// Names the lowest-dimensional entity holding a witness.
fn witness(model: &Model, found: (Point3, Item, [f64; 2])) -> Witness {
    const SNAP: f64 = 1e-7;
    let (point, item, uv) = found;
    let near_vertex = |ids: Option<&[VertexId]>| {
        model
            .vertices
            .iter()
            .filter(|v| ids.is_none_or(|ids| ids.contains(&v.id)))
            .find(|v| v.point.distance(point) <= SNAP)
            .map(|v| Support::Vertex(v.id))
    };
    let support = match item {
        Item::Vertex(i) => Support::Vertex(model.vertices[i].id),
        Item::Edge(i) => {
            let e = &model.edges[i];
            near_vertex(Some(&e.ends)).unwrap_or(Support::Edge {
                edge: e.id,
                t: uv[0],
            })
        }
        Item::Face(i) => {
            let f = &model.faces[i];
            let on_edge = || {
                f.trim.sides.iter().find_map(|side| {
                    let e = model.edges.iter().find(|e| e.id == side.edge)?;
                    let at = cell::Geometry::Point(point);
                    let t = (0..=8)
                        .map(|k| {
                            let seed = e.range[0] + (e.range[1] - e.range[0]) * f64::from(k) / 8.0;
                            solve::minimise(
                                (&at, &[[0.0; 2]; 2]),
                                (&e.geometry, &e.limits),
                                [0.0; 2],
                                [seed, 0.0],
                            )
                        })
                        .min_by(|a, b| a.distance.total_cmp(&b.distance))?
                        .b[0];
                    (e.curve.point(t).distance(point) <= SNAP)
                        .then_some(Support::Edge { edge: e.id, t })
                })
            };
            near_vertex(None).or_else(on_edge).unwrap_or(Support::Face {
                face: f.id,
                u: uv[0],
                v: uv[1],
            })
        }
    };
    Witness { point, support }
}

impl PreparedShape {
    pub fn new(store: &BRepStore, shape: Shape) -> KernelResult<Self> {
        let model = Model::build(store, shape)?;
        let probes = probes(store, shape, &model)?;
        Ok(Self {
            solid: matches!(shape, Shape::Solid(_)),
            model,
            probes,
        })
    }

    /// Bounds containing the shape, as `[min, max]` corners.
    #[must_use]
    pub fn bounds(&self) -> [Point3; 2] {
        let b = self.model.bounds();
        [
            Point3::new(b[0].0, b[1].0, b[2].0),
            Point3::new(b[0].1, b[1].1, b[2].1),
        ]
    }

    /// State of a point against a solid or closed shell.
    pub fn classify(&self, point: Point3, tolerance: f64) -> KernelResult<PointState> {
        classify::state(&self.model, point, tolerance.max(1e-9))
    }

    fn closest(&self, other: &Self) -> KernelResult<Closest> {
        let [a, b] = self.bounds();
        let scale = a.distance(Point3::ORIGIN).max(b.distance(Point3::ORIGIN));
        let mut search = Search::new(f64::INFINITY, scale);
        search.run(&self.model, &other.model);
        search
            .best
            .ok_or_else(|| unsupported("no closest pair was found"))
    }

    /// Exact minimum distance to another shape.
    pub fn distance(&self, other: &Self) -> KernelResult<Distance> {
        let found = self.closest(other)?;
        if found.distance > CONTACT {
            // The boundaries are apart, so each shell is wholly in or out.
            for (outer, inner, containment) in [
                (self, other, Containment::SecondInFirst),
                (other, self, Containment::FirstInSecond),
            ] {
                if !outer.solid {
                    continue;
                }
                for probe in &inner.probes {
                    if outer.classify(probe.point, CONTACT)? == PointState::In {
                        return Ok(Distance {
                            distance: 0.0,
                            a: *probe,
                            b: *probe,
                            containment: Some(containment),
                        });
                    }
                }
            }
        }
        Ok(Distance {
            distance: found.distance,
            a: witness(&self.model, found.a),
            b: witness(&other.model, found.b),
            containment: None,
        })
    }
}

/// Exact minimum distance between two shapes of one store.
pub fn distance(store: &BRepStore, a: Shape, b: Shape) -> KernelResult<Distance> {
    PreparedShape::new(store, a)?.distance(&PreparedShape::new(store, b)?)
}

/// State of a point against a solid.
pub fn classify_point(
    store: &BRepStore,
    solid: SolidId,
    point: Point3,
    tolerance: f64,
) -> KernelResult<PointState> {
    PreparedShape::new(store, Shape::Solid(solid))?.classify(point, tolerance)
}
