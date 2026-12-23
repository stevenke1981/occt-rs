//! Local features on existing solids: constant-radius fillets and chamfers
//! (`BRepFilletAPI_MakeFillet`, `MakeChamfer`).
//!
//! Fillets and chamfers that are planes, cylinders, cones, spheres or tori are
//! exact. Fillets along closed edge loops that need another surface (saddle
//! and ellipse edges, spline faces) are quintic B-splines within 2e-7 of the
//! rolling ball, reported as [`Blended::deviation`]. A configuration that
//! cannot be built is reported as an error; nothing is approximated by a mesh.

mod adjacency;
mod blend;
mod carrier;
mod curves;
mod framed;
mod junction;
mod rebuild;
mod roll;
mod section;
mod spine;

use occt_core::{KernelError, KernelResult};
use occt_math::Point3;
use occt_topo::{BRepStore, EdgeId, SolidId};

use crate::analysis::{Shape, check_shape};

/// Cross section of a blend along an edge.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Profile {
    /// Rolling-ball fillet of this radius.
    Fillet(f64),
    /// Flat chamfer setting back this distance on both faces.
    Chamfer(f64),
}

impl Profile {
    fn size(self) -> f64 {
        match self {
            Self::Fillet(s) | Self::Chamfer(s) => s,
        }
    }
}

pub(crate) fn unsupported(detail: impl Into<String>) -> KernelError {
    KernelError::UnsupportedOperation {
        detail: format!("blend: {}", detail.into()),
    }
}

/// The radius or distance does not fit the faces.
pub(crate) fn too_large(detail: impl Into<String>) -> KernelError {
    KernelError::InvalidParameter {
        context: "blend size",
        detail: format!("too large: {}", detail.into()),
    }
}

/// A blended solid and how far its blend faces are from exact.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Blended {
    pub solid: SolidId,
    /// Zero for planes, cylinders, cones, spheres and tori; for B-spline
    /// blends the largest distance found from the true rolling-ball surface.
    pub deviation: f64,
}

/// Fillets `edges` of `solid` with a constant radius. Edges tangent to a
/// selected edge are filleted with it, as in Open CASCADE. Closed edge loops
/// between other surfaces get a B-spline blend; see [`blend_edges`].
pub fn fillet_edges(
    store: &mut BRepStore,
    solid: SolidId,
    edges: &[EdgeId],
    radius: f64,
) -> KernelResult<SolidId> {
    blend_edges(store, solid, edges, Profile::Fillet(radius)).map(|b| b.solid)
}

/// Chamfers `edges` of `solid`, setting back `distance` on both faces.
pub fn chamfer_edges(
    store: &mut BRepStore,
    solid: SolidId,
    edges: &[EdgeId],
    distance: f64,
) -> KernelResult<SolidId> {
    blend_edges(store, solid, edges, Profile::Chamfer(distance)).map(|b| b.solid)
}

/// Applies `profile` to `edges` and their tangent chains. The input solid is
/// left unchanged.
pub fn blend_edges(
    store: &mut BRepStore,
    solid: SolidId,
    edges: &[EdgeId],
    profile: Profile,
) -> KernelResult<Blended> {
    let size = profile.size();
    if !size.is_finite() || size <= 1e-6 {
        return Err(KernelError::InvalidParameter {
            context: "blend size",
            detail: format!("expected a finite positive size, got {size}"),
        });
    }
    if edges.is_empty() {
        return Err(KernelError::InvalidParameter {
            context: "blend edges",
            detail: "no edge selected".into(),
        });
    }
    let topo = adjacency::Topology::new(store, solid)?;
    for &e in edges {
        if !topo.uses.contains_key(&e) {
            return Err(KernelError::EntityNotFound {
                kind: "edge",
                index: e.index(),
            });
        }
    }
    let swept = blend::chain(store, &topo, edges, profile).and_then(|blends| {
        let plan = junction::resolve(store, &topo, &blends, profile)?;
        rebuild::solid(store, &topo, &blends, &plan)
    });
    let (result, deviation) = match (swept, profile) {
        (Ok(solid), _) => (solid, 0.0),
        // No plane, cylinder or torus fits: roll a ball along the loop.
        (Err(error @ KernelError::UnsupportedOperation { .. }), Profile::Fillet(radius)) => {
            match roll::fillet(store, &topo, edges, radius) {
                Ok(rolled) => rolled,
                Err(KernelError::UnsupportedOperation { detail }) => {
                    return Err(KernelError::UnsupportedOperation {
                        detail: format!("{error}; {detail}"),
                    });
                }
                Err(other) => return Err(other),
            }
        }
        (Err(error), _) => return Err(error),
    };
    validate(store, result)?;
    Ok(Blended {
        solid: result,
        deviation,
    })
}

/// The blended solid must be closed, clean and have positive volume; a blend
/// that runs out of its faces shows up here.
fn validate(store: &BRepStore, solid: SolidId) -> KernelResult<()> {
    let topology = occt_topo::validate_solid(store, solid)?;
    if !topology.is_closed_manifold {
        return Err(unsupported("the result is not a closed manifold"));
    }
    let report = check_shape(store, Shape::Solid(solid))?;
    if let Some(problem) = report.problems.first() {
        return Err(too_large(format!(
            "the blend runs out of its faces ({:?} near {:?})",
            problem.kind, problem.point
        )));
    }
    if let Some(open) = report.unchecked.first() {
        return Err(unsupported(format!(
            "the result could not be checked: {open}"
        )));
    }
    Ok(())
}

/// The edge of `solid` passing closest to `point`, for selecting edges.
pub fn edge_near(store: &BRepStore, solid: SolidId, point: Point3) -> KernelResult<EdgeId> {
    let mut best: Option<(f64, EdgeId)> = None;
    for id in store.solid_edges(solid)? {
        let edge = store.edge(id)?;
        if edge.is_degenerated {
            continue;
        }
        let ends = [
            store.vertex(edge.start)?.point,
            store.vertex(edge.end)?.point,
        ];
        let distance = curves::distance(edge.curve.as_deref(), edge.range, ends, point);
        if best.is_none_or(|b| distance < b.0) {
            best = Some((distance, id));
        }
    }
    best.map(|b| b.1)
        .ok_or_else(|| KernelError::InvalidTopology {
            detail: "the solid has no edges".into(),
        })
}
