//! Lofts, sweeps, threads, revolutions and prisms of curved profiles
//! (`BRepOffsetAPI_ThruSections`, `BRepOffsetAPI_MakePipeShell`,
//! `BRepPrimAPI_MakeRevol`, `BRepPrimAPI_MakePrism`).
//!
//! Every face is a plane, a quadric, a torus or a B-spline surface. Results are
//! checked for closure and, on a sampled boundary, for self-intersection.

mod bezier;
mod check;
mod compat;
mod frame;
mod grid;
mod interp;
mod loft;
mod path;
mod pipe;
mod profile;
mod revolve;
mod spline_pipe;
mod thread;
mod twist;

pub use frame::FrameLaw;
pub use loft::MakeThruSections;
pub use path::RailSegment;
pub use pipe::{MakeExtrusion, MakePipeShell, Rail};
pub use profile::{Profile, ProfileEdge};
pub use revolve::MakeRevolved;
pub use thread::MakeThread;
pub use twist::MakeTwistedSweep;

use occt_core::{KernelError, KernelResult};
use occt_math::{Ax1, Dir3, Point3, Trsf, Vec3};
use occt_topo::SolidId;

/// Model-space confusion distance used for the built topology.
const TOL: f64 = 1e-7;

/// A built solid and the largest distance between its surfaces and the exact
/// swept shape; zero when every surface is exact.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SweptSolid {
    pub solid: SolidId,
    pub deviation: f64,
}

fn invalid(detail: &str) -> KernelError {
    KernelError::InvalidTopology {
        detail: format!("sweep: {detail}"),
    }
}

fn unsupported(detail: &str) -> KernelError {
    KernelError::UnsupportedOperation {
        detail: format!("sweep: {detail}"),
    }
}

/// The smallest rotation taking direction `from` to direction `to`.
fn minimal_rotation(from: Dir3, to: Dir3) -> KernelResult<Trsf> {
    let axis: Vec3 = from.cross(to);
    let sin = axis.norm();
    let cos = from.dot(to);
    match Dir3::try_from_vec(axis) {
        Some(direction) if sin > 1e-12 => Ok(Trsf::rotation(
            Ax1 {
                origin: Point3::ORIGIN,
                direction,
            },
            sin.atan2(cos),
        )),
        _ if cos > 0.0 => Ok(Trsf::rotation(
            Ax1 {
                origin: Point3::ORIGIN,
                direction: Dir3::Z,
            },
            0.0,
        )),
        _ => Err(unsupported("a half-turn between consecutive directions")),
    }
}
