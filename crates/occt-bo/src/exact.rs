//! Regularized solid operations without tessellation.
mod blind;
mod freeform;
mod general;
mod miter_cyl;
mod notch;
mod oblique;
mod orthogonal;
mod round;
mod steinmetz;
mod tee;
pub use freeform::tessellate_height_field;
pub use general::{exact_solid_measure, general_boolean_solids, tessellate_trimmed_solid};

use crate::BooleanOp;
use occt_core::{KernelError, KernelResult};
use occt_math::Tolerance;
use occt_topo::{BRepStore, SolidId, validate_solid, validate_solid_geometry};

fn unsupported(reason: &str) -> KernelError {
    KernelError::UnsupportedOperation {
        detail: format!("exact boolean: {reason}"),
    }
}

/// Performs a regularized Boolean on closed solids. Returns one handle per
/// volumetric component, possibly none. An unchanged component may reuse an
/// input handle. Touching faces, edges and points alone have no common volume.
///
/// Supports axis-aligned orthogonal polyhedra, convex planar polyhedron
/// `Common`, overlapping `Fuse` and oblique `Cut` (including multiple planes
/// and cavities), sealed cylinder cavities, stepped unions, parallel eccentric cylinders with
/// overlapping axial ranges, and drilling a rectangular box including
/// perimeter/multi-arc cuts. Equal-radius and unequal-radius (`R > r`) cylinders
/// with intersecting axes are supported when all end caps clear the intersection.
/// A rectangular polynomial B-spline height field can be intersected with a
/// through-box or cut across its full X or Y extent. The spline geometry is
/// preserved. Box unions support separation, containment and base extensions.
/// Predicates use floating-point coordinates and the supplied spatial tolerance.
/// Configurations outside these special cases go to a general engine for
/// planar, cylindrical, conical, spherical and toroidal faces that meet
/// transversally (see [`general_boolean_solids`]).
/// Never falls back to tessellation. Unsupported intersections return an error.
pub fn boolean_solids_exact(
    store: &mut BRepStore,
    a: SolidId,
    b: SolidId,
    op: BooleanOp,
    tol: Tolerance,
) -> KernelResult<Vec<SolidId>> {
    if !tol.confusion.is_finite() || tol.confusion <= 0.0 {
        return Err(KernelError::InvalidParameter {
            context: "boolean_solids_exact",
            detail: "expected a finite positive spatial tolerance".into(),
        });
    }
    for id in [a, b] {
        check_solid(store, id, tol)?;
    }
    if a == b {
        return Ok(if op == BooleanOp::Cut {
            vec![]
        } else {
            vec![a]
        });
    }
    let result = match special_cases(store, a, b, op, tol) {
        // The general engine takes every configuration no special case covers.
        Err(error @ KernelError::UnsupportedOperation { .. }) => {
            match general::general_boolean_solids(store, a, b, op, tol) {
                Ok(result) => result,
                Err(KernelError::UnsupportedOperation { detail }) => {
                    return Err(KernelError::UnsupportedOperation {
                        detail: format!("{error}; {detail}"),
                    });
                }
                Err(_) => return Err(error),
            }
        }
        result => result?,
    };
    for &id in &result {
        check_solid(store, id, tol)?;
    }
    Ok(result)
}

fn special_cases(
    store: &mut BRepStore,
    a: SolidId,
    b: SolidId,
    op: BooleanOp,
    tol: Tolerance,
) -> KernelResult<Vec<SolidId>> {
    if let Some(result) = steinmetz::apply(store, a, b, op, tol)? {
        return Ok(result);
    }
    if let Some(result) = tee::apply(store, a, b, op, tol)? {
        return Ok(result);
    }
    if let Some(result) = miter_cyl::apply(store, a, b, op, tol)? {
        return Ok(result);
    }
    if let Some(result) = round::apply(store, a, b, op, tol)? {
        return Ok(result);
    }
    match orthogonal::apply(store, a, b, op, tol) {
        Err(KernelError::UnsupportedOperation { .. }) => {
            match oblique::apply(store, a, b, op, tol) {
                Err(error @ KernelError::UnsupportedOperation { .. }) => {
                    freeform::apply(store, a, b, op, tol)?.ok_or(error)
                }
                result => result,
            }
        }
        result => result,
    }
}

fn check_solid(store: &BRepStore, id: SolidId, tol: Tolerance) -> KernelResult<()> {
    let report = validate_solid(store, id)?;
    if !report.is_closed_manifold || report.face_count == 0 {
        return Err(KernelError::InvalidTopology {
            detail: "exact Boolean requires closed manifold solids".into(),
        });
    }
    validate_solid_geometry(store, id, tol)
}

fn disjoint(a: SolidId, b: SolidId, op: BooleanOp) -> Vec<SolidId> {
    match op {
        BooleanOp::Fuse => vec![a, b],
        BooleanOp::Cut => vec![a],
        BooleanOp::Common => vec![],
    }
}
