//! Analytic face angles and tessellated pull-direction diagnostics.
use occt_core::{KernelError, KernelResult, SurfaceDescriptor, TessellationParams};
use occt_math::{Dir3, Tolerance};
use occt_mesh::{DraftReport, analyze_draft_angles};
use occt_topo::{BRepStore, Face, Orientation, Oriented, SolidId};

/// Signed draft in radians, following OCCT `Draft::Angle`. Pass a face occurrence
/// from the shell so both the face orientation and its use are accounted for.
/// Planes accept any pull direction. Cylinders and cones require an axial pull.
pub fn face_draft_angle(
    store: &BRepStore,
    occurrence: Oriented<Face>,
    pull: Dir3,
) -> KernelResult<f64> {
    let face = store.face(occurrence.id)?;
    let angle = match face.surface.descriptor() {
        Some(SurfaceDescriptor::Plane { frame }) => frame.z_dir.dot(pull).clamp(-1.0, 1.0).asin(),
        Some(SurfaceDescriptor::Cylinder { frame, .. }) if axial(frame.z_dir, pull) => 0.0,
        Some(SurfaceDescriptor::Cone {
            frame, semi_angle, ..
        }) if axial(frame.z_dir, pull) => -semi_angle * frame.z_dir.dot(pull).signum(),
        _ => {
            return Err(KernelError::UnsupportedOperation {
                detail: "draft angle requires a plane or an axially pulled cylinder or cone".into(),
            });
        }
    };
    Ok(match occurrence.orientation.compose(face.orientation) {
        Orientation::Forward => angle,
        Orientation::Reversed => -angle,
    })
}

fn axial(axis: Dir3, pull: Dir3) -> bool {
    axis.as_vec().cross(pull.as_vec()).norm() <= Tolerance::STANDARD.angular
}

/// Estimates draft from outward triangle normals. Counts depend on tessellation.
/// The minimum acceptable draft is in degrees, in the inclusive interval 0..=90.
pub fn analyze_solid_draft(
    store: &BRepStore,
    solid: SolidId,
    pull: Dir3,
    min_draft_deg: f64,
    params: TessellationParams,
) -> KernelResult<DraftReport> {
    if !(0.0..=90.0).contains(&min_draft_deg) {
        return Err(KernelError::InvalidParameter {
            context: "analyze_solid_draft",
            detail: "expected a minimum angle in 0..=90 degrees".into(),
        });
    }
    Ok(analyze_draft_angles(
        &crate::tessellate_solid(store, solid, params)?,
        pull,
        min_draft_deg,
    ))
}
