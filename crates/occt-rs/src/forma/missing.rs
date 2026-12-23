//! The requests Forma 3D can make that the kernel cannot answer exactly yet.
//! Every refusal for that reason is made here, so that support for one is
//! added by replacing one function. Nothing is approximated instead.

use std::ops::Range;

use occt_math::Trsf;

use super::Refusal;
use crate::exchange::ShapeSet;

/// Mirroring B-Rep geometry: the writers cannot express a reflected surface
/// yet. Forma's object scales are positive, so it never asks for this.
pub(super) fn mirrored(
    _set: &mut ShapeSet,
    _parts: Range<usize>,
    _trsf: &Trsf,
) -> Result<(), Refusal> {
    Err(Refusal::unsupported("B-Rep 形體的鏡像變形"))
}

/// Non-uniform scale or shear of B-Rep geometry (`BRepBuilderAPI_GTransform`).
/// Meshes and spline patches never come here: moving their points is exact.
pub(super) fn general_affine(
    _set: &mut ShapeSet,
    _parts: Range<usize>,
    _trsf: &Trsf,
) -> Result<(), Refusal> {
    Err(Refusal::unsupported("B-Rep 形體的非等比縮放或斜切變形"))
}
