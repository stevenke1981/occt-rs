//! Volume and area without tessellation.

use occt_core::KernelResult;
use occt_io::BrepProperties;
use occt_topo::{BRepStore, SolidId};

/// Boundary integration and the exact analytic measure of the boolean engine,
/// each falling back to the other for solids it does not accept. The engine
/// goes first on solids with spline faces, where it is some twenty times
/// faster.
pub(super) fn measure(store: &BRepStore, id: SolidId) -> KernelResult<BrepProperties> {
    let spline = store.solid_faces(id)?.iter().any(|f| {
        store
            .face(f.id)
            .is_ok_and(|face| face.surface.descriptor().is_none())
    });
    let exact = || {
        occt_bo::exact_solid_measure(store, id)
            .map(|[volume, area]| BrepProperties { area, volume })
    };
    if spline {
        exact().or_else(|error| occt_io::solid_properties(store, id).map_err(|_| error))
    } else {
        occt_io::solid_properties(store, id).or_else(|error| exact().map_err(|_| error))
    }
}
