//! Volume and area without tessellation.

use occt_core::KernelResult;
use occt_io::BrepProperties;
use occt_topo::{BRepStore, SolidId};

/// Boundary integration, with the exact analytic measure of the boolean engine
/// for solids whose loop directions the former does not accept.
pub(super) fn measure(store: &BRepStore, id: SolidId) -> KernelResult<BrepProperties> {
    occt_io::solid_properties(store, id).or_else(|error| {
        occt_bo::exact_solid_measure(store, id)
            .map(|[volume, area]| BrepProperties { area, volume })
            .map_err(|_| error)
    })
}
