//! The single place where native BREP files connect to the facade.
//!
//! `occt-io` has no BREP reader or writer on this branch. When `read_brep` and
//! `write_brep` land, only the two functions below change.

use occt_core::KernelResult;
use occt_topo::{BRepStore, ShellId, SolidId};

use super::load::unsupported;

/// Solids and free shells of a BREP file.
pub(super) fn read(
    _text: &str,
    _store: &mut BRepStore,
) -> KernelResult<(Vec<SolidId>, Vec<ShellId>)> {
    Err(unsupported("BREP input is not available in this build"))
}

pub(super) fn write(
    _store: &BRepStore,
    _solids: &[SolidId],
    _shells: &[ShellId],
) -> KernelResult<String> {
    Err(unsupported("BREP output is not available in this build"))
}
