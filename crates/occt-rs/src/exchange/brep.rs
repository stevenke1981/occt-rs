//! The single place where native BREP files connect to the facade.
//!
//! BREP carries no unit; lengths are taken as millimetres.

use occt_core::KernelResult;
use occt_topo::{BRepStore, Compound, Orientation, Oriented, Shell, ShellId, SolidId};

/// What a BREP file holds. Loose faces become one-face shells.
pub(super) struct Loaded {
    pub solids: Vec<SolidId>,
    pub shells: Vec<ShellId>,
    /// Free wires, edges and vertices, which have no faces to load.
    pub skipped: usize,
}

pub(super) fn read(text: &str, store: &mut BRepStore) -> KernelResult<Loaded> {
    let import = occt_io::read_brep(text, store)?;
    let mut shells = import.shells;
    for face in import.faces {
        let face = Oriented {
            id: face,
            orientation: Orientation::Forward,
        };
        shells.push(store.add_shell(Shell::new(vec![face], false)));
    }
    Ok(Loaded {
        solids: import.solids,
        shells,
        skipped: import.ignored_shapes,
    })
}

pub(super) fn write(
    store: &BRepStore,
    solids: &[SolidId],
    shells: &[ShellId],
) -> KernelResult<String> {
    if shells.is_empty() {
        return occt_io::write_brep_solids(store, solids);
    }
    let shapes = Compound {
        solids: solids.to_vec(),
        shells: shells.to_vec(),
        faces: Vec::new(),
    };
    occt_io::write_brep(store, &shapes)
}
