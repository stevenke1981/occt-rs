//! Native Open CASCADE ASCII `.brep` (`BRepTools::Read` / `BRepTools::Write`),
//! "CASCADE Topology" format versions 1, 2 and 3.
//!
//! Lengths are kept as written (the format carries no unit). Triangulations and
//! polygons are skipped. Faces the tessellator cannot mesh faithfully are
//! listed in [`BrepImport::unmeshable_faces`]; their B-Rep is still exact.

mod build;
mod convert;
mod face;
mod geom;
mod lex;
mod loc;
mod pcurve_eval;
mod project;
mod shapes;
mod spline;
mod walk;
mod write;

use occt_core::KernelResult;
use occt_topo::{BRepStore, Compound, CompoundId, FaceId, ShellId, SolidId};

/// Topology created by [`read_brep`].
#[derive(Debug, Clone, Default)]
pub struct BrepImport {
    pub solids: Vec<SolidId>,
    /// Shells that belong to no solid.
    pub shells: Vec<ShellId>,
    /// Faces that belong to no shell.
    pub faces: Vec<FaceId>,
    /// The three lists above as one compound.
    pub compound: Option<CompoundId>,
    /// Curved faces whose trim is not a UV rectangle (or that have holes), and
    /// curved free-form faces with a flat boundary. Mesh-based properties of a
    /// solid that owns one can be wrong.
    pub unmeshable_faces: Vec<FaceId>,
    /// Free wires, edges, vertices and internal faces that were not loaded.
    pub ignored_shapes: usize,
}

/// Reads an ASCII BREP document. On error the store may hold partial entities.
pub fn read_brep(input: &str, store: &mut BRepStore) -> KernelResult<BrepImport> {
    let (tables, locations, root) = shapes::parse(input)?;
    let mut builder = build::Builder::new(&tables, &locations, store);
    let Some(root) = root else {
        return Ok(BrepImport::default());
    };
    let loaded = builder.load(root)?;
    let unmeshable_faces = std::mem::take(&mut builder.unmeshable);
    let compound = store.add_compound(Compound {
        solids: loaded.solids.clone(),
        shells: loaded.shells.clone(),
        faces: loaded.faces.clone(),
    });
    Ok(BrepImport {
        solids: loaded.solids,
        shells: loaded.shells,
        faces: loaded.faces,
        compound: Some(compound),
        unmeshable_faces,
        ignored_shapes: loaded.ignored,
    })
}

/// The solids of a BREP document; an error when it contains none.
pub fn read_brep_solids(input: &str, store: &mut BRepStore) -> KernelResult<Vec<SolidId>> {
    let solids = read_brep(input, store)?.solids;
    if solids.is_empty() {
        return Err(lex::bad("document contains no solid"));
    }
    Ok(solids)
}

/// Writes solids, shells and faces in format version 1.
///
/// P-curves are generated for every face that is not a plane. Surfaces or
/// curves without an analytic descriptor or B-spline data give
/// [`UnsupportedOperation`](occt_core::KernelError::UnsupportedOperation).
pub fn write_brep(store: &BRepStore, shapes: &Compound) -> KernelResult<String> {
    write::write(store, shapes)
}

/// Writes one solid, or a compound of several.
pub fn write_brep_solids(store: &BRepStore, solids: &[SolidId]) -> KernelResult<String> {
    write::write(store, &write::solids_compound(solids))
}
