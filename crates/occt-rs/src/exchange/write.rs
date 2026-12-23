//! STEP, IGES and BREP output, verified by reading the text back.

use std::collections::HashMap;
use std::io::Write as _;
use std::ops::Range;
use std::path::Path;

use occt_core::{KernelError, KernelResult};
use occt_io::{IgesWriteMode, StepLengthUnit, StepProtocol};
use occt_topo::{BRepStore, ShellId, SolidId};

use super::load::{load_bytes, unsupported};
use super::measure::measure;
use super::structure::replace_body;
use super::{Body, Format, ShapeSet, brep, canonical, structure};

/// Largest result file, as in the Forma worker.
pub const MAX_OUTPUT_BYTES: usize = 256 * 1024 * 1024;

fn step_text(
    set: &mut ShapeSet,
    parts: Range<usize>,
    protocol: StepProtocol,
) -> KernelResult<String> {
    let model = structure::model(set, parts)?;
    let unit = StepLengthUnit::Millimetre;
    occt_io::write_step_model(&set.store, &model, unit, protocol)
}

/// Whether a face is bounded by nothing but seams and degenerate edges.
fn has_loopless_face(store: &BRepStore, solid: SolidId) -> KernelResult<bool> {
    for face in store.solid_faces(solid)? {
        let face = store.face(face.id)?;
        let mut uses = HashMap::new();
        for &wire in std::iter::once(&face.outer_wire).chain(&face.inner_wires) {
            for edge in &store.wire(wire)?.edges {
                if !store.edge(edge.id)?.is_degenerated {
                    *uses.entry(edge.id).or_insert(0) += 1;
                }
            }
        }
        if uses.values().all(|&n| n > 1) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The BREP writer cannot express every imported wire (an IGES sphere closing
/// across its pole); such solids are rebuilt through STEP and written again.
fn brep_text(
    store: &mut BRepStore,
    solids: &[SolidId],
    shells: &[ShellId],
) -> KernelResult<String> {
    match brep::write(store, solids, shells) {
        Err(KernelError::UnsupportedOperation { .. }) => {
            let mut rebuilt = Vec::with_capacity(solids.len());
            for &id in solids {
                rebuilt.push(canonical::imported(store, id)?);
            }
            brep::write(store, &rebuilt, shells)
        }
        other => other,
    }
}

/// Solid count and volume, then shell count and area, of `parts`.
fn totals(set: &ShapeSet, parts: Range<usize>) -> KernelResult<[(usize, f64); 2]> {
    let mut total = [(0, 0.0); 2];
    for part in &set.parts[parts] {
        match part.body {
            Body::Solid(id) => {
                total[0].0 += 1;
                total[0].1 += measure(&set.store, id)?.volume;
            }
            Body::Shell(id) => {
                total[1].0 += 1;
                total[1].1 += occt_io::shell_properties(&set.store, id)?.area;
            }
        }
    }
    Ok(total)
}

fn same(expected: (usize, f64), found: (usize, f64)) -> bool {
    found.0 == expected.0 && (found.1 - expected.1).abs() <= 1e-6 * expected.1.abs().max(1.0)
}

/// Text of `parts` in `format`. The text is loaded again and rejected if the
/// number of solids or their volume changed, or for STEP the number of shells
/// or their area.
pub fn write_shapes(
    set: &mut ShapeSet,
    parts: Range<usize>,
    format: Format,
    protocol: StepProtocol,
) -> KernelResult<String> {
    if parts.is_empty() || parts.end > set.parts.len() {
        return Err(unsupported("nothing to write"));
    }
    for index in parts.clone() {
        if let Body::Solid(id) = set.parts[index].body {
            if let Some(copy) = canonical::solid(&mut set.store, id)? {
                replace_body(set, index, Body::Solid(copy))?;
            }
        }
    }
    let text = match format {
        Format::Step => step_text(set, parts.clone(), protocol)?,
        Format::Iges => {
            let mut solids = Vec::new();
            let mut shells = Vec::new();
            for part in &set.parts[parts.clone()] {
                match part.body {
                    Body::Solid(id) => solids.push(id),
                    Body::Shell(id) => shells.push(id),
                }
            }
            // A face without a boundary loop (a full sphere or torus) in a
            // type 186 solid crashes the Open CASCADE reader; such solids are
            // written as trimmed surfaces.
            let mut mode = IgesWriteMode::BrepSolid;
            for &id in &solids {
                if has_loopless_face(&set.store, id)? {
                    mode = IgesWriteMode::TrimmedSurfaces;
                }
            }
            occt_io::write_iges_shapes(&set.store, &solids, &shells, mode)?
        }
        Format::Brep => {
            let mut solids = Vec::new();
            let mut shells = Vec::new();
            for part in &set.parts[parts.clone()] {
                match part.body {
                    Body::Solid(id) => solids.push(id),
                    Body::Shell(id) => shells.push(id),
                }
            }
            brep_text(&mut set.store, &solids, &shells)?
        }
    };
    if text.len() > MAX_OUTPUT_BYTES {
        return Err(unsupported("the result is larger than 256 MiB"));
    }
    let expected = totals(set, parts)?;
    let reread = load_bytes(text.as_bytes(), None)?;
    let found = totals(&reread, 0..reread.parts.len())?;
    // IGES and BREP readers may sew shells together differently.
    let shells = format != Format::Step || same(expected[1], found[1]);
    if !same(expected[0], found[0]) || !shells {
        return Err(KernelError::IoFormatError {
            format: "exchange",
            detail: format!(
                "the written file does not read back: solids {:?} became {:?}, shells {:?} became {:?}",
                expected[0], found[0], expected[1], found[1]
            ),
        });
    }
    Ok(text)
}

/// Writes a file that must not exist yet.
pub fn write_new_file(path: &Path, data: &[u8]) -> KernelResult<()> {
    let fail = |e: std::io::Error| KernelError::IoFormatError {
        format: "exchange",
        detail: format!("{}: {e}", path.display()),
    };
    let mut file = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)
        .map_err(fail)?;
    if let Err(error) = file.write_all(data).and_then(|()| file.sync_all()) {
        drop(file);
        let _ = std::fs::remove_file(path);
        return Err(fail(error));
    }
    Ok(())
}
