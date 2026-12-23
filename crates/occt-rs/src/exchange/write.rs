//! STEP, IGES and BREP output, verified by reading the text back.

use std::collections::HashMap;
use std::io::Write as _;
use std::ops::Range;
use std::path::Path;

use occt_core::{KernelError, KernelResult};
use occt_io::{IgesWriteMode, StepLengthUnit, StepProtocol};
use occt_topo::{BRepStore, ShellId, SolidId, WireId};

use super::load::{load_bytes, unsupported};
use super::measure::measure;
use super::structure::replace_body;
use super::{Body, Format, ShapeSet, brep, canonical, structure};

/// Largest result file, as in the Forma worker.
pub const MAX_OUTPUT_BYTES: usize = 256 * 1024 * 1024;

fn step_text(
    set: &mut ShapeSet,
    parts: Range<usize>,
    wires: Vec<WireId>,
    protocol: StepProtocol,
) -> KernelResult<String> {
    let model = structure::model(set, parts, wires)?;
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

fn same(expected: (usize, f64), found: (usize, f64), slack: f64) -> bool {
    found.0 == expected.0
        && (found.1 - expected.1).abs() <= 1e-6 * expected.1.abs().max(1.0) + slack
}

/// How far the volume and area of parts whose edges lie off their faces are
/// uncertain: every edge may move by its tolerance, which the file does not
/// carry. Zero for edges as exact as the kernel makes them.
fn boundary_slack(set: &ShapeSet, parts: Range<usize>) -> KernelResult<[f64; 2]> {
    let store = &set.store;
    let mut strips = 0.0;
    let mut reach: f64 = 0.0;
    let mut origin = None;
    for part in &set.parts[parts] {
        let shells = match part.body {
            Body::Solid(id) => {
                let solid = store.solid(id)?;
                let mut all = vec![solid.outer_shell];
                all.extend(&solid.inner_shells);
                all
            }
            Body::Shell(id) => vec![id],
        };
        for shell in shells {
            for face in &store.shell(shell)?.faces {
                let face = store.face(face.id)?;
                for &wire in std::iter::once(&face.outer_wire).chain(&face.inner_wires) {
                    for oriented in &store.wire(wire)?.edges {
                        let edge = store.edge(oriented.id)?;
                        let start = store.vertex(edge.start)?.point;
                        reach = reach.max(origin.get_or_insert(start).distance(start));
                        let Some(curve) = edge.curve.as_ref().filter(|_| edge.tolerance > 1e-6)
                        else {
                            continue;
                        };
                        let at = |i: u32| curve.point(edge.range.lerp(f64::from(i) / 32.0));
                        let length: f64 = (0..32).map(|i| at(i).distance(at(i + 1))).sum();
                        strips += edge.tolerance * length;
                    }
                }
            }
        }
    }
    // Each strip bounds a cone towards the origin of at most this height.
    Ok([strips * reach / 3.0, strips])
}

/// Number and total length of wires, by Gauss quadrature on each edge.
fn wire_totals(store: &BRepStore, wires: &[WireId]) -> KernelResult<(usize, f64)> {
    const NODES: [(f64, f64); 4] = [
        (-0.861_136_311_594_052_6, 0.347_854_845_137_453_85),
        (-0.339_981_043_584_856_3, 0.652_145_154_862_546_2),
        (0.339_981_043_584_856_3, 0.652_145_154_862_546_2),
        (0.861_136_311_594_052_6, 0.347_854_845_137_453_85),
    ];
    const PIECES: u32 = 64;
    let mut length = 0.0;
    for &wire in wires {
        for oriented in &store.wire(wire)?.edges {
            let edge = store.edge(oriented.id)?;
            let Some(curve) = &edge.curve else {
                continue;
            };
            let step = edge.range.length() / f64::from(PIECES);
            for i in 0..PIECES {
                let middle = edge.range.start + step * (f64::from(i) + 0.5);
                for (x, w) in NODES {
                    length += 0.5 * step * w * curve.d1(middle + 0.5 * step * x).norm();
                }
            }
        }
    }
    Ok((wires.len(), length))
}

/// Text of `parts` in `format`. The text is loaded again and rejected if the
/// number of solids or their volume changed, or for STEP the number of shells
/// or their area. Writing every part also writes the free wires of the set,
/// which STEP and IGES can hold; a set of wires only has the empty range.
pub fn write_shapes(
    set: &mut ShapeSet,
    parts: Range<usize>,
    format: Format,
    protocol: StepProtocol,
) -> KernelResult<String> {
    let whole = parts.start == 0 && parts.end == set.parts.len();
    let wires = if whole && format != Format::Brep {
        set.wires.clone()
    } else {
        Vec::new()
    };
    if parts.end > set.parts.len() || parts.is_empty() && wires.is_empty() {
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
        Format::Step => step_text(set, parts.clone(), wires.clone(), protocol)?,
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
            occt_io::write_iges_wireframe(&set.store, &solids, &shells, &wires, mode)?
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
    let slack = boundary_slack(set, parts.clone())?;
    let expected = totals(set, parts)?;
    let reread = load_bytes(text.as_bytes(), None)?;
    let found = totals(&reread, 0..reread.parts.len())?;
    // IGES and BREP readers may sew shells together differently.
    let shells = format != Format::Step || same(expected[1], found[1], slack[1]);
    let drawn = wire_totals(&set.store, &wires)?;
    if !wires.is_empty() {
        let read = wire_totals(&reread.store, &reread.wires)?;
        if !same(drawn, read, 0.0) {
            return Err(KernelError::IoFormatError {
                format: "exchange",
                detail: format!("the written wires do not read back: {drawn:?} became {read:?}"),
            });
        }
    }
    if !same(expected[0], found[0], slack[0]) || !shells {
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
