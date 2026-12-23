//! The `import`, `export` and `sew` operations of `cad.py`.

use std::path::Path;

use occt_core::KernelResult;
use occt_io::{IgesWriteMode, StepProtocol};

use super::display::display;
use super::json::Value;
use super::shape::{self, part};
use super::{Refusal, read_file, require, write_file};
use crate::exchange::{self, Body, Format, MAX_INPUT_BYTES, ShapeSet};

/// Sewn faces in faults.
const NOT_ONE_SHELL: &str = "無法形成單一曲面殼，請確認共邊或調整接合公差";

/// A STEP file with no product structure is read only when the standalone
/// writer of occt-rs made it, since such a file names no length unit.
fn rooted(data: &[u8]) -> Result<(), Refusal> {
    let found = |needle: &[u8]| data.windows(needle.len()).any(|w| w == needle);
    let marker: &[u8] = b"FILE_DESCRIPTION(('occt-rs analytic B-Rep STEP AP214 export'),'2;1');";
    require(
        found(b"SHAPE_REPRESENTATION")
            || found(b"PRODUCT_DEFINITION")
            || found(b"REPRESENTATION_CONTEXT")
            || data[..data.len().min(512)]
                .windows(marker.len())
                .any(|w| w == marker),
        "STEP 檔沒有可用形體",
    )
}

/// Whether the IGES directory lists a B-Rep solid (entity type 186).
fn has_iges_solid(data: &[u8]) -> bool {
    data.split(|&b| b == b'\n').any(|line| {
        line.len() > 72
            && line[72] == b'D'
            && line[..8]
                .iter()
                .copied()
                .filter(u8::is_ascii_digit)
                .eq(*b"186")
    })
}

/// Open CASCADE leaves the faces of an IGES file without solids apart, so
/// solids sewn from them here are opened again.
fn open_solids(set: &mut ShapeSet) -> Result<(), Refusal> {
    let mut parts = Vec::new();
    for old in std::mem::take(&mut set.parts) {
        let Body::Solid(id) = old.body else {
            parts.push(old);
            continue;
        };
        let solid = set
            .store
            .solid(id)
            .map_err(|e| Refusal::kernel("CAD 檔無法解析", &e))?;
        parts.extend(
            std::iter::once(solid.outer_shell)
                .chain(solid.inner_shells.iter().copied())
                .map(|shell| part(Body::Shell(shell))),
        );
    }
    set.parts = parts;
    Ok(())
}

pub(super) fn decode(cfg: &Value, dir: &Path) -> Result<(), Refusal> {
    let format = cfg.field("format")?.str()?;
    let tolerance = cfg.field("tolerance")?.num()?;
    let mut set = shape::empty();
    match format {
        "brep" => {
            let data = read_file(&dir.join("input.brep"), MAX_INPUT_BYTES)?;
            let text =
                String::from_utf8(data).map_err(|_| Refusal::new("無法讀取專案內的 CAD 形體"))?;
            shape::load_brep(&mut set, &text)?;
        }
        "step" | "iges" => {
            let data = read_file(&dir.join(format!("input.{format}")), MAX_INPUT_BYTES)?;
            let expected = if format == "step" {
                Format::Step
            } else {
                Format::Iges
            };
            let unreadable = "CAD 檔無法解析";
            require(
                exchange::detect_format(&data, None) == Some(expected),
                unreadable,
            )?;
            if expected == Format::Step {
                rooted(&data)?;
            }
            set.append_bytes(&data, None)
                .map_err(|e| shape::load_error(unreadable, &e))?;
            if expected == Format::Iges && !has_iges_solid(&data) {
                open_solids(&mut set)?;
            }
        }
        _ => return Err(Refusal::new("僅支援 STEP、IGES 與 BREP")),
    }
    require(!set.parts.is_empty(), "僅支援包含面的 CAD 檔")?;
    display(&mut set, tolerance, dir)
}

/// IGES as the worker writes it: trimmed surfaces (`IGESControl_Writer` mode 0),
/// read back and compared by surface area.
fn iges_text(set: &mut ShapeSet) -> KernelResult<String> {
    let solids = set.solids();
    let shells = set.shells();
    let text =
        occt_io::write_iges_shapes(&set.store, &solids, &shells, IgesWriteMode::TrimmedSurfaces)?;
    let expected = exchange::report(set)?.area;
    let mut reread = exchange::load_bytes(text.as_bytes(), None)?;
    let found = exchange::report(&mut reread)?.area;
    if (found - expected).abs() > 1e-6 * expected.abs().max(1.0) {
        return Err(exchange::unsupported(format!(
            "the IGES surfaces read back with area {found} instead of {expected}"
        )));
    }
    Ok(text)
}

pub(super) fn encode(cfg: &Value, dir: &Path) -> Result<(), Refusal> {
    let mut set = shape::empty();
    for item in cfg.field("objects")?.arr()? {
        shape::load_placed(&mut set, item)?;
    }
    let format = cfg.field("format")?.str()?;
    let all = 0..set.parts.len();
    let (name, text) = match format {
        "brep" => ("result.brep", super::display::serialize(&mut set)?),
        "step" => {
            let failed = "STEP 轉換失敗";
            require(!set.parts.is_empty(), failed)?;
            let text = exchange::write_shapes(&mut set, all, Format::Step, StepProtocol::DEFAULT)
                .map_err(|e| Refusal::kernel(failed, &e))?;
            ("result.step", text)
        }
        "iges" => {
            let failed = "IGES 轉換失敗";
            require(!set.parts.is_empty(), failed)?;
            (
                "result.iges",
                iges_text(&mut set).map_err(|e| Refusal::kernel(failed, &e))?,
            )
        }
        _ => return Err(Refusal::new("僅支援 STEP、IGES 與 BREP")),
    };
    write_file(&dir.join(name), text.as_bytes())
}

pub(super) fn sew(cfg: &Value, dir: &Path) -> Result<(), Refusal> {
    let seam = cfg.field("seam")?.num()?;
    let tolerance = cfg.field("tolerance")?.num()?;
    let mut set = shape::empty();
    for data in cfg.field("objects")?.arr()? {
        let range = shape::load_placed(&mut set, data)?;
        require(
            range.clone().all(|i| !shape::is_solid(&set, i)),
            "實體無法直接接合，請選擇開放曲面",
        )?;
    }
    exchange::sew(&mut set, seam).map_err(|e| Refusal::kernel(NOT_ONE_SHELL, &e))?;
    // Open CASCADE's sewing gives a shell, closed or not.
    if let Some(Body::Solid(id)) = set.parts.first().map(|p| p.body) {
        let shell = set
            .store
            .solid(id)
            .map_err(|e| Refusal::kernel(NOT_ONE_SHELL, &e))?
            .outer_shell;
        set.parts = vec![part(Body::Shell(shell))];
    }
    require(shape::is_valid(&mut set, 0..1)?, NOT_ONE_SHELL)?;
    display(&mut set, tolerance, dir)
}
