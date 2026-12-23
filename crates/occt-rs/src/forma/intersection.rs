//! `cad_intersection.py`: the section curves, or an exact boolean, of two STEP
//! files, written as `result.step` and read back.

use std::ops::Range;
use std::path::Path;

use occt_bo::BooleanOp;
use occt_io::StepProtocol;

use super::json::Value;
use super::shape::{self, part};
use super::{Refusal, require, write_file};
use crate::exchange::{self, Body, Format, ShapeSet};

const INVALID: &str = "無效 B-Rep";
const MISSING: &str = "結果為空或缺少要求的拓撲";
const FAILED: &str = "曲面相交或實體運算失敗";
const UNWRITTEN: &str = "無法輸出結果";

fn read(set: &mut ShapeSet, text: &str) -> Result<Range<usize>, Refusal> {
    let data = text.as_bytes();
    require(
        exchange::detect_format(data, None) == Some(Format::Step),
        "無法讀取 STEP",
    )?;
    let range = set
        .append_bytes(data, Some(Path::new("input.step")))
        .map_err(|e| Refusal::kernel("無法轉入 STEP", &e))?;
    require(!range.is_empty(), MISSING)?;
    require(shape::is_valid(set, range.clone())?, INVALID)?;
    Ok(range)
}

fn only_solids(set: &ShapeSet, range: Range<usize>) -> bool {
    !range.is_empty() && range.into_iter().all(|i| shape::is_solid(set, i))
}

fn curves(set: &mut ShapeSet, a: Range<usize>, b: Range<usize>) -> Result<String, Refusal> {
    let found = exchange::section(set, a, b).map_err(|e| {
        if e.to_string().contains("the section is empty") {
            Refusal::new(MISSING)
        } else {
            Refusal::kernel(FAILED, &e)
        }
    })?;
    exchange::write_step_curves(&found, StepProtocol::DEFAULT)
        .map_err(|e| Refusal::kernel(UNWRITTEN, &e))
}

fn boolean(
    set: &mut ShapeSet,
    a: Range<usize>,
    b: Range<usize>,
    op: BooleanOp,
) -> Result<String, Refusal> {
    require(
        only_solids(set, a.clone()) && only_solids(set, b.clone()),
        MISSING,
    )?;
    let found = exchange::combine(set, a, b, op).map_err(|e| {
        if e.to_string().contains("the boolean result is empty") {
            Refusal::new(MISSING)
        } else {
            Refusal::kernel(FAILED, &e)
        }
    })?;
    set.parts = found
        .solids
        .into_iter()
        .map(|id| part(Body::Solid(id)))
        .collect();
    set.details.clear();
    let all = 0..set.parts.len();
    require(shape::is_valid(set, all.clone())?, INVALID)?;
    // The writer reads its own text back and compares the volumes.
    exchange::write_shapes(set, all, Format::Step, StepProtocol::DEFAULT)
        .map_err(|e| Refusal::kernel(UNWRITTEN, &e))
}

pub(super) fn intersect(cfg: &Value, dir: &Path) -> Result<(), Refusal> {
    let mode = cfg.field("mode")?.str()?;
    let op = match mode {
        "section" => None,
        "cut" => Some(BooleanOp::Cut),
        "intersect" => Some(BooleanOp::Common),
        "add" => Some(BooleanOp::Fuse),
        _ => return Err(Refusal::new(format!("'{mode}'"))),
    };
    let mut set = shape::empty();
    let a = read(&mut set, cfg.field("a")?.str()?)?;
    let b = read(&mut set, cfg.field("b")?.str()?)?;
    let text = match op {
        None => curves(&mut set, a, b)?,
        Some(op) => boolean(&mut set, a, b, op)?,
    };
    write_file(&dir.join("result.step"), text.as_bytes())
}
