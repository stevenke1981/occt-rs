//! Batch runner of the randomized Boolean stress oracle.
//!
//! `scripts/stress_boolean.py` writes the cases, runs batches of them through
//! this test side by side and compares the printed rows with Open CASCADE.
use std::{collections::HashMap, io::Write as _, panic::AssertUnwindSafe};

use occt_rs::{
    BooleanOp,
    bo::exact_solid_measure,
    boolean_solids_exact,
    core::{KernelError, KernelResult, TessellationParams},
    io::{
        IgesWriteMode, read_brep_solids, read_iges_shapes, read_step_shapes, write_brep_solids,
        write_iges_shapes, write_step_solids,
    },
    math::{Ax3, Dir3, Point3, Tolerance, Trsf, Vec3},
    mesh::analyze_mesh_quality,
    prim::{MakeBox, MakeCone, MakeCylinder, MakeSphere, MakeTorus},
    tessellate_solid,
    topo::{BRepStore, SolidId},
    transform_solid,
};

const TOL: Tolerance = Tolerance::STANDARD;

fn bad(what: &str) -> KernelError {
    KernelError::InvalidParameter {
        context: "stress case",
        detail: what.to_owned(),
    }
}

/// `kind ox oy oz zx zy zz xx xy xz params...`
fn operand(
    s: &mut BRepStore,
    words: &[&str],
    files: &mut HashMap<String, String>,
    dir: &str,
) -> KernelResult<SolidId> {
    let (&kind, rest) = words.split_first().ok_or_else(|| bad("empty operand"))?;
    let numbers: Vec<f64> = rest.iter().filter_map(|w| w.parse().ok()).collect();
    if numbers.len() < 9 {
        return Err(bad("operand frame"));
    }
    let vector = |i: usize| Vec3::new(numbers[i], numbers[i + 1], numbers[i + 2]);
    let dir3 = |v: Vec3| Dir3::try_from_vec(v).ok_or_else(|| bad("frame direction"));
    let origin = Point3::new(numbers[0], numbers[1], numbers[2]);
    let frame = Ax3::try_from_origin_z_x(origin, dir3(vector(3))?, dir3(vector(6))?)
        .ok_or_else(|| bad("frame"))?;
    let p = &numbers[9..];
    let at = |i: usize| p.get(i).copied().ok_or_else(|| bad("parameter"));
    match kind {
        "box" => {
            let id = MakeBox::new(Point3::ORIGIN, at(0)?, at(1)?, at(2)?).build(s)?;
            transform_solid(s, id, &Trsf::from_ax3_to_world(frame))
        }
        "cyl" => MakeCylinder::new(frame, at(0)?, at(1)?).build(s),
        "cone" => MakeCone::new(frame, at(0)?, at(1)?, at(2)?).build(s),
        "ball" => MakeSphere::new(origin, at(0)?).build(s),
        "torus" => MakeTorus::new(frame, at(0)?, at(1)?).build(s),
        _ => {
            if !files.contains_key(kind) {
                let text = std::fs::read_to_string(format!("{dir}/{kind}"))
                    .map_err(|e| bad(&e.to_string()))?;
                files.insert(kind.to_owned(), text);
            }
            let text = &files[kind];
            let solids = if kind.ends_with(".brep") {
                read_brep_solids(text, s)?
            } else if kind.ends_with(".igs") {
                read_iges_shapes(text, s)?.solids
            } else {
                read_step_shapes(text, s)?.solids
            };
            let id = *solids.first().ok_or_else(|| bad("fixture without solid"))?;
            transform_solid(s, id, &Trsf::from_ax3_to_world(frame))
        }
    }
}

/// Applies `op` to the disjoint solids of the running result and one tool.
fn apply(
    s: &mut BRepStore,
    current: &[SolidId],
    tool: SolidId,
    op: BooleanOp,
) -> KernelResult<Vec<SolidId>> {
    let mut out = Vec::new();
    if op == BooleanOp::Fuse {
        let mut merged = tool;
        for &solid in current {
            let result = boolean_solids_exact(s, solid, merged, op, TOL)?;
            match result.as_slice() {
                [one] => merged = *one,
                _ => out.push(solid),
            }
        }
        out.push(merged);
    } else {
        for &solid in current {
            out.extend(boolean_solids_exact(s, solid, tool, op, TOL)?);
        }
    }
    Ok(out)
}

fn measure(s: &BRepStore, solids: &[SolidId]) -> KernelResult<[f64; 2]> {
    let mut total = [0.0; 2];
    for &id in solids {
        let [v, a] = exact_solid_measure(s, id)?;
        total[0] += v;
        total[1] += a;
    }
    Ok(total)
}

/// Writes the result out and reads it back into a fresh store.
fn exchange(
    s: &BRepStore,
    solids: &[SolidId],
    format: &str,
) -> KernelResult<(BRepStore, Vec<SolidId>)> {
    let mut again = BRepStore::new();
    let back = if format == "brep" {
        let text = write_brep_solids(s, solids)?;
        read_brep_solids(&text, &mut again)?
    } else if format == "iges" {
        let text = write_iges_shapes(s, solids, &[], IgesWriteMode::BrepSolid)?;
        read_iges_shapes(&text, &mut again)?.solids
    } else {
        let text = write_step_solids(s, solids, "r09")?;
        read_step_shapes(&text, &mut again)?.solids
    };
    Ok((again, back))
}

/// Total mesh volume of the result, or why there is none.
fn mesh_volume(s: &BRepStore, solids: &[SolidId]) -> Result<f64, String> {
    let mut volume = 0.0;
    for &id in solids {
        let mesh = tessellate_solid(s, id, TessellationParams::default())
            .map_err(|e| format!("refused: {e}"))?;
        let report = analyze_mesh_quality(&mesh, TOL);
        if !report.is_watertight {
            return Err("open".to_owned());
        }
        volume += report.signed_volume;
    }
    Ok(volume)
}

fn line(text: &str) {
    let mut out = std::io::stdout().lock();
    // A leading newline keeps the row apart from the test runner's own output.
    let _ = writeln!(out, "\n{text}");
    let _ = out.flush();
}

/// `seed format | operand | op operand | op operand ...`
fn case(text: &str, dir: &str, export: &str, files: &mut HashMap<String, String>) {
    let mut parts = text.split('|').map(str::trim);
    let head: Vec<&str> = parts.next().unwrap_or("").split_whitespace().collect();
    let [seed, format] = head[..] else {
        return;
    };
    line(&format!("BEGIN {seed}"));
    let mut s = BRepStore::new();
    let mut current: Vec<SolidId> = Vec::new();
    for (step, part) in parts.enumerate() {
        let started = std::time::Instant::now();
        let words: Vec<&str> = part.split_whitespace().collect();
        let outcome = std::panic::catch_unwind(AssertUnwindSafe(|| -> Result<(), String> {
            let fail = |stage: &str, e: KernelError| format!("{stage}: {e}");
            if step == 0 {
                current = vec![operand(&mut s, &words, files, dir).map_err(|e| fail("load", e))?];
                return Ok(());
            }
            let op = match words.first() {
                Some(&"fuse") => BooleanOp::Fuse,
                Some(&"cut") => BooleanOp::Cut,
                _ => BooleanOp::Common,
            };
            let tool = operand(&mut s, &words[1..], files, dir).map_err(|e| fail("load", e))?;
            current = apply(&mut s, &current, tool, op).map_err(|e| fail("boolean", e))?;
            let [volume, area] = measure(&s, &current).map_err(|e| fail("measure", e))?;
            let (mesh, note) = match mesh_volume(&s, &current) {
                Ok(v) => (v, String::new()),
                Err(e) => (-1.0, e),
            };
            let count = current.len();
            line(&format!(
                "ROW {seed} {step} {volume:.12} {area:.12} {count} {mesh:.12} {:.2} {note}",
                started.elapsed().as_secs_f64()
            ));
            if !current.is_empty() {
                let text =
                    write_step_solids(&s, &current, "r09").map_err(|e| fail("write", e))?;
                let _ = std::fs::write(format!("{export}/{seed}-{step}.stp"), text);
                if format != "none" {
                    let (again, back) =
                        exchange(&s, &current, format).map_err(|e| fail("exchange", e))?;
                    let [v, a] = measure(&again, &back).map_err(|e| fail("exchange", e))?;
                    line(&format!(
                        "BACK {seed} {step} {v:.12} {a:.12} {}",
                        back.len()
                    ));
                    s = again;
                    current = back;
                }
            }
            Ok(())
        }));
        match outcome {
            Ok(Ok(())) if step > 0 && current.is_empty() => break,
            Ok(Ok(())) => {}
            Ok(Err(e)) => {
                line(&format!("ERR {seed} {step} {e}"));
                break;
            }
            Err(panic) => {
                let what = panic
                    .downcast_ref::<String>()
                    .map(String::as_str)
                    .or_else(|| panic.downcast_ref::<&str>().copied())
                    .unwrap_or("?");
                line(&format!("PANIC {seed} {step} {what}"));
                break;
            }
        }
    }
    line(&format!("END {seed}"));
}

#[test]
#[ignore = "driven by scripts/stress_boolean.py"]
fn stress_batch() {
    let (Ok(cases), Ok(export)) = (std::env::var("R09_CASES"), std::env::var("R09_OUT")) else {
        return;
    };
    let text = std::fs::read_to_string(&cases).unwrap_or_else(|e| panic!("{cases}: {e}"));
    let dir = std::env::var("R09_FIXTURES").unwrap_or_else(|_| export.clone());
    let mut files = HashMap::new();
    for row in text.lines() {
        case(row, &dir, &export, &mut files);
    }
}
