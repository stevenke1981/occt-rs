//! The blends of `scripts/oracle_features.py` against the volumes, areas and
//! face counts Open CASCADE 7.9 gives for them. Set `R14_OUT` to a directory to
//! write the STEP files that script then reads back with Open CASCADE.

#![allow(clippy::expect_used)]

mod r14_support;

use occt_rs::exchange::Format;
use occt_rs::features::{chamfer_edges, fillet_edges};
use occt_rs::math::{Ax3, Point3, Tolerance, Vec3};
use occt_rs::prim::{MakeBox, MakeCone, MakeCylinder, MakePrism, MakeSphere};
use occt_rs::topo::{BRepStore, SolidId};
use occt_rs::{BooleanOp, boolean_solids_exact};
use r14_support::{edges, measure, p, write};

fn numbers(words: &[&str]) -> Vec<f64> {
    words
        .iter()
        .map(|w| w.parse().expect("number in table"))
        .collect()
}

fn primitive(store: &mut BRepStore, words: &[&str]) -> Result<SolidId, String> {
    let v = numbers(&words[1..]);
    let at = |z: f64| Ax3 {
        origin: p(v[0], v[1], z),
        ..Ax3::STANDARD
    };
    match words[0] {
        "box" => MakeBox::new(p(v[0], v[1], v[2]), v[3], v[4], v[5]).build(store),
        "cyl" => MakeCylinder::new(at(v[2]), v[3], v[4]).build(store),
        "cone" => MakeCone::new(at(v[2]), v[3], v[4], v[5]).build(store),
        "sphere" => MakeSphere::new(p(v[0], v[1], v[2]), v[3]).build(store),
        _ => {
            let base: Vec<Point3> = v[1..].chunks(2).map(|c| p(c[0], c[1], 0.0)).collect();
            MakePrism::extrude_polygon(&base, Vec3::new(0.0, 0.0, v[0])).build(store)
        }
    }
    .map_err(|e| e.to_string())
}

fn build(store: &mut BRepStore, steps: &str) -> Result<SolidId, String> {
    let mut steps = steps.split(';').map(|s| s.split_whitespace().collect());
    let first: Vec<&str> = steps.next().ok_or("empty case")?;
    let mut solid = primitive(store, &first)?;
    for words in steps {
        let words: Vec<&str> = words;
        solid = match words[0] {
            "cut" | "fuse" => {
                let tool = primitive(store, &words[1..])?;
                let op = if words[0] == "cut" {
                    BooleanOp::Cut
                } else {
                    BooleanOp::Fuse
                };
                let out = boolean_solids_exact(store, solid, tool, op, Tolerance::STANDARD)
                    .map_err(|e| format!("boolean: {e}"))?;
                *out.first().ok_or("empty boolean")?
            }
            kind => {
                let v = numbers(&words[1..]);
                let near: Vec<Point3> = v[1..].chunks(3).map(|c| p(c[0], c[1], c[2])).collect();
                let selected = edges(store, solid, &near);
                let blend = if kind == "fillet" {
                    fillet_edges
                } else {
                    chamfer_edges
                };
                blend(store, solid, &selected, v[0]).map_err(|e| e.to_string())?
            }
        };
    }
    Ok(solid)
}

/// Every second line of the table, so that the halves run side by side.
fn compare(half: usize) {
    let table = include_str!("r14_data/features.txt");
    let out = std::env::var_os("R14_OUT").map(std::path::PathBuf::from);
    if let Some(dir) = &out {
        std::fs::create_dir_all(dir).expect("output directory");
    }
    let mut failures = Vec::new();
    let mut count = 0;
    for line in table.lines().skip(half).step_by(2) {
        let parts: Vec<&str> = line.split('|').map(str::trim).collect();
        let [name, steps, expected] = parts[..] else {
            panic!("bad table line {line}");
        };
        let expected: Vec<f64> = numbers(&expected.split_whitespace().collect::<Vec<_>>());
        count += 1;
        let mut store = BRepStore::new();
        let solid = match build(&mut store, steps) {
            Ok(solid) => solid,
            Err(error) => {
                failures.push(format!("{name}: {error}"));
                continue;
            }
        };
        let (volume, area, faces) = measure(&store, solid);
        let dv = (volume - expected[0]).abs() / expected[0];
        let da = (area - expected[1]).abs() / expected[1];
        println!(
            "{name:28} {volume:14.8} {:14.8} dV {dv:.1e} dA {da:.1e} faces {faces}/{}",
            expected[0], expected[2]
        );
        if dv > 1e-5 || da > 1e-5 || faces as f64 != expected[2] {
            failures.push(format!(
                "{name}: volume {volume} / {}, area {area} / {}, faces {faces} / {}",
                expected[0], expected[1], expected[2]
            ));
        }
        if let Some(dir) = &out {
            let text = write(store, solid, Format::Step);
            std::fs::write(dir.join(format!("{name}.step")), text).expect("write");
        }
    }
    assert!(count >= 15);
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn blends_match_open_cascade_even_cases() {
    compare(0);
}

#[test]
fn blends_match_open_cascade_odd_cases() {
    compare(1);
}
