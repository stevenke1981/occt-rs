//! Geometric validity on shapes Open CASCADE wrote and on kernel results.

#![allow(clippy::expect_used)]

use std::path::PathBuf;
use std::time::Instant;

use occt_rs::analysis::{CheckReport, Shape, check_shape};
use occt_rs::exchange::{Body, MAX_INPUT_BYTES, load_path};
use occt_rs::math::{Ax3, Dir3, Point3, Tolerance};
use occt_rs::prim::{MakeBox, MakeCylinder, MakeSphere, MakeTorus};
use occt_rs::topo::BRepStore;
use occt_rs::{BooleanOp, boolean_solids_exact};

fn data() -> PathBuf {
    std::env::var_os("R13_DATA").map_or_else(
        || PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/r13_data"),
        PathBuf::from,
    )
}

fn examine(file: &str) -> Result<CheckReport, String> {
    let set = load_path(&data().join(file), MAX_INPUT_BYTES).map_err(|e| e.to_string())?;
    let mut total = CheckReport::default();
    for part in &set.parts {
        let shape = match part.body {
            Body::Solid(id) => Shape::Solid(id),
            Body::Shell(id) => Shape::Shell(id),
        };
        let report = check_shape(&set.store, shape).map_err(|e| e.to_string())?;
        total.problems.extend(report.problems);
        total.unchecked.extend(report.unchecked);
    }
    // A solid that loads only as loose faces lost its closure.
    Ok(total)
}

#[test]
fn verdicts_on_open_cascade_shapes() {
    let table = std::fs::read_to_string(data().join("check.txt")).expect("check table");
    let mut failures = Vec::new();
    let mut invalid = 0;
    for line in table.lines() {
        let mut fields = line.split_whitespace();
        let name = fields.next().expect("name");
        let file = fields.next().expect("file");
        let valid = name.starts_with("v_");
        invalid += usize::from(!valid);
        let start = Instant::now();
        let outcome = examine(file);
        let summary = match &outcome {
            Ok(r) => {
                let mut kinds: Vec<String> =
                    r.problems.iter().map(|p| format!("{:?}", p.kind)).collect();
                kinds.sort();
                kinds.dedup();
                format!("{kinds:?} unchecked {:?}", r.unchecked)
            }
            Err(e) => format!("error {e}"),
        };
        println!("{name}: {summary} ({} ms)", start.elapsed().as_millis());
        let ok = match &outcome {
            Ok(r) if valid => r.is_valid(),
            Ok(r) => !r.problems.is_empty(),
            Err(_) => false,
        };
        if !ok {
            failures.push(format!("{name}: {summary}"));
        }
    }
    assert!(invalid >= 10);
    assert!(failures.is_empty(), "{failures:#?}");
}

fn frame(origin: Point3, z: [f64; 3]) -> Ax3 {
    let z = Dir3::try_new(z[0], z[1], z[2]).expect("direction");
    Ax3::try_from_origin_z_x(origin, z, z.any_orthogonal()).expect("frame")
}

#[test]
fn boolean_results_are_not_flagged() {
    let mut store = BRepStore::new();
    let s = &mut store;
    let block = MakeBox::new(Point3::ORIGIN, 4.0, 4.0, 3.0)
        .build(s)
        .expect("box");
    let rod = MakeCylinder::new(
        frame(Point3::new(2.0, 2.0, -1.0), [0.0, 0.0, 1.0]),
        1.0,
        5.0,
    )
    .build(s)
    .expect("rod");
    let tilted = MakeCylinder::new(
        frame(Point3::new(1.0, 1.0, -1.0), [0.2, 0.1, 1.0]),
        0.7,
        6.0,
    )
    .build(s)
    .expect("tilted");
    let ball = MakeSphere::new(Point3::new(4.0, 4.0, 3.0), 1.5)
        .build(s)
        .expect("ball");
    let ring = MakeTorus::new(frame(Point3::new(2.0, 2.0, 3.0), [0.0, 0.0, 1.0]), 1.5, 0.4)
        .build(s)
        .expect("ring");
    let cases = [
        ("cut", block, rod, BooleanOp::Cut),
        ("fuse", block, ball, BooleanOp::Fuse),
        ("common", block, ball, BooleanOp::Common),
        ("bite", block, ball, BooleanOp::Cut),
        ("oblique", block, tilted, BooleanOp::Cut),
        ("torus", block, ring, BooleanOp::Fuse),
        ("groove", block, ring, BooleanOp::Cut),
    ];
    let mut failures = Vec::new();
    for (name, a, b, op) in cases {
        let results = match boolean_solids_exact(&mut store, a, b, op, Tolerance::STANDARD) {
            Ok(results) => results,
            Err(error) => {
                failures.push(format!("{name}: {error}"));
                continue;
            }
        };
        for id in results {
            let start = Instant::now();
            let report = check_shape(&store, Shape::Solid(id)).expect("check");
            println!("{name}: {report:?} ({} ms)", start.elapsed().as_millis());
            if !report.is_valid() {
                failures.push(format!("{name}: {report:?}"));
            }
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
}
