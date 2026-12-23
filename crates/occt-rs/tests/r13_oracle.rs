//! Distances, point states and validity verdicts of Open CASCADE on shapes it
//! wrote (`scripts/oracle_analysis.py`). Set `R13_DATA` to check a fresh set.

#![allow(clippy::expect_used)]

use std::collections::HashMap;
use std::path::PathBuf;
use std::time::Instant;

use occt_rs::analysis::{PointState, PreparedShape, Shape};
use occt_rs::exchange::{Body, MAX_INPUT_BYTES, ShapeSet, load_path};
use occt_rs::math::Point3;

fn data() -> PathBuf {
    std::env::var_os("R13_DATA").map_or_else(
        || PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/r13_data"),
        PathBuf::from,
    )
}

fn rows(name: &str) -> Vec<Vec<String>> {
    let text = std::fs::read_to_string(data().join(name)).unwrap_or_default();
    assert!(!text.is_empty(), "missing oracle table {name}");
    text.lines()
        .map(|l| l.split_whitespace().map(str::to_owned).collect())
        .collect()
}

fn load(file: &str) -> Result<ShapeSet, String> {
    load_path(&data().join(file), MAX_INPUT_BYTES).map_err(|e| e.to_string())
}

fn prepare(set: &ShapeSet) -> Result<PreparedShape, String> {
    let part = set.parts.first().ok_or("no part")?;
    let shape = match part.body {
        Body::Solid(id) => Shape::Solid(id),
        Body::Shell(id) => Shape::Shell(id),
    };
    PreparedShape::new(&set.store, shape).map_err(|e| e.to_string())
}

#[test]
fn distances_match_open_cascade() {
    let mut failures = Vec::new();
    let table = rows("distance.txt");
    assert!(table.len() >= 20);
    for row in table {
        let start = Instant::now();
        let expected: f64 = row[3].parse().expect("test setup");
        let outcome = load(&row[1]).and_then(|a| {
            let b = load(&row[2])?;
            let (a, b) = (prepare(&a)?, prepare(&b)?);
            let found = a.distance(&b).map_err(|e| e.to_string())?;
            let back = b.distance(&a).map_err(|e| e.to_string())?;
            Ok((found, back))
        });
        match outcome {
            Ok((found, back)) => {
                let error = (found.distance - expected)
                    .abs()
                    .max((back.distance - expected).abs());
                let witness = found.a.point.distance(found.b.point);
                println!(
                    "{} ours {:.14} occt {expected:.14} error {error:.2e} ({} ms)",
                    row[0],
                    found.distance,
                    start.elapsed().as_millis()
                );
                if error > 1e-7 || (witness - found.distance).abs() > 1e-9 {
                    failures.push(format!(
                        "{}: {} and {} against {expected}",
                        row[0], found.distance, back.distance
                    ));
                }
            }
            Err(error) => failures.push(format!("{}: {error}", row[0])),
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

#[test]
fn point_states_match_open_cascade() {
    let mut shapes: HashMap<String, PreparedShape> = HashMap::new();
    let mut failures = Vec::new();
    let table = rows("points.txt");
    assert!(table.len() >= 500);
    for row in &table {
        let shape = shapes.entry(row[0].clone()).or_insert_with(|| {
            let set = load(&row[0]).expect("test setup");
            prepare(&set).expect("test setup")
        });
        let c: Vec<f64> = row[1..4]
            .iter()
            .map(|v| v.parse().expect("test setup"))
            .collect();
        let expected = match row[4].as_str() {
            "IN" => PointState::In,
            "ON" => PointState::On,
            _ => PointState::Out,
        };
        match shape.classify(Point3::new(c[0], c[1], c[2]), 1e-7) {
            Ok(found) if found == expected => {}
            other => failures.push(format!("{} {c:?}: {other:?} not {expected:?}", row[0])),
        }
    }
    println!("{} points, {} differ", table.len(), failures.len());
    assert!(failures.is_empty(), "{failures:#?}");
}
