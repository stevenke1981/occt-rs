//! Wave 29 tests: exact booleans on STEP-imported ellipse extrusion and
//! revolution solids. Open CASCADE writes those lateral faces as
//! `SURFACE_OF_LINEAR_EXTRUSION` / `SURFACE_OF_REVOLUTION`; the reader keeps
//! them as swept surfaces, and the general boolean engine carries them
//! through their exact rational B-spline data. Fixtures were generated with
//! Open CASCADE 7.9 (`scripts/oracle_ellipse_boolean.py`); expected volumes
//! are that oracle's BRepGProp values.
#![allow(clippy::expect_used)]

use std::ops::Range;
use std::path::PathBuf;

use occt_rs::BooleanOp;
use occt_rs::exchange::{MAX_INPUT_BYTES, ShapeSet, combine, load_path};

fn data(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/wave29")
        .join(name)
}

fn pair(a: &str, b: &str) -> (ShapeSet, Range<usize>, Range<usize>) {
    let mut set = load_path(&data(a), MAX_INPUT_BYTES).expect(a);
    let left = 0..set.parts.len();
    let right = set.append_path(&data(b), MAX_INPUT_BYTES).expect(b);
    (set, left, right)
}

fn volume(a: &str, b: &str, op: BooleanOp) -> f64 {
    let (mut set, left, right) = pair(a, b);
    combine(&mut set, left, right, op).expect("boolean").volume
}

fn close(found: f64, expected: f64, what: &str) {
    assert!(
        (found - expected).abs() <= 1e-3,
        "{what}: {found} instead of {expected}"
    );
}

#[test]
fn ellipse_prism_booleans_match_occt() {
    let prism = "ellipse_prism.step";
    let bx = "ellipse_box.step";
    close(
        volume(prism, bx, BooleanOp::Cut),
        410.094_179_860_584_35,
        "ellipse prism cut",
    );
    close(
        volume(prism, bx, BooleanOp::Common),
        155.392_424_095_754_73,
        "ellipse prism common",
    );
    close(
        volume(prism, bx, BooleanOp::Fuse),
        1_040.094_195_212_447,
        "ellipse prism fuse",
    );
}

// The general-engine NURBS tracing behind this case takes minutes in
// debug builds; run with `cargo test --release` (the oracle script
// checks the same volumes through the release exchange binary).
#[test]
#[ignore]
fn ellipse_revolution_booleans_match_occt() {
    let rev = "ellipse_rev.step";
    let bx = "rev_box.step";
    close(
        volume(rev, bx, BooleanOp::Cut),
        282.123_566_038_183_9,
        "ellipse revolution cut",
    );
    close(
        volume(rev, bx, BooleanOp::Common),
        33.703_782_711_394_1,
        "ellipse revolution common",
    );
    close(
        volume(rev, bx, BooleanOp::Fuse),
        480.123_567_121_897_57,
        "ellipse revolution fuse",
    );
}
