//! The exchange facade on files written by Open CASCADE 7.9
//! (`scripts/oracle_forma_exchange.py --gen`). Expected values are analytic and
//! agree with that script's Open CASCADE comparison.

#![allow(clippy::expect_used)]

use std::f64::consts::{PI, TAU};
use std::ops::Range;
use std::path::PathBuf;

use occt_rs::BooleanOp;
use occt_rs::core::KernelError;
use occt_rs::exchange::{
    Format, MAX_INPUT_BYTES, SectionGeometry, ShapeSet, combine, display_mesh, load_bytes,
    load_path, report, section, sew, write_shapes, write_step_curves,
};
use occt_rs::io::StepProtocol;

fn data(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/r10_data")
        .join(name)
}

fn load(name: &str) -> ShapeSet {
    load_path(&data(name), MAX_INPUT_BYTES).expect(name)
}

fn pair(a: &str, b: &str) -> (ShapeSet, Range<usize>, Range<usize>) {
    let mut set = load(a);
    let left = 0..set.parts.len();
    let right = set.append_path(&data(b), MAX_INPUT_BYTES).expect(b);
    (set, left, right)
}

fn close(found: f64, expected: f64, what: &str) {
    assert!(
        (found - expected).abs() <= 1e-5 * expected.abs().max(1.0),
        "{what}: {found} instead of {expected}"
    );
}

fn volume(a: &str, b: &str, op: BooleanOp) -> (usize, f64, f64) {
    let (mut set, left, right) = pair(a, b);
    let out = combine(&mut set, left, right, op).expect("boolean");
    (out.solids.len(), out.volume, out.area)
}

#[test]
fn step_report_is_exact_and_valid() {
    let mut set = load("box_box_a.step");
    assert_eq!(set.format, Format::Step);
    assert_eq!(set.source_units, ["mm"]);
    let found = report(&mut set).expect("report");
    assert!(found.valid);
    assert_eq!(
        (found.solids, found.faces, found.edges, found.vertices),
        (1, 6, 12, 8)
    );
    close(found.volume, 3200.0, "volume");
    close(found.area, 1360.0, "area");
    let bbox = found.bbox.expect("box");
    close(bbox.min.x, 0.0, "min");
    close(bbox.max.x, 20.0, "max");
    close(bbox.max.z, 10.0, "max");
}

#[test]
fn sphere_bbox_and_mesh_of_a_vertex_bounded_face() {
    let mut set = load("sphere_sphere_a.step");
    let found = report(&mut set).expect("report");
    close(found.volume, 4.0 / 3.0 * PI * 216.0, "volume");
    let bbox = found.bbox.expect("box");
    for (found, expected) in [
        (bbox.min.x, -6.0),
        (bbox.min.y, -6.0),
        (bbox.min.z, -6.0),
        (bbox.max.x, 6.0),
        (bbox.max.y, 6.0),
        (bbox.max.z, 6.0),
    ] {
        close(found, expected, "sphere extreme");
    }
    let text = write_shapes(&mut set, 0..1, Format::Step, StepProtocol::Ap242).expect("STEP");
    assert!(text.contains("SPHERICAL_SURFACE"));
    write_shapes(&mut set, 0..1, Format::Iges, StepProtocol::Ap214).expect("IGES");
}

#[test]
fn display_mesh_is_watertight_face_by_face() {
    let mut set = load("nurbs_cyl_a.step");
    let mesh = display_mesh(&mut set, 0.05).expect("mesh");
    assert_eq!(mesh.faces.len(), 3);
    let mut all = occt_rs::core::TriangleMesh::new();
    for face in &mesh.faces {
        all.append(&face.mesh).expect("append");
    }
    let quality = occt_rs::mesh::analyze_mesh_quality(&all, occt_rs::math::Tolerance::STANDARD);
    assert!(quality.is_watertight, "{quality:?}");
    assert!(matches!(
        display_mesh(&mut set, 0.0),
        Err(KernelError::UnsupportedOperation { .. })
    ));
}

#[test]
fn booleans_on_imported_multi_solids() {
    let (a, b) = ("multi_multi_a.step", "multi_multi_b.step");
    let holes = PI * 9.0 * 6.0 + PI * 4.0 * 3.0;
    let (n, v, _) = volume(a, b, BooleanOp::Cut);
    assert_eq!(n, 2);
    close(v, 1200.0 - holes, "cut");
    let (n, v, _) = volume(a, b, BooleanOp::Common);
    assert_eq!(n, 2);
    close(v, holes, "common");
    let (n, v, _) = volume(a, b, BooleanOp::Fuse);
    assert_eq!(n, 2);
    close(v, 1200.0 + PI * 9.0 * 4.0 + PI * 4.0 * 5.0, "fuse");
}

#[test]
fn iges_through_hole_is_cut_exactly() {
    let (n, v, area) = volume("iges_drill_a.igs", "iges_drill_b.igs", BooleanOp::Cut);
    assert_eq!(n, 1);
    close(v, 3200.0 - 90.0 * PI, "volume");
    close(area, 1360.0 + 42.0 * PI, "area");
}

#[test]
fn spline_quadrics_are_recognised() {
    // A cylinder written entirely as NURBS, cut by a slab through it.
    let (n, v, _) = volume("nurbs_cyl_a.step", "nurbs_cyl_b.step", BooleanOp::Common);
    assert_eq!(n, 1);
    close(v, 100.0 * PI, "common");
}

#[test]
fn spline_extrusion_is_drilled_and_exported() {
    let mut set = load("spline_prism_a.step");
    let before = report(&mut set).expect("report").volume;
    write_shapes(&mut set, 0..1, Format::Step, StepProtocol::Ap214).expect("STEP");
    let (mut set, left, right) = pair("spline_prism_a.step", "spline_prism_b.step");
    let out = combine(&mut set, left, right, BooleanOp::Cut).expect("cut");
    close(out.volume, before - PI * 2.5 * 2.5 * 12.0, "drilled prism");
}

#[test]
fn revolved_spline_is_exported() {
    let mut set = load("revolved_box_a.step");
    write_shapes(&mut set, 0..1, Format::Step, StepProtocol::Ap214).expect("STEP");
}

#[test]
#[ignore = "about a minute in debug; run with --release -- --ignored"]
fn revolved_spline_is_cut() {
    let mut set = load("revolved_box_a.step");
    let before = report(&mut set).expect("report").volume;
    let (n, above, _) = volume("revolved_box_a.step", "revolved_box_b.step", BooleanOp::Cut);
    let (_, inside, _) = volume(
        "revolved_box_a.step",
        "revolved_box_b.step",
        BooleanOp::Common,
    );
    assert!(n >= 1);
    close(above + inside, before, "cut plus common");
}

#[test]
fn section_is_trimmed_to_both_faces() {
    let (mut set, left, right) = pair("box_box_a.step", "box_box_b.step");
    let found = section(&mut set, left, right).expect("section");
    close(found.length, 56.0, "box section");
    assert_eq!(found.wires.len(), 1);
    assert!(
        found
            .curves
            .iter()
            .all(|c| matches!(c.geometry, SectionGeometry::Line { .. }))
    );

    let (mut set, left, right) = pair("cyl_parallel_a.step", "cyl_parallel_b.step");
    let found = section(&mut set, left, right).expect("section");
    // Two lines of length 8 and one arc on each end cap.
    let x = 13.0_f64 / 3.0;
    let half = (25.0 - x * x).sqrt();
    let arcs = 3.0 * 2.0 * (half / (6.0 - x)).atan() + 5.0 * 2.0 * (half / x).atan();
    close(found.length, 16.0 + arcs, "cylinder section");
    let text = write_step_curves(&found, StepProtocol::Ap214).expect("STEP");
    assert!(text.contains("GEOMETRIC_CURVE_SET") && text.contains("CIRCLE("));
}

#[test]
fn section_of_touching_faces_is_their_outline() {
    let (mut set, left, right) = pair("face_touch_a.step", "face_touch_b.step");
    let found = section(&mut set, left, right).expect("section");
    close(found.length, 52.0, "shared face outline");
}

#[test]
fn section_through_spline_faces() {
    let (mut set, left, right) = pair("nurbs_cyl_a.step", "nurbs_cyl_b.step");
    let found = section(&mut set, left, right).expect("section");
    close(found.length, 2.0 * TAU * 5.0, "two circles");
}

#[test]
fn loose_iges_faces_sew_into_a_solid() {
    let mut set = load("sew_cyl_0.igs");
    for i in 1..3 {
        set.append_path(&data(&format!("sew_cyl_{i}.igs")), MAX_INPUT_BYTES)
            .expect("face");
    }
    let found = sew(&mut set, 1e-6).expect("sew");
    assert!(found.solid);
    assert_eq!(found.faces, 3);
    close(
        report(&mut set).expect("report").volume,
        96.0 * PI,
        "volume",
    );
    let error = sew(&mut set, 1e-6).expect_err("a solid cannot be sewn");
    assert!(matches!(error, KernelError::UnsupportedOperation { .. }));
}

#[test]
fn brep_is_read_written_and_combined() {
    let mut set = load("box_box_a.step");
    let text = write_shapes(&mut set, 0..1, Format::Brep, StepProtocol::Ap214).expect("BREP");
    let mut set = load_bytes(text.as_bytes(), None).expect("reload");
    assert_eq!(set.format, Format::Brep);
    close(report(&mut set).expect("report").volume, 3200.0, "volume");
    let text = std::fs::read(data("box_box_b.step")).expect("operand");
    let right = set.append_bytes(&text, None).expect("append");
    let out = combine(&mut set, 0..1, right.clone(), BooleanOp::Common).expect("common");
    close(out.volume, 12.0 * 10.0 * 6.0, "common");
    let found = section(&mut set, 0..1, right).expect("section");
    close(found.length, 56.0, "section");
}

#[test]
fn brep_spline_prism_round_trips() {
    let mut set = load("spline_prism_a.step");
    let before = report(&mut set).expect("report").volume;
    let text = write_shapes(&mut set, 0..1, Format::Brep, StepProtocol::Ap214).expect("BREP");
    let mut set = load_bytes(text.as_bytes(), None).expect("reload");
    close(report(&mut set).expect("report").volume, before, "volume");
}

#[test]
fn iges_sphere_is_written_as_brep() {
    let mut set = load("iges_sphere.igs");
    let text = write_shapes(&mut set, 0..1, Format::Brep, StepProtocol::Ap214).expect("BREP");
    let mut set = load_bytes(text.as_bytes(), None).expect("reload");
    let found = report(&mut set).expect("report");
    close(found.volume, 4.0 / 3.0 * PI * 216.0, "volume");
}

#[test]
fn unknown_and_damaged_input_is_an_error() {
    assert!(load_bytes(b"solid ascii stl", None).is_err());
    assert!(load_bytes(b"ISO-10303-21;\nHEADER;", None).is_err());
}
