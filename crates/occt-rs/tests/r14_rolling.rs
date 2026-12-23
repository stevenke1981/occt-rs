//! B-spline rolling-ball blends on edges no quadric fits: saddles, ellipses and
//! free-form faces.
//!
//! The expected numbers were measured by this kernel and confirmed with Open
//! CASCADE 7.9 reading the written STEP (`scripts/oracle_features.py`). The
//! saddle volumes also match an independent quadrature of the rolling-ball
//! region (`scripts/oracle_features.py saddle`).

#![allow(clippy::expect_used)]

#[allow(dead_code)]
mod r04_common;
mod r14_support;

use occt_rs::analysis::{Shape, check_shape};
use occt_rs::core::KernelError;
use occt_rs::exchange::Format;
use occt_rs::features::{Profile, blend_edges, edge_near, fillet_edges};
use occt_rs::math::{Ax1, Ax3, Dir3, Point3, Tolerance, Trsf};
use occt_rs::prim::{MakeBox, MakeCylinder, MakeSphere};
use occt_rs::topo::{BRepStore, EdgeId, SolidId};
use occt_rs::{BooleanOp, boolean_solids_exact};
use r14_support::{close, measure, p};

/// A point of a circle of radius `r` at an angle away from every seam.
fn at_angle(r: f64) -> (f64, f64) {
    let (s, c) = 1.9_f64.sin_cos();
    (r * c, r * s)
}

fn upright(x: f64, y: f64, z: f64) -> Ax3 {
    Ax3 {
        origin: p(x, y, z),
        ..Ax3::STANDARD
    }
}

fn combine(store: &mut BRepStore, a: SolidId, b: SolidId, op: BooleanOp) -> SolidId {
    boolean_solids_exact(store, a, b, op, Tolerance::STANDARD).expect("boolean")[0]
}

/// A cylinder of radius 3 along X meeting a cylinder of radius 5 along Z.
fn saddle(store: &mut BRepStore, op: BooleanOp) -> (SolidId, EdgeId) {
    let a = MakeCylinder::new(Ax3::STANDARD, 5.0, 16.0)
        .build(store)
        .expect("a");
    let frame = Ax3::try_from_origin_z_x(p(0.0, 0.0, 8.0), Dir3::X, Dir3::Y).expect("frame");
    let b = MakeCylinder::new(frame, 3.0, 9.0).build(store).expect("b");
    let solid = combine(store, a, b, op);
    let (y, z) = at_angle(3.0);
    let near = p((25.0 - y * y).sqrt(), y, 8.0 + z);
    let edge = edge_near(store, solid, near).expect("edge");
    (solid, edge)
}

/// A cylinder cut off by a plane tilted by 0.4: an ellipse edge.
fn oblique(store: &mut BRepStore) -> (SolidId, EdgeId) {
    let a = MakeCylinder::new(Ax3::STANDARD, 4.0, 10.0)
        .build(store)
        .expect("a");
    let b = MakeBox::new(p(-10.0, -10.0, 7.0), 20.0, 20.0, 8.0)
        .build(store)
        .expect("b");
    let axis = Ax1 {
        origin: p(0.0, 0.0, 7.0),
        direction: Dir3::Y,
    };
    let b = occt_rs::transform_solid(store, b, &Trsf::rotation(axis, 0.4)).expect("tilt");
    let solid = combine(store, a, b, BooleanOp::Cut);
    let (x, y) = at_angle(4.0);
    let edge = edge_near(store, solid, p(x, y, 7.0 - x * 0.4_f64.tan())).expect("edge");
    (solid, edge)
}

/// An off-centre boss on a ball.
fn knob(store: &mut BRepStore) -> (SolidId, EdgeId) {
    let a = MakeSphere::new(Point3::ORIGIN, 5.0)
        .build(store)
        .expect("a");
    let b = MakeCylinder::new(upright(1.0, 0.5, 0.0), 2.0, 8.0)
        .build(store)
        .expect("b");
    let solid = combine(store, a, b, BooleanOp::Fuse);
    let (x, y) = at_angle(2.0);
    let (x, y) = (x + 1.0, y + 0.5);
    let near = p(x, y, (25.0 - x * x - y * y).sqrt());
    let edge = edge_near(store, solid, near).expect("edge");
    (solid, edge)
}

/// A hole or a boss on a block whose lid is a B-spline surface.
fn wavy(store: &mut BRepStore, op: BooleanOp) -> (SolidId, EdgeId) {
    let a = r04_common::wavy_box(store, false).expect("block");
    let b = MakeCylinder::new(upright(4.6, 5.3, 4.0), 2.2, 8.0)
        .build(store)
        .expect("b");
    let solid = combine(store, a, b, op);
    let (x, y) = at_angle(2.2);
    let edge = edge_near(store, solid, p(4.6 + x, 5.3 + y, 8.3)).expect("edge");
    (solid, edge)
}

/// Fillets, checks and measures; writes STEP to `R14_OUT` if it is set.
fn roll(name: &str, mut store: BRepStore, case: (SolidId, EdgeId), r: f64) -> (f64, f64, usize) {
    let out = blend_edges(&mut store, case.0, &[case.1], Profile::Fillet(r)).expect(name);
    assert!(
        out.deviation > 0.0 && out.deviation <= 2e-7,
        "{name}: deviation {}",
        out.deviation
    );
    let measured = measure(&store, out.solid);
    println!(
        "{name}: volume {:.9} area {:.9} faces {} deviation {:.2e}",
        measured.0, measured.1, measured.2, out.deviation
    );
    if let Some(dir) = std::env::var_os("R14_OUT") {
        let text = r14_support::write(store, out.solid, Format::Step);
        let path = std::path::Path::new(&dir).join(format!("{name}.step"));
        std::fs::write(path, text).expect("write");
    }
    measured
}

#[test]
fn ellipse_edge_between_a_plane_and_a_cylinder() {
    let mut store = BRepStore::new();
    let case = oblique(&mut store);
    let (volume, area, faces) = roll("oblique_fillet", store, case, 0.6);
    close(volume, 349.525_978_749, 1e-8);
    close(area, 272.519_546_487, 1e-8);
    assert_eq!(faces, 4);
}

#[test]
fn saddle_of_a_boss_on_a_cylinder() {
    let mut store = BRepStore::new();
    let case = saddle(&mut store, BooleanOp::Fuse);
    let (volume, area, faces) = roll("saddle_fuse_fillet", store, case, 0.8);
    // Volume before the fillet plus the independent quadrature of the addition.
    close(volume, 1_376.420_902_609 + 1.377_298_640, 1e-9);
    close(area, 739.753_656_466, 1e-8);
    assert_eq!(faces, 6);
}

#[test]
#[ignore = "about a minute in a debug build; run with --release"]
fn saddle_of_a_hole_through_a_cylinder() {
    let mut store = BRepStore::new();
    let case = saddle(&mut store, BooleanOp::Cut);
    let (volume, area, faces) = roll("saddle_cut_fillet", store, case, 0.8);
    close(volume, 1_121.951_897_647 - 10.082_445_899, 1e-9);
    close(area, 723.579_658_940, 1e-8);
    assert_eq!(faces, 6);
}

#[test]
#[ignore = "about a minute in a debug build; run with --release"]
fn boss_on_a_ball() {
    let mut store = BRepStore::new();
    let case = knob(&mut store);
    let (volume, area, faces) = roll("sphere_boss_fillet", store, case, 0.7);
    close(volume, 566.068_338_398, 1e-8);
    close(area, 356.917_503_565, 1e-8);
    assert_eq!(faces, 4);
}

#[test]
#[ignore = "the free-form Boolean takes minutes in a debug build; run with --release"]
fn edges_on_a_free_form_lid() {
    for (name, op, r, volume, area) in [
        (
            "wavy_cut_fillet",
            BooleanOp::Cut,
            0.5,
            754.143_605_710,
            577.853_803_584,
        ),
        (
            "wavy_fuse_fillet",
            BooleanOp::Fuse,
            0.5,
            877.381_958_747,
            568.881_384_583,
        ),
    ] {
        let mut store = BRepStore::new();
        let case = wavy(&mut store, op);
        let got = roll(name, store, case, r);
        close(got.0, volume, 1e-8);
        close(got.1, area, 1e-8);
        assert_eq!(got.2, 9);
    }
}

#[test]
fn radii_up_to_the_cylinder_radius() {
    let mut store = BRepStore::new();
    let (solid, edge) = oblique(&mut store);
    // Open CASCADE 7.9 gives up at these radii; the expected volumes were
    // confirmed by quadrature of the rolling ball.
    for (radius, volume) in [(3.0, 301.255_174_986), (3.9, 271.223_121_448)] {
        let out = fillet_edges(&mut store, solid, &[edge], radius).expect("fillet");
        let report = check_shape(&store, Shape::Solid(out)).expect("check");
        assert!(report.is_valid(), "{radius}: {report:?}");
        let found = occt_rs::bo::exact_solid_measure(&store, out).expect("measure");
        close(found[0], volume, 1e-7);
    }
    for radius in [4.1, 6.0] {
        let error = fillet_edges(&mut store, solid, &[edge], radius).expect_err("too large");
        assert!(
            matches!(error, KernelError::InvalidParameter { .. }),
            "{radius}: {error}"
        );
    }
}
