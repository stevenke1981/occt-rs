//! Shared helpers of the blend tests.

#![allow(dead_code, clippy::expect_used)]

use occt_rs::analysis::{Shape, check_shape};
use occt_rs::exchange::{Body, Format, Part, ShapeSet, load_bytes, write_shapes};
use occt_rs::io::StepProtocol;
use occt_rs::math::{Point3, Vec3};
use occt_rs::prim::{MakeBox, MakePrism};
use occt_rs::topo::{BRepStore, EdgeId, SolidId};

pub fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

pub fn cuboid(store: &mut BRepStore, dx: f64, dy: f64, dz: f64) -> SolidId {
    MakeBox::new(Point3::ORIGIN, dx, dy, dz)
        .build(store)
        .expect("box")
}

pub fn prism(store: &mut BRepStore, points: &[(f64, f64)], height: f64) -> SolidId {
    let base: Vec<Point3> = points.iter().map(|&(x, y)| p(x, y, 0.0)).collect();
    MakePrism::extrude_polygon(&base, Vec3::new(0.0, 0.0, height))
        .build(store)
        .expect("prism")
}

pub fn edges(store: &BRepStore, solid: SolidId, near: &[Point3]) -> Vec<EdgeId> {
    near.iter()
        .map(|&q| occt_rs::features::edge_near(store, solid, q).expect("edge"))
        .collect()
}

/// Midpoints of the twelve edges of a box at the origin.
pub fn box_edges(dx: f64, dy: f64, dz: f64) -> Vec<Point3> {
    let mut out = Vec::new();
    for a in [0.0, 1.0] {
        for b in [0.0, 1.0] {
            out.push(p(0.5 * dx, a * dy, b * dz));
            out.push(p(a * dx, 0.5 * dy, b * dz));
            out.push(p(a * dx, b * dy, 0.5 * dz));
        }
    }
    out
}

/// Volume, area and face count of a solid that must be closed and clean.
pub fn measure(store: &BRepStore, solid: SolidId) -> (f64, f64, usize) {
    let topology = occt_rs::topo::validate_solid(store, solid).expect("topology");
    assert!(topology.is_closed_manifold, "{topology:?}");
    let report = check_shape(store, Shape::Solid(solid)).expect("check");
    assert!(report.is_valid(), "{report:?}");
    let found = occt_rs::io::solid_properties(store, solid).expect("properties");
    (found.volume, found.area, topology.face_count)
}

/// Writes the solid as `format`, reads it back and returns the text.
pub fn write(store: BRepStore, solid: SolidId, format: Format) -> String {
    let mut set: ShapeSet = load_bytes(
        &std::fs::read(
            std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
                .join("tests/r10_data/box_box_a.step"),
        )
        .expect("fixture"),
        None,
    )
    .expect("set");
    set.store = store;
    set.parts = vec![Part {
        body: Body::Solid(solid),
        name: "blend".into(),
        color: None,
        placement: occt_rs::math::Trsf::default(),
    }];
    write_shapes(&mut set, 0..1, format, StepProtocol::Ap214).expect("written and reread")
}

#[track_caller]
pub fn close(found: f64, expected: f64, tolerance: f64) {
    assert!(
        (found - expected).abs() <= tolerance * expected.abs().max(1.0),
        "{found} instead of {expected}"
    );
}
