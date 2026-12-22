//! Reading BREP files written by Open CASCADE 7.9 (`tests/fixtures/brep`).
//! The expected volumes and areas are OCCT's `BRepGProp` results.
// Helpers outside `#[test]` functions may panic on a broken fixture.
#![allow(clippy::expect_used)]

use occt_core::{SurfaceDescriptor, TessellationParams};
use occt_io::{BrepImport, read_brep};
use occt_topo::{BRepStore, validate_solid, validate_solid_geometry};

fn load(name: &str) -> (BRepStore, BrepImport) {
    let path = format!(
        "{}/tests/fixtures/brep/{name}.brep",
        env!("CARGO_MANIFEST_DIR")
    );
    let text = std::fs::read_to_string(path).expect("fixture");
    let mut store = BRepStore::new();
    let import = read_brep(&text, &mut store).expect("read BREP");
    for &solid in &import.solids {
        let report = validate_solid(&store, solid).expect("connected wires");
        assert!(report.is_closed_manifold, "{name}: {report:?}");
        validate_solid_geometry(&store, solid, occt_math::Tolerance::STANDARD)
            .expect("curves meet vertices");
    }
    (store, import)
}

fn check(name: &str, solids: usize, volume: f64, area: f64) -> (BRepStore, BrepImport) {
    let (store, import) = load(name);
    assert_eq!(import.solids.len(), solids, "{name}");
    let params = TessellationParams {
        linear_deflection: 1e-2,
        angular_deflection: 0.05,
        min_subdivisions: 8,
        max_subdivisions: 128,
    };
    let (mut v, mut a) = (0.0, 0.0);
    for &solid in &import.solids {
        let props = occt_rs::solid_mass_properties(&store, solid, params).expect("mesh");
        v += props.volume;
        a += props.surface_area;
    }
    assert!((v / volume - 1.0).abs() < 2e-3, "{name} volume {v}");
    assert!((a / area - 1.0).abs() < 1e-3, "{name} area {a}");
    (store, import)
}

#[test]
fn box_in_version_one() {
    let (_, import) = check("box_v1", 1, 480.0, 376.0);
    assert!(import.unmeshable_faces.is_empty());
}

#[test]
fn cylinder_in_version_two_keeps_analytic_surfaces() {
    let (store, import) = check("cylinder_v2", 1, 197.920_337, 188.495_559);
    let faces = store.solid_faces(import.solids[0]).expect("faces");
    assert_eq!(faces.len(), 3);
    assert!(faces.iter().any(|f| matches!(
        store.face(f.id).expect("face").surface.descriptor(),
        Some(SurfaceDescriptor::Cylinder { radius, .. }) if radius == 3.0
    )));
}

#[test]
fn primitives_with_poles_and_seams() {
    check("sphere_v1", 1, 523.598_776, 314.159_265);
    check("torus_v1", 1, 789.568_352, 789.568_352);
    check("cone_v1", 1, 65.973_446, 100.051_304);
}

#[test]
fn filleted_box_with_stored_triangulation() {
    let (_, import) = check("fillet_v2", 1, 460.737_458, 333.663_706);
    assert!(import.unmeshable_faces.is_empty());
    check("cylinder_v3", 1, 197.920_337, 188.495_559);
}

#[test]
fn planar_faces_with_holes_and_nurbs_faces() {
    check("holed_plate_v1", 1, 796.637_182, 779.982_297);
    check("nurbs_box_v1", 1, 480.0, 376.0);
}

#[test]
fn nested_locations_in_compounds() {
    let (_, import) = check("compound_v1", 6, 36.849_556, 122.548_668);
    assert!(import.compound.is_some());
}

#[test]
fn intersection_trims_are_reported_not_hidden() {
    let (_, import) = load("cross_drill_v1");
    assert_eq!(import.solids.len(), 1);
    assert_eq!(import.unmeshable_faces.len(), 2);
}
