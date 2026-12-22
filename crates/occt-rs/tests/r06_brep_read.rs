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
    check("box_v1", 1, 480.0, 376.0);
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
    check("fillet_v2", 1, 460.737_458, 333.663_706);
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

/// Reads `name` and requires the exact volume from the B-Rep and a watertight
/// mesh close to it.
fn exact_and_watertight(
    store: &BRepStore,
    import: &BrepImport,
    name: &str,
    volume: f64,
    deflection: f64,
) {
    let solid = import.solids[0];
    let exact = occt_io::solid_properties(store, solid).expect("exact");
    assert!(
        (exact.volume / volume - 1.0).abs() < 1e-6,
        "{name} exact volume {}",
        exact.volume
    );
    let params = TessellationParams {
        linear_deflection: deflection,
        angular_deflection: 0.05,
        min_subdivisions: 8,
        max_subdivisions: 512,
    };
    let mesh = occt_rs::tessellate_solid(store, solid, params).expect("mesh");
    let quality = occt_mesh::analyze_mesh_quality(&mesh, occt_math::Tolerance::STANDARD);
    assert!(quality.is_watertight, "{name}: {quality:?}");
    assert!(
        (quality.signed_volume / volume - 1.0).abs() < 2e-3,
        "{name} mesh volume {}",
        quality.signed_volume
    );
}

#[test]
fn cross_drilled_trims_mesh_and_measure_correctly() {
    let (store, import) = load("cross_drill_v1");
    exact_and_watertight(&store, &import, "cross_drill", 505.903_23, 1e-2);
}

#[test]
fn a_cone_apex_stays_watertight_when_fine() {
    let (store, import) = load("cone_v1");
    // Fine enough to put several samples on one generatrix next to the apex.
    exact_and_watertight(&store, &import, "cone", 65.973_446, 1e-3);
}

/// Through STEP the filleted box loses its pole edges; it used to mesh as 471.21.
#[test]
fn filleted_box_keeps_its_volume_through_step_and_brep() {
    let volume = 400.0 + 18.0 * std::f64::consts::PI + 4.0 * std::f64::consts::PI / 3.0;
    let mut kernel = BRepStore::new();
    let built = occt_prim::MakeFilletBox::new(occt_math::Point3::ORIGIN, 10.0, 8.0, 6.0, 1.0)
        .build(&mut kernel)
        .expect("fillet box");
    let step = occt_io::write_step_solids(&kernel, &[built], "fillet").expect("step");
    let mut store = BRepStore::new();
    let solids = occt_io::read_step_solids(&step, &mut store).expect("read step");
    let from_step = BrepImport {
        solids,
        ..BrepImport::default()
    };
    exact_and_watertight(&store, &from_step, "from STEP", volume, 1e-2);

    let text = occt_io::write_brep_solids(&store, &from_step.solids).expect("write");
    let mut back = BRepStore::new();
    let import = read_brep(&text, &mut back).expect("read BREP");
    exact_and_watertight(&back, &import, "through BREP", volume, 1e-2);
}

/// A coarse grid has no row between the two bores, so chords used to jump from
/// one to the other through the body and lose a quarter of the volume.
#[test]
fn coarse_meshes_do_not_cut_across_a_drilled_cylinder() {
    let (store, import) = load("cross_drill_v1");
    let params = TessellationParams {
        linear_deflection: 0.1,
        angular_deflection: 0.5,
        min_subdivisions: 4,
        max_subdivisions: 64,
    };
    let mesh = occt_rs::tessellate_solid(&store, import.solids[0], params).expect("mesh");
    let quality = occt_mesh::analyze_mesh_quality(&mesh, occt_math::Tolerance::STANDARD);
    assert!(quality.is_watertight, "{quality:?}");
    assert!(
        (quality.signed_volume / 505.903_23 - 1.0).abs() < 0.08,
        "{}",
        quality.signed_volume
    );
}

/// The thin piece of a torus cut almost tangentially: meshed from its boundary
/// alone, the curved face coincided with the flat one beside it.
#[test]
fn a_thin_curved_sliver_does_not_fold_onto_its_cap() {
    let (store, import) = load("sliver_v1");
    let params = TessellationParams {
        linear_deflection: 0.02,
        angular_deflection: 0.5,
        min_subdivisions: 4,
        max_subdivisions: 64,
    };
    assert_eq!(import.solids.len(), 1);
    for &solid in &import.solids {
        let mesh = occt_rs::tessellate_solid(&store, solid, params).expect("mesh");
        let quality = occt_mesh::analyze_mesh_quality(&mesh, occt_math::Tolerance::STANDARD);
        assert!(quality.is_watertight, "{quality:?}");
    }
}
