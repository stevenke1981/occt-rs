//! Regressions in the trimmed-face mesher that both importers use.
#![allow(clippy::expect_used)]

use occt_core::TessellationParams;
use occt_math::Tolerance;
use occt_topo::BRepStore;

/// A NURBS sphere has no normal at its collapsed poles. Reading that noise as a
/// sharp turn used to pile points around them until the mesh folded.
#[test]
fn a_nurbs_sphere_with_collapsed_poles_stays_watertight() {
    let path = format!(
        "{}/tests/fixtures/step/nurbs_sphere.ap214.stp",
        env!("CARGO_MANIFEST_DIR")
    );
    let text = std::fs::read_to_string(path).expect("fixture");
    let mut store = BRepStore::new();
    let solid = occt_io::read_step_solids(&text, &mut store).expect("read")[0];
    let exact = occt_io::solid_properties(&store, solid).expect("exact");
    let params = TessellationParams {
        linear_deflection: 0.01,
        angular_deflection: 0.1,
        ..TessellationParams::default()
    };
    let mesh = occt_rs::tessellate_solid(&store, solid, params).expect("mesh");
    let quality = occt_mesh::analyze_mesh_quality(&mesh, Tolerance::STANDARD);
    assert!(quality.is_watertight, "{quality:?}");
    assert!(
        (quality.signed_volume / exact.volume - 1.0).abs() < 2e-3,
        "{}",
        quality.signed_volume
    );
    // The grid alone is enough here; refinement must not add to it.
    assert!(mesh.indices.len() < 34_000, "{}", mesh.indices.len());
}
