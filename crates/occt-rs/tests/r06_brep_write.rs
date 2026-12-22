//! BREP export of kernel solids, checked by reading the result back. OCCT
//! acceptance of the same output is covered by `scripts/verify_brep_oracle.py`.
#![allow(clippy::expect_used)]

use occt_core::{KernelError, KernelResult, TessellationParams};
use occt_geom::BSplineSurface;
use occt_io::{BrepImport, read_brep, write_brep_solids};
use occt_math::{Ax3, Point3, Tolerance};
use occt_prim::{
    MakeCylinder, MakeFilletBox, MakeHexNut, MakePlateWithHoles, MakeSphere, MakeTorus,
    sew_nurbs_solid,
};
use occt_topo::{BRepStore, SolidId, validate_solid};

fn params() -> TessellationParams {
    TessellationParams {
        linear_deflection: 1e-2,
        angular_deflection: 0.05,
        min_subdivisions: 8,
        max_subdivisions: 128,
    }
}

fn round_trip(store: &BRepStore, solid: SolidId) -> (String, BRepStore, BrepImport) {
    let text = write_brep_solids(store, &[solid]).expect("write");
    let mut back = BRepStore::new();
    let import = read_brep(&text, &mut back).expect("read back");
    assert_eq!(import.solids.len(), 1);
    let report = validate_solid(&back, import.solids[0]).expect("wires");
    assert!(report.is_closed_manifold, "{report:?}");
    (text, back, import)
}

fn same_volume(build: impl Fn(&mut BRepStore) -> KernelResult<SolidId>) -> String {
    let mut store = BRepStore::new();
    let solid = build(&mut store).expect("build");
    let before = occt_rs::solid_mass_properties(&store, solid, params()).expect("mesh");
    let (text, back, import) = round_trip(&store, solid);
    let after = occt_rs::solid_mass_properties(&back, import.solids[0], params()).expect("mesh");
    assert!(
        (after.volume / before.volume - 1.0).abs() < 2e-3,
        "{} became {}",
        before.volume,
        after.volume
    );
    text
}

#[test]
fn analytic_primitives_round_trip() {
    same_volume(|s| MakeCylinder::new(Ax3::STANDARD, 3.0, 7.0).build(s));
    same_volume(|s| MakeSphere::new(Point3::new(1.0, 2.0, 3.0), 5.0).build(s));
    let torus = same_volume(|s| MakeTorus::new(Ax3::STANDARD, 10.0, 2.0).build(s));
    assert!(torus.starts_with("DBRep_DrawableShape\n\nCASCADE Topology V1"));
}

#[test]
fn holes_and_filleted_corners_round_trip() {
    same_volume(|s| MakeHexNut::new(Point3::ORIGIN, 8.0, 4.0, 2.0).build(s));
    same_volume(|s| MakePlateWithHoles::bolt_plate(20.0, 12.0, 3.0, 3.0, 1.5).build(s));
    // The corner spheres gain the pole edges OCCT requires.
    same_volume(|s| MakeFilletBox::new(Point3::ORIGIN, 10.0, 8.0, 6.0, 1.0).build(s));
}

#[test]
fn step_import_without_pole_edges_exports() {
    let text = same_volume(|s| {
        let id = MakeSphere::new(Point3::ORIGIN, 5.0).build(s)?;
        let step = occt_io::write_step_solids(s, &[id], "sphere")?;
        *s = BRepStore::new();
        Ok(occt_io::read_step_solids(&step, s)?[0])
    });
    // One seam and the two added pole edges.
    assert_eq!(text.matches("\nEd\n").count(), 3, "{text}");
}

#[test]
fn domed_nurbs_face_with_flat_boundary_keeps_its_bulge() {
    let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let make = |point: &dyn Fn(f64, f64) -> Point3| {
        let poles = (0..4)
            .map(|u| {
                (0..4)
                    .map(|v| point(f64::from(u) / 3.0, f64::from(v) / 3.0))
                    .collect()
            })
            .collect();
        BSplineSurface::new(
            3,
            3,
            knots.clone(),
            knots.clone(),
            poles,
            vec![vec![1.0; 4]; 4],
        )
        .expect("surface")
    };
    let inner = |t: f64| t > 0.1 && t < 0.9;
    let faces = [
        make(&|u, v| Point3::new(u, v, if inner(u) && inner(v) { 1.5 } else { 1.0 })),
        make(&|u, v| Point3::new(u, v, 0.0)),
        make(&|u, v| Point3::new(u, 0.0, v)),
        make(&|u, v| Point3::new(u, 1.0, v)),
        make(&|u, v| Point3::new(0.0, u, v)),
        make(&|u, v| Point3::new(1.0, u, v)),
    ];
    let (store, solid, _) = sew_nurbs_solid(&faces, Tolerance::STANDARD).expect("sew");
    let (_, back, import) = round_trip(&store, solid);
    let solid = import.solids[0];
    let exact = occt_io::solid_properties(&back, solid).expect("exact");
    assert!((exact.volume - 1.125).abs() < 1e-9, "{}", exact.volume);
    let mesh = occt_rs::solid_mass_properties(&back, solid, params()).expect("mesh");
    assert!((mesh.volume - 1.125).abs() < 5e-3, "{}", mesh.volume);
}

#[test]
fn surfaces_without_an_exportable_form_are_named() {
    let mut store = BRepStore::new();
    let solid = MakeCylinder::new(Ax3::STANDARD, 1.0, 2.0)
        .build(&mut store)
        .expect("cylinder");
    let mirrored = occt_topo::mirror_solid(
        &mut store,
        solid,
        Point3::new(5.0, 0.0, 0.0),
        occt_math::Dir3::X,
    )
    .expect("mirror");
    let error = write_brep_solids(&store, &[mirrored]).expect_err("no mirrored cylinder yet");
    assert!(matches!(error, KernelError::UnsupportedOperation { .. }));
    assert!(error.to_string().contains("TransformedSurface"), "{error}");
}
