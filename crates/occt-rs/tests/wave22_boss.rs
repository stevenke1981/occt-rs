//! Wave 22 tests: exact box + protruding cylindrical boss unions (top, bottom,
//! both faces, and reversed operand order), preserving analytic planes/cylinders.
use occt_rs::{
    BooleanOp::{Common, Cut, Fuse},
    boolean_solids_exact,
    core::{KernelResult, TessellationParams},
    io::{read_step_solids, write_step_solids},
    math::{Ax3, Point3, Tolerance},
    mesh::{analyze_mesh_quality, compute_mass_properties},
    prim::{MakeBox, MakeCylinder},
    tessellate_solid,
    topo::{BRepStore, SolidId, validate_solid, validate_solid_geometry},
};
use std::f64::consts::PI;

const TOL: Tolerance = Tolerance::STANDARD;

fn cylinder(
    store: &mut BRepStore,
    cx: f64,
    cy: f64,
    z0: f64,
    r: f64,
    h: f64,
) -> KernelResult<SolidId> {
    MakeCylinder::new(
        Ax3 {
            origin: Point3::new(cx, cy, z0),
            ..Ax3::STANDARD
        },
        r,
        h,
    )
    .build(store)
}

#[test]
fn box_with_protruding_boss_unions_round_trip() -> KernelResult<()> {
    for (z0, h, exp_extra) in [
        (4.0, 6.0, 4.0),   // top boss only
        (-3.0, 5.0, 3.0),  // bottom boss only
        (-2.0, 11.0, 5.0), // bosses on both faces
    ] {
        let mut s = BRepStore::new();
        let bx = MakeBox::new(Point3::ORIGIN, 10.0, 8.0, 6.0).build(&mut s)?;
        let boss = cylinder(&mut s, 4.0, 3.5, z0, 2.0, h)?;
        for (a, b) in [(bx, boss), (boss, bx)] {
            let out = boolean_solids_exact(&mut s, a, b, Fuse, TOL)?;
            assert_eq!(out.len(), 1);
            let solid = out[0];
            assert!(validate_solid(&s, solid)?.is_closed_manifold);
            validate_solid_geometry(&s, solid, TOL)?;
            let params = TessellationParams::default();
            let mesh = tessellate_solid(&s, solid, params)?;
            let qa = analyze_mesh_quality(&mesh, TOL);
            assert!(qa.is_watertight, "mesh must stay watertight");
            let exp_vol = 10.0 * 8.0 * 6.0 + PI * 4.0 * exp_extra;
            let props = compute_mass_properties(&mesh)?;
            assert!(
                (props.volume - exp_vol).abs() / exp_vol < 0.01,
                "vol={} exp={}",
                props.volume,
                exp_vol
            );
            let step = write_step_solids(&s, &[solid], "boss_box")?;
            assert!(!step.contains("FACETED_BREP"));
            let expected_cylinders = usize::from(z0 + h > 6.0) + usize::from(z0 < 0.0);
            assert_eq!(
                step.matches("= CYLINDRICAL_SURFACE(").count(),
                expected_cylinders
            );
            let mut dst = BRepStore::new();
            let loaded = read_step_solids(&step, &mut dst)?[0];
            assert!(validate_solid(&dst, loaded)?.is_closed_manifold);
            let mesh2 = tessellate_solid(&dst, loaded, params)?;
            let props2 = compute_mass_properties(&mesh2)?;
            assert!((props2.volume - exp_vol).abs() / exp_vol < 0.01);
        }
    }
    Ok(())
}

#[test]
fn box_protruding_cylinder_cut_and_common_stay_exact() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let bx = MakeBox::new(Point3::ORIGIN, 10.0, 8.0, 6.0).build(&mut s)?;
    let cyl = cylinder(&mut s, 4.0, 3.5, -2.0, 2.0, 11.0)?;
    let cut = boolean_solids_exact(&mut s, bx, cyl, Cut, TOL)?;
    assert_eq!(cut.len(), 1);
    let cut_mesh = tessellate_solid(&s, cut[0], TessellationParams::default())?;
    let cut_props = compute_mass_properties(&cut_mesh)?;
    let exp_cut = 10.0 * 8.0 * 6.0 - PI * 4.0 * 6.0;
    assert!((cut_props.volume - exp_cut).abs() / exp_cut < 0.01);
    let common = boolean_solids_exact(&mut s, bx, cyl, Common, TOL)?;
    assert_eq!(common.len(), 1);
    let common_mesh = tessellate_solid(&s, common[0], TessellationParams::default())?;
    let common_props = compute_mass_properties(&common_mesh)?;
    let exp_common = PI * 4.0 * 6.0;
    assert!((common_props.volume - exp_common).abs() / exp_common < 0.01);
    Ok(())
}

#[test]
fn contained_cylinder_still_reuses_box() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let bx = MakeBox::new(Point3::ORIGIN, 10.0, 8.0, 6.0).build(&mut s)?;
    let cyl = cylinder(&mut s, 4.0, 3.5, 1.0, 1.5, 3.0)?;
    let out = boolean_solids_exact(&mut s, bx, cyl, Fuse, TOL)?;
    assert_eq!(out, vec![bx]);
    Ok(())
}
