//! Wave 17 tests: exact non-convex planar BSP booleans, concave L-bracket inputs,
//! chained oblique operations, and cavity slicing (no tessellation).
use occt_rs::{
    BooleanOp::{Common, Cut, Fuse},
    boolean_solids_exact,
    core::KernelResult,
    io::{read_step_solids, write_step_solids},
    math::{Ax1, Point3, Tolerance, Trsf, Vec3},
    mesh::{analyze_mesh_quality, compute_mass_properties},
    prim::{MakeBox, MakePrism},
    tessellate_solid,
    topo::{BRepStore, validate_solid, validate_solid_geometry},
    transform_solid,
};
use std::f64::consts::FRAC_PI_4;

const TOL: Tolerance = Tolerance::STANDARD;

fn check_step_volume(
    s: &BRepStore,
    ids: &[occt_rs::topo::SolidId],
    expected: f64,
) -> KernelResult<()> {
    let text = write_step_solids(s, ids, "wave17")?;
    assert!(!text.contains("FACETED_BREP"));
    let mut dst = BRepStore::new();
    let loaded = read_step_solids(&text, &mut dst)?;
    assert_eq!(loaded.len(), ids.len());
    let mut vol = 0.0;
    for id in loaded {
        assert!(validate_solid(&dst, id)?.is_closed_manifold);
        validate_solid_geometry(&dst, id, TOL)?;
        let mesh = tessellate_solid(&dst, id, Default::default())?;
        assert!(analyze_mesh_quality(&mesh, TOL).is_watertight);
        vol += compute_mass_properties(&mesh)?.volume;
    }
    assert!(
        (vol - expected).abs() < 1e-4,
        "vol={vol} expected={expected}"
    );
    Ok(())
}

#[test]
fn chained_oblique_fuse_then_cut_preserves_exact_planes() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let a = MakeBox::new(Point3::ORIGIN, 4., 4., 4.).build(&mut s)?;
    let b_raw = MakeBox::new(Point3::new(-2., -2., 0.), 4., 4., 4.).build(&mut s)?;
    let b = transform_solid(
        &mut s,
        b_raw,
        &Trsf::translation(Vec3::new(2., 2., 0.)).compose(&Trsf::rotation(Ax1::OZ, FRAC_PI_4)),
    )?;
    // Step 1: Fuse two overlapping rotated boxes (creates a non-convex star solid).
    let star = boolean_solids_exact(&mut s, a, b, Fuse, TOL)?;
    assert_eq!(star.len(), 1);
    let star_vol =
        compute_mass_properties(&tessellate_solid(&s, star[0], Default::default())?)?.volume;
    // Step 2: Slice the non-convex star in half horizontally at z = 2 (exact BSP cut).
    let top_cutter = MakeBox::new(Point3::new(-5., -5., 2.), 10., 10., 10.).build(&mut s)?;
    let half = boolean_solids_exact(&mut s, star[0], top_cutter, Cut, TOL)?;
    assert_eq!(half.len(), 1);
    check_step_volume(&s, &half, star_vol * 0.5)?;
    // Step 3: Chain another oblique cut via a rotated half-space box through (2, 2, 0).
    let ob_raw = MakeBox::new(Point3::new(0., -10., -10.), 20., 20., 20.).build(&mut s)?;
    let oblique = transform_solid(
        &mut s,
        ob_raw,
        &Trsf::translation(Vec3::new(2., 2., 0.)).compose(&Trsf::rotation(Ax1::OZ, 0.5)),
    )?;
    let quarter = boolean_solids_exact(&mut s, half[0], oblique, Cut, TOL)?;
    assert_eq!(quarter.len(), 1);
    check_step_volume(&s, &quarter, star_vol * 0.25)?;
    Ok(())
}

#[test]
fn non_convex_l_prism_booleans_and_self_identities() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let profile = [
        Point3::new(0., 0., 0.),
        Point3::new(6., 0., 0.),
        Point3::new(6., 2., 0.),
        Point3::new(2., 2., 0.),
        Point3::new(2., 6., 0.),
        Point3::new(0., 6., 0.),
    ];
    let l_solid = MakePrism::extrude_polygon(&profile, Vec3::new(0., 0., 4.)).build(&mut s)?;
    let l_vol = (6. * 2. + 4. * 2.) * 4.; // 80 mm^3

    // Self identities on non-convex solid via exact path.
    let copy_l = transform_solid(&mut s, l_solid, &Trsf::IDENTITY)?;
    assert!(boolean_solids_exact(&mut s, l_solid, copy_l, Cut, TOL)?.is_empty());
    let l_common = boolean_solids_exact(&mut s, l_solid, copy_l, Common, TOL)?;
    check_step_volume(&s, &l_common, l_vol)?;
    let l_fuse = boolean_solids_exact(&mut s, l_solid, copy_l, Fuse, TOL)?;
    check_step_volume(&s, &l_fuse, l_vol)?;

    // Overlap with an axis-aligned block in the L-corner pocket: x in [2, 5], y in [2, 5], z in [0, 4].
    // Only touches the L interior faces (zero volume overlap!).
    let pocket = MakeBox::new(Point3::new(2., 2., 0.), 3., 3., 4.).build(&mut s)?;
    assert!(boolean_solids_exact(&mut s, l_solid, pocket, Common, TOL)?.is_empty());
    let pocket_fuse = boolean_solids_exact(&mut s, l_solid, pocket, Fuse, TOL)?;
    check_step_volume(&s, &pocket_fuse, l_vol + 36.)?;

    // Flat box slicing across the L-shape: keep middle slice and split remainder.
    let slice = MakeBox::new(Point3::new(-1., -1., 1.), 8., 8., 2.).build(&mut s)?;
    let mid = boolean_solids_exact(&mut s, l_solid, slice, Common, TOL)?;
    assert_eq!(mid.len(), 1);
    check_step_volume(&s, &mid, l_vol * 0.5)?;
    let split = boolean_solids_exact(&mut s, l_solid, slice, Cut, TOL)?;
    assert_eq!(split.len(), 2);
    check_step_volume(&s, &split, l_vol * 0.5)?;
    Ok(())
}

#[test]
fn cavity_bearing_box_sliced_by_oblique_plane() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let outer = MakeBox::new(Point3::ORIGIN, 10., 10., 10.).build(&mut s)?;
    let void = MakeBox::new(Point3::new(3., 3., 3.), 4., 4., 4.).build(&mut s)?;
    let hollow = boolean_solids_exact(&mut s, outer, void, Cut, TOL)?;
    assert_eq!(hollow.len(), 1);
    // Cut at x = 5 slices right through the center of the cavity (volume = (1000 - 64) / 2 = 468).
    let half_raw = MakeBox::new(Point3::new(0., -10., -10.), 20., 30., 30.).build(&mut s)?;
    let half_cutter = transform_solid(&mut s, half_raw, &Trsf::translation(Vec3::new(5., 0., 0.)))?;
    let half = boolean_solids_exact(&mut s, hollow[0], half_cutter, Cut, TOL)?;
    assert_eq!(half.len(), 1);
    check_step_volume(&s, &half, 468.)?;

    // Truly oblique 35-degree plane through center (5, 5, 5) also halves a point-symmetric hollow box.
    let tilted_raw = MakeBox::new(Point3::new(0., -15., -15.), 30., 30., 30.).build(&mut s)?;
    let tilted_cutter = transform_solid(
        &mut s,
        tilted_raw,
        &Trsf::translation(Vec3::new(5., 5., 5.)).compose(&Trsf::rotation(Ax1::OY, 0.6)),
    )?;
    let tilted_half = boolean_solids_exact(&mut s, hollow[0], tilted_cutter, Cut, TOL)?;
    assert_eq!(tilted_half.len(), 1);
    check_step_volume(&s, &tilted_half, 468.)?;
    Ok(())
}
