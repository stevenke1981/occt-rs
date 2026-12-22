//! Wave 19 tests: exact unequal-radius intersecting cylinders (orthogonal and oblique)
//! with clamped cubic `B_SPLINE_CURVE_WITH_KNOTS` saddle seams, watertight tessellation,
//! analytic/reference volumes, and STEP AP214 round-trips.
use occt_rs::{
    BooleanOp::{Common, Cut, Fuse},
    boolean_solids_exact, boolean_solids_unified,
    core::{KernelResult, TessellationParams},
    io::{read_step_solids, write_step_solids},
    math::{Ax3, Dir3, Point3, Tolerance},
    mesh::{analyze_mesh_quality, compute_mass_properties, min_distance_between_meshes},
    prim::{MakeCylinder, MakeSphere},
    tessellate_solid,
    topo::{BRepStore, validate_solid, validate_solid_geometry},
};
use std::f64::consts::{FRAC_PI_3, PI};

const TOL: Tolerance = Tolerance::STANDARD;

/// High-accuracy Simpson integral for the intersection volume of two orthogonal
/// cylinders of radii `r_big > r_small`:
/// `V = 4 * integral_{-r_small}^{r_small} sqrt(R^2 - y^2) * sqrt(r^2 - y^2) dy`.
fn orthogonal_common_volume(r_big: f64, r_small: f64) -> f64 {
    let n = 4096usize;
    let dy = 2.0 * r_small / n as f64;
    let mut sum = 0.0;
    for i in 0..=n {
        let y = -r_small + dy * i as f64;
        let f =
            (r_big * r_big - y * y).max(0.0).sqrt() * (r_small * r_small - y * y).max(0.0).sqrt();
        let w = if i == 0 || i == n {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        sum += w * f;
    }
    4.0 * sum * dy / 3.0
}

fn check_roundtrip_and_volume(
    s: &BRepStore,
    ids: &[occt_rs::topo::SolidId],
    expected_euler: &[i64],
    expected_total_vol: f64,
    label: &str,
) -> KernelResult<()> {
    assert_eq!(ids.len(), expected_euler.len(), "{label}: solid count");
    let step = write_step_solids(s, ids, label)?;
    assert!(!step.contains("FACETED_BREP"), "{label}: fell back to mesh");
    assert!(
        step.contains("B_SPLINE_CURVE_WITH_KNOTS"),
        "{label}: missing saddle B-spline"
    );
    let mut dst = BRepStore::new();
    let loaded = read_step_solids(&step, &mut dst)?;
    assert_eq!(loaded.len(), ids.len(), "{label}: STEP solid count");
    let params = TessellationParams {
        min_subdivisions: 32,
        max_subdivisions: 128,
        ..Default::default()
    };
    let mut total_vol = 0.0;
    for (i, (&sid, &euler)) in loaded.iter().zip(expected_euler).enumerate() {
        let rep = validate_solid(&dst, sid)?;
        assert!(rep.is_closed_manifold, "{label}[{i}]: {rep:?}");
        assert_eq!(rep.euler_characteristic, euler, "{label}[{i}]: {rep:?}");
        validate_solid_geometry(&dst, sid, TOL)?;
        let mesh = tessellate_solid(&dst, sid, params)?;
        let qa = analyze_mesh_quality(&mesh, TOL);
        assert!(qa.is_watertight, "{label}[{i}]: {qa:?}");
        total_vol += compute_mass_properties(&mesh)?.volume;
    }
    assert!(
        (total_vol - expected_total_vol).abs() / expected_total_vol < 0.01,
        "{label}: vol={total_vol} expected={expected_total_vol}"
    );
    Ok(())
}

#[test]
fn orthogonal_unequal_radius_cylinders_exact_booleans_and_step() -> KernelResult<()> {
    let (r_big, h_big) = (3.0_f64, 14.0_f64);
    let (r_small, h_small) = (1.5_f64, 14.0_f64);
    let v_big = PI * r_big * r_big * h_big;
    let v_small = PI * r_small * r_small * h_small;
    let v_common = orthogonal_common_volume(r_big, r_small);

    let mut s = BRepStore::new();
    let big = MakeCylinder::new(Ax3::STANDARD, r_big, h_big).build(&mut s)?;
    let big = occt_rs::transform_solid(
        &mut s,
        big,
        &occt_rs::math::Trsf::translation(occt_rs::math::Vec3::new(0., 0., -7.)),
    )?;
    let x_frame = Ax3::try_from_origin_z_x(Point3::new(-7., 0., 0.), Dir3::X, Dir3::Y)
        .expect("orthogonal X frame");
    let small = MakeCylinder::new(x_frame, r_small, h_small).build(&mut s)?;

    let common = boolean_solids_exact(&mut s, big, small, Common, TOL)?;
    let cut_big = boolean_solids_exact(&mut s, big, small, Cut, TOL)?;
    let cut_small = boolean_solids_exact(&mut s, small, big, Cut, TOL)?;
    let fuse = boolean_solids_exact(&mut s, big, small, Fuse, TOL)?;

    check_roundtrip_and_volume(&s, &common, &[2], v_common, "tee_common")?;
    check_roundtrip_and_volume(&s, &cut_big, &[0], v_big - v_common, "tee_cut_big")?;
    check_roundtrip_and_volume(&s, &cut_small, &[2, 2], v_small - v_common, "tee_cut_small")?;
    check_roundtrip_and_volume(&s, &fuse, &[2], v_big + v_small - v_common, "tee_fuse")?;

    // Verify saddle B-spline points lie accurately on both cylinders.
    for eid in s.solid_edges(common[0])? {
        let e = s.edge(eid)?;
        if let Some(c) = e.curve.as_ref() {
            if c.descriptor().is_none() {
                for k in 0..=40 {
                    let p = c.point(e.range.lerp(k as f64 / 40.0));
                    assert!((p.x.hypot(p.y) - r_big).abs() < 1e-7, "big cyl err: {p:?}");
                    assert!(
                        (p.y.hypot(p.z) - r_small).abs() < 1e-7,
                        "small cyl err: {p:?}"
                    );
                }
            }
        }
    }
    Ok(())
}

#[test]
fn oblique_unequal_radius_cylinders_match_unified_reference() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let big_raw = MakeCylinder::new(Ax3::STANDARD, 3.0, 20.0).build(&mut s)?;
    let big = occt_rs::transform_solid(
        &mut s,
        big_raw,
        &occt_rs::math::Trsf::translation(occt_rs::math::Vec3::new(0., 0., -10.)),
    )?;
    let axis = Dir3::try_new(FRAC_PI_3.sin(), 0.0, FRAC_PI_3.cos()).expect("oblique axis");
    let frame = Ax3::try_from_origin_z_x(Point3::ORIGIN - axis * 10.0, axis, Dir3::Y)
        .expect("oblique frame");
    let small = MakeCylinder::new(frame, 1.5, 20.0).build(&mut s)?;

    let common = boolean_solids_exact(&mut s, big, small, Common, TOL)?;
    let cut_big = boolean_solids_exact(&mut s, big, small, Cut, TOL)?;
    let fuse = boolean_solids_exact(&mut s, big, small, Fuse, TOL)?;

    let ref_params = TessellationParams {
        min_subdivisions: 48,
        max_subdivisions: 96,
        ..Default::default()
    };
    let ref_common = boolean_solids_unified(&mut s, big, small, Common, ref_params, TOL)?;
    let ref_vol = compute_mass_properties(&tessellate_solid(&s, ref_common, ref_params)?)?.volume;
    let v_big = PI * 9.0 * 20.0;
    let v_small = PI * 2.25 * 20.0;

    check_roundtrip_and_volume(&s, &common, &[2], ref_vol, "oblique_tee_common")?;
    check_roundtrip_and_volume(&s, &cut_big, &[0], v_big - ref_vol, "oblique_tee_cut")?;
    check_roundtrip_and_volume(
        &s,
        &fuse,
        &[2],
        v_big + v_small - ref_vol,
        "oblique_tee_fuse",
    )?;
    Ok(())
}

#[test]
fn a_short_cylinder_inside_the_big_one_is_the_common_part() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let big = MakeCylinder::new(Ax3::STANDARD, 3.0, 10.0).build(&mut s)?;
    let x_frame = Ax3::try_from_origin_z_x(Point3::new(-2.0, 0., 5.0), Dir3::X, Dir3::Y)
        .expect("short X frame");
    let small = MakeCylinder::new(x_frame, 1.5, 4.0).build(&mut s)?;
    // Both ends lie inside the big wall: not a tee, so the general engine
    // returns the small cylinder itself.
    let ids = boolean_solids_exact(&mut s, big, small, Common, TOL)?;
    assert_eq!(ids.len(), 1);
    let [volume, area] = occt_rs::bo::exact_solid_measure(&s, ids[0])?;
    assert!((volume - 9.0 * PI).abs() < 1e-7);
    assert!((area - 16.5 * PI).abs() < 1e-7);
    Ok(())
}

#[test]
fn bounded_min_distance_between_separated_spheres() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let sa = MakeSphere::new(Point3::new(0., 0., 0.), 2.0).build(&mut s)?;
    let sb = MakeSphere::new(Point3::new(7., 0., 0.), 1.5).build(&mut s)?;
    let params = TessellationParams {
        min_subdivisions: 24,
        max_subdivisions: 32,
        ..Default::default()
    };
    let ma = tessellate_solid(&s, sa, params)?;
    let mb = tessellate_solid(&s, sb, params)?;
    let (pa, pb, dist) = min_distance_between_meshes(&ma, &mb).expect("min dist");
    assert!((dist - 3.5).abs() < 0.05, "dist={dist} pa={pa:?} pb={pb:?}");
    Ok(())
}
