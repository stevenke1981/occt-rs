//! Wave 28 tests: exact unequal-radius skew-axis cylinders (`R > r + |offset|`)
//! whose axes do not intersect. The saddle intersection is still two disjoint
//! closed loops, represented as clamped cubic `B_SPLINE_CURVE_WITH_KNOTS`
//! half-curves; STEP round-trip, watertightness and volumes are checked.
use occt_rs::{
    BooleanOp::{Common, Cut, Fuse},
    boolean_solids_exact,
    core::{KernelError, KernelResult, TessellationParams},
    io::{read_step_solids, write_step_solids},
    math::{Ax3, Dir3, Point3, Tolerance, Vec3},
    mesh::{analyze_mesh_quality, compute_mass_properties},
    prim::MakeCylinder,
    tessellate_solid,
    topo::{BRepStore, SolidId, validate_solid, validate_solid_geometry},
};

const TOL: Tolerance = Tolerance::STANDARD;

/// Simpson integral for the common volume of orthogonal cylinders of radii
/// `r_big > r_small` whose axes are skew with offset `off` along the common
/// normal: `V = 4 * integral sqrt(R^2-y^2) * sqrt(r^2-(y-off)^2) dy` over the
/// overlap of the two y ranges.
fn skew_common_volume(r_big: f64, r_small: f64, off: f64) -> f64 {
    let lo = (off - r_small).max(-r_big);
    let hi = (off + r_small).min(r_big);
    let n = 8192usize;
    let dy = (hi - lo) / n as f64;
    let mut sum = 0.0;
    for i in 0..=n {
        let y = lo + dy * i as f64;
        let f = (r_big * r_big - y * y).max(0.0).sqrt()
            * (r_small * r_small - (y - off) * (y - off)).max(0.0).sqrt();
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
    ids: &[SolidId],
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

fn skew_pair(s: &mut BRepStore, off: f64) -> KernelResult<(SolidId, SolidId)> {
    let big_raw = MakeCylinder::new(Ax3::STANDARD, 3.0, 14.0).build(s)?;
    let big = occt_rs::transform_solid(
        s,
        big_raw,
        &occt_rs::math::Trsf::translation(Vec3::new(0.0, 0.0, -7.0)),
    )?;
    let frame = Ax3::try_from_origin_z_x(Point3::new(-7.0, off, 0.0), Dir3::X, Dir3::Y)
        .ok_or_else(|| KernelError::InvalidParameter {
            context: "skew_pair",
            detail: "invalid skew X frame".into(),
        })?;
    let small = MakeCylinder::new(frame, 1.5, 14.0).build(s)?;
    Ok((big, small))
}

#[test]
fn skew_unequal_radius_cylinders_exact_booleans_and_step() -> KernelResult<()> {
    let (r_big, h_big) = (3.0_f64, 14.0_f64);
    let (r_small, h_small) = (1.5_f64, 14.0_f64);
    let off = 1.0_f64;
    let v_big = std::f64::consts::PI * r_big * r_big * h_big;
    let v_small = std::f64::consts::PI * r_small * r_small * h_small;
    let v_common = skew_common_volume(r_big, r_small, off);

    let mut s = BRepStore::new();
    let (big, small) = skew_pair(&mut s, off)?;

    let common = boolean_solids_exact(&mut s, big, small, Common, TOL)?;
    let cut_big = boolean_solids_exact(&mut s, big, small, Cut, TOL)?;
    let cut_small = boolean_solids_exact(&mut s, small, big, Cut, TOL)?;
    let fuse = boolean_solids_exact(&mut s, big, small, Fuse, TOL)?;

    check_roundtrip_and_volume(&s, &common, &[2], v_common, "skew_tee_common")?;
    check_roundtrip_and_volume(&s, &cut_big, &[0], v_big - v_common, "skew_tee_cut_big")?;
    check_roundtrip_and_volume(
        &s,
        &cut_small,
        &[2, 2],
        v_small - v_common,
        "skew_tee_cut_small",
    )?;
    check_roundtrip_and_volume(&s, &fuse, &[2], v_big + v_small - v_common, "skew_tee_fuse")?;

    // Saddle B-spline points lie on both cylinders (big axis = Z through the
    // origin, small axis = X through (0, off, 0)).
    for eid in s.solid_edges(common[0])? {
        let e = s.edge(eid)?;
        if let Some(c) = e.curve.as_ref() {
            if c.descriptor().is_none() {
                let bad = (0..=40).any(|k| {
                    let p = c.point(e.range.lerp(k as f64 / 40.0));
                    (p.x.hypot(p.y) - r_big).abs() >= 1e-6
                        || ((p.y - off).hypot(p.z) - r_small).abs() >= 1e-6
                });
                assert!(!bad, "saddle point off a cylinder");
            }
        }
    }
    Ok(())
}

#[test]
fn skew_offset_sign_is_symmetric() -> KernelResult<()> {
    let v_pos = skew_common_volume(3.0, 1.5, 1.0);
    let v_neg = skew_common_volume(3.0, 1.5, -1.0);
    assert!((v_pos - v_neg).abs() / v_pos < 1e-12);
    let mut s = BRepStore::new();
    let (big, small) = skew_pair(&mut s, -1.0)?;
    let common = boolean_solids_exact(&mut s, big, small, Common, TOL)?;
    check_roundtrip_and_volume(&s, &common, &[2], v_neg, "skew_tee_common_neg")?;
    Ok(())
}

#[test]
fn skew_beyond_two_loop_range_is_correct_or_refused() -> KernelResult<()> {
    // |offset| + r > R: one-loop partial penetration. The exact tee path must
    // decline; the general engine may either solve it (then the exact volume
    // must match the analytic integral) or refuse cleanly.
    let mut s = BRepStore::new();
    let (big, small) = skew_pair(&mut s, 1.6)?;
    match boolean_solids_exact(&mut s, big, small, Common, TOL) {
        Ok(ids) => {
            let mut exact_vol = 0.0;
            for &id in &ids {
                exact_vol += occt_rs::bo::exact_solid_measure(&s, id)?[0];
            }
            let analytic = skew_common_volume(3.0, 1.5, 1.6);
            assert!(
                (exact_vol - analytic).abs() / analytic < 1e-3,
                "partial penetration vol={exact_vol} analytic={analytic}"
            );
        }
        Err(KernelError::UnsupportedOperation { .. }) => {}
        Err(e) => return Err(e),
    }
    Ok(())
}
