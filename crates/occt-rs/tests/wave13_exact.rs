//! Wave 13 exact Boolean tests: partial-depth eccentric cylinders (blind holes
//! and protruding bosses), convex polyhedral `Common`, and single-plane oblique `Cut`.
use occt_rs::{
    BooleanOp::{Common, Cut, Fuse},
    boolean_solids_exact,
    core::{KernelResult, SurfaceDescriptor},
    io::{read_step_solids, write_step_solids},
    math::{Ax1, Ax3, Dir3, Point3, Tolerance, Trsf, Vec3},
    mesh::{analyze_mesh_quality, compute_mass_properties},
    prim::{MakeBox, MakeCylinder, MakeWedge},
    tessellate_solid,
    topo::{BRepStore, validate_solid, validate_solid_geometry},
    transform_solid,
};
use std::f64::consts::{FRAC_PI_4, PI};

const TOL: Tolerance = Tolerance::STANDARD;

#[test]
fn eccentric_blind_holes_and_protruding_bosses_round_trip() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let base = MakeCylinder::new(Ax3::STANDARD, 5., 10.).build(&mut s)?;
    let offset = Point3::new(2., 0., 0.);

    // Bottom blind hole: z in [-1, 4] removes depth 4.
    let tool_bot = MakeCylinder::new(
        Ax3 {
            origin: Point3::new(offset.x, offset.y, -1.),
            ..Ax3::STANDARD
        },
        1.5,
        5.,
    )
    .build(&mut s)?;
    let bot_res = boolean_solids_exact(&mut s, base, tool_bot, Cut, TOL)?;
    assert_eq!(bot_res.len(), 1);
    let bot_step = write_step_solids(&s, &bot_res, "ecc_blind_bot")?;
    assert!(!bot_step.contains("FACETED_BREP"));
    assert_eq!(bot_step.matches("= CYLINDRICAL_SURFACE(").count(), 2);
    let mut dst = BRepStore::new();
    let loaded_bot = read_step_solids(&bot_step, &mut dst)?[0];
    assert!(validate_solid(&dst, loaded_bot)?.is_closed_manifold);
    let qa_bot = analyze_mesh_quality(
        &tessellate_solid(&dst, loaded_bot, Default::default())?,
        TOL,
    );
    let exp_bot = PI * (25. * 10. - 2.25 * 4.);
    assert!(qa_bot.is_watertight);
    assert!((qa_bot.signed_volume - exp_bot).abs() / exp_bot < 0.01);

    // Top blind hole in a tilted parallel frame.
    let top_tool = MakeCylinder::new(
        Ax3 {
            origin: Point3::new(2., 0., 6.),
            ..Ax3::STANDARD
        },
        1.5,
        6.,
    )
    .build(&mut s)?;
    let frame = Ax3::from_origin_and_z(
        Point3::new(3., -2., 1.),
        Dir3::try_new(1., 1., 1.).expect("dir"),
    );
    let tr = Trsf::from_ax3_to_world(frame);
    let t_base = transform_solid(&mut s, base, &tr)?;
    let t_tool = transform_solid(&mut s, top_tool, &tr)?;
    let tilted_blind = boolean_solids_exact(&mut s, t_base, t_tool, Cut, TOL)?;
    assert_eq!(tilted_blind.len(), 1);
    assert!(validate_solid(&s, tilted_blind[0])?.is_closed_manifold);
    let qa_tilted = analyze_mesh_quality(
        &tessellate_solid(&s, tilted_blind[0], Default::default())?,
        TOL,
    );
    assert!(qa_tilted.is_watertight);
    assert!((qa_tilted.signed_volume - exp_bot).abs() / exp_bot < 0.01);

    // Protruding eccentric bosses (top, flush bottom, bottom, and reversed order).
    for (z0, h, exp_extra) in [(6., 8., 4.), (0., 14., 4.), (-4., 8., 4.)] {
        let boss = MakeCylinder::new(
            Ax3 {
                origin: Point3::new(2., 0., z0),
                ..Ax3::STANDARD
            },
            1.5,
            h,
        )
        .build(&mut s)?;
        for (x, y) in [(base, boss), (boss, base)] {
            let fused = boolean_solids_exact(&mut s, x, y, Fuse, TOL)?;
            assert_eq!(fused.len(), 1);
            let txt = write_step_solids(&s, &fused, "ecc_boss")?;
            assert_eq!(txt.matches("= CYLINDRICAL_SURFACE(").count(), 2);
            let mut imp = BRepStore::new();
            let id = read_step_solids(&txt, &mut imp)?[0];
            assert!(validate_solid(&imp, id)?.is_closed_manifold);
            let qa = analyze_mesh_quality(&tessellate_solid(&imp, id, Default::default())?, TOL);
            let exp_vol = PI * (25. * 10. + 2.25 * exp_extra);
            assert!(qa.is_watertight);
            assert!(
                (qa.signed_volume - exp_vol).abs() / exp_vol < 0.01,
                "z0={z0} vol={} exp={exp_vol}",
                qa.signed_volume
            );
        }
    }
    Ok(())
}

#[test]
fn oblique_single_plane_cut_and_convex_common_preserve_analytic_planes() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let stock = MakeBox::new(Point3::ORIGIN, 10., 10., 10.).build(&mut s)?;
    // Large box rotated 45 deg around Y passing through (5, 0, 5) slices stock with ONE oblique plane:
    // keeping x + z <= 10 (exact triangular prism of volume 0.5 * 10 * 10 * 10 = 500).
    let raw_cutter = MakeBox::new(Point3::new(0., -20., -20.), 40., 60., 40.).build(&mut s)?;
    let tr = Trsf::translation(Vec3::new(5., 0., 5.)).compose(&Trsf::rotation(Ax1::OY, -FRAC_PI_4));
    let cutter = transform_solid(&mut s, raw_cutter, &tr)?;
    let cut = boolean_solids_exact(&mut s, stock, cutter, Cut, TOL)?;
    assert_eq!(cut.len(), 1);
    validate_solid_geometry(&s, cut[0], TOL)?;
    let step = write_step_solids(&s, &cut, "miter")?;
    assert!(!step.contains("FACETED_BREP"));
    let mut dst = BRepStore::new();
    let loaded = read_step_solids(&step, &mut dst)?[0];
    let report = validate_solid(&dst, loaded)?;
    assert!(report.is_closed_manifold);
    assert_eq!(report.face_count, 5);
    let props = compute_mass_properties(&tessellate_solid(&dst, loaded, Default::default())?)?;
    assert!((props.volume - 500.).abs() < 1e-6, "vol={}", props.volume);
    assert!(props.centroid.distance(Point3::new(10. / 3., 5., 10. / 3.)) < 1e-6);
    // Confirm the oblique plane face is analytic with normal (+1/sqrt2, 0, +1/sqrt2).
    assert!(dst.solid_faces(loaded)?.iter().any(|of| {
        let Ok(f) = dst.face(of.id) else {
            return false;
        };
        matches!(
            f.surface.descriptor(),
            Some(SurfaceDescriptor::Plane { frame })
                if frame.z_dir.as_vec().x > 0.7 && frame.z_dir.as_vec().z > 0.7
        )
    }));

    // Common of stock and cutter equals the upper triangular prism (volume = 500).
    let common = boolean_solids_exact(&mut s, stock, cutter, Common, TOL)?;
    assert_eq!(common.len(), 1);
    let c_props = compute_mass_properties(&tessellate_solid(&s, common[0], Default::default())?)?;
    assert!((c_props.volume - 500.).abs() < 1e-6);
    assert!(
        c_props
            .centroid
            .distance(Point3::new(20. / 3., 5., 20. / 3.))
            < 1e-6
    );

    // Common of a box and an intersecting wedge produces exact closed convex polyhedron.
    let wedge = MakeWedge::new(Point3::new(2., 2., 0.), 6., 6., 10., 2.).build(&mut s)?;
    let wc = boolean_solids_exact(&mut s, stock, wedge, Common, TOL)?;
    assert_eq!(wc.len(), 1);
    assert!(validate_solid(&s, wc[0])?.is_closed_manifold);
    let w_vol = compute_mass_properties(&tessellate_solid(&s, wedge, Default::default())?)?.volume;
    let wc_vol = compute_mass_properties(&tessellate_solid(&s, wc[0], Default::default())?)?.volume;
    assert!((wc_vol - w_vol).abs() < 1e-6);

    // Disjoint tilted boxes return empty Common and both on Fuse.
    let far = transform_solid(
        &mut s,
        stock,
        &Trsf::translation(Vec3::new(50., 0., 0.)).compose(&Trsf::rotation(Ax1::OZ, 0.4)),
    )?;
    assert!(boolean_solids_exact(&mut s, stock, far, Common, TOL)?.is_empty());
    assert_eq!(
        boolean_solids_exact(&mut s, stock, far, Fuse, TOL)?.len(),
        2
    );

    // The overlapping boxes have coplanar top and bottom faces.
    let overlap = transform_solid(&mut s, stock, &Trsf::rotation(Ax1::OZ, 0.3))?;
    let intersection = boolean_solids_exact(&mut s, stock, overlap, Common, TOL)?;
    let common_volume =
        compute_mass_properties(&tessellate_solid(&s, intersection[0], Default::default())?)?
            .volume;
    for (left, right) in [(stock, overlap), (overlap, stock)] {
        let union = boolean_solids_exact(&mut s, left, right, Fuse, TOL)?;
        assert_eq!(union.len(), 1);
        let step = write_step_solids(&s, &union, "oblique fuse")?;
        let mut dst = BRepStore::new();
        let id = read_step_solids(&step, &mut dst)?[0];
        assert!(validate_solid(&dst, id)?.is_closed_manifold);
        let mesh = tessellate_solid(&dst, id, Default::default())?;
        assert!(analyze_mesh_quality(&mesh, TOL).is_watertight);
        assert!((mesh.signed_volume() + common_volume - 2000.).abs() < 1e-6);
    }
    Ok(())
}

#[test]
fn external_wall_tangency_is_regularized_empty() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let block = MakeBox::new(Point3::ORIGIN, 10., 10., 10.).build(&mut s)?;
    let ext = MakeCylinder::new(
        Ax3 {
            origin: Point3::new(12., 5., 0.),
            ..Ax3::STANDARD
        },
        2.,
        10.,
    )
    .build(&mut s)?;
    assert!(boolean_solids_exact(&mut s, block, ext, Common, TOL)?.is_empty());
    assert_eq!(
        boolean_solids_exact(&mut s, block, ext, Cut, TOL)?,
        vec![block]
    );
    Ok(())
}
