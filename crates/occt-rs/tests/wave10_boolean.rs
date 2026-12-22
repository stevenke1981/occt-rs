use occt_rs::{
    BooleanOp::{Common, Cut, Fuse},
    boolean_solids_exact,
    core::{KernelResult, SurfaceDescriptor},
    io::{parse_step, read_step_solids, write_step_solids},
    math::{Ax1, Ax3, Point3, Tolerance, Trsf},
    mesh::{analyze_mesh_quality, compute_mass_properties},
    prim::{MakeBox, MakeCylinder, MakeSphere},
    tessellate_solid,
    topo::{BRepStore, SolidId, validate_solid, validate_solid_geometry},
    transform_solid,
};

const TOL: Tolerance = Tolerance::STANDARD;
fn stock(s: &mut BRepStore) -> KernelResult<SolidId> {
    MakeBox::new(Point3::ORIGIN, 10., 10., 10.).build(s)
}

fn check(s: &BRepStore, ids: &[SolidId]) -> KernelResult<f64> {
    let mut volume = 0.;
    for &id in ids {
        assert!(validate_solid(s, id)?.is_closed_manifold);
        validate_solid_geometry(s, id, TOL)?;
        let m = tessellate_solid(s, id, Default::default())?;
        assert!(analyze_mesh_quality(&m, TOL).is_watertight);
        assert!(m.signed_volume() > 0.);
        volume += m.signed_volume();
    }
    Ok(volume)
}

#[test]
fn box_overlap_matches_ocp_properties_after_step_roundtrip() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let a = stock(&mut s)?;
    let b = MakeBox::new(Point3::new(5., 2., 3.), 10., 6., 12.).build(&mut s)?;
    for (op, volume, area, cx, cz) in [
        (Cut, 790., 670., 4.335443037974684, 4.60126582278481),
        (Fuse, 1510., 890., 7.0364238410596025, 6.698675496688741),
        (Common, 210., 214., 7.5, 6.5),
    ] {
        let ids = boolean_solids_exact(&mut s, a, b, op, TOL)?;
        assert_eq!(ids.len(), 1);
        assert!((check(&s, &ids)? - volume).abs() < 1e-7);
        let text = write_step_solids(&s, &ids, "result")?;
        assert!(!text.contains("FACETED_BREP"));
        let mut dst = BRepStore::new();
        let copy = read_step_solids(&text, &mut dst)?;
        let p = compute_mass_properties(&tessellate_solid(&dst, copy[0], Default::default())?)?;
        assert!((p.surface_area - area).abs() < 1e-7);
        assert!(p.centroid.distance(Point3::new(cx, 5., cz)) < 1e-7);
    }
    Ok(())
}

#[test]
fn regularized_contact_cavities_splits_and_chained_cuts() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let a = stock(&mut s)?;
    let flush = MakeBox::new(Point3::new(10., 0., 0.), 10., 10., 10.).build(&mut s)?;
    let cavity = MakeBox::new(Point3::new(1., 1., 1.), 8., 8., 8.).build(&mut s)?;
    let knife = MakeBox::new(Point3::new(4., -1., -1.), 2., 12., 12.).build(&mut s)?;
    assert!(boolean_solids_exact(&mut s, a, flush, Common, TOL)?.is_empty());
    assert!(boolean_solids_exact(&mut s, a, a, Cut, TOL)?.is_empty());
    let fused = boolean_solids_exact(&mut s, a, flush, Fuse, TOL)?;
    assert_eq!(validate_solid(&s, fused[0])?.face_count, 6);
    let hollow = boolean_solids_exact(&mut s, a, cavity, Cut, TOL)?;
    assert_eq!(s.solid(hollow[0])?.inner_shells.len(), 1);
    assert!((check(&s, &hollow)? - 488.).abs() < 1e-8);
    let halves = boolean_solids_exact(&mut s, a, knife, Cut, TOL)?;
    assert_eq!(halves.len(), 2);
    assert!((check(&s, &halves)? - 800.).abs() < 1e-8);
    let split = boolean_solids_exact(&mut s, hollow[0], knife, Cut, TOL)?;
    assert_eq!(split.len(), 2);
    assert!((check(&s, &split)? - 416.).abs() < 1e-8);
    let bore = MakeBox::new(Point3::new(-1., 3., 3.), 12., 4., 4.).build(&mut s)?;
    let plate = boolean_solids_exact(&mut s, a, bore, Cut, TOL)?;
    assert!((check(&s, &plate)? - 840.).abs() < 1e-8);
    assert!(boolean_solids_exact(&mut s, plate[0], bore, Common, TOL)?.is_empty());
    Ok(())
}

#[test]
fn analytic_through_hole_and_coaxial_cut_keep_cylinders() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let a = stock(&mut s)?;
    let frame = Ax3 {
        origin: Point3::new(4., 6., -1.),
        ..Ax3::STANDARD
    };
    let drill = MakeCylinder::new(frame, 2., 12.).build(&mut s)?;
    let shaft = MakeCylinder::new(
        Ax3 {
            origin: Point3::new(4., 6., 0.),
            ..frame
        },
        3.,
        10.,
    )
    .build(&mut s)?;
    for (id, count, vol) in [(a, 1, 874.336294), (shaft, 2, 157.079633)] {
        let result = boolean_solids_exact(&mut s, id, drill, Cut, TOL)?;
        assert_eq!(result.len(), 1);
        let text = write_step_solids(&s, &result, "drilled")?;
        assert_eq!(text.matches("= CYLINDRICAL_SURFACE(").count(), count);
        let mut dst = BRepStore::new();
        let ids = read_step_solids(&text, &mut dst)?;
        assert!((check(&dst, &ids)? - vol).abs() / vol < 0.01);
        let common = boolean_solids_exact(&mut s, drill, id, Common, TOL)?;
        let p = occt_rs::solid_analytic_properties(&s, common[0])?.expect("cylinder");
        assert!((p.volume - 40. * std::f64::consts::PI).abs() < 1e-7);
    }
    // A ball at a corner removes exactly one octant (general engine).
    let corner = MakeSphere::new(Point3::ORIGIN, 3.).build(&mut s)?;
    let bitten = boolean_solids_exact(&mut s, a, corner, Cut, TOL)?;
    assert_eq!(bitten.len(), 1);
    let [volume, _] = occt_rs::bo::exact_solid_measure(&s, bitten[0])?;
    assert!((volume - (1000. - 4.5 * std::f64::consts::PI)).abs() < 1e-7);
    // A ball resting on a face stays a second solid, as in `BRepAlgoAPI`.
    let touching = MakeSphere::new(Point3::new(5., 5., 13.), 3.).build(&mut s)?;
    let pair = boolean_solids_exact(&mut s, a, touching, Fuse, TOL)?;
    assert_eq!(pair.len(), 2);
    let mut volume = 0.0;
    for id in pair {
        volume += occt_rs::bo::exact_solid_measure(&s, id)?[0];
    }
    assert!((volume - (1000. + 36. * std::f64::consts::PI)).abs() < 1e-7);
    let tilted = transform_solid(&mut s, a, &Trsf::rotation(Ax1::OZ, 0.2))?;
    let union = boolean_solids_exact(&mut s, a, tilted, Fuse, TOL)?;
    assert_eq!(union.len(), 1);
    assert!(check(&s, &union)? > check(&s, &[a])?);
    Ok(())
}

#[test]
fn adjacent_floats_do_not_lose_thin_solids() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let x = 1_000_000_000_000.000_1_f64;
    let width = f64::from_bits(x.to_bits() + 1) - x;
    let stock = MakeBox::new(Point3::new(x, 0., 0.), width, 10., 10.);
    let a = stock.build(&mut s)?;
    let b = stock.build(&mut s)?;
    let ids = boolean_solids_exact(&mut s, a, b, Common, TOL)?;
    assert_eq!(ids.len(), 1);
    assert_eq!(s.solid_bbox(ids[0])?.size().x, width);
    Ok(())
}

#[test]
fn closed_circle_seam_need_not_match_its_reference_axis() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let id = MakeCylinder::new(Ax3::STANDARD, 2., 10.).build(&mut s)?;
    let mut doc = parse_step(&write_step_solids(&s, &[id], "tool")?)?;
    let number = |raw: &str| raw.trim_start_matches('#').parse::<u64>().ok();
    let circle = doc
        .entities
        .iter()
        .find(|e| e.entity_type == "CIRCLE")
        .expect("circle");
    let axis = circle.params.split(',').nth(1).and_then(number);
    let frame = doc
        .entities
        .iter()
        .find(|e| Some(e.id) == axis)
        .expect("axis");
    let x = frame.params.split(',').next_back().and_then(number);
    let dir = doc
        .entities
        .iter_mut()
        .find(|e| Some(e.id) == x)
        .expect("x-direction");
    dir.params = "'',(0.,1.,0.)".into();
    let loaded = doc.load_solids(&mut s)?[0];
    validate_solid_geometry(&s, loaded, TOL)?;
    let common = boolean_solids_exact(&mut s, id, loaded, Common, TOL)?;
    assert_eq!(common.len(), 1);
    assert!(s.solid_faces(common[0])?.iter().any(|f| matches!(
        s.face(f.id).ok().and_then(|f| f.surface.descriptor()),
        Some(SurfaceDescriptor::Cylinder { .. })
    )));
    Ok(())
}

#[test]
fn blind_holes_in_box_and_cylinder_keep_analytic_floor_and_wall() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let box_id = stock(&mut s)?;
    let frame_top = Ax3 {
        origin: Point3::new(5., 5., 4.),
        ..Ax3::STANDARD
    };
    let tool_top = MakeCylinder::new(frame_top, 2., 8.).build(&mut s)?;
    let blind_top = boolean_solids_exact(&mut s, box_id, tool_top, Cut, TOL)?;
    assert_eq!(blind_top.len(), 1);
    let report = validate_solid(&s, blind_top[0])?;
    assert!(report.is_closed_manifold);
    assert_eq!(report.face_count, 8);
    let text = write_step_solids(&s, &blind_top, "blind_top")?;
    assert!(!text.contains("FACETED_BREP"));
    assert_eq!(text.matches("= CYLINDRICAL_SURFACE(").count(), 1);
    let expected_box = 1000. - std::f64::consts::PI * 4. * 6.;
    let mut dst = BRepStore::new();
    let loaded = read_step_solids(&text, &mut dst)?;
    let vol = check(&dst, &loaded)?;
    assert!((vol - expected_box).abs() / expected_box < 0.01);
    // Verify blind floor plane sits at z = 4 with normal +Z.
    assert!(dst.solid_faces(loaded[0])?.iter().any(|of| {
        let Ok(f) = dst.face(of.id) else {
            return false;
        };
        matches!(
            f.surface.descriptor(),
            Some(SurfaceDescriptor::Plane { frame })
                if (frame.origin.z - 4.).abs() < 1e-8 && frame.z_dir.as_vec().z > 0.999999
        )
    }));

    // Bottom blind hole in box: z in [-2, 6] removes 6 mm depth from bottom.
    let tool_bot = MakeCylinder::new(
        Ax3 {
            origin: Point3::new(5., 5., -2.),
            ..Ax3::STANDARD
        },
        2.,
        8.,
    )
    .build(&mut s)?;
    let blind_bot = boolean_solids_exact(&mut s, box_id, tool_bot, Cut, TOL)?;
    assert_eq!(blind_bot.len(), 1);
    let text_bot = write_step_solids(&s, &blind_bot, "blind_bot")?;
    assert_eq!(text_bot.matches("= CYLINDRICAL_SURFACE(").count(), 1);
    assert!((check(&s, &blind_bot)? - expected_box).abs() / expected_box < 0.01);

    // Coaxial blind holes (top & bottom) and a sealed cavity.
    let outer = MakeCylinder::new(Ax3::STANDARD, 5., 10.).build(&mut s)?;
    let cut_top = MakeCylinder::new(
        Ax3 {
            origin: Point3::new(0., 0., 4.),
            ..Ax3::STANDARD
        },
        2.,
        8.,
    )
    .build(&mut s)?;
    let cut_bot = MakeCylinder::new(
        Ax3 {
            origin: Point3::new(0., 0., -2.),
            ..Ax3::STANDARD
        },
        2.,
        6.,
    )
    .build(&mut s)?;
    for (tool, depth) in [(cut_top, 6.), (cut_bot, 4.)] {
        let expected_cyl = std::f64::consts::PI * (25. * 10. - 4. * depth);
        let res = boolean_solids_exact(&mut s, outer, tool, Cut, TOL)?;
        assert_eq!(res.len(), 1);
        let step = write_step_solids(&s, &res, "coaxial_blind")?;
        assert!(!step.contains("FACETED_BREP"));
        assert_eq!(step.matches("= CYLINDRICAL_SURFACE(").count(), 2);
        assert!((check(&s, &res)? - expected_cyl).abs() / expected_cyl < 0.01);
    }
    let cavity = MakeCylinder::new(
        Ax3 {
            origin: Point3::new(0., 0., 3.),
            ..Ax3::STANDARD
        },
        2.,
        4.,
    )
    .build(&mut s)?;
    let result = boolean_solids_exact(&mut s, outer, cavity, Cut, TOL)?;
    assert_eq!(s.solid(result[0])?.inner_shells.len(), 1);
    let expected = 234. * std::f64::consts::PI;
    assert!((check(&s, &result)? - expected).abs() < expected * 0.01);
    Ok(())
}

#[test]
fn coaxial_union_builds_exact_stepped_shafts_and_collars() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let lower_big = MakeCylinder::new(Ax3::STANDARD, 3., 10.).build(&mut s)?;
    let upper_small = MakeCylinder::new(
        Ax3 {
            origin: Point3::new(0., 0., 5.),
            ..Ax3::STANDARD
        },
        2.,
        10.,
    )
    .build(&mut s)?;
    let stepped = boolean_solids_exact(&mut s, lower_big, upper_small, Fuse, TOL)?;
    let expected_stepped = std::f64::consts::PI * (9. * 10. + 4. * 5.);
    assert_eq!(stepped.len(), 1);
    let step_txt = write_step_solids(&s, &stepped, "stepped")?;
    assert!(!step_txt.contains("FACETED_BREP"));
    assert_eq!(step_txt.matches("= CYLINDRICAL_SURFACE(").count(), 2);
    let mut dst = BRepStore::new();
    let loaded = read_step_solids(&step_txt, &mut dst)?;
    assert!((check(&dst, &loaded)? - expected_stepped).abs() / expected_stepped < 0.01);

    // Inverted order / lower-small upper-big flush union.
    let lower_small = MakeCylinder::new(Ax3::STANDARD, 2., 5.).build(&mut s)?;
    let upper_big = MakeCylinder::new(
        Ax3 {
            origin: Point3::new(0., 0., 5.),
            ..Ax3::STANDARD
        },
        3.,
        10.,
    )
    .build(&mut s)?;
    let flush = boolean_solids_exact(&mut s, lower_small, upper_big, Fuse, TOL)?;
    assert_eq!(flush.len(), 1);
    let expected_flush = std::f64::consts::PI * (4. * 5. + 9. * 10.);
    assert!((check(&s, &flush)? - expected_flush).abs() / expected_flush < 0.01);

    // Mid-shaft collar produces 3 cylindrical walls and exact volume.
    let shaft = MakeCylinder::new(Ax3::STANDARD, 2., 10.).build(&mut s)?;
    let collar = MakeCylinder::new(
        Ax3 {
            origin: Point3::new(0., 0., 3.),
            ..Ax3::STANDARD
        },
        4.,
        4.,
    )
    .build(&mut s)?;
    let flanged = boolean_solids_exact(&mut s, shaft, collar, Fuse, TOL)?;
    let expected_collar = std::f64::consts::PI * (4. * 6. + 16. * 4.);
    let collar_txt = write_step_solids(&s, &flanged, "collar")?;
    assert_eq!(collar_txt.matches("= CYLINDRICAL_SURFACE(").count(), 3);
    assert!((check(&s, &flanged)? - expected_collar).abs() / expected_collar < 0.01);
    Ok(())
}
