use occt_rs::{
    BooleanOp::{Common, Cut, Fuse},
    boolean_solids_exact,
    core::{KernelError, KernelResult, SurfaceDescriptor},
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
    let unsupported = MakeSphere::new(Point3::ORIGIN, 3.).build(&mut s)?;
    assert!(matches!(
        boolean_solids_exact(&mut s, a, unsupported, Cut, TOL),
        Err(KernelError::UnsupportedOperation { .. })
    ));
    let tilted = transform_solid(&mut s, a, &Trsf::rotation(Ax1::OZ, 0.2))?;
    assert!(boolean_solids_exact(&mut s, a, tilted, Fuse, TOL).is_err());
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
