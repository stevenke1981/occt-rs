use occt_rs::{
    BooleanOp::{Common, Cut},
    boolean_solids_exact,
    core::{KernelError, KernelResult},
    io::{read_step_solids, write_step_solids},
    math::{Ax1, Point3, Tolerance, Trsf, Vec3},
    mesh::{analyze_mesh_quality, compute_mass_properties},
    prim::MakeBox,
    tessellate_solid,
    topo::{BRepStore, validate_solid, validate_solid_geometry},
    transform_solid,
};

#[test]
fn oblique_multiple_plane_cut_is_closed_and_round_trips() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let stock = MakeBox::new(Point3::ORIGIN, 10., 10., 10.).build(&mut s)?;
    let raw = MakeBox::new(Point3::new(0., 0., -1.), 5., 5., 12.).build(&mut s)?;
    let tr = Trsf::translation(Vec3::new(5., -2., 0.))
        .compose(&Trsf::rotation(Ax1::OZ, std::f64::consts::FRAC_PI_4));
    let tool = transform_solid(&mut s, raw, &tr)?;
    let common = boolean_solids_exact(&mut s, stock, tool, Common, Tolerance::STANDARD)?;
    let result = boolean_solids_exact(&mut s, stock, tool, Cut, Tolerance::STANDARD)?;
    assert_eq!(result.len(), 1);
    validate_solid_geometry(&s, result[0], Tolerance::STANDARD)?;
    let step = write_step_solids(&s, &result, "oblique_cut")?;
    assert!(!step.contains("FACETED_BREP"));
    let mut loaded = BRepStore::new();
    let id = read_step_solids(&step, &mut loaded)?[0];
    assert!(validate_solid(&loaded, id)?.is_closed_manifold);
    let mesh = tessellate_solid(&loaded, id, Default::default())?;
    assert!(analyze_mesh_quality(&mesh, Tolerance::STANDARD).is_watertight);
    let volume = compute_mass_properties(&mesh)?.volume;
    let common_volume =
        compute_mass_properties(&tessellate_solid(&s, common[0], Default::default())?)?.volume;
    // The diamond has area 25; its triangle below y=0 has area 4.
    assert!((common_volume - 210.).abs() < 1e-6);
    assert!((volume - 790.).abs() < 1e-6);
    assert!(
        (volume + common_volume - 1000.).abs() < 1e-6,
        "volume={volume} common={common_volume}"
    );
    Ok(())
}

#[test]
fn separates_disconnected_results_and_rejects_nonmanifold_boundaries() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let stock = MakeBox::new(Point3::ORIGIN, 10., 10., 10.).build(&mut s)?;
    {
        let (size, y) = (5., 0.);
        let raw = MakeBox::new(Point3::new(0., 0., -1.), size, size, 12.).build(&mut s)?;
        let tr = Trsf::translation(Vec3::new(5., y, 0.))
            .compose(&Trsf::rotation(Ax1::OZ, std::f64::consts::FRAC_PI_4));
        let tool = transform_solid(&mut s, raw, &tr)?;
        assert!(matches!(
            boolean_solids_exact(&mut s, stock, tool, Cut, Tolerance::STANDARD),
            Err(KernelError::UnsupportedOperation { .. })
        ));
    }
    let raw = MakeBox::new(Point3::new(0., 0., -1.), 8., 8., 12.).build(&mut s)?;
    let tr = Trsf::translation(Vec3::new(5., -2., 0.))
        .compose(&Trsf::rotation(Ax1::OZ, std::f64::consts::FRAC_PI_4));
    let tool = transform_solid(&mut s, raw, &tr)?;
    let solids = boolean_solids_exact(&mut s, stock, tool, Cut, Tolerance::STANDARD)?;
    assert!(solids.len() > 1);
    let step = write_step_solids(&s, &solids, "split")?;
    let mut dst = BRepStore::new();
    let loaded = read_step_solids(&step, &mut dst)?;
    assert_eq!(solids.len(), loaded.len());
    for id in loaded {
        assert!(validate_solid(&dst, id)?.is_closed_manifold);
    }
    Ok(())
}

#[test]
fn enclosed_oblique_tool_creates_inner_shell() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let stock = MakeBox::new(Point3::ORIGIN, 10., 10., 10.).build(&mut s)?;
    let raw = MakeBox::new(Point3::new(0., 0., 2.), 2., 2., 3.).build(&mut s)?;
    let tr = Trsf::translation(Vec3::new(5., 3., 0.))
        .compose(&Trsf::rotation(Ax1::OZ, std::f64::consts::FRAC_PI_4));
    let tool = transform_solid(&mut s, raw, &tr)?;
    let result = boolean_solids_exact(&mut s, stock, tool, Cut, Tolerance::STANDARD)?;
    assert_eq!(result.len(), 1);
    assert_eq!(s.solid(result[0])?.inner_shells.len(), 1);
    let step = write_step_solids(&s, &result, "cavity")?;
    assert!(step.contains("BREP_WITH_VOIDS"));
    let mut dst = BRepStore::new();
    let id = read_step_solids(&step, &mut dst)?[0];
    assert_eq!(dst.solid(id)?.inner_shells.len(), 1);
    assert!(validate_solid(&dst, id)?.is_closed_manifold);
    let mesh = tessellate_solid(&dst, id, Default::default())?;
    assert!(analyze_mesh_quality(&mesh, Tolerance::STANDARD).is_watertight);
    assert!((compute_mass_properties(&mesh)?.volume - 988.).abs() < 1e-6);
    Ok(())
}
