//! Meshes of Boolean results must stay near the exact volume: cases found by
//! the stress oracle.
use occt_rs::{
    BooleanOp,
    bo::exact_solid_measure,
    boolean_solids_exact,
    core::{KernelResult, TessellationParams},
    io::read_step_shapes,
    math::{Ax3, Dir3, Point3, Tolerance, Trsf, Vec3},
    prim::MakeCylinder,
    tessellate_solid,
    topo::{BRepStore, SolidId},
    transform_solid,
};

fn frame(origin: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Ax3 {
    let dir = |v: [f64; 3]| Dir3::try_from_vec(Vec3::new(v[0], v[1], v[2])).unwrap_or(Dir3::Z);
    let origin = Point3::new(origin[0], origin[1], origin[2]);
    Ax3::try_from_origin_z_x(origin, dir(z), dir(x)).unwrap_or_default()
}

/// Relative shortfall of the default mesh of the only result solid.
fn mesh_error(s: &mut BRepStore, a: SolidId, b: SolidId, op: BooleanOp) -> KernelResult<f64> {
    let ids = boolean_solids_exact(s, a, b, op, Tolerance::STANDARD)?;
    assert_eq!(ids.len(), 1);
    let [volume, _] = exact_solid_measure(s, ids[0])?;
    let mesh = tessellate_solid(s, ids[0], TessellationParams::default())?;
    let report = occt_rs::mesh::analyze_mesh_quality(&mesh, Tolerance::STANDARD);
    assert!(report.is_watertight);
    Ok((volume - report.signed_volume).abs() / volume)
}

#[test]
fn trimmed_cylinders_do_not_chord_across_the_face() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let a = frame(
        [0.841886374669961, 0.14672242621245823, 3.813977724155714],
        [
            -0.03568381446030624,
            0.6362533307054768,
            -0.7706545040105518,
        ],
        [0.3857822546483516, -0.7026018820552635, -0.5979319755046019],
    );
    let b = frame(
        [-0.16428135904350527, 4.604467167588491, -2.040333531114575],
        [-0.272414112495777, -0.9414575918732295, 0.1986155935907292],
        [-0.9607644199421691, 0.2549614108014501, -0.1092080966564354],
    );
    let a = MakeCylinder::new(a, 1.846, 9.802).build(&mut s)?;
    let b = MakeCylinder::new(b, 1.949, 8.764).build(&mut s)?;
    // 6.6% before long interior chords were split.
    let error = mesh_error(&mut s, a, b, BooleanOp::Common)?;
    assert!(error < 0.03, "{error}");
    Ok(())
}

#[test]
fn a_revolved_profile_is_meshed_around_its_axis() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let mut load = |file: &str, at: Ax3| -> KernelResult<SolidId> {
        let path = format!("{}/tests/fixtures/r09/{file}", env!("CARGO_MANIFEST_DIR"));
        let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{file}: {e}"));
        let id = read_step_shapes(&text, &mut s)?.solids[0];
        transform_solid(&mut s, id, &Trsf::from_ax3_to_world(at))
    };
    let a = load(
        "revolved_ellipse.stp",
        frame([2.0, -2.0, -3.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
    )?;
    let b = load(
        "periodic_prism.stp",
        frame([5.0, -3.5, 2.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]),
    )?;
    // 11% before the grid looked beyond the crest of the profile.
    let error = mesh_error(&mut s, a, b, BooleanOp::Fuse)?;
    assert!(error < 0.02, "{error}");
    Ok(())
}
