use occt_rs::{
    BooleanOp, boolean_solids_exact,
    core::KernelResult,
    math::{Ax3, Dir3, Point3, Tolerance, Trsf, Vec3},
    mesh::analyze_mesh_quality,
    prim::MakeCylinder,
    tessellate_solid,
    topo::{BRepStore, transform_solid, validate_solid},
};
use std::f64::consts::PI;

#[test]
fn unequal_eccentric_round_trip() -> KernelResult<()> {
    use occt_rs::io::{read_step_solids, write_step_solids};
    let r1: f64 = 3.0;
    let r2: f64 = 2.0;
    let d: f64 = 3.0;
    let overlap = 5.0
        * (r1 * r1 * ((d * d + r1 * r1 - r2 * r2) / (2.0 * d * r1)).acos()
            + r2 * r2 * ((d * d + r2 * r2 - r1 * r1) / (2.0 * d * r2)).acos()
            - 0.5 * ((-d + r1 + r2) * (d + r1 - r2) * (d - r1 + r2) * (d + r1 + r2)).sqrt());
    for reverse in [false, true] {
        for op in [BooleanOp::Cut, BooleanOp::Common, BooleanOp::Fuse] {
            let mut s = BRepStore::new();
            let a = MakeCylinder::new(Ax3::STANDARD, r1, 5.0).build(&mut s)?;
            let b = MakeCylinder::new(
                Ax3 {
                    origin: Point3::new(d, 0.0, 0.0),
                    ..Ax3::STANDARD
                },
                r2,
                5.0,
            )
            .build(&mut s)?;
            let (a, b) = if reverse { (b, a) } else { (a, b) };
            let ids = boolean_solids_exact(&mut s, a, b, op, Tolerance::STANDARD)?;
            let step = write_step_solids(&s, &ids, "eccentric")?;
            assert_eq!(step.matches("= CYLINDRICAL_SURFACE(").count(), 2);
            let mut dst = BRepStore::new();
            let ids = read_step_solids(&step, &mut dst)?;
            assert_eq!(ids.len(), 1);
            assert!(validate_solid(&dst, ids[0])?.is_closed_manifold);
            let quality = analyze_mesh_quality(
                &tessellate_solid(&dst, ids[0], Default::default())?,
                Tolerance::STANDARD,
            );
            let expected = match op {
                BooleanOp::Common => overlap,
                BooleanOp::Fuse => 5.0 * PI * (r1 * r1 + r2 * r2) - overlap,
                BooleanOp::Cut => 5.0 * PI * if reverse { r2 * r2 } else { r1 * r1 } - overlap,
            };
            assert!(quality.is_watertight, "{op:?} {reverse} {quality:?}");
            assert!(
                (quality.signed_volume - expected).abs() < 0.8,
                "{op:?} {reverse} {quality:?} expected {expected}"
            );
        }
    }
    Ok(())
}

#[test]
fn eccentric_cylinders() -> KernelResult<()> {
    let intersection = 5.0 * (8.0 * PI / 3.0 - 2.0 * 3.0_f64.sqrt());
    for (op, expected) in [
        (BooleanOp::Common, intersection),
        (BooleanOp::Cut, 20.0 * PI - intersection),
        (BooleanOp::Fuse, 40.0 * PI - intersection),
    ] {
        let mut s = BRepStore::new();
        let a = MakeCylinder::new(Ax3::STANDARD, 2.0, 5.0).build(&mut s)?;
        let b = MakeCylinder::new(
            Ax3 {
                origin: Point3::new(2.0, 0.0, 0.0),
                ..Ax3::STANDARD
            },
            2.0,
            5.0,
        )
        .build(&mut s)?;
        let ids = boolean_solids_exact(&mut s, a, b, op, Tolerance::STANDARD)?;
        assert_eq!(ids.len(), 1);
        assert!(validate_solid(&s, ids[0])?.is_closed_manifold);
        let mesh = tessellate_solid(&s, ids[0], Default::default())?;
        let report = analyze_mesh_quality(&mesh, Tolerance::STANDARD);
        assert!(report.is_watertight, "{op:?} {report:?}");
        assert!(
            (report.signed_volume - expected).abs() < 0.4,
            "{op:?} {report:?} expected {expected}"
        );
    }
    Ok(())
}

#[test]
fn tilted_parallel_cylinders() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let a = MakeCylinder::new(Ax3::STANDARD, 2.0, 5.0).build(&mut s)?;
    let b = MakeCylinder::new(
        Ax3 {
            origin: Point3::new(2.0, 0.0, 0.0),
            ..Ax3::STANDARD
        },
        2.0,
        5.0,
    )
    .build(&mut s)?;
    let direction = Dir3::try_from_vec(Vec3::new(1.0, 0.0, 1.0)).expect("nonzero direction");
    let frame = Ax3::from_origin_and_z(Point3::new(3.0, 4.0, 5.0), direction);
    let tr = Trsf::from_ax3_to_world(frame);
    let a = transform_solid(&mut s, a, &tr)?;
    let b = transform_solid(&mut s, b, &tr)?;
    for op in [BooleanOp::Common, BooleanOp::Cut, BooleanOp::Fuse] {
        let ids = boolean_solids_exact(&mut s, a, b, op, Tolerance::STANDARD)?;
        assert_eq!(ids.len(), 1);
        assert!(validate_solid(&s, ids[0])?.is_closed_manifold);
        let mesh = tessellate_solid(&s, ids[0], Default::default())?;
        assert!(
            analyze_mesh_quality(&mesh, Tolerance::STANDARD).is_watertight,
            "{op:?}"
        );
    }
    Ok(())
}

#[test]
fn contained_and_tangent_cylinders() -> KernelResult<()> {
    use occt_rs::{
        core::KernelError,
        io::{read_step_solids, write_step_solids},
    };
    let mut s = BRepStore::new();
    let a = MakeCylinder::new(Ax3::STANDARD, 3.0, 5.0).build(&mut s)?;
    let b = MakeCylinder::new(
        Ax3 {
            origin: Point3::new(1.0, 0.0, 0.0),
            ..Ax3::STANDARD
        },
        1.0,
        5.0,
    )
    .build(&mut s)?;
    let ids = boolean_solids_exact(&mut s, a, b, BooleanOp::Cut, Tolerance::STANDARD)?;
    assert_eq!(ids.len(), 1);
    assert!(validate_solid(&s, ids[0])?.is_closed_manifold);
    let quality = analyze_mesh_quality(
        &tessellate_solid(&s, ids[0], Default::default())?,
        Tolerance::STANDARD,
    );
    assert!(quality.is_watertight, "{quality:?}");
    assert!(
        (quality.signed_volume - 40.0 * PI).abs() < 1.0,
        "{quality:?}"
    );
    let step = write_step_solids(&s, &ids, "eccentric hole")?;
    let mut dst = BRepStore::new();
    let reloaded = read_step_solids(&step, &mut dst)?;
    assert!(validate_solid(&dst, reloaded[0])?.is_closed_manifold);
    assert!(
        analyze_mesh_quality(
            &tessellate_solid(&dst, reloaded[0], Default::default())?,
            Tolerance::STANDARD
        )
        .is_watertight
    );
    assert_eq!(
        boolean_solids_exact(&mut s, a, b, BooleanOp::Fuse, Tolerance::STANDARD)?,
        vec![a]
    );
    assert!(boolean_solids_exact(&mut s, b, a, BooleanOp::Cut, Tolerance::STANDARD)?.is_empty());
    let c = MakeCylinder::new(
        Ax3 {
            origin: Point3::new(4.0, 0.0, 0.0),
            ..Ax3::STANDARD
        },
        1.0,
        5.0,
    )
    .build(&mut s)?;
    assert!(boolean_solids_exact(&mut s, a, c, BooleanOp::Common, Tolerance::STANDARD)?.is_empty());
    assert_eq!(
        boolean_solids_exact(&mut s, a, c, BooleanOp::Cut, Tolerance::STANDARD)?,
        vec![a]
    );
    let internal_tangent = MakeCylinder::new(
        Ax3 {
            origin: Point3::new(2.0, 0.0, 0.0),
            ..Ax3::STANDARD
        },
        1.0,
        5.0,
    )
    .build(&mut s)?;
    assert!(matches!(
        boolean_solids_exact(
            &mut s,
            a,
            internal_tangent,
            BooleanOp::Cut,
            Tolerance::STANDARD
        ),
        Err(KernelError::UnsupportedOperation { .. })
    ));
    assert_eq!(
        boolean_solids_exact(
            &mut s,
            a,
            internal_tangent,
            BooleanOp::Fuse,
            Tolerance::STANDARD
        )?,
        vec![a]
    );
    assert!(
        boolean_solids_exact(
            &mut s,
            internal_tangent,
            a,
            BooleanOp::Cut,
            Tolerance::STANDARD
        )?
        .is_empty()
    );
    let tangent_common = boolean_solids_exact(
        &mut s,
        a,
        internal_tangent,
        BooleanOp::Common,
        Tolerance::STANDARD,
    )?;
    assert_eq!(tangent_common.len(), 1);
    // Enclosed eccentric cavity and partial-depth top blind hole.
    let blind = MakeCylinder::new(
        Ax3 {
            origin: Point3::new(1.0, 0.0, 2.0),
            ..Ax3::STANDARD
        },
        1.0,
        3.0,
    )
    .build(&mut s)?;
    let cut = boolean_solids_exact(&mut s, a, blind, BooleanOp::Cut, Tolerance::STANDARD)?;
    assert_eq!(cut.len(), 1);
    assert!(validate_solid(&s, cut[0])?.is_closed_manifold);
    let blind_qa = analyze_mesh_quality(
        &tessellate_solid(&s, cut[0], Default::default())?,
        Tolerance::STANDARD,
    );
    assert!(blind_qa.is_watertight, "{blind_qa:?}");
    let expected_blind = PI * (9.0 * 5.0 - 1.0 * 3.0);
    assert!(
        (blind_qa.signed_volume - expected_blind).abs() < 1.0,
        "{blind_qa:?} expected {expected_blind}"
    );
    let enclosed = MakeCylinder::new(
        Ax3 {
            origin: Point3::new(1.0, 0.0, 1.0),
            ..Ax3::STANDARD
        },
        1.0,
        2.0,
    )
    .build(&mut s)?;
    let cut = boolean_solids_exact(&mut s, a, enclosed, BooleanOp::Cut, Tolerance::STANDARD)?;
    assert_eq!(cut.len(), 1);
    let step = occt_rs::io::write_step_solids(&s, &cut, "sealed")?;
    assert!(step.contains("BREP_WITH_VOIDS"));
    let mut dst = BRepStore::new();
    let id = occt_rs::io::read_step_solids(&step, &mut dst)?[0];
    assert_eq!(dst.solid(id)?.inner_shells.len(), 1);
    assert!(validate_solid(&dst, id)?.is_closed_manifold);
    let mesh = tessellate_solid(&dst, id, Default::default())?;
    assert!(analyze_mesh_quality(&mesh, Tolerance::STANDARD).is_watertight);
    assert!((mesh.signed_volume() - 43. * PI).abs() < 1.);
    Ok(())
}
