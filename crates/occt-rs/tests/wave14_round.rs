use occt_rs::{
    BooleanOp, boolean_solids_exact,
    core::KernelResult,
    io::{read_step_solids, write_step_solids},
    math::{Ax3, Point3, Tolerance},
    mesh::analyze_mesh_quality,
    prim::MakeCylinder,
    tessellate_solid,
    topo::{BRepStore, validate_solid},
};
use std::f64::consts::PI;

#[test]
fn double_protruding_eccentric_shaft() -> KernelResult<()> {
    for reverse in [false, true] {
        let mut s = BRepStore::new();
        let base = MakeCylinder::new(Ax3::STANDARD, 3.0, 5.0).build(&mut s)?;
        let shaft = MakeCylinder::new(
            Ax3 {
                origin: Point3::new(1.0, 0.0, -2.0),
                ..Ax3::STANDARD
            },
            1.0,
            9.0,
        )
        .build(&mut s)?;
        let (a, b) = if reverse {
            (shaft, base)
        } else {
            (base, shaft)
        };
        let ids = boolean_solids_exact(&mut s, a, b, BooleanOp::Fuse, Tolerance::STANDARD)?;
        let step = write_step_solids(&s, &ids, "shaft")?;
        let mut dst = BRepStore::new();
        let ids = read_step_solids(&step, &mut dst)?;
        assert_eq!(ids.len(), 1);
        assert!(validate_solid(&dst, ids[0])?.is_closed_manifold);
        let q = analyze_mesh_quality(
            &tessellate_solid(&dst, ids[0], Default::default())?,
            Tolerance::STANDARD,
        );
        assert!(q.is_watertight, "{q:?}");
        assert!((q.signed_volume - 49.0 * PI).abs() < 1.0, "{q:?}");
    }
    Ok(())
}

#[test]
fn different_height_transverse_common() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let a = MakeCylinder::new(Ax3::STANDARD, 3.0, 5.0).build(&mut s)?;
    let b = MakeCylinder::new(
        Ax3 {
            origin: Point3::new(3.0, 0.0, 2.0),
            ..Ax3::STANDARD
        },
        2.0,
        5.0,
    )
    .build(&mut s)?;
    for (a, b) in [(a, b), (b, a)] {
        let ids = boolean_solids_exact(&mut s, a, b, BooleanOp::Common, Tolerance::STANDARD)?;
        assert_eq!(ids.len(), 1);
        let step = write_step_solids(&s, &ids, "different height common")?;
        assert_eq!(step.matches("= CYLINDRICAL_SURFACE(").count(), 2);
        let mut dst = BRepStore::new();
        let ids = read_step_solids(&step, &mut dst)?;
        assert!(validate_solid(&dst, ids[0])?.is_closed_manifold);
        let q = analyze_mesh_quality(
            &tessellate_solid(&dst, ids[0], Default::default())?,
            Tolerance::STANDARD,
        );
        let area =
            9.0 * (7.0_f64 / 9.0).acos() + 4.0 * (1.0_f64 / 3.0).acos() - 4.0 * 2.0_f64.sqrt();
        assert!(q.is_watertight, "{q:?}");
        assert!((q.signed_volume - 3.0 * area).abs() < 0.5, "{q:?}");
    }
    Ok(())
}

#[test]
fn different_height_transverse_cut_and_fuse() -> KernelResult<()> {
    let area = 9.0 * (7.0_f64 / 9.0).acos() + 4.0 * (1.0_f64 / 3.0).acos() - 4.0 * 2.0_f64.sqrt();
    for (z, h) in [(2.0, 5.0), (1.0, 3.0), (-1.0, 7.0)] {
        for reverse in [false, true] {
            for op in [BooleanOp::Cut, BooleanOp::Fuse] {
                let mut s = BRepStore::new();
                let a = MakeCylinder::new(Ax3::STANDARD, 3.0, 5.0).build(&mut s)?;
                let b = MakeCylinder::new(
                    Ax3 {
                        origin: Point3::new(3.0, 0.0, z),
                        ..Ax3::STANDARD
                    },
                    2.0,
                    h,
                )
                .build(&mut s)?;
                let (a, b) = if reverse { (b, a) } else { (a, b) };
                let ids = boolean_solids_exact(&mut s, a, b, op, Tolerance::STANDARD)?;
                let step = write_step_solids(&s, &ids, "layered")?;
                let mut dst = BRepStore::new();
                let ids = read_step_solids(&step, &mut dst)?;
                assert_eq!(ids.len(), 1);
                assert!(
                    validate_solid(&dst, ids[0])?.is_closed_manifold,
                    "{op:?} {reverse} {z} {h}"
                );
                let q = analyze_mesh_quality(
                    &tessellate_solid(&dst, ids[0], Default::default())?,
                    Tolerance::STANDARD,
                );
                let overlap = (5.0_f64.min(z + h) - 0.0_f64.max(z)) * area;
                let expected = match op {
                    BooleanOp::Cut => {
                        if reverse {
                            4.0 * PI * h - overlap
                        } else {
                            45.0 * PI - overlap
                        }
                    }
                    BooleanOp::Fuse => 45.0 * PI + 4.0 * PI * h - overlap,
                    _ => unreachable!(),
                };
                assert!(q.is_watertight, "{op:?} {reverse} {z} {h} {q:?}");
                assert!(
                    (q.signed_volume - expected).abs() < 1.5,
                    "{op:?} {reverse} {z} {h} {q:?} expected {expected}"
                );
            }
        }
    }
    Ok(())
}

#[test]
fn tilted_layered_cylinders() -> KernelResult<()> {
    use occt_rs::{
        math::{Dir3, Trsf, Vec3},
        topo::transform_solid,
    };
    let mut s = BRepStore::new();
    let a = MakeCylinder::new(Ax3::STANDARD, 3.0, 5.0).build(&mut s)?;
    let b = MakeCylinder::new(
        Ax3 {
            origin: Point3::new(3.0, 0.0, 2.0),
            ..Ax3::STANDARD
        },
        2.0,
        5.0,
    )
    .build(&mut s)?;
    let direction = Dir3::try_from_vec(Vec3::new(1.0, 2.0, 3.0)).expect("nonzero direction");
    let tr = Trsf::from_ax3_to_world(Ax3::from_origin_and_z(
        Point3::new(4.0, 5.0, 6.0),
        direction,
    ));
    let a = transform_solid(&mut s, a, &tr)?;
    let b = transform_solid(&mut s, b, &tr)?;
    for op in [BooleanOp::Cut, BooleanOp::Fuse, BooleanOp::Common] {
        let ids = boolean_solids_exact(&mut s, a, b, op, Tolerance::STANDARD)?;
        assert_eq!(ids.len(), 1);
        assert!(validate_solid(&s, ids[0])?.is_closed_manifold, "{op:?}");
        let q = analyze_mesh_quality(
            &tessellate_solid(&s, ids[0], Default::default())?,
            Tolerance::STANDARD,
        );
        assert!(q.is_watertight, "{op:?} {q:?}");
    }
    Ok(())
}
