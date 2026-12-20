use occt_rs::{
    BooleanOp, boolean_solids_exact,
    core::{KernelError, KernelResult},
    io::{read_step_solids, write_step_solids},
    math::{Ax3, Point3, Tolerance},
    mesh::analyze_mesh_quality,
    prim::MakeCylinder,
    tessellate_solid,
    topo::{BRepStore, validate_solid},
};
use std::f64::consts::PI;

#[test]
fn eccentric_end_contacts_are_closed_after_step_roundtrip() -> KernelResult<()> {
    for (base_radius, boss_radius, offset, expected) in
        [(4.0, 1.0, 1.0, 50.0 * PI), (2.0, 2.0, 2.0, 20.0 * PI)]
    {
        for above in [false, true] {
            for reverse in [false, true] {
                let mut s = BRepStore::new();
                let base = MakeCylinder::new(Ax3::STANDARD, base_radius, 3.0).build(&mut s)?;
                let boss = MakeCylinder::new(
                    Ax3 {
                        origin: Point3::new(offset, 0.0, if above { 3.0 } else { -2.0 }),
                        ..Ax3::STANDARD
                    },
                    boss_radius,
                    2.0,
                )
                .build(&mut s)?;
                let (a, b) = if reverse { (boss, base) } else { (base, boss) };
                let ids = boolean_solids_exact(&mut s, a, b, BooleanOp::Fuse, Tolerance::STANDARD)?;
                assert_eq!(ids.len(), 1);
                for roundtrip in [false, true] {
                    let mut dst = BRepStore::new();
                    let step = write_step_solids(&s, &ids, "contact")?;
                    let (store, id) = if roundtrip {
                        let out = read_step_solids(&step, &mut dst)?;
                        assert_eq!(out.len(), 1);
                        (&dst, out[0])
                    } else {
                        (&s, ids[0])
                    };
                    assert!(
                        validate_solid(store, id)?.is_closed_manifold,
                        "{offset} {above} {reverse} {roundtrip}"
                    );
                    let q = analyze_mesh_quality(
                        &tessellate_solid(store, id, Default::default())?,
                        Tolerance::STANDARD,
                    );
                    assert!(
                        q.is_watertight,
                        "{offset} {above} {reverse} {roundtrip} {q:?}"
                    );
                    assert!(
                        (q.signed_volume - expected).abs() < 1.5,
                        "{q:?} expected {expected}"
                    );
                }
                assert!(
                    boolean_solids_exact(&mut s, a, b, BooleanOp::Common, Tolerance::STANDARD)?
                        .is_empty()
                );
                assert_eq!(
                    boolean_solids_exact(&mut s, a, b, BooleanOp::Cut, Tolerance::STANDARD)?,
                    vec![a]
                );
            }
        }
    }
    Ok(())
}

#[test]
fn internally_tangent_protrusion_is_explicitly_rejected() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let a = MakeCylinder::new(Ax3::STANDARD, 3.0, 3.0).build(&mut s)?;
    let b = MakeCylinder::new(
        Ax3 {
            origin: Point3::new(2.0, 0.0, 2.0),
            ..Ax3::STANDARD
        },
        1.0,
        3.0,
    )
    .build(&mut s)?;
    for (a, b) in [(a, b), (b, a)] {
        assert!(matches!(
            boolean_solids_exact(&mut s, a, b, BooleanOp::Fuse, Tolerance::STANDARD),
            Err(KernelError::UnsupportedOperation { .. })
        ));
    }
    // Disjoint eccentric cylinders stacked with a gap remain separate on Fuse.
    let floating = MakeCylinder::new(
        Ax3 {
            origin: Point3::new(1.0, 0.0, 5.0),
            ..Ax3::STANDARD
        },
        1.0,
        2.0,
    )
    .build(&mut s)?;
    assert_eq!(
        boolean_solids_exact(&mut s, a, floating, BooleanOp::Fuse, Tolerance::STANDARD)?.len(),
        2
    );
    Ok(())
}
