use occt_rs::{
    BooleanOp::{Common, Cut, Fuse},
    boolean_solids_exact,
    core::{KernelResult, TessellationParams},
    io::{read_step_solids, write_step_solids},
    math::{Ax3, Dir3, Point3, Tolerance},
    mesh::analyze_mesh_quality,
    prim::MakeCylinder,
    tessellate_solid,
    topo::{BRepStore, validate_solid, validate_solid_geometry},
};
use std::f64::consts::PI;

#[test]
fn a_split_elliptical_rim_still_bounds_a_full_cylinder() -> KernelResult<()> {
    // The oblique upper cap z = 4 + x is split at both ends of its major axis.
    let step = "ISO-10303-21;
HEADER;
ENDSEC;
DATA;
#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5=CYLINDRICAL_SURFACE('',#4,1.);
#6=CIRCLE('',#4,1.);
#7=CARTESIAN_POINT('',(0.,0.,4.));
#8=DIRECTION('',(-1.,0.,1.));
#9=DIRECTION('',(1.,0.,1.));
#10=AXIS2_PLACEMENT_3D('',#7,#8,#9);
#11=ELLIPSE('',#10,1.4142135623730951,1.);
#12=CARTESIAN_POINT('',(1.,0.,0.));
#13=CARTESIAN_POINT('',(1.,0.,5.));
#14=CARTESIAN_POINT('',(-1.,0.,3.));
#15=VERTEX_POINT('',#12);
#16=VERTEX_POINT('',#13);
#17=VERTEX_POINT('',#14);
#18=VECTOR('',#2,1.);
#19=LINE('',#12,#18);
#20=EDGE_CURVE('',#15,#15,#6,.T.);
#21=EDGE_CURVE('',#15,#16,#19,.T.);
#22=EDGE_CURVE('',#16,#17,#11,.T.);
#23=EDGE_CURVE('',#17,#16,#11,.T.);
#24=ORIENTED_EDGE('',*,*,#20,.T.);
#25=ORIENTED_EDGE('',*,*,#21,.T.);
#26=ORIENTED_EDGE('',*,*,#23,.F.);
#27=ORIENTED_EDGE('',*,*,#22,.F.);
#28=ORIENTED_EDGE('',*,*,#21,.F.);
#29=EDGE_LOOP('',(#24,#25,#26,#27,#28));
#30=FACE_OUTER_BOUND('',#29,.T.);
#31=ADVANCED_FACE('',(#30),#5,.T.);
#32=ORIENTED_EDGE('',*,*,#22,.T.);
#33=ORIENTED_EDGE('',*,*,#23,.T.);
#34=EDGE_LOOP('',(#32,#33));
#35=FACE_OUTER_BOUND('',#34,.T.);
#36=PLANE('',#10);
#37=ADVANCED_FACE('',(#35),#36,.T.);
#38=EDGE_LOOP('',(#24));
#39=FACE_OUTER_BOUND('',#38,.F.);
#40=PLANE('',#4);
#41=ADVANCED_FACE('',(#39),#40,.F.);
#42=CLOSED_SHELL('',(#31,#37,#41));
#43=MANIFOLD_SOLID_BREP('',#42);
ENDSEC;
END-ISO-10303-21;";
    let mut store = BRepStore::new();
    let id = read_step_solids(step, &mut store)?[0];
    let wall = store.face(store.solid_faces(id)?[0].id)?;
    assert!((wall.surface.domain().u.length() - 2. * PI).abs() < 1e-10);
    let mesh = tessellate_solid(
        &store,
        id,
        TessellationParams {
            min_subdivisions: 128,
            ..Default::default()
        },
    )?;
    let quality = analyze_mesh_quality(&mesh, Tolerance::STANDARD);
    assert!(quality.is_watertight, "{quality:?}");
    assert!((quality.signed_volume - 4. * PI).abs() < 0.01);
    // One rim is a single circle, the other has two half-ellipses.
    // Both must use exactly n segments, including the split vertex.
    for n in [3, 7, 9, 10, 11] {
        let mesh = tessellate_solid(
            &store,
            id,
            TessellationParams {
                min_subdivisions: n,
                max_subdivisions: n,
                ..Default::default()
            },
        )?;
        assert_eq!(mesh.indices.len(), 2 * n + 2 * (n - 2));
        assert!(analyze_mesh_quality(&mesh, Tolerance::STANDARD).is_watertight);
    }
    for (min_subdivisions, max_subdivisions) in [(9, 8), (1, 1), (2, 2), (0, 9)] {
        assert!(matches!(
            tessellate_solid(
                &store,
                id,
                TessellationParams {
                    min_subdivisions,
                    max_subdivisions,
                    ..Default::default()
                }
            ),
            Err(occt_rs::core::KernelError::InvalidParameter { .. })
        ));
    }
    Ok(())
}

#[test]
#[ignore = "manual release timing"]
fn crossed_cylinder_common_timing() -> KernelResult<()> {
    use std::{hint::black_box, time::Instant};
    let params = TessellationParams {
        linear_deflection: 0.05,
        angular_deflection: 0.2,
        min_subdivisions: 24,
        max_subdivisions: 64,
    };
    for analytic in [false, true] {
        let mut samples = Vec::new();
        for trial in 0..22 {
            let mut store = BRepStore::new();
            let mut cylinder = |z: Dir3| {
                MakeCylinder::new(Ax3::from_origin_and_z(Point3::ORIGIN - z * 6., z), 2., 12.)
                    .build(&mut store)
            };
            let a = cylinder(Dir3::Z)?;
            let b = cylinder(Dir3::X)?;
            let start = Instant::now();
            let id = if analytic {
                boolean_solids_exact(&mut store, a, b, Common, Tolerance::STANDARD)?[0]
            } else {
                occt_rs::boolean_solids_unified(
                    &mut store,
                    a,
                    b,
                    Common,
                    params,
                    Tolerance::STANDARD,
                )?
            };
            black_box(id);
            if trial != 0 {
                samples.push(start.elapsed().as_nanos());
            }
            let mesh = tessellate_solid(&store, id, params)?;
            let q = analyze_mesh_quality(&mesh, Tolerance::STANDARD.with_confusion(1e-4));
            assert!(q.is_watertight && (q.signed_volume - 128. / 3.).abs() < 2.);
        }
        samples.sort_unstable();
        println!("analytic={analytic} Common median {} ns/op", samples[10]);
    }
    Ok(())
}

#[test]
fn shallow_crossing_tracks_the_major_axis_deflection() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let angle = 1.0_f64.to_radians();
    let axis = Dir3::try_new(angle.sin(), 0., angle.cos()).expect("axis");
    let mut cylinder = |z: Dir3| {
        MakeCylinder::new(
            Ax3::from_origin_and_z(Point3::ORIGIN - z * 130., z),
            1.,
            260.,
        )
        .build(&mut s)
    };
    let a = cylinder(Dir3::Z)?;
    let b = cylinder(axis)?;
    let params = TessellationParams {
        linear_deflection: 0.01,
        max_subdivisions: 256,
        ..Default::default()
    };
    for op in [Common, Cut, Fuse] {
        for id in boolean_solids_exact(&mut s, a, b, op, Tolerance::STANDARD)? {
            let mesh = tessellate_solid(&s, id, params)?;
            assert!(analyze_mesh_quality(&mesh, Tolerance::STANDARD).is_watertight);
            if op == Common {
                // Four ruled strips, each with two sampled points per generator.
                let n = mesh.positions.len() / 8 - 1;
                let major = 1. / (angle / 2.).sin();
                assert!(major * (1. - (PI / (2. * n as f64)).cos()) <= params.linear_deflection);
            }
        }
    }
    Ok(())
}

#[test]
fn crossed_bores_keep_elliptical_seams_after_step() -> KernelResult<()> {
    for axis in [Dir3::X, Dir3::try_new(1., 1., 1.).expect("axis")] {
        let mut s = BRepStore::new();
        let o = Point3::new(3., -5., 1.);
        let mut stock = |z: Dir3| {
            MakeCylinder::new(Ax3::from_origin_and_z(o - z * 6., z), 2., 12.).build(&mut s)
        };
        let a = stock(Dir3::Z)?;
        let b = stock(axis)?;
        let common = 128. / (3. * axis.cross(Dir3::Z).norm());
        for (op, n, expected) in [
            (Common, 1, common),
            (Cut, 2, 48. * PI - common),
            (Fuse, 1, 96. * PI - common),
        ] {
            let ids = boolean_solids_exact(&mut s, a, b, op, Tolerance::STANDARD)?;
            assert_eq!(ids.len(), n);
            let step = write_step_solids(&s, &ids, "cross")?;
            assert_eq!(step.matches("= ELLIPSE(").count(), 4);
            assert_eq!(step.matches("= SURFACE_CURVE(").count(), 4);
            assert_eq!(step.matches("= PCURVE(").count(), 8);
            assert!(!step.contains("FACETED_BREP"));
            let mut dst = BRepStore::new();
            let read = read_step_solids(&step, &mut dst)?;
            assert_eq!(read.len(), n);
            for (store, solids) in [(&s, &ids), (&dst, &read)] {
                let mut vol = 0.;
                for &id in solids {
                    assert!(validate_solid(store, id)?.is_closed_manifold);
                    validate_solid_geometry(store, id, Tolerance::STANDARD)?;
                    let mesh = tessellate_solid(
                        store,
                        id,
                        TessellationParams {
                            min_subdivisions: 64,
                            ..Default::default()
                        },
                    )?;
                    let quality = analyze_mesh_quality(&mesh, Tolerance::STANDARD);
                    assert!(quality.is_watertight, "{op:?} {quality:?}");
                    assert!(quality.signed_volume > 0.);
                    vol += quality.signed_volume;
                }
                assert!(
                    (vol - expected).abs() < expected * 0.002,
                    "{op:?} {vol} expected {expected}"
                );
            }
        }
    }
    Ok(())
}

#[test]
fn crossing_with_clipped_ends_or_skew_axes_is_not_a_full_steinmetz_solid() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let a = MakeCylinder::new(
        Ax3::from_origin_and_z(Point3::new(0., 0., -6.), Dir3::Z),
        2.,
        12.,
    )
    .build(&mut s)?;
    // The clipped end touches the other wall tangentially.
    let clipped = MakeCylinder::new(
        Ax3::from_origin_and_z(Point3::new(-1., 0., 0.), Dir3::X),
        2.,
        12.,
    )
    .build(&mut s)?;
    assert!(boolean_solids_exact(&mut s, a, clipped, Common, Tolerance::STANDARD).is_err());
    // Skew equal radii cross transversally: the general engine matches
    // `BRepAlgoAPI_Common`.
    let skew = MakeCylinder::new(
        Ax3::from_origin_and_z(Point3::new(-6., 0.1, 0.), Dir3::X),
        2.,
        12.,
    )
    .build(&mut s)?;
    let ids = boolean_solids_exact(&mut s, a, skew, Common, Tolerance::STANDARD)?;
    assert_eq!(ids.len(), 1);
    let [volume, area] = occt_rs::bo::exact_solid_measure(&s, ids[0])?;
    assert!((volume - 42.483_676_249).abs() < 1e-6);
    assert!((area - 63.888_489_777).abs() < 1e-6);
    // Unequal-radius orthogonal intersections are now handled by exact::tee (Wave 19).
    let unequal = MakeCylinder::new(
        Ax3::from_origin_and_z(Point3::new(-6., 0., 0.), Dir3::X),
        1.,
        12.,
    )
    .build(&mut s)?;
    let ids = boolean_solids_exact(&mut s, a, unequal, Common, Tolerance::STANDARD)?;
    assert_eq!(ids.len(), 1);
    assert!(validate_solid(&s, ids[0])?.is_closed_manifold);
    Ok(())
}
