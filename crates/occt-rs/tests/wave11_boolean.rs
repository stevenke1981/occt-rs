use occt_rs::{
    BooleanOp::Cut,
    boolean_solids_exact, boolean_solids_unified,
    core::{KernelError, KernelResult, SurfaceDescriptor},
    io::{read_step_solids, write_step_solids},
    math::{Ax3, Point3, Tolerance},
    mesh::analyze_mesh_quality,
    prim::{MakeBox, MakeCylinder},
    tessellate_solid,
    topo::{BRepStore, SolidId, validate_solid},
};
use std::f64::consts::{FRAC_PI_2, PI};

const TOL: Tolerance = Tolerance::STANDARD;
fn pair(s: &mut BRepStore, x: f64, y: f64, z: f64, r: f64) -> KernelResult<(SolidId, SolidId)> {
    let stock = MakeBox::new(Point3::new(-3., 2., 7.), 10., 10., 10.).build(s)?;
    let frame = Ax3 {
        origin: Point3::new(x - 3., y + 2., z + 7.),
        ..Ax3::STANDARD
    };
    let tool = MakeCylinder::new(frame, r, 12.).build(s)?;
    Ok((stock, tool))
}

#[test]
fn perimeter_cuts_keep_trimmed_cylinders_and_closed_caps() -> KernelResult<()> {
    for (x, y, sweep, volume) in [
        (0., 0., FRAC_PI_2, 1000. - 10. * PI),
        (10., 0., FRAC_PI_2, 1000. - 10. * PI),
        (0., 10., FRAC_PI_2, 1000. - 10. * PI),
        (10., 10., FRAC_PI_2, 1000. - 10. * PI),
        (5., 0., PI, 1000. - 20. * PI),
        (5., 10., PI, 1000. - 20. * PI),
        (0., 5., PI, 1000. - 20. * PI),
        (10., 5., PI, 1000. - 20. * PI),
        (11., 5., 2. * PI / 3., 975.432606),
        (9., 5., 4. * PI / 3., 898.903688),
    ] {
        let mut s = BRepStore::new();
        let (block, tool) = pair(&mut s, x, y, -1., 2.)?;
        let ids = boolean_solids_exact(&mut s, block, tool, Cut, TOL)?;
        assert_eq!(ids.len(), 1);
        let text = write_step_solids(&s, &ids, "notch")?;
        assert_eq!(text.matches("= CIRCLE(").count(), 2);
        assert_eq!(text.matches("= CYLINDRICAL_SURFACE(").count(), 1);
        assert!(!text.contains("FACETED_BREP"));
        let mut dst = BRepStore::new();
        let id = read_step_solids(&text, &mut dst)?[0];
        assert!(validate_solid(&dst, id)?.is_closed_manifold);
        let angle = dst
            .solid_faces(id)?
            .iter()
            .find_map(|of| {
                let f = dst.face(of.id).ok()?;
                matches!(
                    f.surface.descriptor(),
                    Some(SurfaceDescriptor::Cylinder { .. })
                )
                .then(|| f.surface.domain().u.length())
            })
            .expect("cylindrical face");
        assert!((angle - sweep).abs() < 1e-9);
        let mesh = tessellate_solid(&dst, id, Default::default())?;
        let report = analyze_mesh_quality(&mesh, TOL);
        assert!(report.is_watertight, "{x},{y}");
        assert!(
            (report.signed_volume - volume).abs() < 1.,
            "{x},{y} {:?}",
            report.signed_volume
        );
    }
    Ok(())
}

#[test]
fn unsupported_notch_topologies_leave_the_inputs_valid() -> KernelResult<()> {
    for (x, y, z, r) in [
        (10., 5., 3., 2.), // partial depth
        (8., 5., -1., 2.), // tangent inside
        (5., 5., -1., 6.), // eight intersections
        (3., 4., -1., 5.), // exact corner hit
    ] {
        let mut s = BRepStore::new();
        let (a, b) = pair(&mut s, x, y, z, r)?;
        assert!(matches!(
            boolean_solids_exact(&mut s, a, b, Cut, TOL),
            Err(KernelError::UnsupportedOperation { .. })
        ));
        for id in [a, b] {
            assert!(validate_solid(&s, id)?.is_closed_manifold);
        }
    }
    Ok(())
}

#[test]
#[ignore = "manual release timing"]
fn side_cut_timings() -> KernelResult<()> {
    use std::{hint::black_box, time::Instant};
    for exact in [false, true] {
        let run = || -> KernelResult<()> {
            let mut s = BRepStore::new();
            let (a, b) = pair(&mut s, 10., 5., -1., 2.)?;
            if exact {
                black_box(boolean_solids_exact(&mut s, a, b, Cut, TOL)?);
            } else {
                black_box(boolean_solids_unified(
                    &mut s,
                    a,
                    b,
                    Cut,
                    Default::default(),
                    TOL,
                )?);
            }
            Ok(())
        };
        run()?;
        let mut samples = [0; 21];
        for value in &mut samples {
            let start = Instant::now();
            for _ in 0..5 {
                run()?;
            }
            *value = start.elapsed().as_nanos() / 5;
        }
        samples.sort_unstable();
        println!(
            "side cut with construction exact={exact} {} ns/op",
            samples[10]
        );
    }
    Ok(())
}
