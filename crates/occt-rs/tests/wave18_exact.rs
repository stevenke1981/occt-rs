//! Wave 18 tests: exact oblique-plane mitered cylinders (preserving analytic
//! `ELLIPSE` seams) and unequal-radius / skew-axis cylinder intersection marching.
use occt_rs::{
    BooleanOp::{Common, Cut},
    boolean_solids_exact,
    core::{KernelResult, ParamRange, TessellationParams, UvRange},
    geom::{Cylinder, intersect_surfaces_march},
    io::{read_step_solids, write_step_solids},
    math::{Ax1, Ax3, Dir3, Point3, Tolerance, Trsf, Vec3},
    mesh::{analyze_mesh_quality, compute_mass_properties},
    prim::{MakeBox, MakeCylinder},
    tessellate_solid,
    topo::{BRepStore, validate_solid, validate_solid_geometry},
    transform_solid,
};
use std::f64::consts::{FRAC_PI_4, PI, TAU};

const TOL: Tolerance = Tolerance::STANDARD;

#[test]
fn oblique_mitered_cylinder_preserves_analytic_ellipse_and_volume() -> KernelResult<()> {
    for (tilt, z_cut) in [(FRAC_PI_4, 5.0_f64), (0.5_f64, 6.0_f64)] {
        let mut s = BRepStore::new();
        let cyl = MakeCylinder::new(Ax3::STANDARD, 2., 12.).build(&mut s)?;
        let raw_box = MakeBox::new(Point3::new(0., -15., -15.), 30., 30., 30.).build(&mut s)?;
        // Cutter plane passes through (0, 0, z_cut) tilting around Y.
        let tr =
            Trsf::translation(Vec3::new(0., 0., z_cut)).compose(&Trsf::rotation(Ax1::OY, -tilt));
        let cutter = transform_solid(&mut s, raw_box, &tr)?;
        let full_vol = PI * 4. * 12.;
        let lower_expected = PI * 4. * z_cut;
        let upper_expected = full_vol - lower_expected;

        let cut = boolean_solids_exact(&mut s, cyl, cutter, Cut, TOL)?;
        let common = boolean_solids_exact(&mut s, cyl, cutter, Common, TOL)?;
        let common_rev = boolean_solids_exact(&mut s, cutter, cyl, Common, TOL)?;
        assert_eq!(cut.len(), 1);
        assert_eq!(common.len(), 1);
        assert_eq!(common_rev.len(), 1);

        let params = TessellationParams {
            min_subdivisions: 64,
            ..Default::default()
        };
        for (ids, exp) in [(&cut, lower_expected), (&common, upper_expected)] {
            let step = write_step_solids(&s, ids, "miter_cyl")?;
            assert!(!step.contains("FACETED_BREP"));
            assert_eq!(step.matches("= ELLIPSE(").count(), 2);
            let mut dst = BRepStore::new();
            let loaded = read_step_solids(&step, &mut dst)?;
            assert_eq!(loaded.len(), 1);
            assert!(validate_solid(&dst, loaded[0])?.is_closed_manifold);
            validate_solid_geometry(&dst, loaded[0], TOL)?;
            let mesh = tessellate_solid(&dst, loaded[0], params)?;
            let qa = analyze_mesh_quality(&mesh, TOL);
            assert!(qa.is_watertight, "tilt={tilt} {qa:?}");
            let props = compute_mass_properties(&mesh)?;
            assert!(
                (props.volume - exp).abs() / exp < 0.01,
                "tilt={tilt} vol={} exp={exp}",
                props.volume
            );
        }
    }
    Ok(())
}

#[test]
fn unequal_radius_and_skew_cylinder_intersection_marching() -> KernelResult<()> {
    let uv = UvRange::new(ParamRange::try_new(0., TAU)?, ParamRange::try_new(-8., 8.)?);
    let cz = Cylinder::new(Ax3::STANDARD, 3., uv)?;
    // Case 1: Orthogonal unequal radii (r1=3 along Z, r2=1.5 along X).
    let cx = Cylinder::new(
        Ax3::try_from_origin_z_x(Point3::ORIGIN, Dir3::X, Dir3::Y).expect("x frame"),
        1.5,
        uv,
    )?;
    let seed1 = Point3::new(3., 0., 1.5);
    let c1 = intersect_surfaces_march(&cz, &cx, seed1, 0.2, 120, TOL)?;
    assert!(c1.len() >= 16, "unequal march too short: {}", c1.len());
    for p in &c1 {
        assert!((p.x.hypot(p.y) - 3.).abs() < 1e-4, "off Z cyl: {p:?}");
        assert!((p.y.hypot(p.z) - 1.5).abs() < 1e-4, "off X cyl: {p:?}");
    }

    // Case 2: Skew-axis intersecting cylinders (offset along Y by 1.0, r1=3, r2=1.5).
    let skew = Cylinder::new(
        Ax3::try_from_origin_z_x(Point3::new(0., 1.0, 0.), Dir3::X, Dir3::Y).expect("skew frame"),
        1.5,
        uv,
    )?;
    let y0 = 1.0_f64;
    let x0 = (9.0_f64 - y0 * y0).sqrt();
    let seed2 = Point3::new(x0, y0, 1.5);
    let c2 = intersect_surfaces_march(&cz, &skew, seed2, 0.2, 120, TOL)?;
    assert!(c2.len() >= 16, "skew march too short: {}", c2.len());
    for p in &c2 {
        assert!((p.x.hypot(p.y) - 3.).abs() < 1e-4, "off Z cyl: {p:?}");
        assert!(
            ((p.y - 1.0).hypot(p.z) - 1.5).abs() < 1e-4,
            "off skew cyl: {p:?}"
        );
    }
    Ok(())
}
