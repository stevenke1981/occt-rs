//! General intersection curve and faceted boolean tests for cases outside
//! the exact orthogonal/coaxial kernel subset (Wave 10 Item 5).
use occt_rs::{
    BooleanOp, boolean_solids_exact, boolean_solids_unified,
    core::{KernelResult, ParamRange, TessellationParams, UvRange},
    geom::{
        Cylinder, CylinderPlaneIntersection, Plane, intersect_cylinder_plane,
        intersect_surfaces_march,
    },
    math::{Ax1, Ax3, Dir3, Point3, Tolerance, Trsf},
    mesh::analyze_mesh_quality,
    prim::{MakeBox, MakeCylinder},
    slice_solid_by_plane, split_solid_by_plane, tessellate_solid,
    topo::{BRepStore, validate_solid},
    transform_solid,
};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

const TOL: Tolerance = Tolerance::STANDARD;

#[test]
fn oblique_plane_intersection_ellipse_and_watertight_split() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let cyl_solid = MakeCylinder::new(Ax3::STANDARD, 3., 10.).build(&mut s)?;
    let oblique_normal = Dir3::try_new(0.5, 0.0, 1.0).expect("normal");
    let plane_origin = Point3::new(0., 0., 5.);
    let cyl = Cylinder::new(
        Ax3::STANDARD,
        3.,
        UvRange::new(ParamRange::try_new(0., TAU)?, ParamRange::try_new(0., 10.)?),
    )?;
    let plane_frame = Ax3::from_origin_and_z(plane_origin, oblique_normal);
    let plane = Plane::new(
        plane_frame,
        UvRange::new(
            ParamRange::try_new(-20., 20.)?,
            ParamRange::try_new(-20., 20.)?,
        ),
    );
    match intersect_cylinder_plane(&cyl, &plane, TOL) {
        CylinderPlaneIntersection::Ellipse(e) => {
            let expected_major = 3. / oblique_normal.dot(Dir3::Z).abs();
            assert!((e.minor_radius() - 3.).abs() < 1e-9);
            assert!((e.major_radius() - expected_major).abs() < 1e-9);
        }
        other => panic!("expected ellipse, got {other:?}"),
    }

    // The two clipping planes meet inside the stock.
    let box_a = MakeBox::new(Point3::ORIGIN, 10., 10., 10.).build(&mut s)?;
    let box_b = transform_solid(&mut s, box_a, &Trsf::rotation(Ax1::OY, FRAC_PI_4))?;
    let cut = boolean_solids_exact(&mut s, box_a, box_b, BooleanOp::Cut, TOL)?;
    assert_eq!(cut.len(), 1);
    assert!(validate_solid(&s, cut[0])?.is_closed_manifold);
    let mesh = tessellate_solid(&s, cut[0], Default::default())?;
    let volume = analyze_mesh_quality(&mesh, TOL).signed_volume;
    assert!((volume - 1000. * (2. - 2_f64.sqrt())).abs() < 1e-6);

    // Half-space split on cylinder with oblique plane produces two watertight halves summing to pi*r^2*h.
    let (neg, pos) = split_solid_by_plane(
        &mut s,
        cyl_solid,
        plane_origin,
        oblique_normal,
        TessellationParams::default(),
        TOL,
    )?;
    let m_neg = tessellate_solid(&s, neg.expect("neg half"), Default::default())?;
    let m_pos = tessellate_solid(&s, pos.expect("pos half"), Default::default())?;
    let qa_neg = analyze_mesh_quality(&m_neg, TOL.with_confusion(1e-4));
    let qa_pos = analyze_mesh_quality(&m_pos, TOL.with_confusion(1e-4));
    assert!(qa_neg.is_watertight && qa_pos.is_watertight);
    let expected = PI * 9. * 10.;
    let sum = qa_neg.signed_volume + qa_pos.signed_volume;
    assert!((sum - expected).abs() / expected < 0.02);

    // Cross-section contours lie on the oblique plane.
    let contours = slice_solid_by_plane(
        &s,
        cyl_solid,
        plane_origin,
        oblique_normal,
        TessellationParams::default(),
        TOL,
    )?;
    assert_eq!(contours.len(), 1);
    assert!(
        contours[0]
            .iter()
            .all(|p| { (*p - plane_origin).dot(oblique_normal.as_vec()).abs() < 1e-4 })
    );
    Ok(())
}

#[test]
fn cylinder_piercing_side_wall_cuts_exact_and_watertight_mesh() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let block = MakeBox::new(Point3::ORIGIN, 10., 10., 10.).build(&mut s)?;
    // Cylinder straddling x = 10 lateral face.
    let cutter = MakeCylinder::new(
        Ax3 {
            origin: Point3::new(10., 5., -1.),
            ..Ax3::STANDARD
        },
        2.,
        12.,
    )
    .build(&mut s)?;
    let exact = boolean_solids_exact(&mut s, block, cutter, BooleanOp::Cut, TOL)?;
    assert_eq!(exact.len(), 1);
    let exact_mesh = tessellate_solid(&s, exact[0], Default::default())?;
    let exact_report = analyze_mesh_quality(&exact_mesh, TOL.with_confusion(1e-4));
    assert!(exact_report.is_watertight);
    assert!((exact_report.signed_volume - (1000. - 20. * PI)).abs() < 1.);

    // Faceted Boolean removes a semicircular groove of radius 2 across height 10.
    let p_mesh = TessellationParams {
        linear_deflection: 0.05,
        angular_deflection: 0.15,
        min_subdivisions: 24,
        max_subdivisions: 64,
    };
    let res = boolean_solids_unified(&mut s, block, cutter, BooleanOp::Cut, p_mesh, TOL)?;
    let m = tessellate_solid(&s, res, Default::default())?;
    let qa = analyze_mesh_quality(&m, TOL.with_confusion(1e-4));
    assert!(
        qa.is_watertight,
        "boundary={} non_manifold={} vol={}",
        qa.boundary_edges, qa.non_manifold_edges, qa.signed_volume
    );
    let expected = 1000. - 0.5 * PI * 4. * 10.;
    assert!(
        (qa.signed_volume - expected).abs() / expected < 0.02,
        "vol={} expected={expected}",
        qa.signed_volume
    );
    Ok(())
}

#[test]
fn non_coaxial_cylinders_march_intersection_and_faceted_boolean() -> KernelResult<()> {
    // Two orthogonal intersecting cylinders of radius 2 along Z and X.
    let uv = UvRange::new(ParamRange::try_new(0., TAU)?, ParamRange::try_new(-5., 5.)?);
    let cz = Cylinder::new(Ax3::STANDARD, 2., uv)?;
    let cx = Cylinder::new(
        Ax3::try_from_origin_z_x(Point3::ORIGIN, Dir3::X, Dir3::Y).expect("x"),
        2.,
        uv,
    )?;
    // Start at a transverse point on the Steinmetz intersection (x=1, y=sqrt(3), z=1)
    // since (0, 2, 0) is a singular self-crossing where both normals equal +Y.
    let seed = Point3::new(1., 3.0_f64.sqrt(), 1.);
    let curve = intersect_surfaces_march(&cz, &cx, seed, 0.25, 80, TOL)?;
    assert!(curve.len() >= 16, "march yielded only {} pts", curve.len());
    for p in &curve {
        // Every marched point lies on both x^2 + y^2 = 4 and y^2 + z^2 = 4.
        let r_z = p.x.hypot(p.y);
        let r_x = p.y.hypot(p.z);
        assert!((r_z - 2.).abs() < 1e-4, "off Z cylinder: {p:?}");
        assert!((r_x - 2.).abs() < 1e-4, "off X cylinder: {p:?}");
    }

    // Equal-height parallel non-coaxial cylinders are now handled exactly by round::eccentric.
    let mut s = BRepStore::new();
    let a = MakeCylinder::new(Ax3::STANDARD, 3., 10.).build(&mut s)?;
    let b = MakeCylinder::new(
        Ax3 {
            origin: Point3::new(2., 0., 0.),
            ..Ax3::STANDARD
        },
        3.,
        10.,
    )
    .build(&mut s)?;
    let fused = boolean_solids_exact(&mut s, a, b, BooleanOp::Fuse, TOL)?;
    assert_eq!(fused.len(), 1);
    assert!(validate_solid(&s, fused[0])?.is_closed_manifold);
    let r = 3.0_f64;
    let d = 2.0_f64;
    let lens = 2.0 * r * r * (d / (2.0 * r)).acos() - 0.5 * d * (4.0 * r * r - d * d).sqrt();
    let expected_fuse = 10.0 * (2.0 * PI * r * r - lens);
    let fused_qa = analyze_mesh_quality(
        &tessellate_solid(&s, fused[0], Default::default())?,
        TOL.with_confusion(1e-4),
    );
    assert!(fused_qa.is_watertight);
    assert!((fused_qa.signed_volume - expected_fuse).abs() / expected_fuse < 0.02);

    // Orthogonal crossing cylinders have a Steinmetz volume of 16/3 * r^3.
    let c1 = MakeCylinder::new(
        Ax3 {
            origin: Point3::new(0., 0., -5.),
            ..Ax3::STANDARD
        },
        2.,
        10.,
    )
    .build(&mut s)?;
    let c2 = transform_solid(&mut s, c1, &Trsf::rotation(Ax1::OY, FRAC_PI_2))?;
    let intersection = boolean_solids_exact(&mut s, c1, c2, BooleanOp::Common, TOL)?;
    assert_eq!(intersection.len(), 1);
    assert!(validate_solid(&s, intersection[0])?.is_closed_manifold);
    let common = boolean_solids_unified(
        &mut s,
        c1,
        c2,
        BooleanOp::Common,
        TessellationParams {
            linear_deflection: 0.05,
            angular_deflection: 0.2,
            min_subdivisions: 24,
            max_subdivisions: 64,
        },
        TOL,
    )?;
    let m = tessellate_solid(&s, common, Default::default())?;
    let qa = analyze_mesh_quality(&m, TOL.with_confusion(1e-4));
    assert!(
        qa.is_watertight,
        "boundary={} non_manifold={} vol={}",
        qa.boundary_edges, qa.non_manifold_edges, qa.signed_volume
    );
    let steinmetz = (16. / 3.) * 8.;
    assert!(
        (qa.signed_volume - steinmetz).abs() / steinmetz < 0.05,
        "vol={} expected={steinmetz}",
        qa.signed_volume
    );
    Ok(())
}
