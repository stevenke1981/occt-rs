use std::f64::consts::{FRAC_PI_2, PI};

use occt_rs::bo::unify_same_domain;
use occt_rs::core::TessellationParams;
use occt_rs::io::{SvgOptions, ViewDir, read_step_solid, render_mesh_svg, write_step_solid};
use occt_rs::math::{Ax1, Ax3, Dir3, Point3, Tolerance, Trsf, Vec3};
use occt_rs::mesh::{analyze_mesh_quality, contour_area_2d};
use occt_rs::prim::{
    MakeBox, MakeCone, MakeCylinder, MakeFilletPrism, MakePlateWithHoles, MakeSphere, MakeTorus,
};
use occt_rs::topo::{BRepStore, validate_solid};
use occt_rs::{
    BooleanOp, boolean_solids, slice_solid_by_plane, solid_analytic_properties, solid_distance,
    solid_mass_properties, tessellate_solid, transform_solid,
};

#[test]
fn wave6_analytic_gprop_matches_mesh_integration() {
    let mut store = BRepStore::new();
    let params = TessellationParams::default();

    let b = MakeBox::new(Point3::new(1.0, 2.0, -1.0), 3.0, 4.0, 5.0)
        .build(&mut store)
        .expect("box");
    let b_rot = transform_solid(
        &mut store,
        b,
        &Trsf::rotation(Ax1::OY, FRAC_PI_2 * 0.5).compose(&Trsf::rotation(Ax1::OZ, 0.7)),
    )
    .expect("rot box");
    let cyl = MakeCylinder::new(Ax3::STANDARD, 3.0, 8.0)
        .build(&mut store)
        .expect("cyl");
    let frustum = MakeCone::new(Ax3::STANDARD, 4.0, 2.0, 6.0)
        .build(&mut store)
        .expect("frustum");
    let apex = MakeCone::new(Ax3::STANDARD, 3.0, 0.0, 5.0)
        .build(&mut store)
        .expect("apex");
    let sph = MakeSphere::new(Point3::new(1.0, -1.0, 2.0), 2.5)
        .build(&mut store)
        .expect("sphere");
    let tor = MakeTorus::new(Ax3::STANDARD, 5.0, 1.2)
        .build(&mut store)
        .expect("torus");

    for (label, sid, rel_tol) in [
        ("box", b, 1e-9),
        ("rot_box", b_rot, 1e-9),
        ("cyl", cyl, 0.02),
        ("frustum", frustum, 0.02),
        ("apex", apex, 0.02),
        ("sphere", sph, 0.03),
        ("torus", tor, 0.04),
    ] {
        let exact = solid_analytic_properties(&store, sid)
            .expect("analytic ok")
            .unwrap_or_else(|| panic!("{label} should have analytic props"));
        let approx = solid_mass_properties(&store, sid, params).expect("mesh props");
        assert!(
            (exact.volume - approx.volume).abs() / exact.volume < rel_tol,
            "{label} volume: exact={} approx={}",
            exact.volume,
            approx.volume
        );
        assert!(
            (exact.surface_area - approx.surface_area).abs() / exact.surface_area < rel_tol,
            "{label} area: exact={} approx={}",
            exact.surface_area,
            approx.surface_area
        );
        assert!(
            exact.centroid.distance(approx.centroid) < 1e-2,
            "{label} centroid mismatch"
        );
        if label == "box" || label == "rot_box" {
            for i in 0..3 {
                for j in 0..3 {
                    assert!((exact.inertia[i][j] - approx.inertia[i][j]).abs() < 1e-7);
                }
            }
        }
    }
}

#[test]
fn wave6_fillet_l_shape_bolt_plate_unify_slice_distance_and_svg() {
    let mut store = BRepStore::new();
    let params = TessellationParams::default();

    // 1. Filleted L-shape prism (5 convex + 1 concave corner = 6 cylinder walls)
    let l_shape = [
        [0.0, 0.0],
        [6.0, 0.0],
        [6.0, 2.0],
        [2.0, 2.0],
        [2.0, 6.0],
        [0.0, 6.0],
    ];
    let r = 0.4;
    let h = 3.0;
    let fillet = MakeFilletPrism::new(&l_shape, h, r)
        .build(&mut store)
        .expect("fillet prism");
    let f_mesh = tessellate_solid(&store, fillet, params).expect("f mesh");
    let f_qa = analyze_mesh_quality(&f_mesh, Tolerance::STANDARD.with_confusion(1e-4));
    assert!(
        f_qa.is_watertight,
        "fillet prism boundary={} nm={}",
        f_qa.boundary_edges, f_qa.non_manifold_edges
    );
    // Exact area: base L (6*2 + 2*4 = 20) - 5 convex fillets + 1 concave fillet = 20 - 4*r^2*(1 - pi/4).
    let expected_area = 20.0 - 4.0 * r * r * (1.0 - PI / 4.0);
    let expected_vol = expected_area * h;
    assert!(
        (f_qa.signed_volume - expected_vol).abs() / expected_vol < 0.02,
        "fillet vol={} expected={expected_vol}",
        f_qa.signed_volume
    );
    let f_svg = render_mesh_svg(&f_mesh, ViewDir::Iso, SvgOptions::default()).expect("fillet svg");
    assert!(f_svg.starts_with("<svg ") && f_svg.trim_end().ends_with("</svg>"));

    // 2. Bolt plate exact volume, watertightness, STEP round-trip, and slice returning 5 loops
    let (dx, dy, dz, inset, hr) = (10.0, 8.0, 2.0, 1.5, 0.8);
    let plate = MakePlateWithHoles::bolt_plate(dx, dy, dz, inset, hr)
        .build(&mut store)
        .expect("bolt plate");
    let p_step = write_step_solid(&store, plate, "bolt_plate").expect("plate step");
    assert!(p_step.contains("PLANE"));
    assert!(p_step.contains("CYLINDRICAL_SURFACE"));
    assert!(p_step.contains("FACE_BOUND"));
    let mut dst = BRepStore::new();
    let p_loaded = read_step_solid(&p_step, &mut dst).expect("read bolt plate");
    let p_mesh = tessellate_solid(&dst, p_loaded, params).expect("plate mesh");
    let p_qa = analyze_mesh_quality(&p_mesh, Tolerance::STANDARD.with_confusion(1e-4));
    assert!(
        p_qa.is_watertight,
        "plate boundary={} nm={}",
        p_qa.boundary_edges, p_qa.non_manifold_edges
    );
    let expected_plate_vol = dx * dy * dz - 4.0 * PI * hr * hr * dz;
    assert!(
        (p_qa.signed_volume - expected_plate_vol).abs() / expected_plate_vol < 0.02,
        "plate vol={} expected={expected_plate_vol}",
        p_qa.signed_volume
    );
    let loops = slice_solid_by_plane(
        &dst,
        p_loaded,
        Point3::new(0.0, 0.0, 1.0),
        Dir3::Z,
        params,
        Tolerance::STANDARD,
    )
    .expect("slice");
    assert_eq!(loops.len(), 5);
    let max_area = loops
        .iter()
        .map(|lp| contour_area_2d(lp, Dir3::Z))
        .fold(0.0_f64, f64::max);
    assert!((max_area - dx * dy).abs() < 1e-4);
    assert!(
        solid_analytic_properties(&dst, p_loaded)
            .expect("ok")
            .is_none()
    );

    // 3. UnifySameDomain on fused boxes collapses back to 6 faces / 12 edges / 8 verts
    let a = MakeBox::new(Point3::ORIGIN, 2.0, 2.0, 2.0)
        .build(&mut store)
        .expect("a");
    let b = MakeBox::new(Point3::new(1.0, 0.0, 0.0), 2.0, 2.0, 2.0)
        .build(&mut store)
        .expect("b");
    let fused = boolean_solids(
        &mut store,
        a,
        b,
        BooleanOp::Fuse,
        params,
        Tolerance::STANDARD,
    )
    .expect("fuse");
    let unified = unify_same_domain(&mut store, fused, Tolerance::STANDARD).expect("unify");
    let rep = validate_solid(&store, unified).expect("unified rep");
    assert!(rep.is_closed_manifold);
    assert_eq!(rep.face_count, 6);
    assert_eq!(rep.edge_count, 12);
    assert_eq!(rep.vertex_count, 8);

    // 4. Distance between separated boxes
    let far =
        transform_solid(&mut store, a, &Trsf::translation(Vec3::new(5.0, 0.0, 0.0))).expect("far");
    let (pa, pb, dist) = solid_distance(&store, a, far, params).expect("dist");
    assert!((dist - 3.0).abs() < 1e-9, "dist={dist}");
    assert!((pa.x - 2.0).abs() < 1e-9 && (pb.x - 5.0).abs() < 1e-9);
}
