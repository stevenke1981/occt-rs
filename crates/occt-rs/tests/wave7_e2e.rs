use std::f64::consts::PI;

use occt_rs::core::TessellationParams;
use occt_rs::io::{
    SvgOptions, ViewDir, read_iges_curves, read_ply, read_step_solid, render_mesh_svg,
    write_dxf_contours, write_iges_solid_wireframe, write_ply_binary, write_step_solid,
};
use occt_rs::math::{Ax3, Dir3, Point3, Quaternion, Tolerance};
use occt_rs::mesh::{analyze_mesh_quality, subdivide_mesh_midpoint};
use occt_rs::prim::{MakeBox, MakeHelixSweep, MakeHollowCylinder};
use occt_rs::topo::{BRepStore, clone_solid, validate_solid};
use occt_rs::{
    BooleanOp, boolean_solids_unified, pick_solid, principal_properties, slice_solid_by_plane,
    solid_analytic_properties, solid_mass_properties, split_solid_by_plane, tessellate_solid,
    transform_solid,
};

#[test]
fn wave7_quaternion_principal_props_and_picking() {
    let mut store = BRepStore::new();
    let params = TessellationParams::default();

    let box_s = MakeBox::new(Point3::ORIGIN, 2.0, 4.0, 6.0)
        .build(&mut store)
        .expect("box");
    let q = Quaternion::from_axis_angle(Dir3::try_new(1.0, 1.0, 0.0).expect("axis"), 0.65);
    let rot_box = transform_solid(&mut store, box_s, &q.to_trsf()).expect("rot box");

    let exact = solid_analytic_properties(&store, rot_box)
        .expect("ok")
        .expect("analytic");
    let princ = principal_properties(&exact);
    // Box (a=2, b=4, c=6, V=48): I_min=V*(4+16)/12=80, I_mid=V*(4+36)/12=160, I_max=V*(16+36)/12=208.
    assert!((princ.moments[0] - 80.0).abs() < 1e-9);
    assert!((princ.moments[1] - 160.0).abs() < 1e-9);
    assert!((princ.moments[2] - 208.0).abs() < 1e-9);
    assert!((princ.radii_of_gyration[0] - (80.0_f64 / 48.0).sqrt()).abs() < 1e-9);

    let hit = pick_solid(&store, box_s, Point3::new(-5.0, 2.0, 3.0), Dir3::X, params)
        .expect("pick ok")
        .expect("hit");
    assert!((hit.distance - 5.0).abs() < 1e-9);
    assert!(hit.point.distance(Point3::new(0.0, 2.0, 3.0)) < 1e-9);
}

#[test]
fn wave7_hollow_cyl_spring_split_unify_ply_dxf_iges_and_hlr() {
    let mut store = BRepStore::new();
    let params = TessellationParams::default();

    // 1. Hollow cylinder: exact volume, watertight, STEP round-trip, DXF slice (2 loops)
    let (r_out, r_in, h) = (4.0, 2.0, 5.0);
    let tube = MakeHollowCylinder::new(Ax3::STANDARD, r_out, r_in, h)
        .build(&mut store)
        .expect("tube");
    let t_mesh = tessellate_solid(&store, tube, params).expect("tube mesh");
    let t_qa = analyze_mesh_quality(&t_mesh, Tolerance::STANDARD.with_confusion(1e-4));
    assert!(t_qa.is_watertight, "tube boundary={}", t_qa.boundary_edges);
    let expected_tube = PI * (r_out * r_out - r_in * r_in) * h;
    assert!((t_qa.signed_volume - expected_tube).abs() / expected_tube < 0.03);

    let t_step = write_step_solid(&store, tube, "tube").expect("tube step");
    let mut dst = BRepStore::new();
    let loaded_tube = read_step_solid(&t_step, &mut dst).expect("read tube");
    assert!(
        validate_solid(&dst, loaded_tube)
            .expect("v")
            .is_closed_manifold
    );

    let loops = slice_solid_by_plane(
        &dst,
        loaded_tube,
        Point3::new(0.0, 0.0, 2.5),
        Dir3::Z,
        params,
        Tolerance::STANDARD,
    )
    .expect("slice tube");
    assert_eq!(loops.len(), 2);
    let dxf = write_dxf_contours(&loops, true).expect("dxf");
    assert_eq!(dxf.matches("0\nPOLYLINE\n").count(), 2);

    // 2. Helical spring: watertight + PLY binary round-trip + midpoint subdivision
    let spring = MakeHelixSweep::new(3.0, 0.35, 1.2, 2.0)
        .with_resolution(6, 10)
        .build(&mut store)
        .expect("spring");
    let s_mesh = tessellate_solid(&store, spring, params).expect("spring mesh");
    let s_qa = analyze_mesh_quality(&s_mesh, Tolerance::STANDARD.with_confusion(1e-4));
    assert!(
        s_qa.is_watertight,
        "spring boundary={}",
        s_qa.boundary_edges
    );
    let ply_bytes = write_ply_binary(&s_mesh).expect("ply");
    let ply_rt = read_ply(&ply_bytes).expect("read ply");
    assert_eq!(ply_rt.triangle_count(), s_mesh.triangle_count());
    let sub = subdivide_mesh_midpoint(&s_mesh);
    assert_eq!(sub.triangle_count(), s_mesh.triangle_count() * 4);

    // 3. Solid split by plane + unified boolean + clone_solid
    let a = MakeBox::new(Point3::ORIGIN, 4.0, 2.0, 2.0)
        .build(&mut store)
        .expect("a");
    let b = MakeBox::new(Point3::new(2.0, 0.0, 0.0), 4.0, 2.0, 2.0)
        .build(&mut store)
        .expect("b");
    let fused = boolean_solids_unified(
        &mut store,
        a,
        b,
        BooleanOp::Fuse,
        params,
        Tolerance::STANDARD,
    )
    .expect("fused uni");
    let f_rep = validate_solid(&store, fused).expect("f rep");
    assert_eq!(f_rep.face_count, 6);
    let copied = clone_solid(&mut store, fused).expect("clone");
    let (above, below) = split_solid_by_plane(
        &mut store,
        copied,
        Point3::new(2.5, 0.0, 0.0),
        Dir3::X,
        params,
        Tolerance::STANDARD,
    )
    .expect("split");
    let va = solid_mass_properties(&store, above.expect("above"), params)
        .expect("va")
        .volume;
    let vb = solid_mass_properties(&store, below.expect("below"), params)
        .expect("vb")
        .volume;
    assert!((va + vb - 24.0).abs() < 1e-4, "va={va} vb={vb}");

    // 4. IGES solid wireframe (12 lines for a box) & dashed HLR SVG hidden lines
    let iges = write_iges_solid_wireframe(&store, a).expect("iges wire");
    assert!(iges.lines().all(|l| l.len() == 80));
    assert_eq!(read_iges_curves(&iges).expect("read iges").len(), 12);

    let a_mesh = tessellate_solid(&store, a, params).expect("a mesh");
    let svg = render_mesh_svg(
        &a_mesh,
        ViewDir::Iso,
        SvgOptions {
            show_hidden_lines: true,
            ..SvgOptions::default()
        },
    )
    .expect("hlr svg");
    assert!(svg.contains("stroke-dasharray=\"4 3\""));
}
