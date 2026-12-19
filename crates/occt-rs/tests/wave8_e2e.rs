use std::f64::consts::PI;

use occt_rs::core::TessellationParams;
use occt_rs::io::{read_step_solid, write_gltf_assembly, write_step_assembly, write_step_solid};
use occt_rs::math::{Ax3, Dir3, Point3, Tolerance, Trsf, Vec3};
use occt_rs::mesh::analyze_mesh_quality;
use occt_rs::prim::{MakeBox, MakeFlange, MakeHexNut};
use occt_rs::topo::{Assembly, AssemblyNode, BRepStore, ColorRgb, validate_solid};
use occt_rs::{check_solids_interference, solid_deviation, tessellate_solid, transform_solid};

#[test]
fn wave8_trsf_frame_to_frame_flange_nut_assembly_and_exports() {
    let mut store = BRepStore::new();
    let params = TessellationParams::default();

    // 1. Frame-to-frame alignment (gp_Trsf::SetDisplacement)
    let src = Ax3::STANDARD;
    let dst =
        Ax3::try_from_origin_z_x(Point3::new(3.0, -2.0, 5.0), Dir3::X, Dir3::Y).expect("dst frame");
    let t = Trsf::from_ax3_to_ax3(src, dst);
    assert!(
        t.apply_point(Point3::new(1.0, 0.0, 0.0))
            .distance(dst.to_world_point(1.0, 0.0, 0.0))
            < 1e-12
    );

    // 2. MakeFlange exact volume, watertightness, STEP round-trip
    let (r_out, r_in, thick, bcd_r, bolt_n, bolt_r) = (6.0, 2.0, 1.0, 4.0, 6usize, 0.5);
    let flange = MakeFlange::new(r_out, r_in, thick, bcd_r, bolt_n, bolt_r)
        .build(&mut store)
        .expect("flange");
    let f_mesh = tessellate_solid(&store, flange, params).expect("flange mesh");
    let f_qa = analyze_mesh_quality(&f_mesh, Tolerance::STANDARD.with_confusion(1e-4));
    assert!(
        f_qa.is_watertight,
        "flange boundary={} nm={}",
        f_qa.boundary_edges, f_qa.non_manifold_edges
    );
    let expected_flange_vol =
        PI * (r_out * r_out - r_in * r_in - (bolt_n as f64) * bolt_r * bolt_r) * thick;
    assert!(
        (f_qa.signed_volume - expected_flange_vol).abs() / expected_flange_vol < 0.03,
        "flange vol={} expected={expected_flange_vol}",
        f_qa.signed_volume
    );
    let f_step = write_step_solid(&store, flange, "flange").expect("f step");
    let mut dst_store = BRepStore::new();
    let f_loaded = read_step_solid(&f_step, &mut dst_store).expect("read flange");
    assert!(
        validate_solid(&dst_store, f_loaded)
            .expect("v")
            .is_closed_manifold
    );

    // 3. MakeHexNut exact volume & watertightness
    let (flat, nut_h, bore_r) = (2.0, 1.0, 0.5);
    let nut = MakeHexNut::new(Point3::ORIGIN, flat, nut_h, bore_r)
        .build(&mut store)
        .expect("nut");
    let n_mesh = tessellate_solid(&store, nut, params).expect("nut mesh");
    let n_qa = analyze_mesh_quality(&n_mesh, Tolerance::STANDARD.with_confusion(1e-4));
    assert!(n_qa.is_watertight, "nut boundary={}", n_qa.boundary_edges);
    let hex_area = 0.5 * 3.0_f64.sqrt() * flat * flat;
    let expected_nut_vol = (hex_area - PI * bore_r * bore_r) * nut_h;
    assert!(
        (n_qa.signed_volume - expected_nut_vol).abs() / expected_nut_vol < 0.03,
        "nut vol={} expected={expected_nut_vol}",
        n_qa.signed_volume
    );

    // 4. Hierarchical Assembly -> STEP AP214 assembly + glTF 2.0 multi-part export
    let mut asm = Assembly::new("flange_unit");
    asm.add_node(AssemblyNode::part("flange", flange, Trsf::IDENTITY).with_color(ColorRgb::STEEL));
    asm.add_node(
        AssemblyNode::part(
            "nut_0",
            nut,
            Trsf::translation(Vec3::new(bcd_r, 0.0, thick)),
        )
        .with_color(ColorRgb::BRASS),
    );
    let step_asm = write_step_assembly(&mut store, &asm).expect("step asm");
    assert!(step_asm.contains("NEXT_ASSEMBLY_USAGE_OCCURRENCE"));
    assert!(step_asm.contains("COLOUR_RGB"));
    assert_eq!(step_asm.matches("= MANIFOLD_SOLID_BREP(").count(), 2);

    let gltf = write_gltf_assembly(&[
        ("flange", &f_mesh, Some([0.72, 0.76, 0.82])),
        ("nut_0", &n_mesh, Some([0.85, 0.68, 0.25])),
    ])
    .expect("gltf asm");
    assert!(gltf.contains(r#""version":"2.0""#));
    assert!(gltf.contains(r#""flange""#) && gltf.contains(r#""nut_0""#));

    // 5. Interference & deviation checks
    let b1 = MakeBox::new(Point3::ORIGIN, 2.0, 2.0, 2.0)
        .build(&mut store)
        .expect("b1");
    let b_hit = transform_solid(&mut store, b1, &Trsf::translation(Vec3::new(1.0, 0.0, 0.0)))
        .expect("b hit");
    let b_far = transform_solid(&mut store, b1, &Trsf::translation(Vec3::new(5.0, 0.0, 0.0)))
        .expect("b far");
    assert!(
        check_solids_interference(&store, b1, b_hit, params, Tolerance::STANDARD).expect("hit")
    );
    assert!(
        !check_solids_interference(&store, b1, b_far, params, Tolerance::STANDARD).expect("miss")
    );
    let (mean_d, max_d) = solid_deviation(&store, b1, b_far, params).expect("dev");
    assert!(mean_d > 3.0 && max_d >= 5.0 - 1e-6);
}
