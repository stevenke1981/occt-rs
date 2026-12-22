//! Wave 25 tests: STEP AP203/AP214/AP242 protocol metadata, shared headers, readers,
//! assemblies, faceted export, and CLI `--protocol` conversion/Boolean flags.
use std::path::PathBuf;

use occt_rs::{
    core::{KernelError, KernelResult, TriangleMesh},
    io::{
        StepLengthUnit, StepProtocol, parse_step, read_step_assembly, read_step_faceted_mesh,
        read_step_solids, write_step_assembly_with_attributes_in_unit_and_protocol,
        write_step_from_mesh_with_protocol, write_step_solid_with_protocol,
        write_step_solids_in_unit_with_protocol,
    },
    math::{Point3, Trsf, Vec3},
    prim::MakeBox,
    solid_analytic_properties,
    topo::{Assembly, AssemblyNode, BRepStore, ColorRgb, validate_solid},
};

fn missing_props() -> KernelError {
    KernelError::InvalidTopology {
        detail: "missing analytic mass properties".into(),
    }
}

fn temp_step(tag: &str) -> PathBuf {
    let nanos = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_nanos())
        .unwrap_or(0);
    let mut path = std::env::temp_dir();
    path.push(format!(
        "occt_rs_wave25_{}_{}_{}.step",
        std::process::id(),
        nanos,
        tag
    ));
    path
}

#[test]
fn protocol_aliases_and_schema_detection() {
    assert_eq!(
        "ap203".parse::<StepProtocol>().ok(),
        Some(StepProtocol::Ap203)
    );
    assert_eq!(
        "AP203IS".parse::<StepProtocol>().ok(),
        Some(StepProtocol::Ap203)
    );
    assert_eq!(
        "automotive_design".parse::<StepProtocol>().ok(),
        Some(StepProtocol::Ap214)
    );
    assert_eq!(
        "AP242DIS".parse::<StepProtocol>().ok(),
        Some(StepProtocol::Ap242)
    );
    assert_eq!(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF"
            .parse::<StepProtocol>()
            .ok(),
        Some(StepProtocol::Ap242)
    );
    assert!("ap999".parse::<StepProtocol>().is_err());
    assert_eq!(StepProtocol::default(), StepProtocol::Ap214);
    assert_eq!(StepProtocol::Ap203.to_string(), "AP203");
    assert_eq!(StepProtocol::Ap242.to_string(), "AP242");

    assert_eq!(
        StepProtocol::from_file_schema("('CONFIG_CONTROL_DESIGN')"),
        Some(StepProtocol::Ap203)
    );
    assert_eq!(
        StepProtocol::from_file_schema("('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }')"),
        Some(StepProtocol::Ap214)
    );
    assert_eq!(
        StepProtocol::from_file_schema(
            "('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF {1 0 10303 442 1 1 4 }')"
        ),
        Some(StepProtocol::Ap242)
    );
    assert_eq!(StepProtocol::from_file_schema("('UNKNOWN_SCHEMA')"), None);
}

#[test]
fn analytic_and_faceted_writers_emit_each_protocol() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let solid = MakeBox::new(Point3::ORIGIN, 2.0, 3.0, 4.0).build(&mut store)?;
    let mesh = TriangleMesh {
        positions: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(0.0, 0.0, 1.0),
        ],
        normals: vec![Vec3::Z; 4],
        indices: vec![[0, 2, 1], [0, 1, 3], [1, 2, 3], [0, 3, 2]],
    };

    for protocol in [
        StepProtocol::Ap203,
        StepProtocol::Ap214,
        StepProtocol::Ap242,
    ] {
        let text = write_step_solid_with_protocol(&store, solid, "box's model", protocol)?;
        assert!(text.contains(protocol.file_schema()));
        assert!(text.contains(&format!(
            "APPLICATION_CONTEXT('{}')",
            protocol.application_context()
        )));
        assert!(text.contains(&format!(
            "APPLICATION_PROTOCOL_DEFINITION('international standard','{}',{},#",
            protocol.application_protocol(),
            protocol.application_year()
        )));
        let doc = parse_step(&text)?;
        assert_eq!(doc.protocol(), Some(protocol));

        let mut loaded = BRepStore::new();
        let ids = read_step_solids(&text, &mut loaded)?;
        assert_eq!(ids.len(), 1);
        let report = validate_solid(&loaded, ids[0])?;
        assert!(report.is_closed_manifold);
        let props = solid_analytic_properties(&loaded, ids[0])?.ok_or_else(missing_props)?;
        assert!((props.volume - 24.0).abs() < 1e-9);
        assert!((props.surface_area - 52.0).abs() < 1e-9);
        assert!(props.centroid.distance(Point3::new(1.0, 1.5, 2.0)) < 1e-9);

        let faceted = write_step_from_mesh_with_protocol(&mesh, "mesh's model", protocol)?;
        let faceted_doc = parse_step(&faceted)?;
        assert_eq!(faceted_doc.protocol(), Some(protocol));
        let loaded_mesh = read_step_faceted_mesh(&faceted)?;
        assert_eq!(loaded_mesh.positions.len(), 12);
        assert_eq!(loaded_mesh.triangle_count(), 4);
    }
    Ok(())
}

#[test]
fn assembly_protocol_and_unit_round_trip() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let solid = MakeBox::new(Point3::ORIGIN, 2.0, 3.0, 4.0).build(&mut store)?;
    let mut assembly = Assembly::new("proto's assembly");
    assembly.add_node(
        AssemblyNode::part("part's body", solid, Trsf::IDENTITY).with_color(ColorRgb::BRASS),
    );

    for protocol in [
        StepProtocol::Ap203,
        StepProtocol::Ap214,
        StepProtocol::Ap242,
    ] {
        let text = write_step_assembly_with_attributes_in_unit_and_protocol(
            &store,
            &assembly,
            &Default::default(),
            StepLengthUnit::Inch,
            protocol,
        )?;
        let doc = parse_step(&text)?;
        assert_eq!(doc.protocol(), Some(protocol));
        assert!(text.contains("LENGTH_MEASURE_WITH_UNIT(25.4"));

        let mut imported = BRepStore::new();
        let tree = read_step_assembly(&text, &mut imported)?;
        assert_eq!(tree.name, "proto's assembly");
        let flat = tree.flatten();
        assert_eq!(flat.len(), 1);
        assert_eq!(flat[0].name, "part's body");
        assert_eq!(flat[0].color, Some(ColorRgb::BRASS));
        let props =
            solid_analytic_properties(&imported, flat[0].solid)?.ok_or_else(missing_props)?;
        assert!((props.volume - 24.0).abs() < 1e-8);
    }
    Ok(())
}

#[test]
fn cli_convert_and_boolean_accept_protocol_flag() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let a = MakeBox::new(Point3::ORIGIN, 2.0, 3.0, 4.0).build(&mut store)?;
    let b = MakeBox::new(Point3::new(1.0, 0.0, 0.0), 2.0, 3.0, 4.0).build(&mut store)?;
    let input_a = temp_step("input_a");
    let input_b = temp_step("input_b");
    let out_203 = temp_step("out_203");
    let out_242 = temp_step("out_242");
    let out_bool = temp_step("out_bool");
    let out_bad = temp_step("out_bad");
    std::fs::write(
        &input_a,
        write_step_solids_in_unit_with_protocol(
            &store,
            &[a],
            "a",
            StepLengthUnit::Millimetre,
            StepProtocol::Ap214,
        )?,
    )
    .map_err(|err| KernelError::IoFormatError {
        format: "FILE",
        detail: err.to_string(),
    })?;
    std::fs::write(
        &input_b,
        write_step_solids_in_unit_with_protocol(
            &store,
            &[b],
            "b",
            StepLengthUnit::Millimetre,
            StepProtocol::Ap214,
        )?,
    )
    .map_err(|err| KernelError::IoFormatError {
        format: "FILE",
        detail: err.to_string(),
    })?;

    let exe = env!("CARGO_BIN_EXE_occt-rs");
    let run = |args: &[&str]| -> KernelResult<std::process::Output> {
        std::process::Command::new(exe)
            .args(args)
            .output()
            .map_err(|err| KernelError::IoFormatError {
                format: "CLI",
                detail: err.to_string(),
            })
    };

    let result = run(&[
        "convert",
        input_a.to_str().unwrap_or(""),
        out_203.to_str().unwrap_or(""),
        "--protocol",
        "ap203",
        "--unit",
        "in",
    ])?;
    assert!(
        result.status.success(),
        "convert ap203 failed: {}",
        String::from_utf8_lossy(&result.stderr)
    );
    let text_203 = std::fs::read_to_string(&out_203).map_err(|err| KernelError::IoFormatError {
        format: "FILE",
        detail: err.to_string(),
    })?;
    let doc_203 = parse_step(&text_203)?;
    assert_eq!(doc_203.protocol(), Some(StepProtocol::Ap203));
    assert!(text_203.contains("LENGTH_MEASURE_WITH_UNIT(25.4"));
    let mut loaded = BRepStore::new();
    let ids = read_step_solids(&text_203, &mut loaded)?;
    let props = solid_analytic_properties(&loaded, ids[0])?.ok_or_else(missing_props)?;
    assert!((props.volume - 24.0).abs() < 1e-8);

    let result = run(&[
        "convert",
        input_a.to_str().unwrap_or(""),
        out_242.to_str().unwrap_or(""),
        "--unit",
        "m",
        "--protocol",
        "AP242",
    ])?;
    assert!(
        result.status.success(),
        "convert ap242 failed: {}",
        String::from_utf8_lossy(&result.stderr)
    );
    let doc_242 = parse_step(&std::fs::read_to_string(&out_242).map_err(|err| {
        KernelError::IoFormatError {
            format: "FILE",
            detail: err.to_string(),
        }
    })?)?;
    assert_eq!(doc_242.protocol(), Some(StepProtocol::Ap242));
    assert!(
        std::fs::read_to_string(&out_242)
            .map(|s| s.contains("AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF"))
            .unwrap_or(false)
    );

    let result = run(&[
        "boolean",
        "fuse",
        input_a.to_str().unwrap_or(""),
        input_b.to_str().unwrap_or(""),
        out_bool.to_str().unwrap_or(""),
        "--protocol",
        "ap242",
    ])?;
    assert!(
        result.status.success(),
        "boolean ap242 failed: {}",
        String::from_utf8_lossy(&result.stderr)
    );
    let bool_text =
        std::fs::read_to_string(&out_bool).map_err(|err| KernelError::IoFormatError {
            format: "FILE",
            detail: err.to_string(),
        })?;
    assert_eq!(
        parse_step(&bool_text)?.protocol(),
        Some(StepProtocol::Ap242)
    );
    let mut fused = BRepStore::new();
    let ids = read_step_solids(&bool_text, &mut fused)?;
    let props = solid_analytic_properties(&fused, ids[0])?.ok_or_else(missing_props)?;
    assert!((props.volume - 36.0).abs() < 1e-8);

    let result = run(&[
        "convert",
        input_a.to_str().unwrap_or(""),
        out_bad.to_str().unwrap_or(""),
        "--protocol",
        "ap999",
    ])?;
    assert!(!result.status.success());

    let out_primitive = temp_step("out_primitive");
    let result = run(&[
        "box",
        "2",
        "3",
        "4",
        out_primitive.to_str().unwrap_or(""),
        "--protocol",
        "ap203",
    ])?;
    assert!(
        result.status.success(),
        "primitive ap203 failed: {}",
        String::from_utf8_lossy(&result.stderr)
    );
    let primitive_text =
        std::fs::read_to_string(&out_primitive).map_err(|err| KernelError::IoFormatError {
            format: "FILE",
            detail: err.to_string(),
        })?;
    assert_eq!(
        parse_step(&primitive_text)?.protocol(),
        Some(StepProtocol::Ap203)
    );

    let out_bad_primitive =
        std::path::PathBuf::from(format!("{}.stl", out_bad.to_str().unwrap_or("")));
    let result = run(&[
        "box",
        "2",
        "3",
        "4",
        out_bad_primitive.to_str().unwrap_or(""),
        "--protocol",
        "ap214",
    ])?;
    assert!(!result.status.success());

    for path in [
        input_a,
        input_b,
        out_203,
        out_242,
        out_bool,
        out_bad,
        out_primitive,
        out_bad_primitive,
    ] {
        let _ = std::fs::remove_file(path);
    }
    Ok(())
}
