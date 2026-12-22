#![forbid(unsafe_code)]

//! Minimal pure-Rust CLI for `occt-rs` (primitive generation, CAD conversion, and inspection).

use std::path::Path;
use std::process::ExitCode;

use occt_rs::core::{KernelError, KernelResult, TessellationParams, TriangleMesh};
use occt_rs::io::{
    StepLengthUnit, StepProtocol, SvgOptions, ViewDir, parse_step, read_obj, read_ply,
    read_step_assembly, read_step_faceted_mesh, read_stl_ascii, read_stl_binary,
    render_contours_svg, render_mesh_svg, write_3mf, write_dxf_contours, write_gltf,
    write_iges_solid_wireframe, write_obj, write_ply_binary,
    write_step_assembly_with_attributes_in_unit_and_protocol, write_step_from_mesh_with_protocol,
    write_step_solid_with_protocol, write_step_solids_in_unit_with_protocol,
    write_step_solids_with_protocol, write_stl_ascii, write_stl_binary,
};
use occt_rs::math::{Ax3, Dir3, Point3, Tolerance};
use occt_rs::mesh::{
    analyze_draft_angles, analyze_mesh_quality, compute_mass_properties, contour_area_2d,
    contour_perimeter, meshes_intersect, section_mesh_by_plane, weld_mesh_vertices,
};
use occt_rs::prim::{
    MakeAngleBracket, MakeBox, MakeChamferBox, MakeCone, MakeCounterboreWasher, MakeCylinder,
    MakeFilletBox, MakeFlange, MakeHelixSweep, MakeHexNut, MakeHollowBox, MakeHollowCylinder,
    MakePlateWithHoles, MakeSlotPlate, MakeSphere, MakeTorus,
};
use occt_rs::topo::{BRepStore, SolidId, validate_solid};
use occt_rs::{principal_properties, tessellate_solid};

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match run(&args) {
        Ok(()) => ExitCode::SUCCESS,
        Err(err) => {
            eprintln!("occt-rs error: {err}");
            ExitCode::FAILURE
        }
    }
}

fn run(args: &[String]) -> KernelResult<()> {
    let Some(cmd) = args.first().map(String::as_str) else {
        print_usage();
        return Ok(());
    };
    let rest = &args[1..];
    match cmd {
        "box" => build_and_export(rest, 3, |s, v| {
            MakeBox::new(Point3::ORIGIN, v[0], v[1], v[2]).build(s)
        }),
        "cylinder" => build_and_export(rest, 2, |s, v| {
            MakeCylinder::new(Ax3::STANDARD, v[0], v[1]).build(s)
        }),
        "cone" => build_and_export(rest, 3, |s, v| {
            MakeCone::new(Ax3::STANDARD, v[0], v[1], v[2]).build(s)
        }),
        "sphere" => build_and_export(rest, 1, |s, v| {
            MakeSphere::new(Point3::ORIGIN, v[0]).build(s)
        }),
        "torus" => build_and_export(rest, 2, |s, v| {
            MakeTorus::new(Ax3::STANDARD, v[0], v[1]).build(s)
        }),
        "fillet-box" => build_and_export(rest, 4, |s, v| {
            MakeFilletBox::new(Point3::ORIGIN, v[0], v[1], v[2], v[3]).build(s)
        }),
        "chamfer-box" => build_and_export(rest, 4, |s, v| {
            MakeChamferBox::new(Point3::ORIGIN, v[0], v[1], v[2], v[3]).build(s)
        }),
        "hollow-box" => build_and_export(rest, 4, |s, v| {
            MakeHollowBox::new(Point3::ORIGIN, v[0], v[1], v[2], v[3]).build(s)
        }),
        "bolt-plate" => build_and_export(rest, 5, |s, v| {
            MakePlateWithHoles::bolt_plate(v[0], v[1], v[2], v[3], v[4]).build(s)
        }),
        "hollow-cyl" => build_and_export(rest, 3, |s, v| {
            MakeHollowCylinder::new(Ax3::STANDARD, v[0], v[1], v[2]).build(s)
        }),
        "spring" => build_and_export(rest, 4, |s, v| {
            MakeHelixSweep::new(v[0], v[1], v[2], v[3]).build(s)
        }),
        "hex-nut" => build_and_export(rest, 3, |s, v| {
            MakeHexNut::new(Point3::ORIGIN, v[0], v[1], v[2]).build(s)
        }),
        "flange" => build_and_export(rest, 6, |s, v| {
            MakeFlange::new(v[0], v[1], v[2], v[3], v[4].round().max(0.0) as usize, v[5]).build(s)
        }),
        "slot-plate" => build_and_export(rest, 5, |s, v| {
            MakeSlotPlate::new(v[0], v[1], v[2], v[3], v[4]).build(s)
        }),
        "angle-bracket" => build_and_export(rest, 4, |s, v| {
            MakeAngleBracket::new(v[0], v[1], v[2], v[3]).build(s)
        }),
        "counterbore-washer" => build_and_export(rest, 5, |s, v| {
            MakeCounterboreWasher::new(Ax3::STANDARD, v[0], v[1], v[2], v[3], v[4]).build(s)
        }),
        "draft" => cmd_draft(rest),
        "collide" => cmd_collide(rest),
        "dxf-slice" => cmd_dxf_slice(rest),
        "principal" => cmd_principal(rest),
        "slice" => cmd_slice(rest),
        "render" => cmd_render(rest),
        "inspect" => cmd_inspect(rest),
        "boolean" => cmd_boolean(rest),
        "assembly" => cmd_assembly(rest),
        "convert" => cmd_convert(rest),
        "-h" | "--help" | "help" => {
            print_usage();
            Ok(())
        }
        other => Err(KernelError::InvalidParameter {
            context: "cli",
            detail: format!("unknown subcommand '{other}' (run with --help)"),
        }),
    }
}

fn build_and_export<F>(args: &[String], num_params: usize, builder: F) -> KernelResult<()>
where
    F: FnOnce(&mut BRepStore, &[f64]) -> KernelResult<SolidId>,
{
    let base_len = num_params + 1;
    let (protocol, has_protocol) = match args.len() {
        n if n == base_len => (StepProtocol::DEFAULT, false),
        n if n == base_len + 2 && args[base_len] == "--protocol" => {
            let parsed = args[base_len + 1]
                .parse::<StepProtocol>()
                .map_err(|detail| KernelError::InvalidParameter {
                    context: "cli",
                    detail,
                })?;
            (parsed, true)
        }
        _ => {
            return Err(KernelError::InvalidParameter {
                context: "cli",
                detail: format!(
                    "expected {num_params} numeric params + <output_path> [--protocol ap203|ap214|ap242]"
                ),
            });
        }
    };
    let mut vals = Vec::with_capacity(num_params);
    for raw in &args[..num_params] {
        let v = raw
            .parse::<f64>()
            .map_err(|_| KernelError::InvalidParameter {
                context: "cli",
                detail: format!("invalid number '{raw}'"),
            })?;
        vals.push(v);
    }
    let out_path = Path::new(&args[num_params]);
    if has_protocol && !is_step(out_path) {
        return Err(KernelError::InvalidParameter {
            context: "cli",
            detail: "--protocol requires a .step or .stp output path".into(),
        });
    }
    let mut store = BRepStore::new();
    let solid = builder(&mut store, &vals)?;
    let name = out_path
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("occt_rs_model");
    export_solid(&store, solid, out_path, name, protocol)
}

fn export_solid(
    store: &BRepStore,
    solid: SolidId,
    path: &Path,
    name: &str,
    protocol: StepProtocol,
) -> KernelResult<()> {
    let ext = path
        .extension()
        .and_then(|e| e.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    match ext.as_str() {
        "step" | "stp" => {
            let text = write_step_solid_with_protocol(store, solid, name, protocol)?;
            write_text(path, &text)
        }
        "igs" | "iges" => {
            let text = write_iges_solid_wireframe(store, solid)?;
            write_text(path, &text)
        }
        _ => {
            let mesh = tessellate_solid(store, solid, TessellationParams::default())?;
            export_mesh(&mesh, path, name)
        }
    }
}

fn export_mesh(mesh: &TriangleMesh, path: &Path, name: &str) -> KernelResult<()> {
    export_mesh_with_protocol(mesh, path, name, StepProtocol::DEFAULT)
}

fn export_mesh_with_protocol(
    mesh: &TriangleMesh,
    path: &Path,
    name: &str,
    protocol: StepProtocol,
) -> KernelResult<()> {
    let ext = path
        .extension()
        .and_then(|e| e.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    match ext.as_str() {
        "stl" => {
            let bytes = write_stl_binary(mesh, name)?;
            std::fs::write(path, bytes).map_err(io_err)
        }
        "obj" => write_text(path, &write_obj(mesh, name)?),
        "ply" => {
            let bytes = write_ply_binary(mesh)?;
            std::fs::write(path, bytes).map_err(io_err)
        }
        "3mf" => {
            let indexed = weld_mesh_vertices(mesh, Tolerance::STANDARD);
            if indexed.triangle_count() != mesh.triangle_count() {
                return Err(KernelError::InvalidTopology {
                    detail: "3MF welding would discard invalid or collapsed triangles".into(),
                });
            }
            std::fs::write(path, write_3mf(&indexed)?).map_err(io_err)
        }
        "gltf" => write_text(path, &write_gltf(mesh, name, None)?),
        "step" | "stp" => write_text(
            path,
            &write_step_from_mesh_with_protocol(mesh, name, protocol)?,
        ),
        other => Err(KernelError::UnsupportedOperation {
            detail: format!("unsupported output extension '.{other}'"),
        }),
    }
}

type LoadedBrep = (BRepStore, Vec<SolidId>);

fn load_mesh(path: &Path) -> KernelResult<(Option<LoadedBrep>, TriangleMesh)> {
    let ext = path
        .extension()
        .and_then(|e| e.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    match ext.as_str() {
        "step" | "stp" => {
            let text = read_text(path)?;
            let doc = parse_step(&text)?;
            if !doc.entities.iter().any(|ent| {
                matches!(
                    ent.entity_type.as_str(),
                    "MANIFOLD_SOLID_BREP" | "BREP_WITH_VOIDS"
                )
            }) {
                return Ok((None, read_step_faceted_mesh(&text)?));
            }
            let mut store = BRepStore::new();
            let solids = doc.load_solids(&mut store)?;
            let mut mesh = TriangleMesh::new();
            for &id in &solids {
                mesh.append(&tessellate_solid(
                    &store,
                    id,
                    TessellationParams::default(),
                )?)?;
            }
            Ok((Some((store, solids)), mesh))
        }
        "obj" => Ok((None, read_obj(&read_text(path)?)?)),
        "ply" => Ok((None, read_ply(&std::fs::read(path).map_err(io_err)?)?)),
        "stl" => {
            let bytes = std::fs::read(path).map_err(io_err)?;
            let mesh = match read_stl_binary(&bytes) {
                Ok(m) => m,
                Err(_) => {
                    let text =
                        std::str::from_utf8(&bytes).map_err(|_| KernelError::IoFormatError {
                            format: "STL-ASCII",
                            detail: "input is neither valid binary STL nor UTF-8 ASCII STL"
                                .to_owned(),
                        })?;
                    read_stl_ascii(text)?
                }
            };
            Ok((None, mesh))
        }
        other => Err(KernelError::UnsupportedOperation {
            detail: format!("unsupported input extension '.{other}'"),
        }),
    }
}

fn cmd_inspect(args: &[String]) -> KernelResult<()> {
    let [path_str] = args else {
        return Err(KernelError::InvalidParameter {
            context: "cli inspect",
            detail: "usage: occt-rs inspect <input.(step|stp|stl|obj)>".to_owned(),
        });
    };
    let (brep, mesh) = load_mesh(Path::new(path_str))?;
    if let Some((store, solids)) = brep {
        if solids.len() > 1 {
            println!("Solids: {}", solids.len());
        }
        for solid in solids {
            let rep = validate_solid(&store, solid)?;
            println!(
                "B-Rep: V={} E={} F={} euler={} closed_manifold={}",
                rep.vertex_count,
                rep.edge_count,
                rep.face_count,
                rep.euler_characteristic,
                rep.is_closed_manifold
            );
        }
    }
    let qa = analyze_mesh_quality(&mesh, Tolerance::STANDARD.with_confusion(1e-4));
    let props = compute_mass_properties(&mesh)?;
    println!(
        "Mesh: verts={} tris={} watertight={} boundary={} non_manifold={}",
        qa.vertex_count,
        qa.triangle_count,
        qa.is_watertight,
        qa.boundary_edges,
        qa.non_manifold_edges
    );
    println!(
        "MassProps: volume={:.6} area={:.6} centroid=({:.4}, {:.4}, {:.4})",
        props.volume, props.surface_area, props.centroid.x, props.centroid.y, props.centroid.z
    );
    Ok(())
}

fn cmd_boolean(args: &[String]) -> KernelResult<()> {
    use occt_rs::{BooleanOp, boolean_solids_exact, io::read_step_solids};
    let usage = || {
        KernelError::InvalidParameter {
        context: "cli boolean",
        detail: "usage: occt-rs boolean <cut|fuse|common> <a.step> <b.step> <output.step> [--protocol ap203|ap214|ap242]".into(),
    }
    };
    let (op, left, right, out, protocol) = match args {
        [op, left, right, out] => (op, left, right, out, StepProtocol::DEFAULT),
        [op, left, right, out, flag, raw] if flag == "--protocol" => (
            op,
            left,
            right,
            out,
            raw.parse::<StepProtocol>()
                .map_err(|e| KernelError::InvalidParameter {
                    context: "cli boolean",
                    detail: e,
                })?,
        ),
        _ => return Err(usage()),
    };
    let op = match op.as_str() {
        "cut" => BooleanOp::Cut,
        "fuse" => BooleanOp::Fuse,
        "common" => BooleanOp::Common,
        _ => return Err(usage()),
    };
    if !is_step(Path::new(out)) {
        return Err(usage());
    }
    let mut store = BRepStore::new();
    let mut read_one = |name: &str| -> KernelResult<SolidId> {
        let ids = read_step_solids(&read_text(Path::new(name))?, &mut store)?;
        let [id] = ids.as_slice() else {
            return Err(KernelError::InvalidParameter {
                context: "cli boolean",
                detail: format!(
                    "expected one solid per input, found {} in {name}",
                    ids.len()
                ),
            });
        };
        Ok(*id)
    };
    let a = read_one(left)?;
    let b = read_one(right)?;
    let ids = boolean_solids_exact(&mut store, a, b, op, Tolerance::STANDARD)?;
    if ids.is_empty() {
        return Err(KernelError::UnsupportedOperation {
            detail: "empty Boolean result, no solid STEP file written".into(),
        });
    }
    write_text(
        Path::new(out),
        &write_step_solids_with_protocol(&store, &ids, "boolean", protocol)?,
    )?;
    println!("Exact {op:?}: {} solid(s)", ids.len());
    Ok(())
}

fn cmd_assembly(args: &[String]) -> KernelResult<()> {
    let [input] = args else {
        return Err(KernelError::InvalidParameter {
            context: "assembly",
            detail: "usage: occt-rs assembly <input.step>".into(),
        });
    };
    let mut store = BRepStore::new();
    let assembly = read_step_assembly(&read_text(Path::new(input))?, &mut store)?;
    fn show(nodes: &[occt_rs::topo::AssemblyNode], parent: occt_rs::math::Trsf, depth: usize) {
        for node in nodes {
            let world = parent.compose(&node.local_transform);
            let p = world.apply_point(Point3::ORIGIN);
            let kind = if node.solid.is_some() {
                "part"
            } else {
                "group"
            };
            println!(
                "{}{kind} {:?} origin_mm=({:.6}, {:.6}, {:.6})",
                "  ".repeat(depth),
                node.name,
                p.x,
                p.y,
                p.z
            );
            show(&node.children, world, depth + 1);
        }
    }
    println!(
        "Assembly {:?} ({} parts)",
        assembly.name,
        assembly.flatten().len()
    );
    show(&assembly.roots, occt_rs::math::Trsf::IDENTITY, 1);
    Ok(())
}

fn is_step(path: &Path) -> bool {
    path.extension()
        .and_then(|s| s.to_str())
        .is_some_and(|s| s.eq_ignore_ascii_case("step") || s.eq_ignore_ascii_case("stp"))
}

fn convert_usage() -> KernelError {
    KernelError::InvalidParameter {
        context: "cli convert",
        detail: "usage: occt-rs convert <input> <output> [--unit mm|cm|m|in|ft] [--protocol ap203|ap214|ap242] (flags apply to STEP output; units require analytic STEP input)".into(),
    }
}

fn parse_convert_args(
    args: &[String],
) -> KernelResult<(&str, &str, Option<StepLengthUnit>, Option<StepProtocol>)> {
    if args.len() < 2 {
        return Err(convert_usage());
    }
    let mut unit = None;
    let mut protocol = None;
    let mut i = 2;
    while i < args.len() {
        let Some(value) = args.get(i + 1) else {
            return Err(convert_usage());
        };
        match args[i].as_str() {
            "--unit" if unit.is_none() => {
                unit = Some(match value.as_str() {
                    "mm" => StepLengthUnit::Millimetre,
                    "cm" => StepLengthUnit::Centimetre,
                    "m" => StepLengthUnit::Metre,
                    "in" => StepLengthUnit::Inch,
                    "ft" => StepLengthUnit::Foot,
                    _ => return Err(convert_usage()),
                });
            }
            "--protocol" if protocol.is_none() => {
                protocol = Some(value.parse::<StepProtocol>().map_err(|e| {
                    KernelError::InvalidParameter {
                        context: "cli convert",
                        detail: e,
                    }
                })?);
            }
            _ => return Err(convert_usage()),
        }
        i += 2;
    }
    Ok((&args[0], &args[1], unit, protocol))
}

fn cmd_convert(args: &[String]) -> KernelResult<()> {
    let (in_str, out_str, unit, protocol) = parse_convert_args(args)?;
    let protocol = protocol.unwrap_or_default();
    let out_path = Path::new(out_str);
    if args.iter().any(|arg| arg == "--protocol") && !is_step(out_path) {
        return Err(convert_usage());
    }
    let name = out_path
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("converted");
    let input = Path::new(in_str);
    if is_step(input) && is_step(out_path) {
        let doc = parse_step(&read_text(input)?)?;
        let mut store = BRepStore::new();
        let has_attributes = doc.entities.iter().any(|e| {
            matches!(
                e.entity_type.as_str(),
                "STYLED_ITEM"
                    | "PRESENTATION_LAYER_ASSIGNMENT"
                    | "MATERIAL_DESIGNATION"
                    | "PROPERTY_DEFINITION_REPRESENTATION"
            )
        });
        let has_products = doc
            .entities
            .iter()
            .any(|e| e.entity_type == "SHAPE_DEFINITION_REPRESENTATION");
        if doc.is_assembly() || (has_attributes && has_products) {
            let (asm, attrs) = doc.load_assembly_with_attributes(&mut store)?;
            return write_text(
                out_path,
                &write_step_assembly_with_attributes_in_unit_and_protocol(
                    &store,
                    &asm,
                    &attrs,
                    unit.unwrap_or_default(),
                    protocol,
                )?,
            );
        }
        if doc.entities.iter().any(|e| {
            matches!(
                e.entity_type.as_str(),
                "MANIFOLD_SOLID_BREP" | "BREP_WITH_VOIDS"
            )
        }) {
            let ids = doc.load_solids(&mut store)?;
            return write_text(
                out_path,
                &write_step_solids_in_unit_with_protocol(
                    &store,
                    &ids,
                    name,
                    unit.unwrap_or_default(),
                    protocol,
                )?,
            );
        }
    }
    if unit.is_some() {
        return Err(convert_usage());
    }
    let (_, mesh) = load_mesh(input)?;
    let ext = out_path
        .extension()
        .and_then(|e| e.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    if ext == "stl-ascii" {
        return write_text(out_path, &write_stl_ascii(&mesh, name)?);
    }
    export_mesh_with_protocol(&mesh, out_path, name, protocol)
}

fn cmd_slice(args: &[String]) -> KernelResult<()> {
    if args.len() < 2 || args.len() > 3 {
        return Err(KernelError::InvalidParameter {
            context: "cli slice",
            detail: "usage: occt-rs slice <input> <z> [out.svg]".to_owned(),
        });
    }
    let z = args[1]
        .parse::<f64>()
        .map_err(|_| KernelError::InvalidParameter {
            context: "cli slice",
            detail: format!("invalid z '{}'", args[1]),
        })?;
    let (_, mesh) = load_mesh(Path::new(&args[0]))?;
    let loops = section_mesh_by_plane(
        &mesh,
        Point3::new(0.0, 0.0, z),
        Dir3::Z,
        Tolerance::STANDARD,
    );
    let total_area: f64 = loops.iter().map(|lp| contour_area_2d(lp, Dir3::Z)).sum();
    let total_perim: f64 = loops.iter().map(|lp| contour_perimeter(lp, true)).sum();
    println!(
        "Section z={z:.4}: loops={} area={total_area:.6} perimeter={total_perim:.6}",
        loops.len()
    );
    if let Some(svg_path) = args.get(2) {
        let svg = render_contours_svg(&loops, 800, 600, 32.0)?;
        write_text(Path::new(svg_path), &svg)?;
    }
    Ok(())
}

fn cmd_render(args: &[String]) -> KernelResult<()> {
    if args.len() < 2 || args.len() > 3 {
        return Err(KernelError::InvalidParameter {
            context: "cli render",
            detail: "usage: occt-rs render <input> <out.svg> [iso|front|top|right]".to_owned(),
        });
    }
    let view = match args.get(2) {
        Some(v) => ViewDir::parse_name(v).ok_or_else(|| KernelError::InvalidParameter {
            context: "cli render",
            detail: format!("unknown view '{v}' (expected iso|front|top|right)"),
        })?,
        None => ViewDir::Iso,
    };
    let (_, mesh) = load_mesh(Path::new(&args[0]))?;
    let svg = render_mesh_svg(&mesh, view, SvgOptions::default())?;
    write_text(Path::new(&args[1]), &svg)
}

fn cmd_dxf_slice(args: &[String]) -> KernelResult<()> {
    let [in_str, z_str, out_str] = args else {
        return Err(KernelError::InvalidParameter {
            context: "cli dxf-slice",
            detail: "usage: occt-rs dxf-slice <input> <z> <out.dxf>".to_owned(),
        });
    };
    let z = z_str
        .parse::<f64>()
        .map_err(|_| KernelError::InvalidParameter {
            context: "cli dxf-slice",
            detail: format!("invalid z '{z_str}'"),
        })?;
    let (_, mesh) = load_mesh(Path::new(in_str))?;
    let loops = section_mesh_by_plane(
        &mesh,
        Point3::new(0.0, 0.0, z),
        Dir3::Z,
        Tolerance::STANDARD,
    );
    let dxf = write_dxf_contours(&loops, true)?;
    write_text(Path::new(out_str), &dxf)
}

fn cmd_principal(args: &[String]) -> KernelResult<()> {
    let [path_str] = args else {
        return Err(KernelError::InvalidParameter {
            context: "cli principal",
            detail: "usage: occt-rs principal <input>".to_owned(),
        });
    };
    let (_, mesh) = load_mesh(Path::new(path_str))?;
    let props = compute_mass_properties(&mesh)?;
    let p = principal_properties(&props);
    println!(
        "Principal moments: ({:.6}, {:.6}, {:.6})",
        p.moments[0], p.moments[1], p.moments[2]
    );
    println!(
        "Radii of gyration: ({:.6}, {:.6}, {:.6})",
        p.radii_of_gyration[0], p.radii_of_gyration[1], p.radii_of_gyration[2]
    );
    Ok(())
}

fn cmd_draft(args: &[String]) -> KernelResult<()> {
    const USAGE: &str = "usage: occt-rs draft <input> <dx> <dy> <dz> <min_degrees> (nonzero direction, 0..=90 degrees)";
    let invalid = || KernelError::InvalidParameter {
        context: "cli draft",
        detail: USAGE.into(),
    };
    let [input, x, y, z, angle] = args else {
        return Err(invalid());
    };
    let number = |s: &str| {
        s.parse::<f64>()
            .ok()
            .filter(|v| v.is_finite())
            .ok_or_else(invalid)
    };
    let (x, y, z) = (number(x)?, number(y)?, number(z)?);
    let scale = x.abs().max(y.abs()).max(z.abs());
    if scale == 0.0 {
        return Err(invalid());
    }
    let direction = Dir3::try_new(x / scale, y / scale, z / scale).ok_or_else(invalid)?;
    let degrees = number(angle)?;
    if !(0.0..=90.0).contains(&degrees) {
        return Err(invalid());
    }
    let (_, mesh) = load_mesh(Path::new(input))?;
    let report = analyze_draft_angles(&mesh, direction, degrees);
    println!(
        "Draft: positive={} insufficient={} undercut={} degenerate={} total={}",
        report.positive_draft_triangles,
        report.insufficient_draft_triangles,
        report.undercut_triangles,
        report.degenerate_triangles,
        report.total_triangles
    );
    Ok(())
}

fn cmd_collide(args: &[String]) -> KernelResult<()> {
    let [a_str, b_str] = args else {
        return Err(KernelError::InvalidParameter {
            context: "cli collide",
            detail: "usage: occt-rs collide <input_a> <input_b>".to_owned(),
        });
    };
    let (_, ma) = load_mesh(Path::new(a_str))?;
    let (_, mb) = load_mesh(Path::new(b_str))?;
    let hit = meshes_intersect(&ma, &mb, Tolerance::STANDARD);
    println!("Interference: {hit}");
    Ok(())
}

fn read_text(path: &Path) -> KernelResult<String> {
    std::fs::read_to_string(path).map_err(io_err)
}

fn write_text(path: &Path, text: &str) -> KernelResult<()> {
    std::fs::write(path, text).map_err(io_err)
}

fn io_err(err: std::io::Error) -> KernelError {
    KernelError::IoFormatError {
        format: "FILE",
        detail: err.to_string(),
    }
}

fn print_usage() {
    println!(
        "occt-rs CLI — pure-Rust B-Rep CAD kernel\n\
         Usage:\n\
           occt-rs box <dx> <dy> <dz> <out>\n\
           occt-rs cylinder <r> <h> <out>\n\
           occt-rs cone <r1> <r2> <h> <out>\n\
           occt-rs sphere <r> <out>\n\
           occt-rs torus <R> <r> <out>\n\
           occt-rs fillet-box <dx> <dy> <dz> <r> <out>\n\
           occt-rs chamfer-box <dx> <dy> <dz> <c> <out>\n\
           occt-rs hollow-box <dx> <dy> <dz> <wall> <out>\n\
           occt-rs bolt-plate <dx> <dy> <dz> <inset> <hole_r> <out>\n\
           occt-rs hollow-cyl <r_out> <r_in> <h> <out>\n\
           occt-rs spring <R> <wire_r> <pitch> <turns> <out>\n\
           occt-rs hex-nut <flat> <h> <bore_r> <out>\n\
           occt-rs flange <r_out> <r_in> <t> <bcd_r> <count> <bolt_r> <out>\n\
           occt-rs slot-plate <dx> <dy> <dz> <slot_length> <slot_width> <out>\n\
           occt-rs angle-bracket <width> <leg_x> <leg_z> <thickness> <out>\n\
           occt-rs counterbore-washer <outer_r> <through_r> <cbore_r> <height> <depth> <out>\n\
           (primitive commands also accept [--protocol ap203|ap214|ap242] for STEP output)\n\
           occt-rs draft <input> <dx> <dy> <dz> <min_degrees>\n\
           occt-rs collide <input_a> <input_b>\n\
           occt-rs slice <input> <z> [out.svg]\n\
           occt-rs dxf-slice <input> <z> <out.dxf>\n\
           occt-rs principal <input>\n\
           occt-rs render <input> <out.svg> [iso|front|top|right]\n\
           occt-rs inspect <input.(step|stp|stl|obj|ply)>\n\
           occt-rs boolean <cut|fuse|common> <a.step> <b.step> <output.step> [--protocol ap203|ap214|ap242]\n\
           occt-rs assembly <input.step>\n\
           occt-rs convert <input> <output> [--unit mm|cm|m|in|ft] [--protocol ap203|ap214|ap242] (units for STEP to STEP, .3mf export supported)"
    );
}
