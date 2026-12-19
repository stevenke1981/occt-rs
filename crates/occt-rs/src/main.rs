#![forbid(unsafe_code)]

//! Minimal pure-Rust CLI for `occt-rs` (primitive generation, CAD conversion, and inspection).

use std::path::Path;
use std::process::ExitCode;

use occt_rs::core::{KernelError, KernelResult, TessellationParams, TriangleMesh};
use occt_rs::io::{
    SvgOptions, ViewDir, read_obj, read_ply, read_step_faceted_mesh, read_step_solid,
    read_stl_ascii, read_stl_binary, render_contours_svg, render_mesh_svg, write_dxf_contours,
    write_gltf, write_iges_solid_wireframe, write_obj, write_ply_binary, write_step_from_mesh,
    write_step_solid, write_stl_ascii, write_stl_binary,
};
use occt_rs::math::{Ax3, Dir3, Point3, Tolerance};
use occt_rs::mesh::{
    analyze_mesh_quality, compute_mass_properties, contour_area_2d, contour_perimeter,
    meshes_intersect, section_mesh_by_plane,
};
use occt_rs::prim::{
    MakeBox, MakeChamferBox, MakeCone, MakeCylinder, MakeFilletBox, MakeFlange, MakeHelixSweep,
    MakeHexNut, MakeHollowBox, MakeHollowCylinder, MakePlateWithHoles, MakeSphere, MakeTorus,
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
        "collide" => cmd_collide(rest),
        "dxf-slice" => cmd_dxf_slice(rest),
        "principal" => cmd_principal(rest),
        "slice" => cmd_slice(rest),
        "render" => cmd_render(rest),
        "inspect" => cmd_inspect(rest),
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
    if args.len() != num_params + 1 {
        return Err(KernelError::InvalidParameter {
            context: "cli",
            detail: format!("expected {num_params} numeric params + <output_path>"),
        });
    }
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
    let mut store = BRepStore::new();
    let solid = builder(&mut store, &vals)?;
    let name = out_path
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("occt_rs_model");
    export_solid(&store, solid, out_path, name)
}

fn export_solid(store: &BRepStore, solid: SolidId, path: &Path, name: &str) -> KernelResult<()> {
    let ext = path
        .extension()
        .and_then(|e| e.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    match ext.as_str() {
        "step" | "stp" => {
            let text = write_step_solid(store, solid, name)?;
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
        "gltf" => write_text(path, &write_gltf(mesh, name, None)?),
        "step" | "stp" => write_text(path, &write_step_from_mesh(mesh, name)?),
        other => Err(KernelError::UnsupportedOperation {
            detail: format!("unsupported output extension '.{other}'"),
        }),
    }
}

fn load_mesh(path: &Path) -> KernelResult<(Option<(BRepStore, SolidId)>, TriangleMesh)> {
    let ext = path
        .extension()
        .and_then(|e| e.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    match ext.as_str() {
        "step" | "stp" => {
            let text = read_text(path)?;
            let mut store = BRepStore::new();
            if let Ok(solid) = read_step_solid(&text, &mut store) {
                let mesh = tessellate_solid(&store, solid, TessellationParams::default())?;
                return Ok((Some((store, solid)), mesh));
            }
            let mesh = read_step_faceted_mesh(&text)?;
            Ok((None, mesh))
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
    if let Some((store, solid)) = brep {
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

fn cmd_convert(args: &[String]) -> KernelResult<()> {
    let [in_str, out_str] = args else {
        return Err(KernelError::InvalidParameter {
            context: "cli convert",
            detail: "usage: occt-rs convert <input> <output>".to_owned(),
        });
    };
    let (brep, mesh) = load_mesh(Path::new(in_str))?;
    let out_path = Path::new(out_str);
    let name = out_path
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("converted");
    if let Some((store, solid)) = brep
        && matches!(
            out_path
                .extension()
                .and_then(|e| e.to_str())
                .map(str::to_ascii_lowercase)
                .as_deref(),
            Some("step" | "stp")
        )
    {
        return export_solid(&store, solid, out_path, name);
    }
    let ext = out_path
        .extension()
        .and_then(|e| e.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    if ext == "stl-ascii" {
        return write_text(out_path, &write_stl_ascii(&mesh, name)?);
    }
    export_mesh(&mesh, out_path, name)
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
           occt-rs collide <input_a> <input_b>\n\
           occt-rs slice <input> <z> [out.svg]\n\
           occt-rs dxf-slice <input> <z> <out.dxf>\n\
           occt-rs principal <input>\n\
           occt-rs render <input> <out.svg> [iso|front|top|right]\n\
           occt-rs inspect <input.(step|stp|stl|obj|ply)>\n\
           occt-rs convert <input> <output>"
    );
}
