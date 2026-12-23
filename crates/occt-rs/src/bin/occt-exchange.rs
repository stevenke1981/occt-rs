//! Command line front end of `occt_rs::exchange`: JSON on standard output,
//! existing files are never overwritten, any failure exits non-zero.

use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::time::Duration;

use occt_rs::BooleanOp;
use occt_rs::core::{KernelError, KernelResult};
use occt_rs::exchange::{self, Format, MAX_INPUT_BYTES, ShapeSet, json::Json, unsupported};
use occt_rs::io::StepProtocol;

/// Largest input of the two-operand operations.
const MAX_OPERAND_BYTES: u64 = 16 * 1024 * 1024;
const DEADLINE: Duration = Duration::from_secs(120);

const USAGE: &str = "occt-exchange info FILE [--mesh] [--tolerance MM]
occt-exchange convert INPUT OUTPUT [--protocol ap203|ap214|ap242]
occt-exchange section|cut|add|intersect A B NEW.step [--protocol ap203|ap214|ap242]
occt-exchange sew NEW_OUTPUT INPUT... [--tolerance MM]
occt-exchange repair INPUT NEW_OUTPUT [--tolerance MM] [--protocol ap203|ap214|ap242]";

struct Options {
    words: Vec<String>,
    tolerance: Option<f64>,
    protocol: StepProtocol,
    mesh: bool,
}

fn parse(args: impl Iterator<Item = String>) -> Option<Options> {
    let mut out = Options {
        words: Vec::new(),
        tolerance: None,
        protocol: StepProtocol::DEFAULT,
        mesh: false,
    };
    let mut args = args;
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--mesh" => out.mesh = true,
            "--tolerance" => out.tolerance = Some(args.next()?.parse().ok()?),
            "--protocol" => out.protocol = args.next()?.parse().ok()?,
            flag if flag.starts_with("--") => return None,
            _ => out.words.push(arg),
        }
    }
    Some(out)
}

fn output_format(path: &Path) -> KernelResult<Format> {
    match path
        .extension()
        .and_then(|e| e.to_str())
        .map(str::to_ascii_lowercase)
        .as_deref()
    {
        Some("step" | "stp") => Ok(Format::Step),
        Some("iges" | "igs") => Ok(Format::Iges),
        Some("brep" | "brp") => Ok(Format::Brep),
        _ => Err(unsupported("the output must end in .step, .igs or .brep")),
    }
}

/// The output path, refused early when something is already there.
fn destination(word: &str) -> KernelResult<PathBuf> {
    let path = PathBuf::from(word);
    if path.symlink_metadata().is_ok() {
        return Err(KernelError::IoFormatError {
            format: "exchange",
            detail: format!("{word}: the output already exists"),
        });
    }
    Ok(path)
}

fn point(p: occt_rs::math::Point3) -> Json {
    Json::nums(&[p.x, p.y, p.z])
}

fn bbox(b: Option<occt_rs::math::BBox3>) -> Json {
    b.map_or(Json::Null, |b| {
        Json::Obj(vec![("min", point(b.min)), ("max", point(b.max))])
    })
}

fn optional(value: Option<f64>) -> Json {
    value.map_or(Json::Null, Json::Num)
}

fn mesh_json(set: &mut ShapeSet, tolerance: f64) -> KernelResult<Json> {
    let display = exchange::display_mesh(set, tolerance)?;
    let faces = display
        .faces
        .iter()
        .map(|face| {
            let flat = |values: &[[f64; 3]]| Json::nums(values.as_flattened());
            let positions: Vec<[f64; 3]> = face
                .mesh
                .positions
                .iter()
                .map(|p| [p.x, p.y, p.z])
                .collect();
            let normals: Vec<[f64; 3]> =
                face.mesh.normals.iter().map(|n| [n.x, n.y, n.z]).collect();
            let indices = face
                .mesh
                .indices
                .iter()
                .flatten()
                .map(|&i| Json::Int(i64::from(i)))
                .collect();
            Json::Obj(vec![
                ("body", Json::count(face.part)),
                ("p", flat(&positions)),
                ("n", flat(&normals)),
                ("i", Json::Arr(indices)),
            ])
        })
        .collect();
    Ok(Json::Obj(vec![
        ("triangles", Json::count(display.triangles)),
        ("vertices", Json::count(display.vertices)),
        ("faces", Json::Arr(faces)),
    ]))
}

fn color_json(c: occt_rs::topo::ColorRgb) -> Json {
    Json::nums(&[f64::from(c.r), f64::from(c.g), f64::from(c.b)])
}

fn info(set: &mut ShapeSet, options: &Options) -> KernelResult<Vec<(&'static str, Json)>> {
    let report = exchange::report(set)?;
    let bodies = report
        .bodies
        .iter()
        .zip(&set.parts)
        .map(|(body, part)| {
            let color = part.color.map_or(Json::Null, color_json);
            let validation = body
                .validation
                .iter()
                .map(|check| {
                    Json::Obj(vec![
                        ("quantity", Json::str(check.quantity)),
                        ("declared", Json::Num(check.declared)),
                        ("computed", Json::Num(check.computed)),
                        ("relativeError", Json::Num(check.relative_error)),
                    ])
                })
                .collect();
            Json::Obj(vec![
                (
                    "type",
                    Json::str(if body.solid { "solid" } else { "shell" }),
                ),
                ("name", Json::str(&body.name)),
                ("color", color),
                ("placement", Json::nums(part.placement.m.as_flattened())),
                ("valid", Json::Bool(body.valid)),
                ("closed", Json::Bool(body.closed)),
                (
                    "issues",
                    Json::Arr(body.issues.iter().map(Json::str).collect()),
                ),
                ("volume", optional(body.volume)),
                ("area", optional(body.area)),
                ("bbox", bbox(body.bbox)),
                ("shells", Json::count(body.shells)),
                ("faces", Json::count(body.faces)),
                ("wires", Json::count(body.wires)),
                ("edges", Json::count(body.edges)),
                ("vertices", Json::count(body.vertices)),
                ("validation", Json::Arr(validation)),
            ])
        })
        .collect::<Vec<_>>();
    let details = (0..set.parts.len())
        .map(|i| set.details.get(&i).cloned().unwrap_or_default())
        .map(|d| {
            let materials = d.materials.iter().map(|m| {
                Json::Obj(vec![
                    ("name", Json::str(&m.name)),
                    ("density", optional(m.density_g_cm3)),
                ])
            });
            Json::Obj(vec![
                ("materials", Json::Arr(materials.collect())),
                (
                    "layers",
                    Json::Arr(d.layers.iter().map(Json::str).collect()),
                ),
            ])
        })
        .collect();
    let meshes = set
        .meshes
        .iter()
        .map(|mesh| {
            Json::Obj(vec![
                ("name", Json::str(&mesh.name)),
                ("solid", Json::Bool(mesh.solid)),
                ("color", mesh.color.map_or(Json::Null, color_json)),
                ("triangles", Json::count(mesh.mesh.indices.len())),
            ])
        })
        .collect();
    let mut out = vec![
        ("format", Json::str(set.format.name())),
        ("units", Json::str("mm")),
        (
            "sourceUnits",
            Json::Arr(set.source_units.iter().map(Json::str).collect()),
        ),
        ("skippedEntities", Json::count(set.skipped)),
        ("valid", Json::Bool(report.valid)),
        ("solids", Json::count(report.solids)),
        ("shells", Json::count(report.shells)),
        ("faces", Json::count(report.faces)),
        ("edges", Json::count(report.edges)),
        ("vertices", Json::count(report.vertices)),
        ("volume", Json::Num(report.volume)),
        ("area", Json::Num(report.area)),
        ("bbox", bbox(report.bbox)),
        ("bodies", Json::Arr(bodies)),
        ("details", Json::Arr(details)),
        ("meshes", Json::Arr(meshes)),
        ("wires", Json::count(set.wires.len())),
        (
            "warnings",
            Json::Arr(set.warnings.iter().map(Json::str).collect()),
        ),
    ];
    if options.mesh {
        out.push(("mesh", mesh_json(set, options.tolerance.unwrap_or(0.035))?));
    }
    Ok(out)
}

fn save(
    set: &mut ShapeSet,
    path: &Path,
    options: &Options,
) -> KernelResult<Vec<(&'static str, Json)>> {
    let format = output_format(path)?;
    let parts = 0..set.parts.len();
    let text = exchange::write_shapes(set, parts, format, options.protocol)?;
    exchange::write_new_file(path, text.as_bytes())?;
    Ok(vec![
        ("output", Json::str(path.display().to_string())),
        ("format", Json::str(format.name())),
        ("solids", Json::count(set.solids().len())),
        ("shells", Json::count(set.shells().len())),
        ("units", Json::str("mm")),
    ])
}

fn two_operands(mode: &str, a: &str, b: &str, out: &str, options: &Options) -> KernelResult<Json> {
    let path = destination(out)?;
    if output_format(&path)? != Format::Step {
        return Err(unsupported("the output must be a .step file"));
    }
    let mut set = exchange::load_path(Path::new(a), MAX_OPERAND_BYTES)?;
    let left = 0..set.parts.len();
    let right = set.append_path(Path::new(b), MAX_OPERAND_BYTES)?;
    let mut fields = vec![("mode", Json::str(mode))];
    if mode == "section" {
        let section = exchange::section(&mut set, left, right)?;
        let text = exchange::write_step_curves(&section, options.protocol)?;
        // Read the file back and count its curves before publishing it.
        let document = occt_rs::io::parse_step(&text)?;
        let listed = document
            .entities
            .iter()
            .find(|e| e.entity_type == "GEOMETRIC_CURVE_SET")
            .map_or(0, |e| e.params.matches('#').count());
        if listed != section.curves.len() {
            return Err(unsupported("the section did not read back"));
        }
        exchange::write_new_file(&path, text.as_bytes())?;
        fields.extend([
            ("edges", Json::count(section.curves.len())),
            ("wires", Json::count(section.wires.len())),
            ("length", Json::Num(section.length)),
        ]);
    } else {
        let op = match mode {
            "cut" => BooleanOp::Cut,
            "add" => BooleanOp::Fuse,
            _ => BooleanOp::Common,
        };
        let result = exchange::combine(&mut set, left, right, op)?;
        let first = set.parts.len();
        for &id in &result.solids {
            set.parts.push(exchange::Part {
                body: exchange::Body::Solid(id),
                name: String::new(),
                color: None,
                placement: occt_rs::math::Trsf::IDENTITY,
            });
        }
        let parts = first..set.parts.len();
        let text = exchange::write_shapes(&mut set, parts, Format::Step, options.protocol)?;
        exchange::write_new_file(&path, text.as_bytes())?;
        fields.extend([
            ("solids", Json::count(result.solids.len())),
            ("volume", Json::Num(result.volume)),
            ("area", Json::Num(result.area)),
        ]);
    }
    fields.extend([
        ("output", Json::str(out)),
        ("units", Json::str("mm")),
        ("backend", Json::str("occt-rs")),
    ]);
    Ok(Json::Obj(fields))
}

fn run(options: &Options) -> Option<KernelResult<Json>> {
    let words: Vec<&str> = options.words.iter().map(String::as_str).collect();
    let fields = |f: Vec<(&'static str, Json)>| Json::Obj(f);
    Some(match words.as_slice() {
        ["info", file] => exchange::load_path(Path::new(file), MAX_INPUT_BYTES)
            .and_then(|mut set| info(&mut set, options))
            .map(fields),
        ["convert", input, output] => destination(output).and_then(|path| {
            let mut set = exchange::load_path(Path::new(input), MAX_INPUT_BYTES)?;
            save(&mut set, &path, options).map(fields)
        }),
        [mode @ ("section" | "cut" | "add" | "intersect"), a, b, out] => {
            two_operands(mode, a, b, out, options)
        }
        ["sew", output, first, rest @ ..] => destination(output).and_then(|path| {
            let mut set = exchange::load_path(Path::new(first), MAX_INPUT_BYTES)?;
            for input in rest {
                set.append_path(Path::new(input), MAX_INPUT_BYTES)?;
            }
            let report = exchange::sew(&mut set, options.tolerance.unwrap_or(1e-6))?;
            let mut out = save(&mut set, &path, options)?;
            out.extend([
                ("faces", Json::count(report.faces)),
                ("mergedEdges", Json::count(report.merged_edges)),
                ("freeEdges", Json::count(report.free_edges)),
                ("maxGap", Json::Num(report.max_gap)),
            ]);
            Ok(fields(out))
        }),
        ["repair", input, output] => destination(output).and_then(|path| {
            let mut set = exchange::load_path(Path::new(input), MAX_INPUT_BYTES)?;
            let report = exchange::repair(&mut set, options.tolerance.unwrap_or(1e-3))?;
            let mut out = save(&mut set, &path, options)?;
            out.extend(repair_json(&report));
            Ok(fields(out))
        }),
        _ => return None,
    })
}

fn repair_json(report: &exchange::RepairReport) -> Vec<(&'static str, Json)> {
    let boundaries = report
        .free_boundaries
        .iter()
        .map(|b| {
            Json::Obj(vec![
                ("edges", Json::count(b.edges)),
                ("closed", Json::Bool(b.closed)),
                ("length", Json::Num(b.length)),
                ("bbox", bbox(Some(b.bbox))),
            ])
        })
        .collect();
    let counts = [
        ("weldedVertices", report.welded_vertices),
        ("mergedEdges", report.merged_edges),
        ("splitEdges", report.split_edges),
        ("flippedFaces", report.flipped_faces),
        ("reversedLoops", report.reversed_loops),
        ("addedSeams", report.added_seams),
        ("removedSmallEdges", report.removed_small_edges),
        ("removedSmallFaces", report.removed_small_faces),
        ("removedSliverFaces", report.removed_sliver_faces),
        ("removedDuplicateFaces", report.removed_duplicate_faces),
        ("solidBodies", report.solids),
        ("openShells", report.open_shells),
        ("nestedShells", report.nested_shells),
    ];
    let mut out: Vec<(&'static str, Json)> = counts
        .into_iter()
        .map(|(key, value)| (key, Json::count(value)))
        .collect();
    out.extend([
        ("maxMovement", Json::Num(report.max_movement)),
        ("maxSurfaceGap", Json::Num(report.max_surface_gap)),
        ("closed", Json::Bool(report.closed)),
        ("freeBoundaries", Json::Arr(boundaries)),
    ]);
    out
}

fn kind(error: &KernelError) -> &'static str {
    match error {
        KernelError::UnsupportedOperation { .. } => "unsupported",
        KernelError::IoFormatError { .. } => "io",
        KernelError::InvalidTopology { .. } => "topology",
        KernelError::InvalidParameter { .. } => "parameter",
        _ => "geometry",
    }
}

fn failure(kind: &str, message: String) -> Json {
    Json::Obj(vec![
        ("ok", Json::Bool(false)),
        (
            "error",
            Json::Obj(vec![
                ("kind", Json::str(kind)),
                ("message", Json::Str(message)),
            ]),
        ),
    ])
}

fn main() -> ExitCode {
    let parsed = parse(std::env::args().skip(1));
    // The worker being replaced was killed after two minutes.
    std::thread::spawn(|| {
        std::thread::sleep(DEADLINE);
        println!("{}", failure("timeout", "the operation timed out".into()));
        std::process::exit(1);
    });
    let Some(result) = parsed.as_ref().and_then(run) else {
        println!("{}", failure("usage", USAGE.into()));
        return ExitCode::from(2);
    };
    match result {
        Ok(Json::Obj(mut fields)) => {
            fields.insert(0, ("ok", Json::Bool(true)));
            println!("{}", Json::Obj(fields));
            ExitCode::SUCCESS
        }
        Ok(other) => {
            println!("{other}");
            ExitCode::SUCCESS
        }
        Err(error) => {
            println!("{}", failure(kind(&error), error.to_string()));
            ExitCode::FAILURE
        }
    }
}
