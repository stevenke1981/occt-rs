//! Writing what the STEP reader returns: product structure, names, colours,
//! layers, materials and validation properties.

use std::collections::BTreeSet;

use occt_rs::core::KernelResult;
use occt_rs::exchange::{self, Body, Format, ShapeSet};
use occt_rs::io::{
    StepAssemblyAttributes, StepLengthUnit, StepProtocol,
    write_step_assembly_with_attributes_in_unit,
};
use occt_rs::math::{Point3, Trsf, Vec3};
use occt_rs::prim::MakeBox;
use occt_rs::topo::{Assembly, AssemblyNode, BRepStore, ColorRgb, FaceId};

/// Written by Open CASCADE (`scripts/oracle_step_attributes.py --fixtures`):
/// an assembly used twice inside another, with a trimmed NURBS solid and an
/// open shell.
const TWO_LEVEL: &str = include_str!("r15_data/occt_two_level.step");
/// Occurrence colours on parts and on a whole sub-assembly.
const OCCURRENCES: &str = include_str!("r15_data/occt_occurrence_colors.step");

fn rgb(color: Option<ColorRgb>) -> String {
    color.map_or_else(
        || "-".to_owned(),
        |c| format!("{:.3}/{:.3}/{:.3}", c.r, c.g, c.b),
    )
}

/// The faces of a body in shell order.
fn faces(set: &ShapeSet, body: Body) -> KernelResult<Vec<FaceId>> {
    let shells = match body {
        Body::Solid(id) => {
            let solid = set.store.solid(id)?;
            std::iter::once(solid.outer_shell)
                .chain(solid.inner_shells.iter().copied())
                .collect()
        }
        Body::Shell(id) => vec![id],
    };
    let mut out = Vec::new();
    for shell in shells {
        out.extend(set.store.shell(shell)?.faces.iter().map(|f| f.id));
    }
    Ok(out)
}

/// Everything a file says about its parts, one line each, in a fixed order.
fn describe(set: &mut ShapeSet) -> KernelResult<Vec<String>> {
    let report = exchange::report(set)?;
    let mut out = Vec::new();
    for (index, (part, body)) in set.parts.iter().zip(&report.bodies).enumerate() {
        assert!(body.valid, "{}: {:?}", part.name, body.issues);
        let details = set.details.get(&index).cloned().unwrap_or_default();
        let source = details.source.as_ref();
        let path: Vec<String> = source
            .map_or(&[][..], |s| &s.path)
            .iter()
            .map(|o| format!("{}({}) {}", o.name, o.product, rgb(o.color)))
            .collect();
        let mut face_attributes = Vec::new();
        for (number, face) in faces(set, part.body)?.iter().enumerate() {
            if let Some(&color) = set.face_colors.get(face) {
                face_attributes.push(format!("{number}:{}", rgb(Some(color))));
            }
            if let Some(layers) = set.face_layers.get(face) {
                face_attributes.push(format!("{number}:{layers:?}"));
            }
        }
        let materials: Vec<_> = details
            .materials
            .iter()
            .map(|m| (&m.name, &m.description, m.density_g_cm3))
            .collect();
        let declared: Vec<String> = body
            .validation
            .iter()
            .map(|c| {
                assert!(c.relative_error < 1e-6, "{}: {c:?}", part.name);
                format!("{} {:.6}", c.quantity, c.declared)
            })
            .collect();
        let t = part.placement;
        let moved = t.apply_point(Point3::new(1.0, 2.0, 3.0));
        out.push(format!(
            "{path:?} {} colour {} own {} at {:.6},{:.6},{:.6} volume {:.6} area {:.6} \
             {materials:?} {:?} {declared:?} {face_attributes:?}",
            part.name,
            rgb(part.color),
            rgb(source.and_then(|s| s.own_color)),
            moved.x,
            moved.y,
            moved.z,
            body.volume.unwrap_or(0.0),
            body.area.unwrap_or(0.0),
            details.layers,
        ));
    }
    out.sort();
    Ok(out)
}

fn count(text: &str, entity: &str) -> usize {
    text.matches(&format!("= {entity}(")).count()
}

/// Reads, writes, reads, writes and reads again; returns the first output.
fn round_trip(source: &str, protocol: StepProtocol) -> KernelResult<String> {
    let mut set = exchange::load_bytes(source.as_bytes(), None)?;
    assert!(set.warnings.is_empty(), "{:?}", set.warnings);
    let expected = describe(&mut set)?;
    let mut text = source.to_owned();
    let mut first = String::new();
    for _ in 0..2 {
        let mut set = exchange::load_bytes(text.as_bytes(), None)?;
        let parts = 0..set.parts.len();
        text = exchange::write_shapes(&mut set, parts, Format::Step, protocol)?;
        let mut again = exchange::load_bytes(text.as_bytes(), None)?;
        assert!(again.warnings.is_empty(), "{:?}", again.warnings);
        assert_eq!(describe(&mut again)?, expected);
        if first.is_empty() {
            first.clone_from(&text);
        }
    }
    Ok(first)
}

#[test]
fn a_nested_assembly_keeps_structure_and_attributes() -> KernelResult<()> {
    let text = round_trip(TWO_LEVEL, StepProtocol::Ap242)?;
    // top, sub, block, drilled and skin, each written once.
    assert_eq!(count(&text, "PRODUCT"), 5);
    assert_eq!(count(&text, "MANIFOLD_SOLID_BREP"), 2);
    assert_eq!(count(&text, "SHELL_BASED_SURFACE_MODEL"), 1);
    // subA, subB, skinA, loose, and left, right and hole in `sub`.
    assert_eq!(count(&text, "NEXT_ASSEMBLY_USAGE_OCCURRENCE"), 7);
    let set = exchange::load_bytes(TWO_LEVEL.as_bytes(), None)?;
    assert_eq!(set.parts.len(), 8);
    let layers: BTreeSet<&String> = set.face_layers.values().flatten().collect();
    assert_eq!(layers.len(), 1);
    Ok(())
}

#[test]
fn a_colour_on_a_sub_assembly_reaches_its_parts_and_survives() -> KernelResult<()> {
    let set = exchange::load_bytes(OCCURRENCES.as_bytes(), None)?;
    // The uncoloured ball shows the colour of the sub-assembly above it, the
    // grey pin keeps its own.
    let shown: Vec<(String, String)> = set
        .parts
        .iter()
        .enumerate()
        .map(|(i, p)| {
            let path = &set.details[&i].source.as_ref().map(|s| s.path.clone());
            let branch = path
                .as_ref()
                .and_then(|p| p.get(1))
                .map_or("", |o| o.name.as_str());
            (format!("{branch}/{}", p.name), rgb(p.color))
        })
        .collect();
    let magenta = rgb(Some(ColorRgb::new(1.0, 0.0, 1.0)));
    assert!(
        shown.contains(&("magenta/ball1".to_owned(), magenta)),
        "{shown:?}"
    );
    assert!(
        shown.contains(&("plain/ball1".to_owned(), "-".to_owned())),
        "{shown:?}"
    );
    round_trip(OCCURRENCES, StepProtocol::Ap214)?;
    Ok(())
}

#[test]
fn changes_made_after_loading_are_written() -> KernelResult<()> {
    let mut set = exchange::load_bytes(TWO_LEVEL.as_bytes(), None)?;
    let left = set.parts.iter().position(|p| p.name == "left").unwrap_or(0);
    let blue = ColorRgb::new(0.0, 0.0, 1.0);
    set.parts[left].color = Some(blue);
    set.parts[left].name = "port".to_owned();
    let parts = 0..set.parts.len();
    let text = exchange::write_shapes(&mut set, parts, Format::Step, StepProtocol::Ap214)?;
    let again = exchange::load_bytes(text.as_bytes(), None)?;
    let renamed: Vec<_> = again.parts.iter().filter(|p| p.name == "port").collect();
    // `sub` is now two different products, so that only one of them changes.
    assert_eq!(renamed.len(), 1);
    assert_eq!(rgb(renamed[0].color), rgb(Some(blue)));
    assert_eq!(again.parts.len(), set.parts.len());
    Ok(())
}

#[test]
fn face_colours_of_single_occurrences_survive() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let solid = MakeBox::new(Point3::ORIGIN, 1.0, 2.0, 3.0).build(&mut store)?;
    let face = store.solid_faces(solid)?[0].id;
    let mut assembly = Assembly::new("pair");
    for (name, x) in [("a", 0.0), ("b", 5.0)] {
        let pose = Trsf::translation(Vec3::new(x, 0.0, 0.0));
        assembly.add_node(AssemblyNode::part(name, solid, pose));
    }
    let mut attributes = StepAssemblyAttributes::default();
    attributes
        .face_colors
        .insert(face, ColorRgb::new(1.0, 0.0, 0.0));
    attributes
        .instance_face_colors
        .insert((1, face), ColorRgb::new(0.0, 1.0, 0.0));
    let text = write_step_assembly_with_attributes_in_unit(
        &store,
        &assembly,
        &attributes,
        StepLengthUnit::Millimetre,
    )?;
    let again = round_trip(&text, StepProtocol::Ap214)?;
    let set = exchange::load_bytes(again.as_bytes(), None)?;
    let mut colours: Vec<String> = set
        .face_colors
        .iter()
        .filter(|(face, _)| {
            set.parts
                .iter()
                .any(|p| faces(&set, p.body).is_ok_and(|f| f.contains(face)))
        })
        .map(|(_, &c)| rgb(Some(c)))
        .collect();
    colours.sort();
    assert_eq!(
        colours,
        [
            rgb(Some(ColorRgb::new(0.0, 1.0, 0.0))),
            rgb(Some(ColorRgb::new(1.0, 0.0, 0.0)))
        ]
    );
    Ok(())
}

#[test]
fn flat_and_mapped_files_survive_too() -> KernelResult<()> {
    round_trip(
        include_str!("r12_data/occt_attributes.step"),
        StepProtocol::Ap214,
    )?;
    let mapped = include_str!("r12_data/synthetic_creo_assembly_mapped.step");
    let mut set = exchange::load_bytes(mapped.as_bytes(), None)?;
    let before = exchange::report(&mut set)?;
    let parts = 0..set.parts.len();
    let text = exchange::write_shapes(&mut set, parts, Format::Step, StepProtocol::Ap214)?;
    let mut again = exchange::load_bytes(text.as_bytes(), None)?;
    let after = exchange::report(&mut again)?;
    assert_eq!(after.solids, before.solids);
    assert!((after.volume - before.volume).abs() < 1e-9 * before.volume);
    let names = |s: &ShapeSet| {
        let mut n: Vec<String> = s.parts.iter().map(|p| p.name.clone()).collect();
        n.sort();
        n
    };
    assert_eq!(names(&again), names(&set));
    Ok(())
}
