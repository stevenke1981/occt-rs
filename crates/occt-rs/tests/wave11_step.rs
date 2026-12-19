//! STEPCAF-style presentation contexts, independent of the legacy override.
use occt_rs::{
    core::KernelResult,
    io::{StepDocument, parse_step, write_step_assembly},
    math::{Point3, Trsf},
    prim::MakeBox,
    topo::{Assembly, AssemblyNode, BRepStore, ColorRgb},
};

const RED: ColorRgb = ColorRgb::new(1., 0., 0.);
const BLUE: ColorRgb = ColorRgb::new(0., 0., 1.);

#[test]
fn stepcaf_srgb_matches_linear_quantity_color() -> KernelResult<()> {
    let mut doc = sample()?;
    for e in &mut doc.entities {
        if e.entity_type == "COLOUR_RGB" {
            e.params = "'',0.9,0.1,0.01".into();
        }
    }
    let mut store = BRepStore::new();
    let tree = doc.load_assembly(&mut store)?;
    let c = tree.flatten()[0].color.expect("colored instance");
    assert!((f64::from(c.r) - 0.78741223).abs() < 1e-7);
    assert!((c.g - 0.010022826).abs() < 1e-7);
    assert!((c.b - 0.000773994).abs() < 1e-8);
    let encoded = parse_step(&write_step_assembly(&mut store, &tree)?)?;
    let rgb = encoded
        .entities
        .iter()
        .find(|e| e.entity_type == "COLOUR_RGB")
        .expect("RGB");
    for (field, expected) in rgb.params.split(',').skip(1).zip([0.9, 0.1, 0.01]) {
        assert!((field.parse::<f64>().expect("channel") - expected).abs() < 1e-7);
    }
    let bad = doc
        .entities
        .iter_mut()
        .find(|e| e.entity_type == "COLOUR_RGB")
        .expect("RGB");
    bad.params = "'',0.,1.01,0.".into();
    assert!(doc.load_assembly(&mut store).is_err());
    Ok(())
}

fn sample() -> KernelResult<StepDocument> {
    let mut store = BRepStore::new();
    let id = MakeBox::new(Point3::ORIGIN, 10., 20., 5.).build(&mut store)?;
    let mut asm = Assembly::new("overlapping instances");
    for (name, color) in [("red", Some(RED)), ("blue", Some(BLUE)), ("plain", None)] {
        let mut part = AssemblyNode::part(name, id, Trsf::IDENTITY);
        part.color = color;
        asm.add_node(part);
    }
    parse_step(&write_step_assembly(&mut store, &asm)?)
}

#[test]
fn both_style_encodings_preserve_coincident_occurrences() -> KernelResult<()> {
    let source = sample()?;
    for legacy in [false, true] {
        let mut doc = source.clone();
        doc.entities.retain(|e| {
            if legacy {
                !(e.entity_type == "STYLED_ITEM" && e.params.starts_with("'color'"))
            } else {
                e.entity_type != "CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM"
            }
        });
        doc.entities.reverse();
        let tree = doc.load_assembly(&mut BRepStore::new())?;
        let parts = tree.flatten();
        assert_eq!(parts.len(), 3);
        for p in &parts {
            assert_eq!(p.solid, parts[0].solid);
            assert_eq!(
                p.color,
                match p.name.as_str() {
                    "red" => Some(RED),
                    "blue" => Some(BLUE),
                    "plain" => None,
                    _ => panic!("unknown instance"),
                }
            );
        }
    }
    Ok(())
}

#[test]
fn predefined_override_and_unrelated_context_do_not_recolor_the_part() -> KernelResult<()> {
    let mut doc = sample()?;
    doc.entities
        .retain(|e| e.entity_type != "CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM");
    let base = doc
        .entities
        .iter()
        .find(|e| e.entity_type == "STYLED_ITEM")
        .expect("base")
        .id;
    let unrelated = doc
        .entities
        .iter()
        .find(|e| e.entity_type == "ADVANCED_BREP_SHAPE_REPRESENTATION")
        .expect("part")
        .id;
    for e in &mut doc.entities {
        if e.entity_type == "COLOUR_RGB" {
            e.entity_type = "DRAUGHTING_PRE_DEFINED_COLOUR".into();
            e.params = "'cyan'".into();
        }
        if e.entity_type == "STYLED_ITEM" && e.id != base {
            e.entity_type = "OVER_RIDING_STYLED_ITEM".into();
            e.params.push_str(&format!(",#{base}"));
        }
    }
    let style = doc
        .entities
        .iter_mut()
        .find(|e| e.entity_type == "PRESENTATION_STYLE_BY_CONTEXT")
        .expect("style");
    let (first, _) = style.params.rsplit_once(',').expect("context");
    style.params = format!("{first},#{unrelated}");
    let tree = doc.load_assembly(&mut BRepStore::new())?;
    let parts = tree.flatten();
    assert_eq!(parts[0].color, None);
    assert_eq!(parts[1].color, Some(ColorRgb::new(0., 1., 1.)));
    assert_eq!(parts[2].color, None);
    Ok(())
}

#[test]
fn dangling_style_context_fails_and_a_clean_retry_succeeds() -> KernelResult<()> {
    let mut doc = sample()?;
    let mut store = BRepStore::new();
    let style = doc
        .entities
        .iter_mut()
        .find(|e| e.entity_type == "PRESENTATION_STYLE_BY_CONTEXT")
        .expect("style");
    let (assignment, _) = style.params.rsplit_once(',').expect("split");
    style.params = format!("{assignment},#999999");
    assert!(doc.load_assembly(&mut store).is_err());
    assert_eq!(sample()?.load_assembly(&mut store)?.flatten().len(), 3);
    Ok(())
}
