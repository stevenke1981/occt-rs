//! SYNTHETIC files imitating the export habits of CATIA, SolidWorks, NX, Creo
//! and Inventor (`scripts/gen_step_styles.py`). None was written by those
//! systems, so passing here is not evidence about their real exports.

use std::f64::consts::PI;

use occt_rs::core::KernelResult;
use occt_rs::exchange::{self, ShapeSet};
use occt_rs::io::read_step_shapes;
use occt_rs::topo::BRepStore;

/// A 40 x 30 x 10 block with a hole of radius 6.
const BLOCK: (f64, f64) = (12000.0 - 360.0 * PI, 3800.0 + 48.0 * PI);

fn check(text: &str, (volume, area): (f64, f64), names: &[&str]) -> KernelResult<ShapeSet> {
    assert!(text.contains("SYNTHETIC"));
    let mut set = exchange::load_bytes(text.as_bytes(), None)?;
    let report = exchange::report(&mut set)?;
    assert!(report.valid, "{:?}", report.bodies);
    assert!(set.warnings.is_empty(), "{:?}", set.warnings);
    assert!(
        (report.volume - volume).abs() < 1e-9 * volume,
        "{} != {volume}",
        report.volume
    );
    assert!(
        (report.area - area).abs() < 1e-9 * area,
        "{} != {area}",
        report.area
    );
    let found: Vec<&str> = set.parts.iter().map(|p| p.name.as_str()).collect();
    assert_eq!(found, names);
    Ok(set)
}

fn units(text: &str) -> KernelResult<(Vec<String>, Vec<String>)> {
    let shapes = read_step_shapes(text, &mut BRepStore::new())?;
    Ok((shapes.length_units, shapes.angle_units))
}

#[test]
fn synthetic_catia_style() -> KernelResult<()> {
    let text = include_str!("r12_data/synthetic_catia_block.step");
    check(text, BLOCK, &["PartBody"])?;
    Ok(())
}

#[test]
fn synthetic_solidworks_style_in_inches() -> KernelResult<()> {
    let text = include_str!("r12_data/synthetic_solidworks_block_inch.step");
    let set = check(text, BLOCK, &["Boss-Extrude1"])?;
    assert_eq!(set.source_units, ["inch"]);
    assert!(set.parts[0].color.is_some());
    Ok(())
}

#[test]
fn synthetic_nx_style_with_degrees() -> KernelResult<()> {
    let text = include_str!("r12_data/synthetic_nx_cone_degrees.step");
    check(text, (52.0 * PI, 64.0 * PI), &["model1"])?;
    assert_eq!(units(text)?.1, ["degree"]);
    Ok(())
}

#[test]
fn synthetic_creo_style_with_nested_mapped_items() -> KernelResult<()> {
    let text = include_str!("r12_data/synthetic_creo_assembly_mapped.step");
    let mut set = check(text, (4.0 * BLOCK.0, 4.0 * BLOCK.1), &["SOLID1"; 4])?;
    let boxes = exchange::set_bbox(&mut set)?;
    // The second pair is turned upside down and moved 200 along y.
    assert!((boxes.min.z + 40.0).abs() < 1e-9, "{boxes:?}");
    assert!((boxes.max.x - 140.0).abs() < 1e-9, "{boxes:?}");
    Ok(())
}

#[test]
fn synthetic_inventor_style_in_centimetres() -> KernelResult<()> {
    let text = include_str!("r12_data/synthetic_inventor_block_cm.step");
    let set = check(text, BLOCK, &["Geh\u{e4}use \u{5e95}\u{5ea7}"])?;
    assert_eq!(set.source_units, ["cm"]);
    Ok(())
}
