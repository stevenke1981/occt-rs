//! In-process timing for parsing vs topology and attribute construction on a large
//! multi-level, multi-color, attributed STEP assembly (excludes CLI startup cost).
//! Run with: cargo test -p occt-rs --release --test wave12_timing -- --ignored --nocapture
use occt_rs::{
    core::KernelResult,
    io::{
        LayerItems, StepAssemblyAttributes, StepLengthUnit, StepMaterial, parse_step,
        write_step_assembly_with_attributes_in_unit,
    },
    math::{Ax1, Point3, Trsf, Vec3},
    prim::{MakeBox, MakeCylinder},
    topo::{Assembly, AssemblyNode, BRepStore, ColorRgb},
};
use std::{f64::consts::FRAC_PI_2, hint::black_box, time::Instant};

fn build_large_assembly() -> KernelResult<(String, usize)> {
    let mut store = BRepStore::new();
    let plate = MakeBox::new(Point3::ORIGIN, 20., 12., 4.).build(&mut store)?;
    let pin = MakeCylinder::new(occt_rs::math::Ax3::STANDARD, 2.5, 10.).build(&mut store)?;
    let plate_face = store.shell(store.solid(plate)?.outer_shell)?.faces[0].id;

    let palette = [
        ColorRgb::new(0.85, 0.2, 0.2),
        ColorRgb::new(0.2, 0.45, 0.85),
        ColorRgb::new(0.2, 0.72, 0.35),
        ColorRgb::new(0.85, 0.68, 0.25),
    ];
    let mut asm = Assembly::new("large_multi_level");
    let mut attrs = StepAssemblyAttributes::default();
    attrs
        .face_colors
        .insert(plate_face, ColorRgb::new(0.9, 0.5, 0.1));
    attrs.layers.insert(
        "structure".into(),
        LayerItems {
            solids: vec![plate],
            faces: vec![plate_face],
        },
    );
    attrs.layers.insert(
        "fasteners".into(),
        LayerItems {
            solids: vec![pin],
            faces: vec![],
        },
    );
    attrs.material_details.insert(
        plate,
        vec![StepMaterial {
            name: "6061-T6".into(),
            description: "aluminium".into(),
            density_g_cm3: Some(2.7),
        }],
    );
    attrs.material_details.insert(
        pin,
        vec![StepMaterial {
            name: "304".into(),
            description: "stainless steel".into(),
            density_g_cm3: Some(8.0),
        }],
    );

    let mut inst_idx = 0usize;
    for bay in 0..4usize {
        let mut bay_children = Vec::with_capacity(8);
        for row in 0..8usize {
            let mut row_children = Vec::with_capacity(8);
            for col in 0..8usize {
                let is_pin = (row + col) % 2 == 1;
                let solid = if is_pin { pin } else { plate };
                let x = col as f64 * 25.;
                let y = row as f64 * 16.;
                let pose = Trsf::translation(Vec3::new(x, y, 0.))
                    .compose(&Trsf::rotation(Ax1::OZ, (col % 4) as f64 * FRAC_PI_2));
                let node = AssemblyNode::part(format!("b{bay}_r{row}_c{col}"), solid, pose)
                    .with_color(palette[(bay + row + col) % palette.len()]);
                if !is_pin && col % 4 == 0 {
                    attrs.instance_face_colors.insert(
                        (inst_idx, plate_face),
                        palette[(inst_idx + 1) % palette.len()],
                    );
                }
                row_children.push(node);
                inst_idx += 1;
            }
            bay_children.push(AssemblyNode::group(
                format!("row_{bay}_{row}"),
                Trsf::translation(Vec3::new(0., row as f64 * 140., 0.)),
                row_children,
            ));
        }
        asm.add_node(AssemblyNode::group(
            format!("bay_{bay}"),
            Trsf::translation(Vec3::new(bay as f64 * 250., 0., 0.)),
            bay_children,
        ));
    }
    let text = write_step_assembly_with_attributes_in_unit(
        &store,
        &asm,
        &attrs,
        StepLengthUnit::Millimetre,
    )?;
    Ok((text, inst_idx))
}

fn median_ns<T>(
    name: &str,
    batches: usize,
    ops: usize,
    mut f: impl FnMut() -> KernelResult<T>,
) -> KernelResult<()> {
    black_box(f()?);
    let mut samples = Vec::with_capacity(batches);
    for _ in 0..batches {
        let start = Instant::now();
        for _ in 0..ops {
            black_box(f()?);
        }
        samples.push(start.elapsed().as_nanos() / ops as u128);
    }
    samples.sort_unstable();
    println!(
        "{name}: {} ns/op ({:.3} ms/op)",
        samples[batches / 2],
        samples[batches / 2] as f64 / 1e6
    );
    Ok(())
}

#[test]
#[ignore = "manual release timing"]
fn large_assembly_parse_and_build_timing() -> KernelResult<()> {
    let (text, instances) = build_large_assembly()?;
    let doc = parse_step(&text)?;
    println!(
        "large assembly: {} bytes, {} STEP entities, {} leaf occurrences",
        text.len(),
        doc.entities.len(),
        instances
    );
    median_ns("parse_step", 21, 5, || parse_step(&text))?;
    median_ns(
        "load_assembly (attributes collected and discarded)",
        21,
        5,
        || doc.load_assembly(&mut BRepStore::new()),
    )?;
    median_ns("load_assembly_with_attributes", 21, 5, || {
        doc.load_assembly_with_attributes(&mut BRepStore::new())
    })?;
    let (asm, attrs) = doc.load_assembly_with_attributes(&mut BRepStore::new())?;
    let plain = doc.load_assembly(&mut BRepStore::new())?;
    assert_eq!(plain, asm);
    assert_eq!(asm.flatten().len(), instances);
    assert_eq!(attrs.face_colors.len(), 1);
    assert_eq!(attrs.instance_face_colors.len(), 32);
    assert_eq!(attrs.layers.len(), 2);
    assert_eq!(attrs.material_details.len(), 2);
    println!(
        "loaded attrs: face_colors={} instance_face_colors={} layers={} materials={}",
        attrs.face_colors.len(),
        attrs.instance_face_colors.len(),
        attrs.layers.len(),
        attrs.material_details.len()
    );
    Ok(())
}
