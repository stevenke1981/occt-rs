use StepLengthUnit::*;
use occt_rs::{
    core::KernelResult,
    io::{
        StepLengthUnit, parse_step, read_step_assembly, read_step_solids,
        write_step_assembly_in_unit, write_step_solids_in_unit,
    },
    math::{Ax1, Ax3, Point3, Trsf, Vec3},
    prim::{MakeBox, MakeCylinder},
    solid_analytic_properties,
    topo::{Assembly, AssemblyNode, BRepStore, ColorRgb},
};
use std::f64::consts::FRAC_PI_2;

fn assembly(unit: StepLengthUnit) -> KernelResult<String> {
    let mut s = BRepStore::new();
    let id = MakeBox::new(Point3::ORIGIN, 25.4, 50.8, 12.7).build(&mut s)?;
    let mut asm = Assembly::new("motor's base");
    let pose =
        Trsf::translation(Vec3::new(254., 25.4, 0.)).compose(&Trsf::rotation(Ax1::OZ, FRAC_PI_2));
    asm.add_node(
        AssemblyNode::group(
            "rail",
            pose,
            vec![
                AssemblyNode::part("left", id, Trsf::IDENTITY),
                AssemblyNode::part("right's", id, Trsf::translation(Vec3::X * 76.2)),
            ],
        )
        .with_color(ColorRgb::BRASS),
    );
    asm.add_node(
        AssemblyNode::part("spare", id, Trsf::translation(Vec3::Y * 127.))
            .with_color(ColorRgb::BRASS),
    );
    write_step_assembly_in_unit(&s, &asm, unit)
}

#[test]
fn nested_instances_share_definition_and_scale_once() -> KernelResult<()> {
    for unit in [Millimetre, Centimetre, Metre, Inch, Foot] {
        let text = assembly(unit)?;
        assert_eq!(text.matches("= MANIFOLD_SOLID_BREP(").count(), 1);
        assert_eq!(text.matches("= NEXT_ASSEMBLY_USAGE_OCCURRENCE(").count(), 4);
        let mut store = BRepStore::new();
        let tree = read_step_assembly(&text, &mut store)?;
        assert_eq!(tree.name, "motor's base");
        assert_eq!(tree.roots.len(), 2);
        assert_eq!(tree.roots[0].children[1].name, "right's");
        let parts = tree.flatten();
        assert_eq!(parts.len(), 3);
        for p in &parts {
            assert_eq!(p.solid, parts[0].solid);
            assert_eq!(p.color, Some(ColorRgb::BRASS));
        }
        assert!(
            parts[1]
                .world_transform
                .apply_point(Point3::ORIGIN)
                .distance(Point3::new(254., 101.6, 0.))
                < 1e-8
        );
        let ids = read_step_solids(&text, &mut store)?;
        assert_eq!(ids.len(), 3);
        for (id, expected) in ids
            .into_iter()
            .zip([[228.6, 38.1], [228.6, 114.3], [12.7, 152.4]])
        {
            let props = solid_analytic_properties(&store, id)?.expect("box");
            assert!((props.volume - 16387.064).abs() < 1e-7);
            assert!(
                props
                    .centroid
                    .distance(Point3::new(expected[0], expected[1], 6.35))
                    < 1e-8
            );
        }
    }
    Ok(())
}

#[test]
fn omitted_placement_axes_and_broken_references() -> KernelResult<()> {
    let text = assembly(Metre)?;
    let mut doc = parse_step(&text)?;
    // The first placement is the identity source frame for each occurrence.
    let frame = doc
        .entities
        .iter_mut()
        .find(|e| e.entity_type == "AXIS2_PLACEMENT_3D")
        .expect("source frame");
    let point = frame.params.split(',').nth(1).expect("origin").to_owned();
    frame.params = format!("'',{point},$,$");
    let tree = doc.load_assembly(&mut BRepStore::new())?;
    assert!(
        tree.flatten()[2]
            .world_transform
            .apply_vec(Vec3::X)
            .dot(Vec3::X)
            > 0.999999
    );
    for kind in [
        "ADVANCED_BREP_SHAPE_REPRESENTATION",
        "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION",
    ] {
        let mut broken = doc.clone();
        let e = broken
            .entities
            .iter_mut()
            .find(|e| e.entity_type == kind)
            .expect("entity");
        let (prefix, _) = e.params.rsplit_once(',').expect("fields");
        e.params = format!("{prefix},#999999");
        assert!(broken.load_solids(&mut BRepStore::new()).is_err(), "{kind}");
    }
    for kind in [
        "NEXT_ASSEMBLY_USAGE_OCCURRENCE",
        "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION",
        "SHAPE_DEFINITION_REPRESENTATION",
    ] {
        let mut missing = doc.clone();
        let i = missing
            .entities
            .iter()
            .position(|e| e.entity_type == kind)
            .expect("link");
        missing.entities.remove(i);
        assert!(missing.load_solids(&mut BRepStore::new()).is_err());
        missing.entities.retain(|e| e.entity_type != kind);
        assert!(missing.load_solids(&mut BRepStore::new()).is_err());
    }
    let bad = assembly(Inch)?.replace(
        "LENGTH_MEASURE_WITH_UNIT(25.4",
        "LENGTH_MEASURE_WITH_UNIT(-25.4",
    );
    assert!(read_step_assembly(&bad, &mut BRepStore::new()).is_err());
    Ok(())
}

#[test]
fn curved_dimensions_and_mixed_representation_units() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let cyl = MakeCylinder::new(
        Ax3 {
            origin: Point3::new(25.4, 0., 0.),
            ..Ax3::STANDARD
        },
        12.7,
        50.8,
    )
    .build(&mut s)?;
    for unit in [Millimetre, Metre, Inch, Foot] {
        let text = write_step_solids_in_unit(&s, &[cyl], "cyl", unit)?;
        let mut dst = BRepStore::new();
        let id = read_step_solids(&text, &mut dst)?[0];
        let p = solid_analytic_properties(&dst, id)?.expect("cylinder");
        assert!((p.volume - std::f64::consts::PI * 12.7 * 12.7 * 50.8).abs() < 1e-7);
        assert!(p.centroid.distance(Point3::new(25.4, 0., 25.4)) < 1e-8);
    }
    let mut doc = parse_step(&write_step_solids_in_unit(
        &s,
        &[cyl, cyl],
        "mix",
        Millimetre,
    )?)?;
    use occt_rs::io::StepEntity;
    doc.entities.push(StepEntity {
        id: 99991,
        entity_type: String::new(),
        params: "LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.CENTI.,.METRE.)".into(),
    });
    doc.entities.push(StepEntity {
        id: 99992,
        entity_type: String::new(),
        params: "GLOBAL_UNIT_ASSIGNED_CONTEXT((#99991)) REPRESENTATION_CONTEXT('','')".into(),
    });
    let rep = doc
        .entities
        .iter_mut()
        .rev()
        .find(|e| e.entity_type == "ADVANCED_BREP_SHAPE_REPRESENTATION")
        .expect("second shape");
    rep.params = format!("{},#99992", rep.params.rsplit_once(',').expect("context").0);
    let mut dst = BRepStore::new();
    let ids = doc.load_solids(&mut dst)?;
    let v0 = solid_analytic_properties(&dst, ids[0])?.expect("mm").volume;
    let v1 = solid_analytic_properties(&dst, ids[1])?.expect("cm").volume;
    assert!((v1 / v0 - 1000.).abs() < 1e-8);
    Ok(())
}
