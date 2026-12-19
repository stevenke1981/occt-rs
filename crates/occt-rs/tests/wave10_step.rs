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

#[test]
fn shared_part_preserves_per_instance_colors_and_single_definition() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let id = MakeBox::new(Point3::ORIGIN, 10., 20., 5.).build(&mut s)?;
    let red = ColorRgb::new(0.9, 0.1, 0.1);
    let blue = ColorRgb::new(0.1, 0.2, 0.9);
    let mut asm = Assembly::new("colored_pair");
    asm.add_node(AssemblyNode::part("red_part", id, Trsf::IDENTITY).with_color(red));
    asm.add_node(
        AssemblyNode::part("blue_part", id, Trsf::translation(Vec3::X * 30.)).with_color(blue),
    );
    asm.add_node(AssemblyNode::part(
        "plain_part",
        id,
        Trsf::translation(Vec3::Y * 40.),
    ));
    let text = write_step_assembly_in_unit(&s, &asm, Millimetre)?;
    assert_eq!(text.matches("= MANIFOLD_SOLID_BREP(").count(), 1);
    assert_eq!(text.matches("= PRODUCT_DEFINITION(").count(), 1 + 1);
    assert_eq!(
        text.matches("= CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM(")
            .count(),
        2
    );
    let mut dst = BRepStore::new();
    let tree = read_step_assembly(&text, &mut dst)?;
    let flat = tree.flatten();
    assert_eq!(flat.len(), 3);
    assert_eq!(flat[0].solid, flat[1].solid);
    assert_eq!(flat[0].solid, flat[2].solid);
    assert_eq!(flat[0].name, "red_part");
    assert_eq!(flat[1].name, "blue_part");
    assert_eq!(flat[2].name, "plain_part");
    assert_eq!(flat[0].color, Some(red));
    assert_eq!(flat[1].color, Some(blue));
    assert_eq!(flat[2].color, None);
    assert!(
        flat[1]
            .world_transform
            .apply_point(Point3::ORIGIN)
            .distance(Point3::new(30., 0., 0.))
            < 1e-9
    );
    assert!(
        flat[2]
            .world_transform
            .apply_point(Point3::ORIGIN)
            .distance(Point3::new(0., 40., 0.))
            < 1e-9
    );
    Ok(())
}

#[test]
fn multiple_product_representations_and_attributes_do_not_duplicate() -> KernelResult<()> {
    use occt_rs::io::{StepEntity, read_step_assembly_with_attributes};
    let mut s = BRepStore::new();
    let id = MakeBox::new(Point3::ORIGIN, 4., 5., 6.).build(&mut s)?;
    let mut asm = Assembly::new("multi_rep");
    asm.add_node(AssemblyNode::part(
        "block",
        id,
        Trsf::translation(Vec3::X * 10.),
    ));
    let mut doc = parse_step(&write_step_assembly_in_unit(&s, &asm, Millimetre)?)?;
    let solid_id = doc
        .entities
        .iter()
        .find(|e| e.entity_type == "MANIFOLD_SOLID_BREP")
        .expect("solid")
        .id;
    let face_id = doc
        .entities
        .iter()
        .find(|e| e.entity_type == "ADVANCED_FACE")
        .expect("face")
        .id;
    let (part_pds, part_rep) = {
        let mut found = None;
        for e in &doc.entities {
            if e.entity_type == "SHAPE_DEFINITION_REPRESENTATION" {
                let parts: Vec<&str> = e.params.split(',').collect();
                let rep_id: u64 = parts[1]
                    .trim()
                    .trim_start_matches('#')
                    .parse()
                    .expect("rep");
                if doc.entities.iter().any(|r| {
                    r.id == rep_id && r.entity_type == "ADVANCED_BREP_SHAPE_REPRESENTATION"
                }) {
                    let pds_id: u64 = parts[0]
                        .trim()
                        .trim_start_matches('#')
                        .parse()
                        .expect("pds");
                    found = Some((pds_id, rep_id));
                }
            }
        }
        found.expect("part representation")
    };
    let ctx_id = doc
        .entities
        .iter()
        .find(|e| e.id == part_rep)
        .and_then(|e| e.params.rsplit_once(','))
        .expect("ctx")
        .1
        .trim()
        .trim_start_matches('#')
        .parse::<u64>()
        .expect("ctx id");
    // Attach a second representation listing the same solid (must not double-count),
    // plus a face color, a presentation layer, and a material designation.
    let part_def_id = doc
        .entities
        .iter()
        .find(|e| e.id == part_pds)
        .and_then(|e| e.params.rsplit_once(','))
        .expect("def")
        .1
        .trim()
        .trim_start_matches('#')
        .parse::<u64>()
        .expect("def id");
    let extras = [
        (
            99100,
            "ADVANCED_BREP_SHAPE_REPRESENTATION",
            format!("'dup',(#{solid_id}),#{ctx_id}"),
        ),
        (
            99101,
            "SHAPE_DEFINITION_REPRESENTATION",
            format!("#{part_pds},#99100"),
        ),
        (99102, "COLOUR_RGB", "'',0.2,0.8,0.3".into()),
        (99103, "FILL_AREA_STYLE_COLOUR", "'',#99102".into()),
        (99104, "FILL_AREA_STYLE", "'',(#99103)".into()),
        (99105, "SURFACE_STYLE_FILL_AREA", "#99104".into()),
        (99106, "SURFACE_SIDE_STYLE", "'',(#99105)".into()),
        (99107, "SURFACE_STYLE_USAGE", ".BOTH.,#99106".into()),
        (99108, "PRESENTATION_STYLE_ASSIGNMENT", "(#99107)".into()),
        (99109, "STYLED_ITEM", format!("'',(#99108),#{face_id}")),
        (
            99110,
            "PRESENTATION_LAYER_ASSIGNMENT",
            format!("'machined','',( #{solid_id},#{face_id})"),
        ),
        (
            99111,
            "MATERIAL_DESIGNATION",
            format!("'6061-T6',(#{part_def_id})"),
        ),
    ];
    for (eid, etype, params) in extras {
        doc.entities.push(StepEntity {
            id: eid,
            entity_type: etype.into(),
            params,
        });
    }
    let mut dst = BRepStore::new();
    let text = format!(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('test'),'2;1');\nFILE_NAME('t.stp','2026-12-19',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n{}\nENDSEC;\nEND-ISO-10303-21;\n",
        doc.entities
            .iter()
            .map(|e| format!(
                "#{} = {}{};",
                e.id,
                if e.entity_type.is_empty() {
                    format!("({})", e.params)
                } else {
                    format!("{}({})", e.entity_type, e.params)
                },
                ""
            ))
            .collect::<Vec<_>>()
            .join("\n")
    );
    let (tree, attrs) = read_step_assembly_with_attributes(&text, &mut dst)?;
    let flat = tree.flatten();
    assert_eq!(flat.len(), 1);
    assert_eq!(attrs.face_colors.len(), 1);
    let face_rgb = attrs.face_colors.values().next().copied().expect("rgb");
    // STEP sRGB 0.8 corresponds to linear green 0.60382734.
    assert!((face_rgb.g - 0.60382734).abs() < 1e-6);
    let layer = attrs.layers.get("machined").expect("layer");
    assert_eq!(layer.solids, vec![flat[0].solid]);
    assert_eq!(layer.faces.len(), 1);
    assert_eq!(
        attrs.solid_materials.get(&flat[0].solid),
        Some(&vec!["6061-T6".to_owned()])
    );
    Ok(())
}

#[test]
fn adjacent_float_thin_box_roundtrips_in_millimetres() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let x0 = 1_000_000_000_000.000_1_f64;
    let x1 = f64::from_bits(x0.to_bits() + 1);
    let width = x1 - x0;
    let thin = MakeBox::new(Point3::new(x0, 0., 0.), width, 10., 10.).build(&mut s)?;
    let text = write_step_solids_in_unit(&s, &[thin], "thin", Millimetre)?;
    let mut dst = BRepStore::new();
    let loaded = read_step_solids(&text, &mut dst)?[0];
    let bb = dst.solid_bbox(loaded)?;
    assert_ne!(bb.min.x, bb.max.x);
    assert_eq!(bb.min.x, x0);
    assert_eq!(bb.max.x, x1);
    assert_eq!(bb.size().x, width);
    Ok(())
}

#[test]
fn mixed_unit_rotated_assembly_inch_parent_mm_child() -> KernelResult<()> {
    use occt_rs::core::SurfaceDescriptor;
    let mut s = BRepStore::new();
    let cyl = MakeCylinder::new(Ax3::STANDARD, 5., 20.).build(&mut s)?;
    let mut asm = Assembly::new("mixed_units");
    let pose =
        Trsf::translation(Vec3::new(50.8, 25.4, 0.)).compose(&Trsf::rotation(Ax1::OZ, FRAC_PI_2));
    asm.add_node(AssemblyNode::part("pin", cyl, pose));
    let mut doc = parse_step(&write_step_assembly_in_unit(&s, &asm, Millimetre)?)?;
    // Switch parent assembly context to INCH and convert its placement origin (50.8, 25.4, 0) mm -> (2, 1, 0) in.
    use occt_rs::io::StepEntity;
    let part_rep = doc
        .entities
        .iter()
        .find(|e| e.entity_type == "ADVANCED_BREP_SHAPE_REPRESENTATION")
        .expect("part rep")
        .id;
    let parent_rep = doc
        .entities
        .iter()
        .find(|e| e.entity_type == "SHAPE_REPRESENTATION")
        .expect("parent rep")
        .id;
    let pose_axis_id = doc
        .entities
        .iter()
        .find(|e| e.entity_type == "ITEM_DEFINED_TRANSFORMATION")
        .and_then(|e| e.params.rsplit_once(','))
        .expect("to axis")
        .1
        .trim()
        .trim_start_matches('#')
        .parse::<u64>()
        .expect("axis id");
    let pose_pt_id = doc
        .entities
        .iter()
        .find(|e| e.id == pose_axis_id)
        .and_then(|e| e.params.split(',').nth(1))
        .expect("origin")
        .trim()
        .trim_start_matches('#')
        .parse::<u64>()
        .expect("pt id");
    if let Some(pt) = doc.entities.iter_mut().find(|e| e.id == pose_pt_id) {
        pt.params = "'',(2.0,1.0,0.0)".into();
    }
    let inch_entities = [
        (
            99200,
            "",
            "LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.)".into(),
        ),
        (99201, "LENGTH_MEASURE_WITH_UNIT", "25.4,#99200".into()),
        (
            99202,
            "DIMENSIONAL_EXPONENTS",
            "1.,0.,0.,0.,0.,0.,0.".into(),
        ),
        (
            99203,
            "",
            "CONVERSION_BASED_UNIT('INCH',#99201) LENGTH_UNIT() NAMED_UNIT(#99202)".into(),
        ),
        (
            99204,
            "",
            "GLOBAL_UNIT_ASSIGNED_CONTEXT((#99203)) REPRESENTATION_CONTEXT('','')".into(),
        ),
    ];
    for (eid, etype, params) in inch_entities {
        doc.entities.push(StepEntity {
            id: eid,
            entity_type: etype.into(),
            params,
        });
    }
    if let Some(rep) = doc.entities.iter_mut().find(|e| e.id == parent_rep) {
        rep.params = format!("{},#99204", rep.params.rsplit_once(',').expect("ctx").0);
    }
    assert_ne!(part_rep, parent_rep);
    let mut dst = BRepStore::new();
    let placed = doc.load_solids(&mut dst)?[0];
    let p = solid_analytic_properties(&dst, placed)?.expect("cylinder");
    assert!((p.volume - std::f64::consts::PI * 25. * 20.).abs() < 1e-7);
    assert!(p.centroid.distance(Point3::new(50.8, 25.4, 10.)) < 1e-8);
    let cyl_radius = dst
        .solid_faces(placed)?
        .into_iter()
        .find_map(|f| match dst.face(f.id).ok()?.surface.descriptor() {
            Some(SurfaceDescriptor::Cylinder { radius, .. }) => Some(radius),
            _ => None,
        })
        .expect("cyl face");
    assert!((cyl_radius - 5.).abs() < 1e-9);
    // Verify rotation carried across mixed units: local X maps to world +Y.
    let tree = doc.load_assembly(&mut BRepStore::new())?;
    let wf = tree.flatten()[0].world_transform;
    assert!((wf.apply_vec(Vec3::X) - Vec3::Y).norm() < 1e-9);
    Ok(())
}
