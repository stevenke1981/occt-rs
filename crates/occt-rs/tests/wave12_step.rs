use occt_rs::{
    core::KernelResult,
    io::{
        LayerItems, StepAssemblyAttributes, StepLengthUnit, StepMaterial,
        read_step_assembly_with_attributes, write_step_assembly_with_attributes_in_unit,
    },
    math::{Point3, Trsf, Vec3},
    prim::MakeBox,
    topo::{Assembly, AssemblyNode, BRepStore, ColorRgb},
};

#[test]
fn assembly_attributes_survive_shared_occurrences() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let solid = MakeBox::new(Point3::ORIGIN, 4., 5., 6.).build(&mut store)?;
    let shell = store.solid(solid)?.outer_shell;
    let faces = &store.shell(shell)?.faces;
    let first = faces[0].id;
    let mut asm = Assembly::new("assembly");
    asm.add_node(AssemblyNode::part("first", solid, Trsf::IDENTITY));
    asm.add_node(AssemblyNode::part(
        "second",
        solid,
        Trsf::translation(Vec3::X * 10.),
    ));
    let mut attrs = StepAssemblyAttributes::default();
    attrs.face_colors.insert(first, ColorRgb::new(1., 0., 0.));
    attrs
        .instance_face_colors
        .insert((1, first), ColorRgb::new(0., 0., 1.));
    attrs.layers.insert(
        "paint's layer".into(),
        LayerItems {
            solids: vec![solid],
            faces: vec![first],
        },
    );
    attrs.solid_materials.insert(solid, vec!["6061-T6".into()]);
    attrs.material_details.insert(
        solid,
        vec![StepMaterial {
            name: "6061-T6".into(),
            description: "aluminium".into(),
            density_g_cm3: Some(2.7),
        }],
    );
    let text =
        write_step_assembly_with_attributes_in_unit(&store, &asm, &attrs, StepLengthUnit::Inch)?;
    let mut result = BRepStore::new();
    let (tree, actual) = read_step_assembly_with_attributes(&text, &mut result)?;
    let mut doc = occt_rs::io::parse_step(&text)?;
    assert_eq!(doc.load_assembly(&mut BRepStore::new())?, tree);
    let density = doc
        .entities
        .iter()
        .position(|e| e.entity_type == "MEASURE_REPRESENTATION_ITEM")
        .expect("density");
    // Plain geometry tolerates an unknown material unit, but a caller that
    // explicitly requests material attributes must not get an unscaled value.
    doc.entities[density].params = "'density',2.7,#9999999".into();
    assert_eq!(doc.load_assembly(&mut BRepStore::new())?, tree);
    assert!(
        doc.load_assembly_with_attributes(&mut BRepStore::new())
            .is_err()
    );
    doc.entities[density].params = "'density',NaN,#9999999".into();
    assert!(doc.load_assembly(&mut BRepStore::new()).is_err());
    assert!(
        doc.load_assembly_with_attributes(&mut BRepStore::new())
            .is_err()
    );
    let instances = tree.flatten();
    assert_eq!(instances.len(), 2);
    assert_eq!(instances[0].solid, instances[1].solid);
    assert_eq!(actual.face_colors.len(), 1);
    assert_eq!(actual.instance_face_colors.len(), 1);
    assert_eq!(
        actual.instance_face_colors.values().next(),
        Some(&ColorRgb::new(0., 0., 1.))
    );
    assert_eq!(
        actual.instance_face_colors.keys().next().map(|(i, _)| *i),
        Some(1)
    );
    assert_eq!(actual.layers["paint's layer"].faces.len(), 1);
    assert_eq!(
        actual.layers["paint's layer"].solids,
        vec![instances[0].solid]
    );
    assert_eq!(
        actual.material_details[&instances[0].solid][0],
        StepMaterial {
            name: "6061-T6".into(),
            description: "aluminium".into(),
            density_g_cm3: Some(2.7)
        }
    );
    Ok(())
}
