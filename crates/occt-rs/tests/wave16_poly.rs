use occt_rs::{
    BooleanOp::{Common, Fuse},
    boolean_solids_exact,
    core::KernelResult,
    io::{read_step_solids, write_step_solids},
    math::{Ax1, Point3, Tolerance, Trsf},
    mesh::{analyze_mesh_quality, compute_mass_properties},
    prim::MakeBox,
    tessellate_solid,
    topo::{BRepStore, validate_solid, validate_solid_geometry},
    transform_solid,
};

#[test]
fn rotated_boxes_face_contact_and_lower_dimensional_contacts() -> KernelResult<()> {
    for (y, z, expected_count) in [(0., 0., 1), (1., 0.5, 1), (2., 0., 2), (2., 2., 2)] {
        let mut s = BRepStore::new();
        let a = MakeBox::new(Point3::ORIGIN, 2., 2., 2.).build(&mut s)?;
        let b = MakeBox::new(Point3::new(2., y, z), 2., 2., 2.).build(&mut s)?;
        let rotation = Trsf::rotation(Ax1::OY, 0.37);
        let a = transform_solid(&mut s, a, &rotation)?;
        let b = transform_solid(&mut s, b, &rotation)?;
        assert!(boolean_solids_exact(&mut s, a, b, Common, Tolerance::STANDARD)?.is_empty());
        for (a, b) in [(a, b), (b, a)] {
            let result = boolean_solids_exact(&mut s, a, b, Fuse, Tolerance::STANDARD)?;
            assert_eq!(result.len(), expected_count, "contact offset {y}, {z}");
            let step = write_step_solids(&s, &result, "contact")?;
            let mut loaded = BRepStore::new();
            let ids = read_step_solids(&step, &mut loaded)?;
            assert_eq!(ids.len(), expected_count);
            let mut volume = 0.;
            for id in ids {
                assert!(validate_solid(&loaded, id)?.is_closed_manifold);
                validate_solid_geometry(&loaded, id, Tolerance::STANDARD)?;
                let mesh = tessellate_solid(&loaded, id, Default::default())?;
                assert!(analyze_mesh_quality(&mesh, Tolerance::STANDARD).is_watertight);
                volume += compute_mass_properties(&mesh)?.volume;
            }
            assert!((volume - 16.).abs() < 1e-6, "volume {volume}");
        }
    }
    Ok(())
}
