use occt_rs::{
    BooleanOp::{Common, Cut, Fuse},
    boolean_solids_exact,
    core::KernelResult,
    io::{read_step_solids, write_step_solids},
    math::{Ax3, Point3, Tolerance},
    mesh::analyze_mesh_quality,
    prim::{MakeBox, MakeCylinder},
    tessellate_solid,
    topo::{BRepStore, validate_solid},
};
use std::f64::consts::PI;

#[test]
fn partial_side_cut_and_common_have_closed_shared_edges() -> KernelResult<()> {
    for (op, z, height, volume) in [
        (Cut, 3., 12., 1000. - 14. * PI),
        (Cut, -2., 6., 1000. - 8. * PI),
        (Cut, 3., 4., 1000. - 8. * PI),
        (Common, -1., 12., 20. * PI),
        (Fuse, -1., 12., 1000. + 28. * PI),
        (Fuse, 3., 4., 1000. + 8. * PI),
    ] {
        let mut store = BRepStore::new();
        let block = MakeBox::new(Point3::new(0., 0., 0.), 10., 10., 10.).build(&mut store)?;
        let frame = Ax3 {
            origin: Point3::new(10., 5., z),
            ..Ax3::STANDARD
        };
        let tool = MakeCylinder::new(frame, 2., height).build(&mut store)?;
        let ids = boolean_solids_exact(&mut store, block, tool, op, Tolerance::STANDARD)?;
        assert_eq!(ids.len(), 1);
        assert!(validate_solid(&store, ids[0])?.is_closed_manifold);
        let text = write_step_solids(&store, &ids, "side operation")?;
        let mut imported = BRepStore::new();
        let round_trip = read_step_solids(&text, &mut imported)?;
        assert_eq!(round_trip.len(), 1);
        assert!(validate_solid(&imported, round_trip[0])?.is_closed_manifold);
        let mesh = tessellate_solid(&store, ids[0], Default::default())?;
        let quality = analyze_mesh_quality(&mesh, Tolerance::STANDARD);
        assert!(quality.is_watertight);
        assert!(
            (quality.signed_volume - volume).abs() < 1.,
            "{} != {volume}",
            quality.signed_volume
        );
    }
    Ok(())
}

#[test]
fn transverse_vertex_crossing_is_closed() -> KernelResult<()> {
    for op in [Cut, Common, Fuse] {
        let mut store = BRepStore::new();
        let block = MakeBox::new(Point3::new(0., 0., 0.), 10., 10., 10.).build(&mut store)?;
        let frame = Ax3 {
            origin: Point3::new(2., -1., -1.),
            ..Ax3::STANDARD
        };
        let tool = MakeCylinder::new(frame, 5_f64.sqrt(), 12.).build(&mut store)?;
        let ids = boolean_solids_exact(&mut store, block, tool, op, Tolerance::STANDARD)?;
        assert_eq!(ids.len(), 1);
        assert!(validate_solid(&store, ids[0])?.is_closed_manifold);
        let mesh = tessellate_solid(&store, ids[0], Default::default())?;
        assert!(analyze_mesh_quality(&mesh, Tolerance::STANDARD).is_watertight);
    }
    Ok(())
}

#[test]
fn multi_arc_through_cut_produces_four_corner_solids() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let block = MakeBox::new(Point3::new(0., 0., 0.), 10., 10., 10.).build(&mut store)?;
    let frame = Ax3 {
        origin: Point3::new(5., 5., -1.),
        ..Ax3::STANDARD
    };
    let tool = MakeCylinder::new(frame, 6., 12.).build(&mut store)?;
    let ids = boolean_solids_exact(&mut store, block, tool, Cut, Tolerance::STANDARD)?;
    assert_eq!(ids.len(), 4);
    let mut volume = 0.;
    for id in ids {
        assert!(validate_solid(&store, id)?.is_closed_manifold);
        let quality = analyze_mesh_quality(
            &tessellate_solid(&store, id, Default::default())?,
            Tolerance::STANDARD,
        );
        assert!(quality.is_watertight);
        volume += quality.signed_volume;
    }
    let removed_area = 36. * PI - 4. * (36. * (5_f64 / 6.).acos() - 5. * 11_f64.sqrt());
    assert!((volume - (100. - removed_area) * 10.).abs() < 1.);
    Ok(())
}
