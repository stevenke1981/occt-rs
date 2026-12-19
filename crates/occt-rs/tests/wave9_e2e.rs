use occt_rs::core::{KernelResult, TessellationParams};
use occt_rs::io::{
    read_step_solid, read_step_solids, write_3mf, write_step_assembly, write_step_solids,
};
use occt_rs::math::{Ax1, Ax3, Dir3, Point3, Tolerance, Trsf, Vec3};
use occt_rs::mesh::{
    analyze_draft_angles, analyze_mesh_quality, meshes_intersect, weld_mesh_vertices,
};
use occt_rs::prim::{
    MakeBox, MakeCone, MakeCylinder, MakeHollowBox, MakeHollowCylinder, MakeSlotPlate,
};
use occt_rs::topo::{Assembly, AssemblyNode, BRepStore, validate_solid};
use occt_rs::{
    analyze_solid_draft, circular_pattern, face_draft_angle, linear_pattern, mirror_solid,
    solid_mass_properties, tessellate_solid, transform_solid,
};
use std::f64::consts::FRAC_PI_2;

#[test]
#[ignore = "manual release timing; run with --ignored --nocapture"]
fn bore_clearance_timing() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let ring = MakeHollowCylinder::new(Ax3::STANDARD, 5., 2., 3.).build(&mut store)?;
    let pin = MakeBox::new(Point3::new(-1., -1., 0.), 2., 2., 3.).build(&mut store)?;
    let params = TessellationParams::default();
    let a = tessellate_solid(&store, ring, params)?;
    let b = tessellate_solid(&store, pin, params)?;
    let check = || meshes_intersect(std::hint::black_box(&a), &b, Tolerance::STANDARD);
    assert!(!check());
    let mut samples = [0u128; 21];
    for sample in &mut samples {
        let start = std::time::Instant::now();
        for _ in 0..20 {
            assert!(!check());
        }
        *sample = start.elapsed().as_nanos() / 20;
    }
    samples.sort_unstable();
    println!(
        "{} x {} triangles: median {} ns/query",
        a.triangle_count(),
        b.triangle_count(),
        samples[10]
    );
    Ok(())
}

#[test]
fn axial_draft_matches_ocp_and_respects_face_orientation() -> KernelResult<()> {
    let mut store = BRepStore::new();
    // OCP 7.9.3.1 Draft.Angle_s on MakeCone(3,1,4) and its widening counterpart.
    for (r1, r2, expected) in [
        (3., 1., 0.46364760900080615),
        (1., 3., -0.46364760900080615),
        (2., 2., 0.),
    ] {
        let solid = MakeCone::new(Ax3::STANDARD, r1, r2, 4.).build(&mut store)?;
        let mut angles = Vec::new();
        for face in store.solid_faces(solid)? {
            let angle = face_draft_angle(&store, face, Dir3::Z)?;
            assert!((angle + face_draft_angle(&store, face, Dir3::NEG_Z)?).abs() < 1e-12);
            if angle.abs() < 1.0 {
                assert!(face_draft_angle(&store, face, Dir3::X).is_err());
                let reversed = occt_rs::topo::Oriented::new(face.id, face.orientation.flip());
                assert!((angle + face_draft_angle(&store, reversed, Dir3::Z)?).abs() < 1e-12);
            }
            angles.push(angle);
        }
        angles.sort_by(f64::total_cmp);
        assert_eq!(angles.len(), 3);
        for (actual, want) in angles.into_iter().zip([-FRAC_PI_2, expected, FRAC_PI_2]) {
            assert!((actual - want).abs() < 1e-12);
        }
    }
    let solid = MakeBox::new(Point3::ORIGIN, 2., 2., 2.).build(&mut store)?;
    let params = TessellationParams::default();
    let report = analyze_solid_draft(&store, solid, Dir3::Z, 2., params)?;
    assert_eq!(
        (
            report.positive_draft_triangles,
            report.insufficient_draft_triangles,
            report.undercut_triangles
        ),
        (2, 8, 2)
    );
    assert!(analyze_solid_draft(&store, solid, Dir3::Z, f64::NAN, params).is_err());
    let mut mesh = tessellate_solid(&store, solid, params)?;
    mesh.indices.push([0, 0, 0]);
    let report = analyze_draft_angles(&mesh, Dir3::Z, 90.);
    assert_eq!(
        (report.degenerate_triangles, report.total_triangles),
        (1, 13)
    );
    Ok(())
}

#[test]
fn clearance_contact_and_material_overlap() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let ring = MakeHollowCylinder::new(Ax3::STANDARD, 5., 2., 3.).build(&mut store)?;
    let pin = MakeCylinder::new(Ax3::STANDARD, 1., 3.).build(&mut store)?;
    let params = TessellationParams::default();
    let a = tessellate_solid(&store, ring, params)?;
    for (dx, dz, expected) in [
        (0., 0., false),
        (1., 0., false),
        (1.2, 0., true),
        (3.5, 3., false),
        (3.5, 2.9, true),
    ] {
        let copy = transform_solid(&mut store, pin, &Trsf::translation(Vec3::new(dx, 0., dz)))?;
        let b = tessellate_solid(&store, copy, params)?;
        for (first, second) in [(&a, &b), (&b, &a)] {
            assert_eq!(
                meshes_intersect(first, second, Tolerance::STANDARD),
                expected,
                "dx={dx} dz={dz}"
            );
        }
    }
    Ok(())
}

#[test]
fn patterns_place_copies_from_seed_and_mirror_preserves_volume() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let seed = MakeBox::new(Point3::new(3., 0., 0.), 2., 2., 2.).build(&mut store)?;
    let line = linear_pattern(&mut store, seed, Vec3::X * 5., 3)?;
    let circle = circular_pattern(
        &mut store,
        seed,
        Ax1::new(Point3::new(1., 1., 0.), Dir3::Z),
        FRAC_PI_2,
        4,
    )?;
    let mirror = mirror_solid(&mut store, seed, Point3::new(1., 0., 0.), Dir3::X)?;
    assert_eq!(line[0], seed);
    assert_eq!(circle[0], seed);
    for (id, x, y) in [
        (seed, 4., 1.),
        (line[2], 14., 1.),
        (circle[1], 1., 4.),
        (circle[3], 1., -2.),
        (mirror, -2., 1.),
    ] {
        assert!(validate_solid(&store, id)?.is_closed_manifold);
        let mesh = tessellate_solid(&store, id, Default::default())?;
        assert!((mesh.signed_volume() - 8.).abs() < 1e-8);
        let props = solid_mass_properties(&store, id, Default::default())?;
        assert!(props.centroid.distance(Point3::new(x, y, 1.)) < 1e-8);
    }
    assert!(linear_pattern(&mut store, seed, Vec3::X, 0).is_err());
    assert!(linear_pattern(&mut store, seed, Vec3::ZERO, 2).is_err());
    assert!(circular_pattern(&mut store, seed, Ax1::OZ, f64::INFINITY, 4).is_err());
    Ok(())
}

#[test]
fn multi_step_keeps_order_cavities_slots_and_later_errors() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let plate = MakeSlotPlate::new(20., 10., 2., 12., 4.).build(&mut store)?;
    let hollow = MakeHollowBox::new(Point3::ORIGIN, 6., 6., 6., 1.).build(&mut store)?;
    let mut assembly = Assembly::new("tool's set");
    assembly.add_node(AssemblyNode::part("slot", plate, Trsf::IDENTITY));
    assembly.add_node(AssemblyNode::part(
        "hollow",
        hollow,
        Trsf::translation(Vec3::X * 30.),
    ));
    let input = write_step_assembly(&mut store, &assembly)?;
    let mut dst = BRepStore::new();
    let solids = read_step_solids(&input, &mut dst)?;
    assert_eq!(solids.len(), 2);
    let text = write_step_solids(&dst, &solids, "tool's set")?;
    assert!(text.contains("tool''s set"));
    assert_eq!(
        text.matches("= SHAPE_DEFINITION_REPRESENTATION(").count(),
        2
    );
    let mut reloaded = BRepStore::new();
    let ids = read_step_solids(&text, &mut reloaded)?;
    assert_eq!(ids.len(), 2);
    assert_eq!(reloaded.solid(ids[1])?.inner_shells.len(), 1);
    for (id, vol, center) in [
        (ids[0], 310.86725877128157, Point3::new(10., 5., 1.)),
        (ids[1], 152., Point3::new(33., 3., 3.)),
    ] {
        let mesh = tessellate_solid(&reloaded, id, Default::default())?;
        assert!(analyze_mesh_quality(&mesh, Tolerance::STANDARD).is_watertight);
        assert!((mesh.signed_volume() - vol).abs() < 0.2);
        assert!(
            occt_rs::mesh::compute_mass_properties(&mesh)?
                .centroid
                .distance(center)
                < 1e-6
        );
    }
    let broken = text.replace(
        "BREP_WITH_VOIDS('tool''s set',#",
        "BREP_WITH_VOIDS('tool''s set',#999999",
    );
    assert!(read_step_solid(&broken, &mut BRepStore::new()).is_ok());
    assert!(read_step_solids(&broken, &mut BRepStore::new()).is_err());
    Ok(())
}

#[test]
fn three_mf_requires_shared_edges_and_valid_indices() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let solid = MakeBox::new(Point3::ORIGIN, 1., 2., 3.).build(&mut store)?;
    let mesh = tessellate_solid(&store, solid, Default::default())?;
    let mut indexed = weld_mesh_vertices(&mesh, Tolerance::STANDARD);
    let zip = write_3mf(&indexed)?;
    assert!(zip.starts_with(b"PK\x03\x04"));
    assert_eq!(&zip[zip.len() - 22..zip.len() - 18], b"PK\x05\x06");
    let xml = String::from_utf8_lossy(&zip);
    assert_eq!(xml.matches("<vertex ").count(), 8);
    assert_eq!(xml.matches("<triangle ").count(), 12);
    let mut far = mesh.clone();
    for point in &mut far.positions {
        *point = *point + Vec3::new(1e12, -1e12, 0.0);
    }
    let welded = weld_mesh_vertices(&far, Tolerance::STANDARD);
    assert_eq!(welded.positions.len(), 8);
    assert!(write_3mf(&welded).is_ok());
    indexed.indices.pop();
    assert!(write_3mf(&indexed).is_err());
    indexed.indices.push([0, 1, u32::MAX]);
    assert!(write_3mf(&indexed).is_err());
    Ok(())
}

#[test]
fn occt_curve_wrappers_and_reversed_cap_bound() -> KernelResult<()> {
    use occt_rs::io::{StepEntity, parse_step, write_step_solid};
    let mut store = BRepStore::new();
    let id = MakeCylinder::new(Ax3::STANDARD, 2., 4.).build(&mut store)?;
    let text = write_step_solid(&store, id, "cylinder")?;
    let mut doc = parse_step(&text)?;
    doc.header_description = "Open CASCADE Model".into();
    // Use the same 3D-curve indirection as OCCT. The cap's loop has a
    // single edge, so flipping both that edge and its bound preserves it.
    let mut wrappers = Vec::new();
    for ent in &mut doc.entities {
        if ent.entity_type == "EDGE_CURVE" {
            let mut fields: Vec<_> = ent.params.split(',').map(str::to_owned).collect();
            let id = 10000 + ent.id;
            wrappers.push(StepEntity {
                id,
                entity_type: if wrappers.len() == 1 {
                    "SEAM_CURVE"
                } else {
                    "SURFACE_CURVE"
                }
                .into(),
                params: format!("'',{},(),.CURVE_3D.", fields[3]),
            });
            fields[3] = format!("#{id}");
            ent.params = fields.join(",");
        }
    }
    for kind in ["FACE_OUTER_BOUND", "ORIENTED_EDGE"] {
        let entity = doc
            .entities
            .iter_mut()
            .rev()
            .find(|e| e.entity_type == kind)
            .expect("bottom bound or edge");
        let (prefix, flag) = entity.params.rsplit_once(',').expect("orientation");
        entity.params = format!("{prefix},{}", if flag == ".T." { ".F." } else { ".T." });
    }
    doc.entities.extend(wrappers);
    let mut dst = BRepStore::new();
    let solids = doc.load_solids(&mut dst)?;
    assert!(validate_solid(&dst, solids[0])?.is_closed_manifold);
    Ok(())
}

#[test]
fn cli_preserves_both_solids_and_rejects_invalid_draft() -> Result<(), Box<dyn std::error::Error>> {
    use std::{fs, process::Command};
    let dir = std::env::temp_dir().join(format!(
        "occt-wave9-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)?
            .as_nanos()
    ));
    fs::create_dir(&dir)?;
    let run = |args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_occt-rs"))
            .current_dir(&dir)
            .args(args)
            .output()
    };
    let mut store = BRepStore::new();
    let seed = MakeBox::new(Point3::ORIGIN, 2., 3., 4.).build(&mut store)?;
    let ids = linear_pattern(&mut store, seed, Vec3::X * 10., 2)?;
    fs::write(
        dir.join("two.step"),
        write_step_solids(&store, &ids, "two")?,
    )?;
    let failed = run(&["draft", "two.step", "0", "0", "0", "2"])?;
    assert!(!failed.status.success());
    assert!(String::from_utf8(failed.stderr)?.contains("nonzero direction"));
    let draft = run(&["draft", "two.step", "0", "0", "1e308", "2"])?;
    assert!(draft.status.success());
    assert!(String::from_utf8(draft.stdout)?.contains("positive=4 insufficient=16 undercut=4"));
    assert!(run(&["convert", "two.step", "out.stp"])?.status.success());
    let step = fs::read_to_string(dir.join("out.stp"))?;
    assert_eq!(read_step_solids(&step, &mut BRepStore::new())?.len(), 2);
    assert!(run(&["convert", "out.stp", "out.3mf"])?.status.success());
    let package = fs::read(dir.join("out.3mf"))?;
    assert_eq!(
        String::from_utf8_lossy(&package)
            .matches("<triangle ")
            .count(),
        24
    );
    for name in ["two.step", "out.stp", "out.3mf"] {
        fs::remove_file(dir.join(name))?;
    }
    fs::remove_dir(dir)?;
    Ok(())
}
