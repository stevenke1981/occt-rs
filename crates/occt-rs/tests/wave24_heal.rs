//! Wave 24 tests: topological healing (sewing gaps, orientation repair, collapsed-edge
//! removal, tolerance clamping, and cavity-shell preservation).
use occt_rs::{
    core::{KernelResult, TessellationParams},
    math::{Point3, Tolerance},
    mesh::compute_mass_properties,
    prim::MakeHollowBox,
    tessellate_solid,
    topo::{
        BRepStore, Face, HealOptions, HealSolidResult, Oriented, Shell, Solid, SolidId,
        analyze_solid_tolerance, heal_shell, heal_solid, make_planar_face, make_polygon_wire,
        sew_faces, validate_solid,
    },
};

const TOL: Tolerance = Tolerance::STANDARD;

fn box_quad_faces(store: &mut BRepStore) -> KernelResult<Vec<occt_rs::topo::FaceId>> {
    let p = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(2.0, 0.0, 0.0),
        Point3::new(2.0, 2.0, 0.0),
        Point3::new(0.0, 2.0, 0.0),
        Point3::new(0.0, 0.0, 2.0),
        Point3::new(2.0, 0.0, 2.0),
        Point3::new(2.0, 2.0, 2.0),
        Point3::new(0.0, 2.0, 2.0),
    ];
    let quads = [
        [p[0], p[3], p[2], p[1]],
        [p[4], p[5], p[6], p[7]],
        [p[0], p[1], p[5], p[4]],
        [p[2], p[3], p[7], p[6]],
        [p[1], p[2], p[6], p[5]],
        [p[3], p[0], p[4], p[7]],
    ];
    let mut faces = Vec::with_capacity(6);
    for quad in quads {
        let wire = make_polygon_wire(store, &quad)?;
        faces.push(make_planar_face(store, wire, Vec::new())?);
    }
    Ok(faces)
}

fn broken_box_solid(store: &mut BRepStore) -> KernelResult<SolidId> {
    let faces = box_quad_faces(store)?;
    let sewn = sew_faces(store, &faces, TOL)?;
    let shell = store.shell(sewn.shell)?.clone();
    let mut shell_faces = shell.faces;
    let bad_id = shell_faces[5].id;
    let bad = store.face(bad_id)?.clone();
    let reversed = store.add_face(Face {
        orientation: bad.orientation.flip(),
        ..bad
    });
    shell_faces[5] = Oriented::new(reversed, shell_faces[5].orientation);
    let broken_shell = store.add_shell(Shell::new(shell_faces, true));
    Ok(store.add_solid(Solid::new(broken_shell, Vec::new())))
}

#[test]
fn heal_shell_welds_cracks_and_removes_collapsed_edge() -> KernelResult<()> {
    let gap = 5e-5;
    let mut store = BRepStore::new();
    let left = make_polygon_wire(
        &mut store,
        &[
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 2.0, 0.0),
            Point3::new(0.0, 2.0, 0.0),
        ],
    )?;
    let right = make_polygon_wire(
        &mut store,
        &[
            Point3::new(1.0 + gap, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(2.0, 2.0, 0.0),
            Point3::new(1.0 + gap, 2.0, 0.0),
        ],
    )?;
    let faces = [
        make_planar_face(&mut store, left, Vec::new())?,
        make_planar_face(&mut store, right, Vec::new())?,
    ];

    let unhealed = heal_shell(&mut store, &faces, HealOptions::default())?;
    assert_eq!(unhealed.merged_edges, 0);
    assert_eq!(unhealed.free_edges, 8);
    assert!(!unhealed.is_closed_manifold);

    let healed = heal_shell(
        &mut store,
        &faces,
        HealOptions {
            tolerance: TOL.with_confusion(1e-4),
            ..HealOptions::default()
        },
    )?;
    assert_eq!(healed.welded_vertices, 2);
    assert_eq!(healed.merged_edges, 1);
    assert_eq!(healed.free_edges, 6);
    assert_eq!(healed.removed_collapsed_edges, 0);
    assert!(!healed.is_closed_manifold);

    let mut s2 = BRepStore::new();
    let collapsed_wire = make_polygon_wire(
        &mut s2,
        &[
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.5, 0.0, 0.0),
            Point3::new(0.5 + gap, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ],
    )?;
    let collapsed_face = make_planar_face(&mut s2, collapsed_wire, Vec::new())?;
    let collapsed = heal_shell(
        &mut s2,
        &[collapsed_face],
        HealOptions {
            tolerance: TOL.with_confusion(1e-4),
            ..HealOptions::default()
        },
    )?;
    assert_eq!(collapsed.removed_collapsed_edges, 1);
    let shell = s2.shell(collapsed.shell)?;
    let face = s2.face(shell.faces[0].id)?;
    let wire = s2.wire(face.outer_wire)?;
    assert_eq!(wire.edges.len(), 5);
    assert_eq!(collapsed.free_edges, 5);
    Ok(())
}

#[test]
fn heal_solid_fixes_orientation_and_clamps_tolerance() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let broken = broken_box_solid(&mut store)?;
    let before = analyze_solid_tolerance(&store, broken)?;
    let broken_report = validate_solid(&store, broken)?;
    assert!(!broken_report.is_closed_manifold);
    assert_eq!(broken_report.non_manifold_edges, 4);

    let healed = heal_solid(
        &mut store,
        broken,
        HealOptions {
            tolerance: TOL.with_confusion(1e-6),
            remove_collapsed_edges: true,
            clamp_tolerances: Some((1e-5, 1e-4)),
        },
    )?;
    assert!(healed.is_closed_manifold);
    assert_eq!(healed.flipped_faces, 1);
    assert_eq!(healed.free_edges, 0);
    assert_eq!(healed.non_manifold_edges, 0);
    assert_eq!(healed.inconsistent_edges, 0);
    assert_eq!(healed.removed_collapsed_edges, 0);
    assert!(healed.tolerance_after.min >= 1e-5 - 1e-12);
    assert!(healed.tolerance_after.max <= 1e-4 + 1e-12);
    assert_eq!(healed.tolerance_before, before);

    let report = validate_solid(&store, healed.solid)?;
    assert!(report.is_closed_manifold);
    assert_eq!(report.euler_characteristic, 2);
    assert_eq!(validate_solid(&store, broken)?.non_manifold_edges, 4);
    Ok(())
}

#[test]
fn heal_solid_preserves_inner_cavity_shell_and_volume() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let hollow = MakeHollowBox::new(Point3::ORIGIN, 6.0, 6.0, 6.0, 1.0).build(&mut store)?;
    assert_eq!(store.solid(hollow)?.inner_shells.len(), 1);

    let params = TessellationParams::default();
    let before_mesh = tessellate_solid(&store, hollow, params)?;
    let before_volume = compute_mass_properties(&before_mesh)?.volume;

    let healed: HealSolidResult = heal_solid(
        &mut store,
        hollow,
        HealOptions {
            tolerance: TOL.with_confusion(1e-6),
            ..HealOptions::default()
        },
    )?;
    assert!(healed.is_closed_manifold);
    assert_eq!(healed.shells.len(), 2);
    assert_eq!(healed.shells[0].free_edges, 0);
    assert_eq!(healed.shells[1].free_edges, 0);
    assert_eq!(healed.removed_collapsed_edges, 0);
    assert_eq!(healed.flipped_faces, 0);
    assert_eq!(store.solid(healed.solid)?.inner_shells.len(), 1);

    let report = validate_solid(&store, healed.solid)?;
    assert!(report.is_closed_manifold);
    let after_mesh = tessellate_solid(&store, healed.solid, params)?;
    let after_volume = compute_mass_properties(&after_mesh)?.volume;
    assert!(
        (after_volume - before_volume).abs() <= 1e-9 * before_volume.abs(),
        "before={before_volume} after={after_volume}"
    );
    Ok(())
}

#[test]
fn heal_rejects_invalid_options() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let wire = make_polygon_wire(
        &mut store,
        &[
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ],
    )?;
    let face = make_planar_face(&mut store, wire, Vec::new())?;
    assert!(
        heal_shell(
            &mut store,
            &[face],
            HealOptions {
                tolerance: TOL.with_confusion(1e-10),
                ..HealOptions::default()
            },
        )
        .is_err()
    );
    assert!(
        heal_shell(
            &mut store,
            &[face],
            HealOptions {
                clamp_tolerances: Some((2e-4, 1e-4)),
                ..HealOptions::default()
            },
        )
        .is_err()
    );
    Ok(())
}
