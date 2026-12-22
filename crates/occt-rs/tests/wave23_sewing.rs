//! Wave 23 tests: sewing orientation propagation and topology diagnostics
//! (flipped faces, non-manifold edges, non-orientable cycles).
use occt_rs::{
    core::{KernelResult, TessellationParams},
    math::{Point3, Tolerance},
    mesh::{analyze_mesh_quality, compute_mass_properties},
    tessellate_solid,
    topo::{
        BRepStore, Face, FaceId, Solid, make_planar_face, make_polygon_wire, sew_faces,
        validate_solid,
    },
};

const TOL: Tolerance = Tolerance::STANDARD;

fn loose_box_faces(store: &mut BRepStore, flip_last: bool) -> KernelResult<Vec<FaceId>> {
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
    for (index, quad) in quads.into_iter().enumerate() {
        let wire = make_polygon_wire(store, &quad)?;
        let mut fid = make_planar_face(store, wire, Vec::new())?;
        if flip_last && index == 5 {
            let face = store.face(fid)?.clone();
            fid = store.add_face(Face {
                orientation: face.orientation.flip(),
                ..face
            });
        }
        faces.push(fid);
    }
    Ok(faces)
}

#[test]
fn sewing_flips_misoriented_face_and_preserves_outward_volume() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let faces = loose_box_faces(&mut store, true)?;
    let sewn = sew_faces(&mut store, &faces, TOL)?;
    assert!(sewn.is_closed_manifold);
    assert_eq!(sewn.welded_vertices, 16);
    assert_eq!(sewn.merged_edges, 12);
    assert_eq!(sewn.free_edges, 0);
    assert_eq!(sewn.non_manifold_edges, 0);
    assert_eq!(sewn.flipped_faces, 1);
    assert_eq!(sewn.inconsistent_edges, 0);

    let solid = store.add_solid(Solid::new(sewn.shell, Vec::new()));
    let report = validate_solid(&store, solid)?;
    assert!(report.is_closed_manifold);
    assert_eq!(report.euler_characteristic, 2);
    let mesh = tessellate_solid(&store, solid, TessellationParams::default())?;
    assert!(analyze_mesh_quality(&mesh, TOL).is_watertight);
    let props = compute_mass_properties(&mesh)?;
    assert!(
        (props.volume - 8.0).abs() < 1e-9,
        "outward orientation must retain +8 volume, got {}",
        props.volume
    );
    Ok(())
}

#[test]
fn sewing_reports_three_face_non_manifold_edge() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let a = Point3::new(0.0, 0.0, 0.0);
    let b = Point3::new(2.0, 0.0, 0.0);
    let thirds = [
        Point3::new(0.0, 1.0, 0.0),
        Point3::new(0.0, -1.0, 0.0),
        Point3::new(1.0, 0.0, 1.0),
    ];
    let mut faces = Vec::new();
    for third in thirds {
        let wire = make_polygon_wire(&mut store, &[a, b, third])?;
        faces.push(make_planar_face(&mut store, wire, Vec::new())?);
    }
    let sewn = sew_faces(&mut store, &faces, TOL)?;
    assert!(!sewn.is_closed_manifold);
    assert_eq!(sewn.non_manifold_edges, 1);
    assert_eq!(sewn.free_edges, 6);
    let solid = store.add_solid(Solid::new(sewn.shell, Vec::new()));
    let report = validate_solid(&store, solid)?;
    assert_eq!(report.non_manifold_edges, 1);
    assert_eq!(report.open_edges, 6);
    Ok(())
}

#[test]
fn sewing_flags_non_orientable_mobius_triangulation() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let pts: Vec<Point3> = (0..5)
        .map(|i| {
            let x = i as f64;
            Point3::new(x, x * x, x * x * x)
        })
        .collect();
    let tris = [[0usize, 1, 2], [2, 3, 4], [4, 0, 1], [2, 1, 3], [4, 3, 0]];
    let mut faces = Vec::new();
    for tri in tris {
        let quad = [pts[tri[0]], pts[tri[1]], pts[tri[2]]];
        let wire = make_polygon_wire(&mut store, &quad)?;
        faces.push(make_planar_face(&mut store, wire, Vec::new())?);
    }
    let sewn = sew_faces(&mut store, &faces, TOL)?;
    assert!(!sewn.is_closed_manifold);
    assert_eq!(sewn.free_edges, 5);
    assert_eq!(sewn.non_manifold_edges, 0);
    assert_eq!(sewn.inconsistent_edges, 1);
    let solid = store.add_solid(Solid::new(sewn.shell, Vec::new()));
    let report = validate_solid(&store, solid)?;
    assert_eq!(report.open_edges, 5);
    assert_eq!(report.non_manifold_edges, 1);
    Ok(())
}
