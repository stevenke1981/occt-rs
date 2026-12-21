use occt_rs::{
    core::TessellationParams,
    io::{read_step_solids, write_step_solid},
    math::{Point3, Tolerance},
    solid_mass_properties,
    topo::{BRepStore, sew_convex_solid, validate_solid, validate_solid_geometry},
};

fn box_facets() -> Vec<Vec<Point3>> {
    let bounds = [
        [0.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [2.0, 3.0, 0.0],
        [0.0, 3.0, 0.0],
        [0.0, 0.0, 4.0],
        [2.0, 0.0, 4.0],
        [2.0, 3.0, 4.0],
        [0.0, 3.0, 4.0],
    ];
    // Deliberately mix inward and outward winding.
    [
        [0, 1, 2, 3],
        [4, 5, 6, 7],
        [0, 1, 5, 4],
        [2, 3, 7, 6],
        [1, 5, 6, 2],
        [3, 0, 4, 7],
    ]
    .into_iter()
    .map(|corners| {
        corners
            .into_iter()
            .map(|i| {
                let [x, y, z] = bounds[i];
                Point3::new(x, y, z)
            })
            .collect()
    })
    .collect()
}

#[test]
fn sewn_convex_solid_step_roundtrip() {
    let (store, id, volume) = sew_convex_solid(&box_facets(), Tolerance::STANDARD).expect("solid");
    assert!((volume - 24.0).abs() < 1e-9);
    let step = write_step_solid(&store, id, "sewn box").expect("write");
    assert!(step.contains("MANIFOLD_SOLID_BREP"));
    assert!(step.contains("CLOSED_SHELL"));
    let mut imported = BRepStore::new();
    let solids = read_step_solids(&step, &mut imported).expect("read");
    assert_eq!(solids.len(), 1);
    let report = validate_solid(&imported, solids[0]).expect("validate");
    assert!(report.is_closed_manifold);
    assert_eq!(
        (report.vertex_count, report.edge_count, report.face_count),
        (8, 12, 6)
    );
    let bbox = imported.solid_bbox(solids[0]).expect("bbox");
    assert_eq!(bbox.min, Point3::ORIGIN);
    assert_eq!(bbox.max, Point3::new(2.0, 3.0, 4.0));
    let mass = solid_mass_properties(&imported, solids[0], TessellationParams::default())
        .expect("mass properties");
    assert!((mass.volume - 24.0).abs() < 1e-9);
}

#[test]
fn convex_solid_fits_lines_to_welded_endpoints() {
    let mut facets = box_facets();
    for point in &mut facets[1] {
        point.x += 2e-6;
    }
    assert!(sew_convex_solid(&facets, Tolerance::STANDARD).is_err());
    let tol = Tolerance::STANDARD.with_confusion(1e-5);
    let (store, solid, volume) = sew_convex_solid(&facets, tol).expect("weld near seams");
    assert!((volume - 24.0).abs() < 1e-9);
    validate_solid_geometry(&store, solid, Tolerance::STANDARD).expect("welded lines");
    let step = write_step_solid(&store, solid, "welded box").expect("write");
    let mut imported = BRepStore::new();
    let solids = read_step_solids(&step, &mut imported).expect("read");
    assert!(
        validate_solid(&imported, solids[0])
            .expect("validate")
            .is_closed_manifold
    );
    validate_solid_geometry(&imported, solids[0], Tolerance::STANDARD).expect("STEP lines");
}

#[test]
fn convex_solid_rejects_bad_inputs() {
    let mut open = box_facets();
    open.pop();
    assert!(sew_convex_solid(&open, Tolerance::STANDARD).is_err());

    let mut duplicated = box_facets();
    duplicated.push(duplicated[0].clone());
    assert!(sew_convex_solid(&duplicated, Tolerance::STANDARD).is_err());

    let mut intersecting_ring = box_facets();
    intersecting_ring[0].swap(1, 2);
    assert!(sew_convex_solid(&intersecting_ring, Tolerance::STANDARD).is_err());

    let mut subdivided = box_facets();
    let quad = subdivided.remove(0);
    subdivided.push(vec![quad[0], quad[1], quad[2]]);
    subdivided.push(vec![quad[0], quad[2], quad[3]]);
    assert!(sew_convex_solid(&subdivided, Tolerance::STANDARD).is_err());
}
