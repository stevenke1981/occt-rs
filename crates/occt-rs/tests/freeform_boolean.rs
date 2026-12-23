use occt_rs::{
    BooleanOp, boolean_solids_exact,
    core::{NurbsCurveData, NurbsSurfaceData, TessellationParams},
    io::{StepNurbsFace, read_step_solids, sew_trimmed_nurbs_solid, write_step_solids},
    math::{Point3, Tolerance},
    prim::MakeBox,
    topo::{BRepStore, SolidId, validate_solid, validate_solid_geometry},
};

fn face(control_grid: Vec<Vec<Point3>>) -> StepNurbsFace {
    let degree_u = control_grid.len() - 1;
    let degree_v = control_grid[0].len() - 1;
    let knot = |degree| [vec![0.; degree + 1], vec![1.; degree + 1]].concat();
    let corners = [[0., 0.], [1., 0.], [1., 1.], [0., 1.]];
    StepNurbsFace {
        surface: NurbsSurfaceData {
            degree_u,
            degree_v,
            knots_u: knot(degree_u),
            knots_v: knot(degree_v),
            weights: vec![vec![1.; degree_v + 1]; degree_u + 1],
            control_grid,
        },
        outer: (0..4)
            .map(|i| NurbsCurveData {
                degree: 1,
                knots: knot(1),
                control_points: [corners[i], corners[(i + 1) % 4]]
                    .map(|[u, v]| Point3::new(u, v, 0.))
                    .to_vec(),
                weights: vec![1.; 2],
            })
            .collect(),
        holes: vec![],
        forward: true,
    }
}

fn height_field_step() -> String {
    let lid = [(0., 3.), (2., 3.), (4., 4.)]
        .map(|(x, z)| [Point3::new(x, 0., z), Point3::new(x, 2., z + 0.5)]);
    let flat = |p: Point3| Point3::new(p.x, p.y, 0.);
    let walls = [
        lid.iter().map(|row| row[0]).collect(),
        lid[2].to_vec(),
        lid.iter().map(|row| row[1]).collect(),
        lid[0].to_vec(),
    ];
    let mut faces = vec![
        face(lid.map(Vec::from).to_vec()),
        face(lid.map(|row| row.map(flat).to_vec()).to_vec()),
    ];
    faces.extend(
        walls
            .into_iter()
            .map(|wall: Vec<_>| face(wall.into_iter().map(|p| vec![flat(p), p]).collect())),
    );
    sew_trimmed_nurbs_solid(&faces, Tolerance::STANDARD)
        .and_then(|solid| solid.write_step("Spline roof"))
        .unwrap_or_else(|e| panic!("{e}"))
}

fn box_at(store: &mut BRepStore, x: f64, y: f64, z: f64, size: [f64; 3]) -> SolidId {
    MakeBox::new(Point3::new(x, y, z), size[0], size[1], size[2])
        .build(store)
        .unwrap_or_else(|e| panic!("{e}"))
}

fn assert_roof(store: &BRepStore, id: SolidId, lo: f64, hi: f64, y0: f64, y1: f64) {
    let report = validate_solid(store, id).unwrap_or_else(|e| panic!("{e}"));
    assert!(report.is_closed_manifold);
    assert_eq!(
        (report.face_count, report.edge_count, report.vertex_count),
        (6, 12, 8)
    );
    validate_solid_geometry(store, id, Tolerance::STANDARD).unwrap_or_else(|e| panic!("{e}"));
    let curves = store
        .solid_edges(id)
        .unwrap_or_else(|e| panic!("{e}"))
        .into_iter()
        .filter(|&id| {
            // Spline seams are the edges with NURBS data but no analytic
            // descriptor (lines/circles/ellipses now carry exact NURBS data
            // too, so presence of data alone no longer identifies splines).
            store.edge(id).is_ok_and(|e| {
                e.curve
                    .as_ref()
                    .is_some_and(|c| c.descriptor().is_none() && c.nurbs_curve_data().is_some())
            })
        })
        .count();
    assert_eq!(curves, 4);
    let roof = store
        .solid_faces(id)
        .unwrap_or_else(|e| panic!("{e}"))
        .into_iter()
        .find_map(|of| {
            let face = store.face(of.id).ok()?;
            face.surface.nurbs_surface_data()?;
            Some(face.surface.as_ref())
        })
        .unwrap_or_else(|| panic!("lost spline roof"));
    let domain = roof.domain();
    for j in 0..=4 {
        for i in 0..=8 {
            let (u, v) = (i as f64 / 8., j as f64 / 4.);
            let p = roof.point(domain.u.lerp(u), domain.v.lerp(v));
            let x = lo + u * (hi - lo);
            let y = y0 + v * (y1 - y0);
            assert!(p.distance(Point3::new(x, y, 3. + x * x / 16. + y / 4.)) < 1e-10);
        }
    }
}

#[test]
fn intersects_and_cuts_a_step_height_field_without_tessellation() {
    let mut store = BRepStore::new();
    let src = height_field_step();
    let stock = read_step_solids(&src, &mut store).expect("sewn STEP")[0];
    let tool = box_at(&mut store, 1., -1., -1., [2., 4., 8.]);

    let common = boolean_solids_exact(
        &mut store,
        stock,
        tool,
        BooleanOp::Common,
        Tolerance::STANDARD,
    )
    .expect("clip spline roof");
    assert_eq!(common.len(), 1);
    assert_roof(&store, common[0], 1., 3., 0., 2.);
    let pieces = boolean_solids_exact(&mut store, stock, tool, BooleanOp::Cut, Tolerance::STANDARD)
        .expect("split spline roof");
    assert_eq!(pieces.len(), 2);
    assert_roof(&store, pieces[0], 0., 1., 0., 2.);
    assert_roof(&store, pieces[1], 3., 4., 0., 2.);

    let step =
        write_step_solids(&store, &pieces, "Split spline roof").expect("write analytic STEP");
    let mut reopened = BRepStore::new();
    let reopened_ids = read_step_solids(&step, &mut reopened).expect("read analytic STEP");
    assert_eq!(reopened_ids.len(), 2);
    assert_roof(&reopened, reopened_ids[0], 0., 1., 0., 2.);
    assert_roof(&reopened, reopened_ids[1], 3., 4., 0., 2.);
    for id in reopened_ids.iter().copied() {
        let mesh = occt_rs::tessellate_solid(&reopened, id, TessellationParams::default())
            .expect("tessellate STEP with matching seams");
        let quality = occt_rs::mesh::analyze_mesh_quality(&mesh, Tolerance::STANDARD);
        assert!(quality.is_watertight, "{quality:?}");
        assert!(quality.signed_volume > 0.0, "{quality:?}");
    }

    let tool = box_at(&mut reopened, -1., 0.5, -1., [3., 1., 7.]);
    let common = boolean_solids_exact(
        &mut reopened,
        tool,
        reopened_ids[0],
        BooleanOp::Common,
        Tolerance::STANDARD,
    )
    .expect("clip a round-tripped spline roof along V with operands swapped");
    assert_roof(&reopened, common[0], 0., 1., 0.5, 1.5);
}

#[test]
fn spline_base_union_and_explicit_unsupported_intersections() {
    let mut store = BRepStore::new();
    let stock = read_step_solids(&height_field_step(), &mut store).expect("sewn STEP")[0];
    let base = box_at(&mut store, 0., 0., -2., [4., 2., 3.]);
    let result = boolean_solids_exact(
        &mut store,
        base,
        stock,
        BooleanOp::Fuse,
        Tolerance::STANDARD,
    )
    .expect("extend the full flat base");
    assert_eq!(result.len(), 1);
    assert_roof(&store, result[0], 0., 4., 0., 2.);
    assert_eq!(store.solid_bbox(result[0]).expect("bounds").min.z, -2.);
    let partial = box_at(&mut store, 1., 0.5, -1., [2., 1., 8.]);
    // Beyond the height-field special case: the general engine matches
    // `BRepAlgoAPI` for a box poking through the spline lid.
    for (op, volume, area) in [
        (BooleanOp::Cut, 21.625, 77.308_089_893),
        (BooleanOp::Fuse, 37.625, 86.891_423_226),
    ] {
        let ids = boolean_solids_exact(&mut store, stock, partial, op, Tolerance::STANDARD)
            .expect("general engine");
        assert_eq!(ids.len(), 1);
        validate_solid_geometry(&store, ids[0], Tolerance::STANDARD).expect("geometry");
        let [v, a] = occt_rs::bo::exact_solid_measure(&store, ids[0]).expect("measure");
        assert!(
            (v - volume).abs() < 1e-6 && (a - area).abs() < 1e-6,
            "{v} {a}"
        );
    }
    let result = boolean_solids_exact(
        &mut store,
        stock,
        partial,
        BooleanOp::Common,
        Tolerance::STANDARD,
    )
    .expect("intersect a box inside the footprint");
    assert_roof(&store, result[0], 1., 3., 0.5, 1.5);
    let shallow = box_at(&mut store, 0., 0., 4., [2., 2., 3.]);
    // The roof stays below z = 4 over this footprint, so nothing is common.
    let common = boolean_solids_exact(
        &mut store,
        stock,
        shallow,
        BooleanOp::Common,
        Tolerance::STANDARD,
    )
    .expect("disjoint solids");
    assert!(common.is_empty());
}
