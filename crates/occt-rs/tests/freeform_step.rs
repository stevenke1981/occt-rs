use occt_rs::{
    core::{ParamRange, UvRange},
    geom::BSplineSurface,
    io::{read_step_solids, write_step_solid},
    math::{Point3, Tolerance},
    prim::sew_nurbs_solid,
    topo::{BRepStore, validate_solid},
};

#[test]
fn sews_and_round_trips_a_trimmed_spline_solid() {
    let region = |u0, u1| {
        UvRange::new(
            ParamRange { start: u0, end: u1 },
            ParamRange {
                start: 0.0,
                end: 1.0,
            },
        )
    };
    let create = |point: &dyn Fn(usize, usize) -> Point3| {
        let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let controls = (0..4)
            .map(|u| (0..4).map(|v| point(u, v)).collect())
            .collect();
        BSplineSurface::new(3, 3, knots.clone(), knots, controls, vec![vec![1.0; 4]; 4])
    };
    let z = [1.0, 5.0 / 3.0, 5.0 / 3.0, 1.0];
    let side_height = 1.0 + 2.0 * 0.125 * 0.875;
    let f = |i| i as f64 / 3.0;
    let source = [
        create(&|u, v| Point3::new(2.0 * f(u), f(v), z[u])),
        create(&|u, v| Point3::new(2.0 * f(u), f(v), 0.0)),
        create(&|u, v| Point3::new(2.0 * f(u), 0.0, z[u] * f(v))),
        create(&|u, v| Point3::new(2.0 * f(u), 1.0, z[u] * f(v))),
        create(&|u, v| Point3::new(0.25, f(u), side_height * f(v))),
        create(&|u, v| Point3::new(1.75, f(u), side_height * f(v))),
    ];
    let faces: Vec<_> = source
        .into_iter()
        .enumerate()
        .map(|(i, surface)| {
            let surface = surface.expect("surface");
            if i < 4 {
                surface
                    .insert_knot_u(0.4)
                    .expect("multi-span")
                    .trim_rectangle(region(0.125, 0.875))
                    .expect("exact trim")
            } else {
                surface
            }
        })
        .collect();
    let (store, solid, volume) =
        sew_nurbs_solid(&faces, Tolerance::STANDARD).expect("closed spline shell");
    assert!((volume - 2.109_375).abs() < 1e-12, "{volume}");
    let topology = validate_solid(&store, solid).expect("validate");
    assert_eq!(
        (
            topology.vertex_count,
            topology.edge_count,
            topology.face_count
        ),
        (8, 12, 6)
    );
    assert!(topology.is_closed_manifold);
    let step = write_step_solid(&store, solid, "Trimmed spline solid").expect("write STEP");
    assert!(step.contains("MANIFOLD_SOLID_BREP"));
    assert!(step.contains("B_SPLINE_SURFACE_WITH_KNOTS"));
    assert!(step.contains("B_SPLINE_CURVE_WITH_KNOTS"));
    let mut round_trip = BRepStore::new();
    let solids = read_step_solids(&step, &mut round_trip).expect("read STEP");
    assert_eq!(solids.len(), 1);
    assert_eq!(
        validate_solid(&round_trip, solids[0]).expect("round-trip topology"),
        topology
    );
    assert!(sew_nurbs_solid(&faces[1..], Tolerance::STANDARD).is_err());
}

#[test]
fn rejects_a_top_face_that_crosses_the_opposite_bottom_face() {
    let create = |point: &dyn Fn(usize, usize) -> Point3| {
        let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let controls = (0..4)
            .map(|u| (0..4).map(|v| point(u, v)).collect())
            .collect();
        BSplineSurface::new(3, 3, knots.clone(), knots, controls, vec![vec![1.0; 4]; 4])
    };
    let f = |i| i as f64 / 3.0;
    let top = |height| {
        create(&|u, v| {
            let z = if (1..=2).contains(&u) && (1..=2).contains(&v) {
                height
            } else {
                1.0
            };
            Point3::new(f(u), f(v), z)
        })
    };
    let mut faces = [
        top(-0.1).expect("depressed but valid top"),
        create(&|u, v| Point3::new(f(u), f(v), 0.0)).expect("bottom"),
        create(&|u, v| Point3::new(f(u), 0.0, f(v))).expect("front"),
        create(&|u, v| Point3::new(f(u), 1.0, f(v))).expect("back"),
        create(&|u, v| Point3::new(0.0, f(u), f(v))).expect("left"),
        create(&|u, v| Point3::new(1.0, f(u), f(v))).expect("right"),
    ];
    let (_, _, volume) =
        sew_nurbs_solid(&faces, Tolerance::STANDARD).expect("disjoint after subdivision");
    assert!((volume - 0.725).abs() < 1e-12);
    faces[0] = top(-2.0).expect("top penetrates bottom");
    let Err(error) = sew_nurbs_solid(&faces, Tolerance::STANDARD) else {
        panic!("a shell with crossing non-adjacent faces was accepted");
    };
    assert!(
        error
            .to_string()
            .contains("could not separate non-adjacent")
    );
}
