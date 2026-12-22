//! Repairs of defective input: distinct arcs, small edges, sliver faces,
//! unordered wires, pinched and non-manifold shells, and solid orientation.

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use occt_rs::{
    core::{KernelResult, ParamRange, UvRange},
    geom::{BSplineCurve3d, Circle3d, Plane},
    math::{Ax3, Dir3, Point3, Tolerance},
    prim::{MakeCylinder, MakeHollowBox},
    topo::{
        BRepStore, Edge, Face, FaceId, FixOptions, HealOptions, Orientation, Oriented, SewOptions,
        Shell, Solid, Wire, fix_shape, heal_solid, make_planar_face, make_polygon_wire,
        sew_faces_with, solid_from_shell, validate_solid,
    },
};

const TOL: f64 = 1e-3;

fn options() -> FixOptions {
    FixOptions {
        tolerance: Tolerance::STANDARD.with_confusion(TOL),
        ..FixOptions::default()
    }
}

fn polygon(store: &mut BRepStore, points: &[[f64; 3]]) -> KernelResult<FaceId> {
    let points: Vec<Point3> = points
        .iter()
        .map(|p| Point3::new(p[0], p[1], p[2]))
        .collect();
    let wire = make_polygon_wire(store, &points)?;
    make_planar_face(store, wire, Vec::new())
}

fn cube_quads(s: f64) -> [[[f64; 3]; 4]; 6] {
    [
        [[0., 0., 0.], [0., s, 0.], [s, s, 0.], [s, 0., 0.]],
        [[0., 0., s], [s, 0., s], [s, s, s], [0., s, s]],
        [[0., 0., 0.], [s, 0., 0.], [s, 0., s], [0., 0., s]],
        [[s, s, 0.], [0., s, 0.], [0., s, s], [s, s, s]],
        [[s, 0., 0.], [s, s, 0.], [s, s, s], [s, 0., s]],
        [[0., s, 0.], [0., 0., 0.], [0., 0., s], [0., s, s]],
    ]
}

/// A face bounded by the chord from `(-1,0,0)` to `(1,0,0)` and an arc of the
/// circle centred at `(0, centre, 0)`.
fn segment_face(store: &mut BRepStore, centre: f64) -> KernelResult<FaceId> {
    let radius = 1.0_f64.hypot(centre);
    let origin = Point3::new(0.0, centre, 0.0);
    let frame = Ax3::try_from_origin_z_x(origin, Dir3::Z, Dir3::X).unwrap_or(Ax3::default());
    let right = (-centre).atan2(1.0);
    let range = ParamRange::try_new(right, PI - right)?;
    let a = store.add_vertex(Point3::new(1.0, 0.0, 0.0), 1e-7);
    let b = store.add_vertex(Point3::new(-1.0, 0.0, 0.0), 1e-7);
    let arc = store.add_edge(Edge {
        start: a,
        end: b,
        curve: Some(Arc::new(Circle3d::new(frame, radius, range)?)),
        range,
        tolerance: 1e-7,
        is_degenerated: false,
    });
    let chord = store.add_edge(Edge {
        start: b,
        end: a,
        curve: None,
        range: ParamRange::try_new(0.0, 1.0)?,
        tolerance: 1e-7,
        is_degenerated: false,
    });
    let wire = store.add_wire(Wire::new(
        vec![Oriented::forward(arc), Oriented::forward(chord)],
        true,
    ));
    let side = ParamRange::try_new(-4.0, 4.0)?;
    Ok(store.add_face(Face {
        surface: Arc::new(Plane::new(frame, UvRange::new(side, side))),
        outer_wire: wire,
        inner_wires: Vec::new(),
        orientation: Orientation::Forward,
        tolerance: 1e-7,
    }))
}

#[test]
fn different_arcs_between_the_same_vertices_stay_separate() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let faces = [
        segment_face(&mut store, 0.0)?,
        segment_face(&mut store, -1.0)?,
    ];
    let sewn = sew_faces_with(&mut store, &faces, &SewOptions::default())?;
    // Only the common chord is shared.
    assert_eq!(sewn.merged_edges, 1);
    assert_eq!(sewn.free_edges, 2);
    assert_eq!(sewn.split_edges, 0);
    assert!(!sewn.is_closed_manifold);
    Ok(())
}

#[test]
fn a_rational_spline_arc_is_shared_with_an_analytic_one() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let analytic = segment_face(&mut store, 0.0)?;
    let spline = segment_face(&mut store, 0.0)?;
    // The same half circle, run backwards with a rational parametrisation.
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let poles = [[-1., 0.], [-1., 1.], [0., 1.], [1., 1.], [1., 0.]]
        .map(|[x, y]| Point3::new(x, y, 0.0))
        .to_vec();
    let knots = vec![0., 0., 0., 0.5, 0.5, 1., 1., 1.];
    let curve = BSplineCurve3d::new(2, knots, poles, vec![1.0, w, 1.0, w, 1.0])?;
    let wire = store.face(spline)?.outer_wire;
    let oe = store.wire(wire)?.edges[0];
    let edge = store.edge(oe.id)?.clone();
    let arc = store.add_edge(Edge {
        start: edge.end,
        end: edge.start,
        curve: Some(Arc::new(curve)),
        range: ParamRange::try_new(0.0, 1.0)?,
        ..edge
    });
    let mut edges = store.wire(wire)?.edges.clone();
    edges[0] = Oriented::reversed(arc);
    let outer_wire = store.add_wire(Wire::new(edges, true));
    let face = store.face(spline)?.clone();
    let spline = store.add_face(Face { outer_wire, ..face });
    let sewn = sew_faces_with(&mut store, &[analytic, spline], &SewOptions::default())?;
    assert_eq!((sewn.merged_edges, sewn.free_edges), (2, 0));
    Ok(())
}

#[test]
fn small_edges_and_sliver_faces_are_removed() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let s = 10.0;
    let gap = 0.4 * TOL;
    let quads = cube_quads(s);
    let mut faces = Vec::new();
    // The bottom corner is chopped by an edge shorter than the tolerance.
    faces.push(polygon(
        &mut store,
        &[
            [0., 0., 0.],
            [0., s, 0.],
            [s, s, 0.],
            [s, gap, 0.],
            [s - gap, 0., 0.],
        ],
    )?);
    for quad in &quads[1..] {
        faces.push(polygon(&mut store, quad)?);
    }
    // A needle face lying along one edge of the cube.
    faces.push(polygon(
        &mut store,
        &[[0., 0., s], [s, 0., s], [s / 2.0, gap, s]],
    )?);
    let result = fix_shape(&mut store, &faces, &options())?;
    assert_eq!(result.removed_small_edges, 1);
    assert_eq!(result.removed_sliver_faces, 1);
    assert!(result.is_closed, "{result:?}");
    let solid = result.shells[0].solid.expect("solid");
    let report = validate_solid(&store, solid)?;
    assert_eq!(
        (report.vertex_count, report.edge_count, report.face_count),
        (8, 12, 6)
    );
    Ok(())
}

#[test]
fn wires_are_reordered() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let mut faces = Vec::new();
    for quad in cube_quads(10.0) {
        faces.push(polygon(&mut store, &quad)?);
    }
    let face = store.face(faces[2])?.clone();
    let mut edges = store.wire(face.outer_wire)?.edges.clone();
    edges.swap(1, 2);
    edges[3] = edges[3].flipped();
    let outer_wire = store.add_wire(Wire::new(edges, true));
    faces[2] = store.add_face(Face { outer_wire, ..face });
    let result = fix_shape(&mut store, &faces, &options())?;
    assert_eq!(result.reordered_wires, 1);
    assert!(result.is_closed && result.open_wires == 0, "{result:?}");
    assert!(result.shells[0].solid.is_some());

    // Left unordered, the face cannot be part of a closed shell.
    let raw = fix_shape(
        &mut store,
        &faces,
        &FixOptions {
            reorder_wires: false,
            ..options()
        },
    )?;
    assert!(!raw.is_closed);
    assert_eq!(raw.open_wires, 1);
    Ok(())
}

#[test]
fn non_manifold_shapes_are_not_closed() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let mut faces = Vec::new();
    for quad in cube_quads(10.0) {
        faces.push(polygon(&mut store, &quad)?);
    }
    // A fin standing on one edge.
    faces.push(polygon(
        &mut store,
        &[[0., 0., 0.], [10., 0., 0.], [10., -5., 0.], [0., -5., 0.]],
    )?);
    let result = fix_shape(&mut store, &faces, &options())?;
    assert!(!result.is_closed);
    assert_eq!(result.non_manifold_edges, 1);
    assert!(result.shells.iter().all(|s| s.solid.is_none()));
    let shell = result.shells[0].shell;
    assert!(solid_from_shell(&mut store, shell, Tolerance::STANDARD).is_err());
    Ok(())
}

#[test]
fn inward_shells_become_outward_solids() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let solid = MakeCylinder::new(Ax3::default(), 3.0, TAU).build(&mut store)?;
    let shell = store.solid(solid)?.outer_shell;
    let inward = store
        .shell(shell)?
        .faces
        .iter()
        .map(|f| f.flipped())
        .collect();
    let inward = store.add_shell(Shell::new(inward, true));
    let fixed = solid_from_shell(&mut store, inward, Tolerance::STANDARD)?;
    let outer = store.solid(fixed)?.outer_shell;
    assert_eq!(store.shell(outer)?.faces, store.shell(shell)?.faces);

    // Healing keeps full circles, which also start and end at one vertex.
    let broken = store.add_solid(Solid::new(inward, Vec::new()));
    let healed = heal_solid(&mut store, broken, HealOptions::default())?;
    assert_eq!(healed.removed_collapsed_edges, 0);
    assert!(healed.is_closed_manifold);
    let outer = store.solid(healed.solid)?.outer_shell;
    assert!(
        store
            .shell(outer)?
            .faces
            .iter()
            .all(|f| !f.orientation.is_reversed())
    );
    Ok(())
}

#[test]
fn separate_shells_give_separate_solids_and_cavities_are_flagged() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let hollow = MakeHollowBox::new(Point3::ORIGIN, 6.0, 6.0, 6.0, 1.0).build(&mut store)?;
    let faces: Vec<FaceId> = store.solid_faces(hollow)?.iter().map(|f| f.id).collect();
    let result = fix_shape(&mut store, &faces, &options())?;
    assert!(result.is_closed);
    assert_eq!(result.shells.len(), 2);
    assert_eq!(result.shells.iter().filter(|s| s.is_nested).count(), 1);
    assert_eq!(
        result.shells.iter().filter(|s| s.solid.is_some()).count(),
        1
    );
    Ok(())
}
