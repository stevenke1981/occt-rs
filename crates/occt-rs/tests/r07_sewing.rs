//! Sewing of loose faces: curved edges, T-junctions, gaps and defects.
//! `R07_EXPORT=1 cargo test -p occt-rs --test r07_sewing -- --nocapture` prints
//! the rows compared with Open CASCADE by `scripts/oracle_sewing.py`.

use std::collections::HashMap;
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use occt_rs::{
    core::{KernelResult, ParamRange, TessellationParams, UvRange},
    geom::{BSplineSurface, Circle3d, Plane},
    math::{Ax3, Dir3, Point3, Tolerance},
    mesh::compute_mass_properties,
    prim::{MakeCylinder, MakeFilletBox, MakeSphere, MakeTorus},
    tessellate_solid,
    topo::{
        BRepStore, Edge, Face, FaceId, FixOptions, FixResult, Orientation, Oriented, SewOptions,
        SewResult, SolidId, VertexId, Wire, WireId, fix_shape, free_boundaries, make_planar_face,
        make_polygon_wire, sew_faces_with, validate_solid, validate_solid_geometry,
    },
};

const TOL: f64 = 1e-3;

fn tol() -> Tolerance {
    Tolerance::STANDARD.with_confusion(TOL)
}

/// Copies a face so that it shares no edge or vertex with any other face.
fn detach(store: &mut BRepStore, face_id: FaceId) -> KernelResult<FaceId> {
    let face = store.face(face_id)?.clone();
    let mut edges = HashMap::new();
    let mut vertices = HashMap::new();
    let mut wires = Vec::new();
    for wire_id in std::iter::once(face.outer_wire).chain(face.inner_wires.iter().copied()) {
        let wire = store.wire(wire_id)?.clone();
        let mut copied = Vec::new();
        for oe in wire.edges {
            let id = match edges.get(&oe.id) {
                Some(&id) => id,
                None => {
                    let edge = store.edge(oe.id)?.clone();
                    let mut ends = [edge.start, edge.end];
                    for end in &mut ends {
                        *end = match vertices.get(end) {
                            Some(&v) => v,
                            None => {
                                let old = *store.vertex(*end)?;
                                let new: VertexId = store.add_vertex(old.point, old.tolerance);
                                vertices.insert(*end, new);
                                new
                            }
                        };
                    }
                    let id = store.add_edge(Edge {
                        start: ends[0],
                        end: ends[1],
                        ..edge
                    });
                    edges.insert(oe.id, id);
                    id
                }
            };
            copied.push(Oriented::new(id, oe.orientation));
        }
        wires.push(store.add_wire(Wire::new(copied, wire.is_closed)));
    }
    let outer_wire: WireId = wires.remove(0);
    Ok(store.add_face(Face {
        outer_wire,
        inner_wires: wires,
        ..face
    }))
}

fn explode(store: &mut BRepStore, solid: SolidId) -> KernelResult<Vec<FaceId>> {
    let mut out = Vec::new();
    for face in store.solid_faces(solid)? {
        let id = detach(store, face.id)?;
        if face.orientation.is_reversed() {
            let face = store.face(id)?.clone();
            let flipped = face.orientation.flip();
            out.push(store.add_face(Face {
                orientation: flipped,
                ..face
            }));
        } else {
            out.push(id);
        }
    }
    Ok(out)
}

fn polygon(store: &mut BRepStore, points: &[[f64; 3]]) -> KernelResult<FaceId> {
    let points: Vec<Point3> = points
        .iter()
        .map(|p| Point3::new(p[0], p[1], p[2]))
        .collect();
    let wire = make_polygon_wire(store, &points)?;
    make_planar_face(store, wire, Vec::new())
}

/// Faces of the box `[0,10] x [0,20] x [0,30]`, outward, top face last.
fn box_faces(store: &mut BRepStore, top_z: f64) -> KernelResult<Vec<FaceId>> {
    let (x, y, z) = (10.0, 20.0, 30.0);
    [
        [[0., 0., 0.], [0., y, 0.], [x, y, 0.], [x, 0., 0.]],
        [[0., 0., 0.], [x, 0., 0.], [x, 0., z], [0., 0., z]],
        [[x, y, 0.], [0., y, 0.], [0., y, z], [x, y, z]],
        [[x, 0., 0.], [x, y, 0.], [x, y, z], [x, 0., z]],
        [[0., y, 0.], [0., 0., 0.], [0., 0., z], [0., y, z]],
        [
            [0., 0., top_z],
            [x, 0., top_z],
            [x, y, top_z],
            [0., y, top_z],
        ],
    ]
    .iter()
    .map(|quad| polygon(store, quad))
    .collect()
}

fn flip(store: &mut BRepStore, face_id: FaceId) -> KernelResult<FaceId> {
    let face = store.face(face_id)?.clone();
    let orientation = face.orientation.flip();
    Ok(store.add_face(Face {
        orientation,
        ..face
    }))
}

/// A disk at height `z` whose circle starts at angle `seam`.
fn disk(store: &mut BRepStore, radius: f64, z: f64, seam: f64, up: bool) -> KernelResult<FaceId> {
    let (sin, cos) = seam.sin_cos();
    let normal = if up { Dir3::Z } else { Dir3::NEG_Z };
    let x_dir = Dir3::try_from_vec(Point3::new(cos, sin, 0.0) - Point3::ORIGIN).unwrap_or(Dir3::X);
    let origin = Point3::new(0.0, 0.0, z);
    let frame = Ax3::try_from_origin_z_x(origin, normal, x_dir).unwrap_or(Ax3::default());
    let vertex = store.add_vertex(origin + x_dir * radius, 1e-7);
    let edge = store.add_edge(Edge {
        start: vertex,
        end: vertex,
        curve: Some(Arc::new(Circle3d::full(frame, radius)?)),
        range: ParamRange::try_new(0.0, TAU)?,
        tolerance: 1e-7,
        is_degenerated: false,
    });
    let wire = store.add_wire(Wire::new(vec![Oriented::forward(edge)], true));
    let side = ParamRange::try_new(-radius, radius)?;
    Ok(store.add_face(Face {
        surface: Arc::new(Plane::new(frame, UvRange::new(side, side))),
        outer_wire: wire,
        inner_wires: Vec::new(),
        orientation: Orientation::Forward,
        tolerance: 1e-7,
    }))
}

fn cylinder_faces(store: &mut BRepStore) -> KernelResult<Vec<FaceId>> {
    let solid = MakeCylinder::new(Ax3::default(), 5.0, 12.0).build(store)?;
    explode(store, solid)
}

/// The cube `[0,10]^3` whose top is a bicubic bulge with straight boundary.
fn bulged_faces(store: &mut BRepStore) -> KernelResult<Vec<FaceId>> {
    let mut faces = box_faces_cube(store)?;
    faces.pop();
    let grid: Vec<Vec<Point3>> = (0..4)
        .map(|i| {
            (0..4)
                .map(|j| {
                    let inner = (1..3).contains(&i) && (1..3).contains(&j);
                    Point3::new(
                        10.0 * i as f64 / 3.0,
                        10.0 * j as f64 / 3.0,
                        if inner { 13.0 } else { 10.0 },
                    )
                })
                .collect()
        })
        .collect();
    let knots = vec![0., 0., 0., 0., 1., 1., 1., 1.];
    let surface = BSplineSurface::new(3, 3, knots.clone(), knots, grid, vec![vec![1.0; 4]; 4])?;
    let curves = [
        (surface.iso_v(0.0)?, false),
        (surface.iso_u(1.0)?, false),
        (surface.iso_v(1.0)?, true),
        (surface.iso_u(0.0)?, true),
    ];
    let corners = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
    let vertices: Vec<VertexId> = corners
        .iter()
        .map(|c| store.add_vertex(Point3::new(c[0], c[1], 10.0), 1e-7))
        .collect();
    let mut edges = Vec::new();
    for (i, (curve, reversed)) in curves.into_iter().enumerate() {
        let (from, to) = (vertices[i], vertices[(i + 1) % 4]);
        let (start, end) = if reversed { (to, from) } else { (from, to) };
        let id = store.add_edge(Edge {
            start,
            end,
            range: ParamRange::try_new(0.0, 1.0)?,
            curve: Some(Arc::new(curve)),
            tolerance: 1e-7,
            is_degenerated: false,
        });
        edges.push(if reversed {
            Oriented::reversed(id)
        } else {
            Oriented::forward(id)
        });
    }
    let wire = store.add_wire(Wire::new(edges, true));
    faces.push(store.add_face(Face {
        surface: Arc::new(surface),
        outer_wire: wire,
        inner_wires: Vec::new(),
        orientation: Orientation::Forward,
        tolerance: 1e-7,
    }));
    Ok(faces)
}

fn box_faces_cube(store: &mut BRepStore) -> KernelResult<Vec<FaceId>> {
    let s = 10.0;
    [
        [[0., 0., 0.], [0., s, 0.], [s, s, 0.], [s, 0., 0.]],
        [[0., 0., 0.], [s, 0., 0.], [s, 0., s], [0., 0., s]],
        [[s, s, 0.], [0., s, 0.], [0., s, s], [s, s, s]],
        [[s, 0., 0.], [s, s, 0.], [s, s, s], [s, 0., s]],
        [[0., s, 0.], [0., 0., 0.], [0., 0., s], [0., s, s]],
        [[0., 0., s], [s, 0., s], [s, s, s], [0., s, s]],
    ]
    .iter()
    .map(|quad| polygon(store, quad))
    .collect()
}

fn case_faces(store: &mut BRepStore, name: &str) -> KernelResult<Vec<FaceId>> {
    Ok(match name {
        "box" => box_faces(store, 30.0)?,
        "cylinder" => cylinder_faces(store)?,
        "cylinder_turned_caps" => {
            let mut faces = cylinder_faces(store)?;
            faces.truncate(1);
            faces.push(disk(store, 5.0, 12.0, FRAC_PI_2, true)?);
            faces.push(disk(store, 5.0, 0.0, 2.5, false)?);
            faces
        }
        "filleted_box" => {
            let solid = MakeFilletBox::new(Point3::ORIGIN, 10.0, 10.0, 10.0, 2.0).build(store)?;
            explode(store, solid)?
        }
        "sphere" => {
            let solid = MakeSphere::new(Point3::ORIGIN, 4.0).build(store)?;
            explode(store, solid)?
        }
        "torus" => {
            let solid = MakeTorus::new(Ax3::default(), 8.0, 2.0).build(store)?;
            explode(store, solid)?
        }
        "nurbs_bulge" => bulged_faces(store)?,
        "t_junction" => {
            let mut faces = box_faces(store, 30.0)?;
            faces.pop();
            for [a, b] in [[0.0, 4.0], [4.0, 10.0]] {
                faces.push(polygon(
                    store,
                    &[[a, 0., 30.], [b, 0., 30.], [b, 20., 30.], [a, 20., 30.]],
                )?);
            }
            faces
        }
        "gap_below" => box_faces(store, 30.0 + 0.5 * TOL)?,
        "gap_above" => box_faces(store, 30.0 + 5.0 * TOL)?,
        "flipped_faces" => {
            let mut faces = box_faces(store, 30.0)?;
            for i in [0, 3] {
                faces[i] = flip(store, faces[i])?;
            }
            faces
        }
        "duplicated_face" => {
            let mut faces = box_faces(store, 30.0)?;
            faces.push(detach(store, faces[5])?);
            faces
        }
        _ => {
            let mut faces = box_faces(store, 30.0)?;
            faces.pop();
            faces
        }
    })
}

struct Outcome {
    free_edges: usize,
    closed: bool,
    volume: f64,
    area: f64,
}

fn run(name: &str) -> KernelResult<(BRepStore, FixResult, Outcome)> {
    let mut store = BRepStore::new();
    let faces = case_faces(&mut store, name)?;
    let options = FixOptions {
        tolerance: tol(),
        ..FixOptions::default()
    };
    let result = fix_shape(&mut store, &faces, &options)?;
    let (mut volume, mut area) = (0.0, 0.0);
    let params = TessellationParams {
        linear_deflection: 2e-3,
        angular_deflection: 0.04,
        min_subdivisions: 8,
        max_subdivisions: 256,
    };
    for shell in &result.shells {
        if let Some(solid) = shell.solid {
            assert!(validate_solid(&store, solid)?.is_closed_manifold, "{name}");
            validate_solid_geometry(&store, solid, tol())?;
            let mesh = tessellate_solid(&store, solid, params)?;
            let props = compute_mass_properties(&mesh)?;
            volume += props.volume;
            area += props.surface_area;
        }
    }
    let outcome = Outcome {
        free_edges: result.free_edges,
        closed: result.is_closed,
        volume,
        area,
    };
    if std::env::var_os("R07_EXPORT").is_some() {
        println!(
            "R07 {name} {} {} {} {}",
            outcome.free_edges,
            u8::from(outcome.closed),
            outcome.volume,
            outcome.area
        );
    }
    Ok((store, result, outcome))
}

fn expect_solid(name: &str, volume: f64, area: f64, relative: f64) -> KernelResult<FixResult> {
    let (_, result, outcome) = run(name)?;
    assert!(outcome.closed, "{name}: {result:?}");
    assert_eq!(outcome.free_edges, 0, "{name}");
    assert!(
        (outcome.volume - volume).abs() <= relative * volume,
        "{name}: volume {} expected {volume}",
        outcome.volume
    );
    assert!(
        (outcome.area - area).abs() <= relative * area,
        "{name}: area {} expected {area}",
        outcome.area
    );
    Ok(result)
}

#[test]
fn box_cylinder_and_flipped_faces_become_solids() -> KernelResult<()> {
    expect_solid("box", 6000.0, 2200.0, 1e-12)?;
    expect_solid("flipped_faces", 6000.0, 2200.0, 1e-12)?;
    let (volume, area) = (PI * 25.0 * 12.0, TAU * 5.0 * 17.0);
    expect_solid("cylinder", volume, area, 2e-3)?;
    Ok(())
}

#[test]
fn closed_edges_with_different_seams_are_cut_and_shared() -> KernelResult<()> {
    let (volume, area) = (PI * 25.0 * 12.0, TAU * 5.0 * 17.0);
    let result = expect_solid("cylinder_turned_caps", volume, area, 2e-3)?;
    assert_eq!(result.split_edges, 4);
    Ok(())
}

#[test]
fn filleted_sphere_and_torus_faces_become_solids() -> KernelResult<()> {
    let (s, r) = (10.0_f64, 2.0_f64);
    let c = s - 2.0 * r;
    let volume = c.powi(3) + 6.0 * c * c * r + 3.0 * PI * r * r * c + 4.0 / 3.0 * PI * r.powi(3);
    let area = 6.0 * c * c + 6.0 * PI * r * c + 4.0 * PI * r * r;
    expect_solid("filleted_box", volume, area, 2e-3)?;
    expect_solid("sphere", 4.0 / 3.0 * PI * 64.0, 4.0 * PI * 16.0, 5e-3)?;
    expect_solid(
        "torus",
        2.0 * PI * PI * 8.0 * 4.0,
        4.0 * PI * PI * 16.0,
        5e-3,
    )?;
    Ok(())
}

#[test]
fn nurbs_boundary_curves_sew_to_lines() -> KernelResult<()> {
    let (_, result, outcome) = run("nurbs_bulge")?;
    assert!(outcome.closed, "{result:?}");
    // The bulge adds the integral of the two inner Bernstein polynomials.
    let volume = 1000.0 + 3.0 * 100.0 / 4.0;
    assert!(
        (outcome.volume - volume).abs() < 2e-3 * volume,
        "{}",
        outcome.volume
    );
    Ok(())
}

#[test]
fn long_edges_are_shared_with_short_ones() -> KernelResult<()> {
    let result = expect_solid("t_junction", 6000.0, 2200.0, 1e-12)?;
    assert_eq!(result.split_edges, 2);
    assert!(result.free_boundaries.is_empty());
    Ok(())
}

#[test]
fn gaps_are_closed_only_within_tolerance() -> KernelResult<()> {
    let (store, result, outcome) = run("gap_below")?;
    assert!(outcome.closed);
    assert!(
        (result.max_gap - 0.5 * TOL).abs() < 1e-9,
        "{}",
        result.max_gap
    );
    let solid = result.shells[0].solid.expect("solid");
    let mut widest: f64 = 0.0;
    for edge in store.solid_edges(solid)? {
        widest = widest.max(store.edge(edge)?.tolerance);
    }
    assert!((widest - 0.5 * TOL).abs() < 1e-9, "{widest}");

    let (_, result, outcome) = run("gap_above")?;
    assert!(!outcome.closed);
    assert_eq!(outcome.free_edges, 8);
    assert_eq!(result.free_boundaries.len(), 2);
    assert!(
        result
            .free_boundaries
            .iter()
            .all(|b| b.is_closed && b.edges.len() == 4)
    );
    assert!(result.shells.iter().all(|s| s.solid.is_none()));
    Ok(())
}

#[test]
fn duplicated_and_missing_faces() -> KernelResult<()> {
    let result = expect_solid("duplicated_face", 6000.0, 2200.0, 1e-12)?;
    assert_eq!(result.removed_duplicate_faces, 1);

    let (_, result, outcome) = run("missing_face")?;
    assert!(!outcome.closed);
    assert_eq!(outcome.free_edges, 4);
    assert_eq!(result.free_boundaries.len(), 1);
    assert!(result.free_boundaries[0].is_closed);
    Ok(())
}

#[test]
fn plain_sewing_reports_boundaries_and_keeps_the_input() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let faces = case_faces(&mut store, "t_junction")?;
    let before: Vec<_> = faces
        .iter()
        .map(|&f| store.face(f).map(|f| (f.outer_wire, f.orientation)))
        .collect::<KernelResult<_>>()?;
    let wire_sizes: Vec<_> = before
        .iter()
        .map(|&(w, _)| store.wire(w).map(|w| w.edges.clone()))
        .collect::<KernelResult<_>>()?;
    let whole: SewResult = sew_faces_with(
        &mut store,
        &faces,
        &SewOptions {
            tolerance: tol(),
            split_edges: false,
        },
    )?;
    assert!(!whole.is_closed_manifold);
    assert_eq!(whole.split_edges, 0);
    assert!(!free_boundaries(&store, whole.shell)?.is_empty());
    let cut = sew_faces_with(
        &mut store,
        &faces,
        &SewOptions {
            tolerance: tol(),
            split_edges: true,
        },
    )?;
    assert!(cut.is_closed_manifold);
    for (&face, (&old, edges)) in faces.iter().zip(before.iter().zip(&wire_sizes)) {
        let face = store.face(face)?;
        assert_eq!((face.outer_wire, face.orientation), old);
        assert_eq!(&store.wire(face.outer_wire)?.edges, edges);
    }
    Ok(())
}
