//! Small and awkward trims from a random sweep: every result has to be
//! measurable and mesh watertight. References are `BRepAlgoAPI` values.
use std::sync::Arc;

use occt_rs::{
    BooleanOp::{Common, Cut, Fuse},
    bo::exact_solid_measure,
    boolean_solids_exact,
    core::{KernelError, KernelResult, ParamRange, TessellationParams},
    geom::Circle3d,
    math::{Ax3, Dir3, Point3, Tolerance},
    mesh::analyze_mesh_quality,
    prim::{MakeCone, MakeCylinder, MakeSphere, MakeTorus},
    tessellate_solid,
    topo::{BRepStore, Edge, Face, Orientation, Oriented, Shell, Solid, SolidId, Wire},
};

#[derive(Clone, Copy)]
enum Shape {
    Sphere(f64),
    Cylinder(f64, f64),
    /// Base radius and height; the top radius is 0.4 of the base.
    Cone(f64, f64),
    /// Major radius; the tube radius is 0.3 of it.
    Torus(f64),
}

/// Origin, axis (0 = Z, 1 = X, 2 = Y) and shape.
type Body = ([f64; 3], u8, Shape);

fn make(s: &mut BRepStore, (o, axis, shape): Body) -> KernelResult<SolidId> {
    let origin = Point3::new(o[0], o[1], o[2]);
    let frame = match axis {
        1 => Ax3 {
            origin,
            x_dir: Dir3::Y,
            y_dir: Dir3::Z,
            z_dir: Dir3::X,
        },
        2 => Ax3 {
            origin,
            x_dir: Dir3::Z,
            y_dir: Dir3::X,
            z_dir: Dir3::Y,
        },
        _ => Ax3 {
            origin,
            ..Ax3::STANDARD
        },
    };
    match shape {
        Shape::Sphere(r) => MakeSphere::new(origin, r).build(s),
        Shape::Cylinder(r, h) => MakeCylinder::new(frame, r, h).build(s),
        Shape::Cone(r, h) => MakeCone::new(frame, r, 0.4 * r, h).build(s),
        Shape::Torus(r) => MakeTorus::new(frame, r, 0.3 * r).build(s),
    }
}

/// Checks volumes of fuse, A-B, B-A and common.
fn run(a: Body, b: Body, expected: [f64; 4]) -> KernelResult<()> {
    let ops = [(Fuse, false), (Cut, false), (Cut, true), (Common, false)];
    for ((op, swap), want) in ops.into_iter().zip(expected) {
        let mut s = BRepStore::new();
        let (x, y) = (make(&mut s, a)?, make(&mut s, b)?);
        let (x, y) = if swap { (y, x) } else { (x, y) };
        let ids = boolean_solids_exact(&mut s, x, y, op, Tolerance::STANDARD)?;
        assert_eq!(ids.len(), 1, "{op:?}");
        let [volume, _] = exact_solid_measure(&s, ids[0])?;
        assert!(
            (volume - want).abs() < 1e-6 * want,
            "{op:?}: {volume} != {want}"
        );
        let mesh = tessellate_solid(&s, ids[0], TessellationParams::default())?;
        assert!(
            analyze_mesh_quality(&mesh, Tolerance::STANDARD).is_watertight,
            "{op:?}: mesh is not watertight"
        );
    }
    Ok(())
}

#[test]
fn cylinder_against_torus() -> KernelResult<()> {
    run(
        ([-0.614, -1.667, 1.586], 2, Shape::Cylinder(2.52, 4.547)),
        ([1.843, -2.468, 2.345], 1, Shape::Torus(2.771)),
        [
            125.204_118_153,
            87.404_986_047,
            34.489_785_865,
            3.309_346_299,
        ],
    )
}

#[test]
fn cone_against_sphere() -> KernelResult<()> {
    run(
        ([2.002, 1.414, -0.183], 1, Shape::Cone(2.695, 2.706)),
        ([0.812, -0.842, 2.285], 2, Shape::Sphere(1.99)),
        [
            64.724_118_384,
            31.713_942_576,
            32.617_205_623,
            0.392_970_155,
        ],
    )
}

#[test]
fn torus_against_cylinder() -> KernelResult<()> {
    run(
        ([-2.093, 0.379, 0.997], 1, Shape::Torus(1.952)),
        ([1.158, 2.077, 0.242], 0, Shape::Cylinder(3.29, 2.537)),
        [
            97.878_413_997,
            11.607_949_629,
            84.665_101_232,
            1.605_363_159,
        ],
    )
}

#[test]
fn torus_cut_by_cylinder() -> KernelResult<()> {
    run(
        ([1.432, 2.455, -1.177], 0, Shape::Torus(1.555)),
        ([-2.103, 0.932, -1.983], 1, Shape::Cylinder(1.434, 5.073)),
        [36.799_087_024, 4.026_325_430, 30.119_287_416, 2.653_474_114],
    )
}

/// A sphere face bounded by one small circle is a cap. Meshing the whole sphere
/// would be watertight and wrong, so it has to be an error.
#[test]
fn a_trimmed_face_is_never_meshed_as_its_whole_surface() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let ball = MakeSphere::new(Point3::ORIGIN, 2.0).build(&mut s)?;
    let face = s.solid_faces(ball)?[0].id;
    let surface = s.face(face)?.surface.clone();
    let circle = Circle3d::full(
        Ax3 {
            origin: Point3::new(0., 0., 1.6),
            ..Ax3::STANDARD
        },
        1.2,
    )?;
    let vertex = s.add_vertex(Point3::new(1.2, 0., 1.6), 1e-7);
    let edge = s.add_edge(Edge {
        start: vertex,
        end: vertex,
        curve: Some(Arc::new(circle)),
        range: ParamRange::try_new(0.0, std::f64::consts::TAU)?,
        tolerance: 1e-7,
        is_degenerated: false,
    });
    let outer_wire = s.add_wire(Wire::new(vec![Oriented::forward(edge)], true));
    let cap = s.add_face(Face {
        surface,
        outer_wire,
        inner_wires: Vec::new(),
        orientation: Orientation::Forward,
        tolerance: 1e-7,
    });
    let shell = s.add_shell(Shell::new(vec![Oriented::forward(cap)], true));
    let solid = s.add_solid(Solid::new(shell, Vec::new()));
    assert!(matches!(
        tessellate_solid(&s, solid, TessellationParams::default()),
        Err(KernelError::UnsupportedOperation { .. })
    ));
    Ok(())
}
