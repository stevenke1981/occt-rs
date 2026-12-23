//! Exact distance and point classification against closed-form answers.

#![allow(clippy::expect_used)]

use occt_rs::analysis::{Containment, PointState, PreparedShape, Shape, Support};
use occt_rs::math::{Ax1, Ax3, Dir3, Point3, Trsf, Vec3};
use occt_rs::prim::{MakeBox, MakeCylinder, MakeSphere, MakeTorus};
use occt_rs::topo::{BRepStore, SolidId, transform_solid};

fn frame(origin: Point3, z: Vec3) -> Ax3 {
    let z = Dir3::try_from_vec(z).expect("test setup");
    let x = z.any_orthogonal();
    Ax3::try_from_origin_z_x(origin, z, x).expect("test setup")
}

fn check(store: &BRepStore, a: SolidId, b: SolidId, expected: f64) {
    let a = PreparedShape::new(store, Shape::Solid(a)).expect("test setup");
    let b = PreparedShape::new(store, Shape::Solid(b)).expect("test setup");
    for (x, y) in [(&a, &b), (&b, &a)] {
        let found = x.distance(y).expect("test setup");
        assert!(
            (found.distance - expected).abs() < 1e-9,
            "{} != {expected}: {found:?}",
            found.distance
        );
        let gap = found.a.point.distance(found.b.point);
        assert!((gap - expected).abs() < 1e-9, "witness gap {gap}");
    }
}

#[test]
fn boxes_and_round_solids() {
    let mut store = BRepStore::new();
    let block = MakeBox::new(Point3::ORIGIN, 1.0, 1.0, 1.0)
        .build(&mut store)
        .expect("test setup");
    let far = MakeBox::new(Point3::new(3.0, 4.0, 0.0), 1.0, 1.0, 1.0)
        .build(&mut store)
        .expect("test setup");
    check(&store, block, far, 13.0_f64.sqrt());
    let ball = MakeSphere::new(Point3::new(4.0, 0.5, 0.5), 1.0)
        .build(&mut store)
        .expect("test setup");
    check(&store, block, ball, 2.0);
    let other = MakeSphere::new(Point3::new(4.0, 4.5, 3.5), 1.5)
        .build(&mut store)
        .expect("test setup");
    check(&store, ball, other, 5.0 - 2.5);
    let rod = MakeCylinder::new(frame(Point3::new(-3.0, 0.5, 0.0), Vec3::Z), 0.5, 1.0)
        .build(&mut store)
        .expect("test setup");
    check(&store, block, rod, 2.5);
    let ring = MakeTorus::new(frame(Point3::new(0.0, 0.0, 6.0), Vec3::Z), 3.0, 0.5)
        .build(&mut store)
        .expect("test setup");
    // The box corner (1, 1, 1) is nearest the tube circle below the ring.
    check(&store, block, ring, (3.0 - 2.0_f64.sqrt()).hypot(5.0) - 0.5);
}

#[test]
fn coaxial_and_parallel_continua() {
    let mut store = BRepStore::new();
    let inner = MakeCylinder::new(frame(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0)), 1.0, 4.0)
        .build(&mut store)
        .expect("test setup");
    let parallel = MakeCylinder::new(
        frame(Point3::new(6.0, -3.0, 0.0), Vec3::new(1.0, 2.0, 3.0)),
        0.5,
        4.0,
    )
    .build(&mut store)
    .expect("test setup");
    let axis = Vec3::new(1.0, 2.0, 3.0) / 14.0_f64.sqrt();
    let offset = Vec3::new(6.0, -3.0, 0.0);
    let radial = (offset - axis * offset.dot(axis)).norm();
    check(&store, inner, parallel, radial - 1.5);
    let a = MakeBox::new(Point3::ORIGIN, 2.0, 2.0, 2.0)
        .build(&mut store)
        .expect("test setup");
    let b = MakeBox::new(Point3::new(0.5, 0.5, 2.25), 2.0, 2.0, 2.0)
        .build(&mut store)
        .expect("test setup");
    let turn = Trsf::rotation(
        Ax1 {
            origin: Point3::ORIGIN,
            direction: Dir3::try_new(1.0, 1.0, 0.3).expect("test setup"),
        },
        0.7,
    );
    let a = transform_solid(&mut store, a, &turn).expect("test setup");
    let b = transform_solid(&mut store, b, &turn).expect("test setup");
    check(&store, a, b, 0.25);
}

#[test]
fn contact_overlap_and_containment() {
    let mut store = BRepStore::new();
    let block = MakeBox::new(Point3::ORIGIN, 4.0, 4.0, 4.0)
        .build(&mut store)
        .expect("test setup");
    let touching = MakeBox::new(Point3::new(4.0, 1.0, 1.0), 1.0, 1.0, 1.0)
        .build(&mut store)
        .expect("test setup");
    check(&store, block, touching, 0.0);
    let overlapping = MakeSphere::new(Point3::new(4.0, 2.0, 2.0), 1.0)
        .build(&mut store)
        .expect("test setup");
    check(&store, block, overlapping, 0.0);
    let held = MakeSphere::new(Point3::new(2.0, 2.0, 2.0), 1.0)
        .build(&mut store)
        .expect("test setup");
    let a = PreparedShape::new(&store, Shape::Solid(block)).expect("test setup");
    let b = PreparedShape::new(&store, Shape::Solid(held)).expect("test setup");
    let found = a.distance(&b).expect("test setup");
    assert_eq!(found.distance, 0.0);
    assert_eq!(found.containment, Some(Containment::SecondInFirst));
    assert_eq!(
        b.distance(&a).expect("test setup").containment,
        Some(Containment::FirstInSecond)
    );
}

#[test]
fn supports_name_the_entity() {
    let mut store = BRepStore::new();
    let block = MakeBox::new(Point3::ORIGIN, 1.0, 1.0, 1.0)
        .build(&mut store)
        .expect("test setup");
    let diagonal = MakeBox::new(Point3::new(2.0, 2.0, 2.0), 1.0, 1.0, 1.0)
        .build(&mut store)
        .expect("test setup");
    let a = PreparedShape::new(&store, Shape::Solid(block)).expect("test setup");
    let b = PreparedShape::new(&store, Shape::Solid(diagonal)).expect("test setup");
    let found = a.distance(&b).expect("test setup");
    assert!(matches!(found.a.support, Support::Vertex(_)));
    assert!(matches!(found.b.support, Support::Vertex(_)));
    let ball = MakeSphere::new(Point3::new(3.0, 0.4, 0.5), 0.5)
        .build(&mut store)
        .expect("test setup");
    let c = PreparedShape::new(&store, Shape::Solid(ball)).expect("test setup");
    let found = a.distance(&c).expect("test setup");
    assert!((found.distance - 1.5).abs() < 1e-9);
    assert!(matches!(found.a.support, Support::Face { .. }));
    assert!(matches!(found.b.support, Support::Face { .. }));
}

#[test]
fn points_in_round_solids() {
    let mut store = BRepStore::new();
    let ring = MakeTorus::new(frame(Point3::ORIGIN, Vec3::new(0.2, 0.1, 1.0)), 3.0, 1.0)
        .build(&mut store)
        .expect("test setup");
    let ball = MakeSphere::new(Point3::ORIGIN, 2.0)
        .build(&mut store)
        .expect("test setup");
    let rod = MakeCylinder::new(frame(Point3::ORIGIN, Vec3::Z), 1.0, 3.0)
        .build(&mut store)
        .expect("test setup");
    let ring = PreparedShape::new(&store, Shape::Solid(ring)).expect("test setup");
    let ball = PreparedShape::new(&store, Shape::Solid(ball)).expect("test setup");
    let rod = PreparedShape::new(&store, Shape::Solid(rod)).expect("test setup");
    let state = |s: &PreparedShape, p: [f64; 3]| {
        s.classify(Point3::new(p[0], p[1], p[2]), 1e-7)
            .expect("test setup")
    };
    assert_eq!(state(&ring, [0.0, 0.0, 0.0]), PointState::Out);
    assert_eq!(state(&ring, [0.0, 3.0, -0.3]), PointState::In);
    assert_eq!(state(&ball, [0.0, 0.0, 0.0]), PointState::In);
    assert_eq!(state(&ball, [0.0, 0.0, 2.0]), PointState::On);
    assert_eq!(state(&ball, [1.2, 1.2, 1.2]), PointState::Out);
    assert_eq!(state(&rod, [0.0, 0.0, 1.0]), PointState::In);
    assert_eq!(state(&rod, [1.0, 0.0, 1.0]), PointState::On);
    assert_eq!(state(&rod, [0.0, 0.0, 3.0]), PointState::On);
    assert_eq!(state(&rod, [0.0, 0.0, 3.5]), PointState::Out);
}
