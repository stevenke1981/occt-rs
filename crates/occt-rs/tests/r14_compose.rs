//! Blends on Boolean results, tangent chains, and what can be done with the
//! blended solid afterwards.

#![allow(clippy::expect_used)]

mod r14_support;

use std::f64::consts::PI;

use occt_rs::exchange::Format;
use occt_rs::features::{chamfer_edges, fillet_edges};
use occt_rs::math::{Ax3, Tolerance, Trsf};
use occt_rs::prim::{MakeCone, MakeCylinder, MakeFilletPrism};
use occt_rs::topo::{BRepStore, SolidId, transform_solid};
use occt_rs::{BooleanOp, boolean_solids_exact, tessellate_solid};
use r14_support::{close, cuboid, edges, measure, p, write};

fn cylinder(store: &mut BRepStore, x: f64, y: f64, z: f64, r: f64, h: f64) -> SolidId {
    let frame = Ax3 {
        origin: p(x, y, z),
        ..Ax3::STANDARD
    };
    MakeCylinder::new(frame, r, h)
        .build(store)
        .expect("cylinder")
}

fn combine(store: &mut BRepStore, a: SolidId, b: SolidId, op: BooleanOp) -> SolidId {
    let out = boolean_solids_exact(store, a, b, op, Tolerance::STANDARD).expect("boolean");
    assert_eq!(out.len(), 1);
    out[0]
}

fn watertight(store: &BRepStore, solid: SolidId) -> f64 {
    let params = occt_rs::core::TessellationParams {
        linear_deflection: 0.005,
        angular_deflection: 0.05,
        min_subdivisions: 8,
        max_subdivisions: 512,
    };
    let mesh = tessellate_solid(store, solid, params).expect("mesh");
    let quality = occt_rs::mesh::analyze_mesh_quality(&mesh, Tolerance::STANDARD);
    assert!(quality.is_watertight, "{quality:?}");
    mesh.signed_volume()
}

/// A point of the circle of radius `r` about the boss axis, away from seams.
fn around(r: f64, z: f64) -> occt_rs::math::Point3 {
    let (s, c) = 1.9_f64.sin_cos();
    p(10.0 + r * c, 10.0 + r * s, z)
}

/// Removed volume of a fillet (area of the corner times the centroid path).
fn ring(r: f64, radius: f64, outward: bool) -> f64 {
    let inset = r * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
    let path = if outward {
        radius + inset
    } else {
        radius - inset
    };
    (1.0 - PI / 4.0) * r * r * 2.0 * PI * path
}

#[test]
fn boss_and_hole_from_a_boolean() {
    let mut store = BRepStore::new();
    let plate = cuboid(&mut store, 20.0, 20.0, 4.0);
    let boss = cylinder(&mut store, 10.0, 10.0, 4.0, 4.0, 5.0);
    let fused = combine(&mut store, plate, boss, BooleanOp::Fuse);
    let base = 1600.0 + PI * 16.0 * 5.0;
    // The concave ring where the boss meets the plate gains material.
    let selected = edges(&store, fused, &[around(4.0, 4.0)]);
    let filleted = fillet_edges(&mut store, fused, &selected, 1.5).expect("fillet");
    close(
        measure(&store, filleted).0,
        base + ring(1.5, 4.0, true),
        1e-9,
    );
    let chamfered = chamfer_edges(&mut store, fused, &selected, 1.5).expect("chamfer");
    let gained = 1.5 * 1.5 / 2.0 * 2.0 * PI * (4.0 + 0.5);
    close(measure(&store, chamfered).0, base + gained, 1e-9);

    let drill = cylinder(&mut store, 10.0, 10.0, -1.0, 3.0, 12.0);
    let drilled = combine(&mut store, fused, drill, BooleanOp::Cut);
    let selected = edges(&store, drilled, &[around(3.0, 0.0), around(3.0, 9.0)]);
    let rims = fillet_edges(&mut store, drilled, &selected, 0.5).expect("fillet");
    let expected = base - PI * 9.0 * 9.0 - 2.0 * ring(0.5, 3.0, true);
    close(measure(&store, rims).0, expected, 1e-9);
    close(watertight(&store, rims), expected, 2e-3);

    // The blended solid goes into another Boolean.
    let half = cuboid(&mut store, 10.0, 30.0, 30.0);
    let half = transform_solid(
        &mut store,
        half,
        &Trsf::translation(occt_rs::math::Vec3::new(0.0, -5.0, -5.0)),
    )
    .expect("moved");
    let cut = combine(&mut store, rims, half, BooleanOp::Cut);
    close(measure(&store, cut).0, 0.5 * expected, 1e-8);

    for format in [Format::Step, Format::Iges, Format::Brep] {
        let mut store = BRepStore::new();
        let plate = cuboid(&mut store, 20.0, 20.0, 4.0);
        let boss = cylinder(&mut store, 10.0, 10.0, 4.0, 4.0, 5.0);
        let fused = combine(&mut store, plate, boss, BooleanOp::Fuse);
        let selected = edges(&store, fused, &[around(4.0, 4.0), around(4.0, 9.0)]);
        let filleted = fillet_edges(&mut store, fused, &selected, 1.5).expect("fillet");
        assert!(!write(store, filleted, format).is_empty());
    }
}

#[test]
fn tangent_chain_around_a_rounded_plate() {
    let mut store = BRepStore::new();
    let plate = MakeFilletPrism::new(
        &[[0.0, 0.0], [12.0, 0.0], [12.0, 8.0], [0.0, 8.0]],
        5.0,
        2.0,
    )
    .build(&mut store)
    .expect("plate");
    let (volume, _, _) = measure(&store, plate);
    let bbox = store.solid_bbox(plate).expect("bbox");
    let top = p(0.5 * (bbox.min.x + bbox.max.x), bbox.min.y, bbox.max.z);
    // One straight edge selects the whole tangent loop.
    let selected = edges(&store, plate, &[top]);
    let r = 1.0;
    let result = fillet_edges(&mut store, plate, &selected, r).expect("fillet");
    let (found, _, faces) = measure(&store, result);
    assert_eq!(faces, 18);
    let straight = 2.0 * (8.0 + 4.0);
    let inset = r * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
    let removed = (1.0 - PI / 4.0) * r * r * (straight + 2.0 * PI * (2.0 - inset));
    close(found, volume - removed, 1e-9);
    close(watertight(&store, result), found, 2e-3);
    let chamfered = chamfer_edges(&mut store, plate, &selected, r).expect("chamfer");
    let removed = r * r / 2.0 * (straight + 2.0 * PI * (2.0 - r / 3.0));
    close(measure(&store, chamfered).0, volume - removed, 1e-9);
    assert!(!write(store, result, Format::Step).is_empty());
}

#[test]
fn a_tube_thinner_than_its_fillet_ring_and_cone_rims() {
    let mut store = BRepStore::new();
    let pin = cylinder(&mut store, 0.0, 0.0, 0.0, 3.0, 8.0);
    let selected = edges(&store, pin, &[p(-3.0, 0.0, 8.0)]);
    let result = fillet_edges(&mut store, pin, &selected, 2.0).expect("fillet");
    close(
        measure(&store, result).0,
        PI * 72.0 - ring(2.0, 3.0, false),
        1e-9,
    );

    let cone = MakeCone::new(Ax3::STANDARD, 6.0, 3.0, 5.0)
        .build(&mut store)
        .expect("cone");
    let selected = edges(&store, cone, &[p(-3.0, 0.0, 5.0), p(-6.0, 0.0, 0.0)]);
    let filleted = fillet_edges(&mut store, cone, &selected, 1.0).expect("fillet");
    let (volume, _, faces) = measure(&store, filleted);
    assert_eq!(faces, 5);
    close(watertight(&store, filleted), volume, 2e-3);
    let chamfered = chamfer_edges(&mut store, cone, &selected, 1.0).expect("chamfer");
    assert_eq!(measure(&store, chamfered).2, 5);
    assert!(!write(store, filleted, Format::Step).is_empty());
}

#[test]
fn blends_on_a_blended_solid_and_a_mirrored_one() {
    let mut store = BRepStore::new();
    let block = cuboid(&mut store, 10.0, 8.0, 6.0);
    let vertical = edges(
        &store,
        block,
        &[
            p(0.0, 0.0, 3.0),
            p(10.0, 0.0, 3.0),
            p(10.0, 8.0, 3.0),
            p(0.0, 8.0, 3.0),
        ],
    );
    let rounded = fillet_edges(&mut store, block, &vertical, 2.0).expect("vertical");
    let top = edges(&store, rounded, &[p(5.0, 0.0, 6.0)]);
    let both = fillet_edges(&mut store, rounded, &top, 1.0).expect("top loop");
    let (volume, _, faces) = measure(&store, both);
    assert_eq!(faces, 18);
    let inset = (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
    let corner = 1.0 - PI / 4.0;
    let expected = 480.0 - 4.0 * 4.0 * corner * 6.0 - corner * (20.0 + 2.0 * PI * (2.0 - inset));
    close(volume, expected, 1e-9);

    let mirrored = transform_solid(
        &mut store,
        rounded,
        &Trsf::mirror_plane(p(0.0, 0.0, 0.0), occt_rs::math::Dir3::X),
    )
    .expect("mirror");
    let top = edges(&store, mirrored, &[p(-5.0, 0.0, 6.0)]);
    match fillet_edges(&mut store, mirrored, &top, 1.0) {
        Ok(result) => close(measure(&store, result).0, expected, 1e-9),
        // Mirrored surfaces carry no analytic description.
        Err(occt_rs::core::KernelError::UnsupportedOperation { .. }) => {}
        Err(other) => panic!("{other}"),
    }
}

#[test]
fn a_blend_running_into_a_curved_face_is_refused() {
    let mut store = BRepStore::new();
    let shaft = cylinder(&mut store, 0.0, 0.0, 0.0, 5.0, 10.0);
    let tool = cuboid(&mut store, 6.0, 12.0, 12.0);
    let tool = transform_solid(
        &mut store,
        tool,
        &Trsf::translation(occt_rs::math::Vec3::new(3.0, -6.0, -1.0)),
    )
    .expect("moved");
    let flat = combine(&mut store, shaft, tool, BooleanOp::Cut);
    let chord = edges(&store, flat, &[p(3.0, 0.0, 10.0)]);
    assert!(matches!(
        chamfer_edges(&mut store, flat, &chord, 0.5),
        Err(occt_rs::core::KernelError::UnsupportedOperation { .. })
    ));
}
