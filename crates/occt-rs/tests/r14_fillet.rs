//! Fillets and chamfers against closed forms.

#![allow(clippy::expect_used)]

mod r14_support;

use std::f64::consts::{FRAC_PI_2, PI};

use occt_rs::features::{chamfer_edges, fillet_edges};
use occt_rs::math::{Ax3, Point3};
use occt_rs::prim::MakeCylinder;
use occt_rs::topo::BRepStore;
use r14_support::{box_edges, close, cuboid, edges, measure, p, prism};

/// Area of the corner a fillet of radius `r` removes from a right angle.
fn corner(r: f64) -> f64 {
    (1.0 - PI / 4.0) * r * r
}

#[test]
fn one_box_edge() {
    let mut store = BRepStore::new();
    let solid = cuboid(&mut store, 10.0, 8.0, 6.0);
    let selected = edges(&store, solid, &[p(5.0, 0.0, 6.0)]);
    let result = fillet_edges(&mut store, solid, &selected, 2.0).expect("fillet");
    let (volume, area, faces) = measure(&store, result);
    assert_eq!(faces, 7);
    close(volume, 480.0 - corner(2.0) * 10.0, 1e-9);
    close(
        area,
        376.0 - 2.0 * 2.0 * 10.0 + FRAC_PI_2 * 2.0 * 10.0 - 2.0 * corner(2.0),
        1e-9,
    );
    let chamfered = chamfer_edges(&mut store, solid, &selected, 2.0).expect("chamfer");
    let (volume, _, faces) = measure(&store, chamfered);
    assert_eq!(faces, 7);
    close(volume, 480.0 - 2.0 * 10.0, 1e-9);
}

#[test]
fn all_twelve_box_edges() {
    let (a, r) = (10.0, 2.0);
    let mut store = BRepStore::new();
    let solid = cuboid(&mut store, a, a, a);
    let selected = edges(&store, solid, &box_edges(a, a, a));
    let result = fillet_edges(&mut store, solid, &selected, r).expect("fillet");
    let (volume, area, faces) = measure(&store, result);
    assert_eq!(faces, 26);
    let c = a - 2.0 * r;
    close(
        volume,
        c * c * c + 6.0 * r * c * c + 3.0 * PI * r * r * c + 4.0 / 3.0 * PI * r * r * r,
        1e-9,
    );
    close(
        area,
        6.0 * c * c + 6.0 * PI * r * c + 4.0 * PI * r * r,
        1e-9,
    );
    let chamfered = chamfer_edges(&mut store, solid, &selected, r).expect("chamfer");
    let (_, _, faces) = measure(&store, chamfered);
    assert_eq!(faces, 26);
}

#[test]
fn box_edges_meeting_in_mitres() {
    let mut store = BRepStore::new();
    let solid = cuboid(&mut store, 10.0, 8.0, 6.0);
    let top = [
        p(5.0, 0.0, 6.0),
        p(5.0, 8.0, 6.0),
        p(0.0, 4.0, 6.0),
        p(10.0, 4.0, 6.0),
    ];
    let selected = edges(&store, solid, &top);
    let r = 1.5;
    let result = fillet_edges(&mut store, solid, &selected, r).expect("fillet");
    let (volume, _, faces) = measure(&store, result);
    assert_eq!(faces, 10);
    // Each corner square is counted twice; together it holds the region above
    // the larger of two quarter circles.
    let twice = r * r * r * (5.0 / 3.0 - FRAC_PI_2);
    close(volume, 480.0 - corner(r) * 36.0 + 4.0 * twice, 1e-9);
    let chamfered = chamfer_edges(&mut store, solid, &selected, r).expect("chamfer");
    let (volume, _, faces) = measure(&store, chamfered);
    assert_eq!(faces, 10);
    close(
        volume,
        480.0 - r * r / 2.0 * 36.0 + 4.0 * r * r * r / 3.0,
        1e-9,
    );
}

#[test]
fn concave_edge_of_an_l_prism() {
    let mut store = BRepStore::new();
    let solid = prism(
        &mut store,
        &[
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 4.0),
            (4.0, 4.0),
            (4.0, 10.0),
            (0.0, 10.0),
        ],
        5.0,
    );
    let selected = edges(&store, solid, &[p(4.0, 4.0, 2.5)]);
    let result = fillet_edges(&mut store, solid, &selected, 2.0).expect("fillet");
    let (volume, _, faces) = measure(&store, result);
    assert_eq!(faces, 9);
    close(volume, 320.0 + corner(2.0) * 5.0, 1e-9);
    let chamfered = chamfer_edges(&mut store, solid, &selected, 2.0).expect("chamfer");
    close(measure(&store, chamfered).0, 320.0 + 10.0, 1e-9);
}

#[test]
fn cylinder_rims_become_tori() {
    let (radius, height) = (5.0, 8.0);
    for r in [1.0, 3.0] {
        let mut store = BRepStore::new();
        let solid = MakeCylinder::new(Ax3::STANDARD, radius, height)
            .build(&mut store)
            .expect("cylinder");
        let selected = edges(
            &store,
            solid,
            &[Point3::new(-radius, 0.0, height), p(-radius, 0.0, 0.0)],
        );
        let result = fillet_edges(&mut store, solid, &selected, r).expect("fillet");
        let (volume, _, faces) = measure(&store, result);
        assert_eq!(faces, 5);
        // Pappus: the removed corner times the path of its centroid.
        let inset = r * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
        let removed = corner(r) * 2.0 * PI * (radius - inset);
        close(volume, PI * radius * radius * height - 2.0 * removed, 1e-9);
        let chamfered = chamfer_edges(&mut store, solid, &selected, r).expect("chamfer");
        let (volume, _, faces) = measure(&store, chamfered);
        assert_eq!(faces, 5);
        let removed = r * r / 2.0 * 2.0 * PI * (radius - r / 3.0);
        close(volume, PI * radius * radius * height - 2.0 * removed, 1e-9);
    }
}

#[test]
fn sizes_that_do_not_fit_are_errors() {
    use occt_rs::core::KernelError;
    let mut store = BRepStore::new();
    let solid = cuboid(&mut store, 10.0, 8.0, 2.0);
    let selected = edges(&store, solid, &[p(5.0, 0.0, 2.0)]);
    for r in [2.5, 20.0] {
        let error = fillet_edges(&mut store, solid, &selected, r).expect_err("too large");
        assert!(
            matches!(
                error,
                KernelError::InvalidParameter {
                    context: "blend size",
                    ..
                }
            ),
            "{error}"
        );
    }
    let both = edges(&store, solid, &[p(5.0, 0.0, 2.0), p(5.0, 8.0, 2.0)]);
    assert!(fillet_edges(&mut store, solid, &both, 1.9).is_ok());
    let tall = cuboid(&mut store, 10.0, 3.0, 8.0);
    let both = edges(&store, tall, &[p(5.0, 0.0, 8.0), p(5.0, 3.0, 8.0)]);
    assert!(fillet_edges(&mut store, tall, &both, 2.0).is_err());
    let other = cuboid(&mut store, 1.0, 1.0, 1.0);
    let foreign = edges(&store, other, &[p(0.5, 0.0, 0.0)]);
    assert!(matches!(
        fillet_edges(&mut store, solid, &foreign, 0.1),
        Err(KernelError::EntityNotFound { kind: "edge", .. })
    ));
    assert!(fillet_edges(&mut store, solid, &selected, -1.0).is_err());
    assert!(fillet_edges(&mut store, solid, &[], 1.0).is_err());
}
