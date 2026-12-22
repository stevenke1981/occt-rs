//! Interference audits and the deep check of the exchange report.

#![allow(clippy::expect_used)]

use std::path::PathBuf;

use occt_rs::analysis::{InterferenceStatus, ProblemKind, interference_audit};
use occt_rs::exchange::{MAX_INPUT_BYTES, deep_report, load_path, report};
use occt_rs::math::Point3;
use occt_rs::prim::{MakeBox, MakeSphere};
use occt_rs::topo::BRepStore;

#[test]
fn audit_tells_contact_overlap_and_clearance_apart() {
    let mut store = BRepStore::new();
    let cube = |store: &mut BRepStore, x: f64| {
        MakeBox::new(Point3::new(x, 0.0, 0.0), 2.0, 2.0, 2.0)
            .build(store)
            .expect("box")
    };
    let solids = vec![
        cube(&mut store, 0.0),
        // Face to face with the first.
        cube(&mut store, 2.0),
        // Half inside the second.
        cube(&mut store, 3.0),
        // A quarter unit from the third.
        cube(&mut store, 5.25),
        cube(&mut store, 40.0),
        MakeSphere::new(Point3::new(41.0, 1.0, 1.0), 0.5)
            .build(&mut store)
            .expect("ball"),
    ];
    let audit = interference_audit(&mut store, &solids, 0.5).expect("audit");
    assert_eq!((audit.objects, audit.pairs), (6, 15));
    assert!(audit.candidates < 8, "{}", audit.candidates);
    let found: Vec<_> = audit
        .issues
        .iter()
        .map(|i| (i.pair, i.status.clone(), i.distance, i.volume))
        .collect();
    let expect = [
        ([0, 1], InterferenceStatus::Contact, 0.0, 0.0),
        ([1, 2], InterferenceStatus::Overlap, 0.0, 4.0),
        ([2, 3], InterferenceStatus::Clearance, 0.25, 0.0),
        (
            [4, 5],
            InterferenceStatus::Overlap,
            0.0,
            std::f64::consts::FRAC_PI_6,
        ),
    ];
    assert_eq!(found.len(), expect.len(), "{found:#?}");
    for (got, want) in found.iter().zip(expect) {
        assert_eq!((got.0, &got.1), (want.0, &want.1), "{found:#?}");
        assert!((got.2 - want.2).abs() < 1e-9, "{found:#?}");
        assert!((got.3 - want.3).abs() < 1e-7, "{found:#?}");
    }
}

#[test]
fn deep_report_finds_the_bow_tie() {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/r13_data/c_bowtie_prism.brep");
    let mut set = load_path(&path, MAX_INPUT_BYTES).expect("load");
    let shallow = report(&mut set).expect("report");
    assert!(shallow.bodies.iter().all(|b| b.problems.is_empty()));
    let deep = deep_report(&mut set).expect("report");
    assert!(!deep.valid);
    assert!(
        deep.bodies
            .iter()
            .flat_map(|b| &b.problems)
            .any(|p| p.kind == ProblemKind::SelfIntersectingWire)
    );
}
