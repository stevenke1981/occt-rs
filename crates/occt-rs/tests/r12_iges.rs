//! Lone type 510 faces and curve-only files, written by Open CASCADE.

use std::f64::consts::PI;

use occt_rs::core::KernelResult;
use occt_rs::exchange::{self, Body};
use occt_rs::io::read_iges_shapes;
use occt_rs::topo::{BRepStore, WireId};

#[test]
fn lone_faces_become_shells() -> KernelResult<()> {
    let text = include_str!("r12_data/occt_lone_face.igs");
    let mut set = exchange::load_bytes(text.as_bytes(), None)?;
    assert_eq!(set.parts.len(), 1);
    assert!(matches!(set.parts[0].body, Body::Shell(_)));
    let area = exchange::report(&mut set)?.area;
    // The side of a cylinder of radius 3 and height 4.
    assert!((area - 24.0 * PI).abs() < 1e-7, "{area}");

    let text = include_str!("r12_data/occt_two_faces.igs");
    let mut set = exchange::load_bytes(text.as_bytes(), None)?;
    assert_eq!(set.parts.len(), 2);
    let area = exchange::report(&mut set)?.area;
    assert!((area - (6.0 + 24.0 * PI)).abs() < 1e-7, "{area}");
    Ok(())
}

/// Length by fine chords, and whether the wire is closed.
fn measure(store: &BRepStore, wire: WireId) -> KernelResult<(f64, bool)> {
    let wire = store.wire(wire)?;
    let mut total = 0.0;
    for oriented in &wire.edges {
        let edge = store.edge(oriented.id)?;
        let Some(curve) = edge.curve.as_ref() else {
            panic!("an edge without a curve");
        };
        let at = |i: u32| {
            let t = f64::from(i) / 4000.0;
            curve.point(edge.range.start + (edge.range.end - edge.range.start) * t)
        };
        total += (0..4000).map(|i| at(i).distance(at(i + 1))).sum::<f64>();
    }
    Ok((total, wire.is_closed))
}

#[test]
fn a_curve_only_file_gives_wires() -> KernelResult<()> {
    let text = include_str!("r12_data/occt_curves.igs");
    let mut store = BRepStore::new();
    let shapes = read_iges_shapes(text, &mut store)?;
    assert!(shapes.solids.is_empty() && shapes.shells.is_empty());
    let found: Vec<(f64, bool)> = shapes
        .wires
        .iter()
        .map(|&w| measure(&store, w))
        .collect::<KernelResult<_>>()?;
    let closed: Vec<bool> = found.iter().map(|f| f.1).collect();
    assert_eq!(closed, [true, true, false]);
    let total: f64 = found.iter().map(|f| f.0).sum();
    // Three sides of a 4 x 2 rectangle closed by an arc of radius 2.5, a
    // circle of radius 2 and a parabola. (Open CASCADE's LinearProperties
    // gives 28.1594, 0.005% short of the closed form.)
    let arc = 5.0 * 0.8_f64.asin();
    let parabola = (2.0 * 5.0_f64.sqrt() + 2.0_f64.asinh()) / 2.0;
    let expected = 8.0 + arc + 4.0 * PI + parabola;
    assert!((total - expected).abs() < 1e-5, "{total} != {expected}");
    assert!((found[1].0 - 4.0 * PI).abs() < 1e-5);

    let set = exchange::load_bytes(text.as_bytes(), None)?;
    assert!(set.parts.is_empty());
    assert_eq!(set.wires.len(), 3);
    Ok(())
}
