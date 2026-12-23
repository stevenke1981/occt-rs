//! Curve-only STEP files as wires, and wires written as STEP and IGES.

mod r12_common;

use std::f64::consts::PI;

use occt_rs::core::KernelResult;
use occt_rs::exchange::{self, Format, ShapeSet};
use occt_rs::io::StepProtocol;
use r12_common::Data;

/// Written by Open CASCADE (`scripts/oracle_wires.py`): a closed outline of
/// four lines, a tilted circle, a Bezier curve and an elliptic arc.
const OCCT_WIRES: &str = include_str!("r15_data/occt_wires.step");

/// Edges, total length and closedness of every wire of a set.
fn measure(set: &ShapeSet) -> KernelResult<Vec<(usize, f64, bool)>> {
    let mut out = Vec::new();
    for &id in &set.wires {
        let wire = set.store.wire(id)?;
        let mut length = 0.0;
        for oriented in &wire.edges {
            let edge = set.store.edge(oriented.id)?;
            let Some(curve) = edge.curve.as_ref() else {
                panic!("an edge without a curve");
            };
            let at = |i: u32| curve.point(edge.range.lerp(f64::from(i) / 4200.0));
            length += (0..4200).map(|i| at(i).distance(at(i + 1))).sum::<f64>();
        }
        out.push((wire.edges.len(), length, wire.is_closed));
    }
    Ok(out)
}

fn total(wires: &[(usize, f64, bool)]) -> f64 {
    wires.iter().map(|w| w.1).sum()
}

/// Converts to `format` and reads the result again.
fn convert(set: &mut ShapeSet, format: Format) -> KernelResult<ShapeSet> {
    let parts = 0..set.parts.len();
    let text = exchange::write_shapes(set, parts, format, StepProtocol::Ap214)?;
    exchange::load_bytes(text.as_bytes(), None)
}

#[test]
fn occt_curve_files_convert_to_step_and_iges() -> KernelResult<()> {
    let mut set = exchange::load_bytes(OCCT_WIRES.as_bytes(), None)?;
    assert!(set.parts.is_empty() && set.warnings.is_empty());
    let found = measure(&set)?;
    assert_eq!(found.len(), 7);
    // Outline 4 + 2 + sqrt(17) + sqrt(5) and a circle of radius 2.
    let outline = 4.0 + 2.0 + 17f64.sqrt() + 5f64.sqrt();
    let lines: f64 = found[..4].iter().map(|w| w.1).sum();
    assert!((lines - outline).abs() < 1e-9, "{found:?}");
    assert!((found[4].1 - 4.0 * PI).abs() < 1e-5 && found[4].2);
    for format in [Format::Step, Format::Iges] {
        let again = convert(&mut set, format)?;
        assert_eq!(again.wires.len(), 7);
        assert!((total(&measure(&again)?) - total(&found)).abs() < 1e-7);
    }
    assert!(
        exchange::write_shapes(&mut set, 0..0, Format::Brep, StepProtocol::Ap214).is_err(),
        "wires are not written as BREP"
    );
    Ok(())
}

/// A wireframe representation listing `items` in a millimetre context.
fn representation(data: &mut Data, items: &[u64]) {
    let context = data.context();
    let list: Vec<String> = items.iter().map(|i| format!("#{i}")).collect();
    data.add(&format!(
        "GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION('',({}),#{context})",
        list.join(",")
    ));
}

#[test]
fn composite_curves_and_edge_based_wireframes_keep_connectivity() -> KernelResult<()> {
    let mut data = Data::default();
    // A composite of a line and a half circle given backwards.
    let a = data.point([-2.0, 0.0, 0.0]);
    let b = data.point([2.0, 0.0, 0.0]);
    let d = data.direction([1.0, 0.0, 0.0]);
    let v = data.add(&format!("VECTOR('',#{d},1.)"));
    let line = data.add(&format!("LINE('',#{a},#{v})"));
    let line = data.add(&format!(
        "TRIMMED_CURVE('',#{line},(#{a}),(#{b}),.T.,.CARTESIAN.)"
    ));
    let frame = data.axis2([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let circle = data.add(&format!("CIRCLE('',#{frame},2.)"));
    // Degrees: the upper half, from 0 to 180, run from 180 to 0.
    let arc = data.add(&format!(
        "TRIMMED_CURVE('',#{circle},(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(180.)),.T.,.PARAMETER.)"
    ));
    let first = data.add(&format!(
        "COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#{line})"
    ));
    let second = data.add(&format!(
        "COMPOSITE_CURVE_SEGMENT(.DISCONTINUOUS.,.T.,#{arc})"
    ));
    let composite = data.add(&format!("COMPOSITE_CURVE('',(#{first},#{second}),.F.)"));
    let square = data.polyline(&[[5.0, 0.0, 0.0], [6.0, 0.0, 0.0], [6.0, 1.0, 0.0]]);
    let loose = data.point([9.0, 9.0, 9.0]);
    let set = data.add(&format!(
        "GEOMETRIC_CURVE_SET('',(#{composite},#{square},#{loose}))"
    ));
    // Three edges listed out of order, one of them used backwards.
    let corners = [[0.0, 5.0, 0.0], [3.0, 5.0, 0.0], [3.0, 9.0, 0.0]];
    let vertices: Vec<u64> = corners
        .iter()
        .map(|&p| {
            let p = data.point(p);
            data.add(&format!("VERTEX_POINT('',#{p})"))
        })
        .collect();
    let mut edges = Vec::new();
    for (from, to) in [(0, 1), (2, 0), (1, 2)] {
        let points: Vec<u64> = [corners[from], corners[to]]
            .iter()
            .map(|&p| data.point(p))
            .collect();
        let polyline = data.add(&format!("POLYLINE('',(#{},#{}))", points[0], points[1]));
        edges.push(data.add(&format!(
            "EDGE_CURVE('',#{},#{},#{polyline},.T.)",
            vertices[from], vertices[to]
        )));
    }
    let edge_set = data.add(&format!(
        "CONNECTED_EDGE_SET('',(#{},#{},#{}))",
        edges[0], edges[1], edges[2]
    ));
    let wireframe = data.add(&format!("EDGE_BASED_WIREFRAME_MODEL('',(#{edge_set}))"));
    representation(&mut data, &[set, wireframe]);

    let mut set = exchange::load_bytes(data.file().as_bytes(), None)?;
    assert!(set.warnings.is_empty(), "{:?}", set.warnings);
    let found = measure(&set)?;
    let expected = [
        (2, 4.0 + 2.0 * PI, true),
        (1, 2.0 + 2f64.sqrt(), true),
        (3, 12.0, true),
    ];
    assert_eq!(found.len(), expected.len(), "{found:?}");
    for (a, b) in found.iter().zip(expected) {
        assert!(
            a.0 == b.0 && (a.1 - b.1).abs() < 1e-5 && a.2 == b.2,
            "{found:?}"
        );
    }
    // Both formats keep the grouping into wires.
    for format in [Format::Step, Format::Iges] {
        let again = measure(&convert(&mut set, format)?)?;
        let grouping: Vec<(usize, bool)> = again.iter().map(|w| (w.0, w.2)).collect();
        assert_eq!(grouping, [(2, true), (1, true), (3, true)]);
        assert!((total(&again) - total(&found)).abs() < 1e-7);
    }
    Ok(())
}

#[test]
fn an_unbounded_line_is_an_error_not_an_empty_result() {
    let mut data = Data::default();
    let a = data.point([0.0; 3]);
    let d = data.direction([1.0, 0.0, 0.0]);
    let v = data.add(&format!("VECTOR('',#{d},1.)"));
    let line = data.add(&format!("LINE('',#{a},#{v})"));
    let set = data.add(&format!("GEOMETRIC_CURVE_SET('',(#{line}))"));
    representation(&mut data, &[set]);
    let found = exchange::load_bytes(data.file().as_bytes(), None);
    let error = match found {
        Ok(_) => panic!("an unbounded line was accepted"),
        Err(error) => error.to_string(),
    };
    assert!(error.contains("unbounded"), "{error}");
}
