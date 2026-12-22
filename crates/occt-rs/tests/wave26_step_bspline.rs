//! Wave 26 tests: STEP B-spline family compatibility (`BEZIER_*`, `QUASI_UNIFORM_*`,
//! `UNIFORM_*`, rational complex entities), quote-aware complex parsing, and strict validation.
use occt_rs::{
    core::Curve3d,
    core::Surface,
    io::{read_step_nurbs_curves, read_step_nurbs_surfaces},
    math::Point3,
};

fn wrap_step(schema: &str, data: &str) -> String {
    format!(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('wave26'),'2;1');\nFILE_NAME('w26.step','2026-01-01T00:00:00',(''),(''),'','','');\nFILE_SCHEMA(('{schema}'));\nENDSEC;\nDATA;\n{data}\nENDSEC;\nEND-ISO-10303-21;\n"
    )
}

fn assert_point_close(actual: Point3, expected: Point3, eps: f64, label: &str) {
    assert!(
        actual.distance(expected) <= eps,
        "{label}: got {actual:?}, expected {expected:?} (dist={})",
        actual.distance(expected)
    );
}

#[test]
fn bezier_quasi_uniform_and_uniform_curves_parse_accurately() {
    let bezier = wrap_step(
        "CONFIG_CONTROL_DESIGN",
        "#1 = CARTESIAN_POINT('',(0.,0.,0.));
#2 = CARTESIAN_POINT('',(1.,2.,0.));
#3 = CARTESIAN_POINT('',(3.,2.,0.));
#4 = CARTESIAN_POINT('',(4.,0.,0.));
#5 = BEZIER_CURVE('',3,(#1,#2,#3,#4),.UNSPECIFIED.,.F.,.F.);",
    );
    let curves = read_step_nurbs_curves(&bezier).unwrap_or_else(|e| panic!("bezier parse: {e}"));
    assert_eq!(curves.len(), 1);
    let c = &curves[0];
    assert_point_close(
        c.point(c.domain().start),
        Point3::new(0.0, 0.0, 0.0),
        1e-12,
        "bez start",
    );
    assert_point_close(
        c.point(c.domain().lerp(0.5)),
        Point3::new(2.0, 1.5, 0.0),
        1e-12,
        "bez mid",
    );
    assert_point_close(
        c.point(c.domain().end),
        Point3::new(4.0, 0.0, 0.0),
        1e-12,
        "bez end",
    );

    // Two-segment cubic Bezier (7 control points = 2 * 3 + 1).
    let bezier2 = wrap_step(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF { 1 0 10303 442 1 1 4 }",
        "#1 = CARTESIAN_POINT('',(0.,0.,0.));
#2 = CARTESIAN_POINT('',(1.,1.,0.));
#3 = CARTESIAN_POINT('',(2.,1.,0.));
#4 = CARTESIAN_POINT('',(3.,0.,0.));
#5 = CARTESIAN_POINT('',(4.,-1.,0.));
#6 = CARTESIAN_POINT('',(5.,-1.,0.));
#7 = CARTESIAN_POINT('',(6.,0.,0.));
#8 = BEZIER_CURVE('',3,(#1,#2,#3,#4,#5,#6,#7),.UNSPECIFIED.,.F.,.F.);",
    );
    let c2 = &read_step_nurbs_curves(&bezier2).unwrap_or_else(|e| panic!("bezier2 parse: {e}"))[0];
    assert_point_close(
        c2.point(c2.domain().lerp(0.5)),
        Point3::new(3.0, 0.0, 0.0),
        1e-12,
        "bez2 join",
    );

    // Quasi-uniform cubic curve with 5 control points (clamped knots [0,0,0,0,1,2,2,2,2]).
    let quasi = wrap_step(
        "AUTOMOTIVE_DESIGN",
        "#1 = CARTESIAN_POINT('',(0.,0.,0.));
#2 = CARTESIAN_POINT('',(1.,2.,0.));
#3 = CARTESIAN_POINT('',(2.,2.,0.));
#4 = CARTESIAN_POINT('',(3.,2.,0.));
#5 = CARTESIAN_POINT('',(4.,0.,0.));
#6 = QUASI_UNIFORM_CURVE('',3,(#1,#2,#3,#4,#5),.UNSPECIFIED.,.F.,.F.);",
    );
    let cq = &read_step_nurbs_curves(&quasi).unwrap_or_else(|e| panic!("quasi parse: {e}"))[0];
    assert_point_close(
        cq.point(cq.domain().start),
        Point3::new(0.0, 0.0, 0.0),
        1e-12,
        "qu start",
    );
    assert_point_close(
        cq.point(cq.domain().end),
        Point3::new(4.0, 0.0, 0.0),
        1e-12,
        "qu end",
    );
    assert!((cq.point(cq.domain().lerp(0.5)).x - 2.0).abs() < 1e-12);

    // Uniform unclamped cubic B-spline with 4 control points: domain [3, 4], midpoint = (P0+4P1+P2)/6? (1+4+4+1)/?
    // At t = 3.5 (midpoint of [3,4]), cubic basis is (1, 23, 23, 1) / 48.
    let uniform = wrap_step(
        "AUTOMOTIVE_DESIGN",
        "#1 = CARTESIAN_POINT('',(0.,0.,0.));
#2 = CARTESIAN_POINT('',(1.,2.,0.));
#3 = CARTESIAN_POINT('',(3.,2.,0.));
#4 = CARTESIAN_POINT('',(4.,0.,0.));
#5 = UNIFORM_CURVE('',3,(#1,#2,#3,#4),.UNSPECIFIED.,.F.,.F.);",
    );
    let cu = &read_step_nurbs_curves(&uniform).unwrap_or_else(|e| panic!("uniform parse: {e}"))[0];
    assert!((cu.domain().start - 3.0).abs() < 1e-12);
    assert!((cu.domain().end - 4.0).abs() < 1e-12);
    let mid_y = (0.0 + 23.0 * 2.0 + 23.0 * 2.0 + 0.0) / 48.0;
    assert_point_close(
        cu.point(3.5),
        Point3::new(2.0, mid_y, 0.0),
        1e-12,
        "uniform mid",
    );
}

#[test]
fn rational_complex_bezier_with_parentheses_in_name_parses() {
    let step = wrap_step(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF { 1 0 10303 442 1 1 4 }",
        "#1 = CARTESIAN_POINT('',(1.,0.,0.));
#2 = CARTESIAN_POINT('',(1.,1.,0.));
#3 = CARTESIAN_POINT('',(0.,1.,0.));
#4 = ( BEZIER_CURVE() B_SPLINE_CURVE(2,(#1,#2,#3),.UNSPECIFIED.,.F.,.F.) BOUNDED_CURVE() CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE((1.,0.7071067811865476,1.)) REPRESENTATION_ITEM('arc(90)''q') );",
    );
    let curves = read_step_nurbs_curves(&step).unwrap_or_else(|e| panic!("rat bezier parse: {e}"));
    assert_eq!(curves.len(), 1);
    let mid = curves[0].point(curves[0].domain().lerp(0.5));
    let r = (mid.x * mid.x + mid.y * mid.y).sqrt();
    assert!(
        (r - 1.0).abs() < 1e-12,
        "expected unit circle radius, got {r}"
    );
}

#[test]
fn bezier_quasi_uniform_and_uniform_surfaces_parse() {
    let step = wrap_step(
        "AUTOMOTIVE_DESIGN",
        "#1 = CARTESIAN_POINT('',(0.,0.,0.));
#2 = CARTESIAN_POINT('',(0.,1.,0.));
#3 = CARTESIAN_POINT('',(1.,0.,0.));
#4 = CARTESIAN_POINT('',(1.,1.,2.));
#5 = BEZIER_SURFACE('',1,1,((#1,#2),(#3,#4)),.UNSPECIFIED.,.F.,.F.,.F.);
#6 = ( BEZIER_SURFACE() B_SPLINE_SURFACE(1,1,((#1,#2),(#3,#4)),.UNSPECIFIED.,.F.,.F.,.F.) BOUNDED_SURFACE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(((1.,1.),(1.,3.))) REPRESENTATION_ITEM('dome(1)') SURFACE() );
#7 = QUASI_UNIFORM_SURFACE('',1,1,((#1,#2),(#3,#4)),.UNSPECIFIED.,.F.,.F.,.F.);
#8 = UNIFORM_SURFACE('',1,1,((#1,#2),(#3,#4)),.UNSPECIFIED.,.F.,.F.,.F.);",
    );
    let surfs = read_step_nurbs_surfaces(&step).unwrap_or_else(|e| panic!("surfs parse: {e}"));
    assert_eq!(surfs.len(), 4);
    assert_point_close(
        surfs[0].point(0.5, 0.5),
        Point3::new(0.5, 0.5, 0.5),
        1e-12,
        "bez surf mid",
    );
    // Rational bilinear patch with weights (1,1; 1,3): sum w=6, z = (3*2)/6 = 1.0.
    assert_point_close(
        surfs[1].point(0.5, 0.5),
        Point3::new(2.0 / 3.0, 2.0 / 3.0, 1.0),
        1e-12,
        "rat bez surf mid",
    );
    assert_point_close(
        surfs[2].point(0.5, 0.5),
        Point3::new(0.5, 0.5, 0.5),
        1e-12,
        "qu surf mid",
    );
    assert_point_close(
        surfs[3].point(1.5, 1.5),
        Point3::new(0.5, 0.5, 0.5),
        1e-12,
        "unif surf mid",
    );
}

#[test]
fn invalid_bspline_family_entities_are_rejected() {
    let bad_bezier = wrap_step(
        "AUTOMOTIVE_DESIGN",
        "#1 = CARTESIAN_POINT('',(0.,0.,0.));
#2 = CARTESIAN_POINT('',(1.,0.,0.));
#3 = CARTESIAN_POINT('',(2.,0.,0.));
#4 = CARTESIAN_POINT('',(3.,0.,0.));
#5 = CARTESIAN_POINT('',(4.,0.,0.));
#6 = BEZIER_CURVE('',3,(#1,#2,#3,#4,#5),.UNSPECIFIED.,.F.,.F.);",
    );
    assert!(read_step_nurbs_curves(&bad_bezier).is_err());

    let bad_weights = wrap_step(
        "AUTOMOTIVE_DESIGN",
        "#1 = CARTESIAN_POINT('',(0.,0.,0.));
#2 = CARTESIAN_POINT('',(1.,0.,0.));
#3 = CARTESIAN_POINT('',(2.,0.,0.));
#4 = ( BEZIER_CURVE() B_SPLINE_CURVE(2,(#1,#2,#3),.UNSPECIFIED.,.F.,.F.) BOUNDED_CURVE() CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE((1.,1.)) REPRESENTATION_ITEM('') );",
    );
    assert!(read_step_nurbs_curves(&bad_weights).is_err());

    let bad_point_type = wrap_step(
        "AUTOMOTIVE_DESIGN",
        "#1 = DIRECTION('',(0.,0.,0.));
#2 = CARTESIAN_POINT('',(1.,0.,0.));
#3 = BEZIER_CURVE('',1,(#1,#2),.UNSPECIFIED.,.F.,.F.);",
    );
    assert!(read_step_nurbs_curves(&bad_point_type).is_err());
}
