//! Entities and syntax beyond what Open CASCADE writes.

mod r03_support;

use std::f64::consts::PI;

use occt_rs::core::{KernelResult, TessellationParams};
use occt_rs::io::{read_step_shapes, read_step_solids, shell_properties, solid_properties};
use occt_rs::math::Tolerance;
use occt_rs::mesh::analyze_mesh_quality;
use occt_rs::tessellate_solid;
use occt_rs::topo::{BRepStore, validate_solid};
use r03_support::*;

/// Writes the edge curve between two points.
type Curve = fn(&mut Data, P, P) -> u64;
/// Writes the surface of one cube side.
type Surface = fn(&mut Data, Side) -> u64;

/// Volume, area and solid count of a file whose solids must be closed and mesh.
fn measure(text: &str) -> KernelResult<(f64, f64, usize)> {
    let mut store = BRepStore::new();
    let solids = read_step_solids(text, &mut store)?;
    let (mut volume, mut area) = (0.0, 0.0);
    for &solid in &solids {
        assert!(validate_solid(&store, solid)?.is_closed_manifold);
        let found = solid_properties(&store, solid)?;
        volume += found.volume;
        area += found.area;
        let mesh = tessellate_solid(&store, solid, TessellationParams::default())?;
        let quality = analyze_mesh_quality(&mesh, Tolerance::STANDARD);
        assert!(quality.is_watertight, "{quality:?}");
    }
    Ok((volume, area, solids.len()))
}

fn assert_cube(label: &str, cube: &Cube) {
    let found = measure(&cube.file());
    let (volume, area, _) = found.unwrap_or((f64::NAN, f64::NAN, 0));
    assert!(
        (volume - 1000.0).abs() < 1e-6 && (area - 600.0).abs() < 1e-6,
        "{label}: {volume} {area} {:?}",
        measure(&cube.file())
    );
}

fn polyline(data: &mut Data, a: P, b: P) -> u64 {
    let mid = along(a, sub(b, a), 0.25);
    let (a, m, b) = (data.point(a), data.point(mid), data.point(b));
    data.add(&format!("POLYLINE('',(#{a},#{m},#{b}))"))
}

fn trimmed_by_parameter(data: &mut Data, a: P, b: P) -> u64 {
    // The basis starts one edge length early, so the trim is [1, 2].
    let line = data.line(along(a, sub(b, a), -1.0), b);
    data.add(&format!(
        "TRIMMED_CURVE('',#{line},(PARAMETER_VALUE(0.5)),(PARAMETER_VALUE(1.)),.T.,.PARAMETER.)"
    ))
}

fn trimmed_by_point(data: &mut Data, a: P, b: P) -> u64 {
    let line = data.line(a, b);
    let (p, q) = (data.point(a), data.point(b));
    data.add(&format!(
        "TRIMMED_CURVE('',#{line},(#{p}),(#{q}),.T.,.CARTESIAN.)"
    ))
}

fn composite(data: &mut Data, a: P, b: P) -> u64 {
    let mid = along(a, sub(b, a), 0.5);
    let first = polyline(data, a, mid);
    let second = polyline(data, b, mid);
    let first = data.add(&format!(
        "COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#{first})"
    ));
    let second = data.add(&format!(
        "COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.F.,#{second})"
    ));
    data.add(&format!("COMPOSITE_CURVE('',(#{first},#{second}),.F.)"))
}

fn bezier_edge(data: &mut Data, a: P, b: P) -> u64 {
    let (a, b) = (data.point(a), data.point(b));
    data.add(&format!(
        "BEZIER_CURVE('',1,(#{a},#{b}),.UNSPECIFIED.,.F.,.F.)"
    ))
}

fn uniform_edge(data: &mut Data, a: P, b: P) -> u64 {
    let (a, b) = (data.point(a), data.point(b));
    data.add(&format!(
        "UNIFORM_CURVE('',1,(#{a},#{b}),.UNSPECIFIED.,.F.,.F.)"
    ))
}

fn rational_edge(data: &mut Data, a: P, b: P) -> u64 {
    let (a, b) = (data.point(a), data.point(b));
    data.add(&format!(
        "(BOUNDED_CURVE() B_SPLINE_CURVE(1,(#{a},#{b}),.UNSPECIFIED.,.F.,.F.) \
         B_SPLINE_CURVE_WITH_KNOTS((2,2),(0.,1.),.UNSPECIFIED.) CURVE() \
         GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE((1.,3.)) REPRESENTATION_ITEM(''))"
    ))
}

fn offset_edge(data: &mut Data, a: P, b: P) -> u64 {
    let d = scale(sub(b, a), 0.1);
    let reference = if d[2].abs() < 0.5 {
        [0., 0., 1.]
    } else {
        [1., 0., 0.]
    };
    let side = cross(d, reference);
    let basis = data.line(along(a, side, -2.0), along(b, side, -2.0));
    let direction = data.direction(reference);
    data.add(&format!("OFFSET_CURVE_3D('',#{basis},2.,.F.,#{direction})"))
}

fn poles(data: &mut Data, side: Side) -> String {
    let corner = |data: &mut Data, i: f64, j: f64| {
        let p = along(along(side.origin, side.e1, i), side.e2, j);
        data.point(p)
    };
    let (a, b) = (corner(data, 0., 0.), corner(data, 0., 1.));
    let (c, d) = (corner(data, 1., 0.), corner(data, 1., 1.));
    format!("((#{a},#{b}),(#{c},#{d}))")
}

fn bezier_face(data: &mut Data, side: Side) -> u64 {
    let poles = poles(data, side);
    data.add(&format!(
        "BEZIER_SURFACE('',1,1,{poles},.UNSPECIFIED.,.F.,.F.,.F.)"
    ))
}

fn quasi_uniform_face(data: &mut Data, side: Side) -> u64 {
    let poles = poles(data, side);
    data.add(&format!(
        "QUASI_UNIFORM_SURFACE('',1,1,{poles},.UNSPECIFIED.,.F.,.F.,.F.)"
    ))
}

fn uniform_face(data: &mut Data, side: Side) -> u64 {
    let poles = poles(data, side);
    data.add(&format!(
        "UNIFORM_SURFACE('',1,1,{poles},.UNSPECIFIED.,.F.,.F.,.F.)"
    ))
}

fn trimmed_face(data: &mut Data, side: Side) -> u64 {
    let basis = plane(data, side);
    data.add(&format!(
        "RECTANGULAR_TRIMMED_SURFACE('',#{basis},0.,10.,0.,10.,.T.,.T.)"
    ))
}

fn extruded_face(data: &mut Data, side: Side) -> u64 {
    let line = data.line(side.origin, along(side.origin, side.e1, 1.0));
    let direction = data.direction(scale(side.e2, 0.1));
    let vector = data.add(&format!("VECTOR('',#{direction},1.)"));
    data.add(&format!(
        "SURFACE_OF_LINEAR_EXTRUSION('',#{line},#{vector})"
    ))
}

fn offset_face(data: &mut Data, side: Side) -> u64 {
    let lowered = Side {
        origin: along(side.origin, side.normal(), -3.0),
        ..side
    };
    let basis = plane(data, lowered);
    data.add(&format!("OFFSET_SURFACE('',#{basis},3.,.F.)"))
}

#[test]
fn every_edge_curve_form_bounds_the_same_cube() {
    let cases: [(&str, Curve); 8] = [
        ("polyline", polyline),
        ("trimmed by parameter", trimmed_by_parameter),
        ("trimmed by point", trimmed_by_point),
        ("composite", composite),
        ("bezier", bezier_edge),
        ("uniform", uniform_edge),
        ("rational complex", rational_edge),
        ("offset", offset_edge),
    ];
    for (label, edge) in cases {
        assert_cube(
            label,
            &Cube {
                edge,
                ..Cube::default()
            },
        );
    }
}

#[test]
fn every_planar_surface_form_bounds_the_same_cube() {
    let cases: [(&str, Surface); 6] = [
        ("bezier", bezier_face),
        ("quasi uniform", quasi_uniform_face),
        ("uniform", uniform_face),
        ("rectangular trimmed", trimmed_face),
        ("linear extrusion", extruded_face),
        ("offset", offset_face),
    ];
    for (label, surface) in cases {
        assert_cube(
            label,
            &Cube {
                surface,
                ..Cube::default()
            },
        );
    }
}

#[test]
fn face_surface_and_oriented_face_are_faces() {
    for face in ["FACE_SURFACE", "ORIENTED_FACE"] {
        assert_cube(
            face,
            &Cube {
                face,
                ..Cube::default()
            },
        );
    }
}

#[test]
fn an_open_shell_model_keeps_its_faces() -> KernelResult<()> {
    let text = file(|data| {
        let shell = Cube {
            faces: 5,
            ..Cube::default()
        }
        .shell(data);
        data.add(&format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
    });
    let mut store = BRepStore::new();
    let shapes = read_step_shapes(&text, &mut store)?;
    assert_eq!((shapes.solids.len(), shapes.shells.len()), (0, 1));
    assert!((shell_properties(&store, shapes.shells[0])?.area - 500.0).abs() < 1e-9);
    Ok(())
}

#[test]
fn mapped_items_place_each_instance() -> KernelResult<()> {
    let text = file(|data| {
        let shell = Cube::default().shell(data);
        let brep = data.add(&format!("MANIFOLD_SOLID_BREP('',#{shell})"));
        let unit = data.add("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))");
        let context = data.add(&format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#{unit})) \
             REPRESENTATION_CONTEXT('',''))"
        ));
        let origin = data.axis([0., 0., 0.], [0., 0., 1.], [1., 0., 0.]);
        let part = data.add(&format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{origin},#{brep}),#{context})"
        ));
        let map = data.add(&format!("REPRESENTATION_MAP(#{origin},#{part})"));
        let items: Vec<String> = [[20., 0., 0.], [40., 0., 0.]]
            .into_iter()
            .map(|at| {
                let target = data.axis(at, [0., 0., 1.], [0., 1., 0.]);
                format!(
                    "#{}",
                    data.add(&format!("MAPPED_ITEM('',#{map},#{target})"))
                )
            })
            .collect();
        data.add(&format!(
            "SHAPE_REPRESENTATION('',({}),#{context})",
            items.join(",")
        ));
    });
    let mut store = BRepStore::new();
    let solids = read_step_solids(&text, &mut store)?;
    assert_eq!(solids.len(), 2);
    let mut lows = Vec::new();
    for solid in solids {
        assert!((solid_properties(&store, solid)?.volume - 1000.0).abs() < 1e-6);
        let mesh = tessellate_solid(&store, solid, TessellationParams::default())?;
        lows.push(
            mesh.positions
                .iter()
                .map(|p| p.x)
                .fold(f64::INFINITY, f64::min),
        );
    }
    // A quarter turn about Z maps the cube's y range onto negative x.
    lows.sort_by(f64::total_cmp);
    assert!(
        (lows[0] - 10.0).abs() < 1e-9 && (lows[1] - 30.0).abs() < 1e-9,
        "{lows:?}"
    );
    Ok(())
}

#[test]
fn a_degenerate_torus_keeps_its_outer_apple() -> KernelResult<()> {
    let (major, minor) = (3.0_f64, 5.0_f64);
    let limit = (-major / minor).acos();
    let top = minor * limit.sin();
    let text = file(|data| {
        let axis = data.axis([0., 0., 0.], [0., 0., 1.], [1., 0., 0.]);
        let surface = data.add(&format!(
            "DEGENERATE_TOROIDAL_SURFACE('',#{axis},{major:?},{minor:?},.T.)"
        ));
        let point = data.point([0., 0., top]);
        let vertex = data.add(&format!("VERTEX_POINT('',#{point})"));
        let wire = data.add(&format!("VERTEX_LOOP('',#{vertex})"));
        let bound = data.add(&format!("FACE_BOUND('',#{wire},.T.)"));
        let face = data.add(&format!("ADVANCED_FACE('',(#{bound}),#{surface},.T.)"));
        let shell = data.add(&format!("CLOSED_SHELL('',(#{face}))"));
        data.add(&format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    });
    let mut store = BRepStore::new();
    let solid = read_step_solids(&text, &mut store)?[0];
    let found = solid_properties(&store, solid)?;
    let (s, c) = limit.sin_cos();
    let area = 4.0 * PI * minor * (major * limit + minor * s);
    let volume = PI
        * minor
        * (2.0 * major * major * s
            + 2.0 * major * minor * (limit + s * c)
            + minor * minor * (2.0 * s - 2.0 / 3.0 * s * s * s));
    assert!(
        (found.area - area).abs() < 1e-6 * area,
        "{} {area}",
        found.area
    );
    assert!(
        (found.volume - volume).abs() < 1e-6 * volume,
        "{} {volume}",
        found.volume
    );
    Ok(())
}

#[test]
fn comments_line_breaks_and_escapes_do_not_change_the_shape() -> KernelResult<()> {
    let plain = Cube::default().file();
    let noisy = plain
        .replace(
            "DATA;",
            "DATA; /* a comment with ; ' ( #1= */\n/* and\nanother */",
        )
        .replace(
            "MANIFOLD_SOLID_BREP(''",
            "MANIFOLD_SOLID_BREP\n (\n'it''s; (\\X2\\00E9\\X0\\ \\X\\E9 \\S\\i \\X4\\0001F600\\X0\\'\n",
        )
        .replace(",.T.)", " ,\r\n .T. )")
        .replace('\n', "\r\n");
    assert_eq!(measure(&noisy)?, measure(&plain)?);
    Ok(())
}

#[test]
fn length_units_scale_the_model_to_millimetres() -> KernelResult<()> {
    for (unit, factor) in [
        ("SI_UNIT(.CENTI.,.METRE.)", 10.0_f64),
        ("SI_UNIT($,.METRE.)", 1000.0),
        ("SI_UNIT(.MICRO.,.METRE.)", 0.001),
    ] {
        let text = Cube::default().file().replace(
            "ENDSEC;\nEND-ISO",
            &format!(
                "#900 = (LENGTH_UNIT() NAMED_UNIT(*) {unit});\n\
                 #901 = (GEOMETRIC_REPRESENTATION_CONTEXT(3) \
                 GLOBAL_UNIT_ASSIGNED_CONTEXT((#900)) REPRESENTATION_CONTEXT('',''));\n\
                 ENDSEC;\nEND-ISO"
            ),
        );
        let (volume, area, _) = measure(&text)?;
        let (v, a) = (1000.0 * factor.powi(3), 600.0 * factor.powi(2));
        assert!((volume - v).abs() < 1e-9 * v, "{unit}: {volume}");
        assert!((area - a).abs() < 1e-9 * a, "{unit}: {area}");
    }
    Ok(())
}

#[test]
fn unsupported_entities_are_named_with_their_id() {
    let with = |from: &str, to: &str| {
        let text = Cube::default().file().replacen(from, to, 1);
        let mut store = BRepStore::new();
        read_step_solids(&text, &mut store)
            .map(|_| String::new())
            .unwrap_or_else(|e| e.to_string())
    };
    for (from, to, name) in [
        ("LINE('',", "CLOTHOID('',", "CLOTHOID"),
        ("PLANE('',", "SURFACE_PATCH('',", "SURFACE_PATCH"),
        (
            "MANIFOLD_SOLID_BREP('',",
            "TESSELLATED_SOLID('',",
            "TESSELLATED_SOLID",
        ),
    ] {
        let message = with(from, to);
        assert!(message.contains(name) && message.contains('#'), "{message}");
    }
}
