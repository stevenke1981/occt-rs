//! Attributes, surface models in assemblies, tessellations and CSG solids.

mod r12_common;

use std::f64::consts::PI;

use occt_rs::core::KernelResult;
use occt_rs::exchange::{self, Body, ShapeSet};
use occt_rs::io::{read_step_shapes, read_step_solid, read_step_solids, solid_properties};
use occt_rs::topo::BRepStore;
use r12_common::Data;

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * b.abs().max(1.0)
}

/// Written by Open CASCADE: an assembly of two boxes and an open shell with
/// names, colours, layers, a material and validation properties.
const ATTRIBUTES: &str = include_str!("r12_data/occt_attributes.step");

#[test]
fn attributes_and_surfaces_of_an_occt_assembly() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let shapes = read_step_shapes(ATTRIBUTES, &mut store)?;
    assert!(shapes.warnings.is_empty(), "{:?}", shapes.warnings);
    assert_eq!((shapes.solids.len(), shapes.shells.len()), (2, 1));
    let names: Vec<&str> = shapes.solid_info.iter().map(|i| i.name.as_str()).collect();
    assert_eq!(names, ["b1", "b2 \u{e9}"]);
    assert_eq!(shapes.shell_info[0].name, "s1");
    // Instance colour, shell colour and one face colour per box instance.
    assert!(shapes.solid_info[0].color.is_none());
    assert_eq!(
        shapes.solid_info[1].color.map(|c| (c.r, c.b)),
        Some((1.0, 0.0))
    );
    assert_eq!(
        shapes.shell_info[0].color.map(|c| (c.r, c.g)),
        Some((0.0, 1.0))
    );
    assert_eq!(shapes.face_colors.len(), 2);
    assert_eq!(shapes.layers["solids"].solids, [0, 1]);
    assert_eq!(shapes.layers["surfaces"].shells, [0]);
    for info in &shapes.solid_info {
        assert_eq!(info.materials[0].name, "steel");
        assert_eq!(info.materials[0].density_g_cm3, Some(7.85));
    }
    assert_eq!(shapes.length_units, ["mm"]);
    let checks = shapes.check_validation(&store)?;
    assert_eq!(checks.len(), 6, "{checks:?}");
    assert!(checks.iter().all(|c| c.relative_error < 1e-9), "{checks:?}");
    // The solid-only reader still works on an assembly holding surfaces.
    let mut other = BRepStore::new();
    assert_eq!(read_step_solids(ATTRIBUTES, &mut other)?.len(), 2);
    Ok(())
}

#[test]
fn the_facade_places_parts_and_reports_declared_properties() -> KernelResult<()> {
    let mut set = exchange::load_bytes(ATTRIBUTES.as_bytes(), None)?;
    assert_eq!(set.parts.len(), 3);
    assert!(matches!(set.parts[2].body, Body::Shell(_)));
    assert_eq!(set.details[&0].layers, ["solids"]);
    // The shell is placed 5 mm along x from its definition at x = 20.
    let shell = exchange::body_bbox(&mut set.store, set.parts[2].body)?;
    assert!(
        close(shell.min.x, 25.0) && close(shell.max.x, 29.0),
        "{shell:?}"
    );
    let report = exchange::report(&mut set)?;
    assert_eq!(report.bodies[0].validation.len(), 3);
    assert!(
        report.bodies[1]
            .validation
            .iter()
            .all(|c| c.relative_error < 1e-9)
    );
    Ok(())
}

#[test]
fn tessellations_stay_apart_from_exact_geometry() -> KernelResult<()> {
    let text = include_str!("r12_data/occt_tessellated.step");
    let mut store = BRepStore::new();
    let shapes = read_step_shapes(text, &mut store)?;
    assert_eq!((shapes.solids.len(), shapes.meshes.len()), (1, 1));
    let mesh = &shapes.meshes[0];
    assert!(mesh.solid);
    assert_eq!(mesh.mesh.indices.len(), 100);
    let exact = solid_properties(&store, shapes.solids[0])?;
    assert!(close(exact.volume, 36.0 * PI));
    // A file holding only triangles gives no solid.
    let only = text
        .replace("MANIFOLD_SOLID_BREP", "NOT_A_SOLID")
        .replace("(#11,#15,#113)", "(#11,#113)");
    let mut empty = BRepStore::new();
    let shapes = read_step_shapes(&only, &mut empty)?;
    assert!(shapes.solids.is_empty() && !shapes.meshes.is_empty());
    let set = exchange::load_bytes(only.as_bytes(), None)?;
    assert!(set.parts.is_empty() && set.meshes.len() == 1);
    Ok(())
}

#[test]
fn a_void_written_by_occt_is_read() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let solid = read_step_solid(include_str!("r12_data/occt_void.step"), &mut store)?;
    assert!(close(solid_properties(&store, solid)?.volume, 973.0));
    Ok(())
}

/// One CSG item in a shape representation.
fn csg_file(build: impl FnOnce(&mut Data) -> u64) -> String {
    let mut data = Data::default();
    let item = build(&mut data);
    let context = data.context();
    data.add(&format!(
        "CSG_SHAPE_REPRESENTATION('',(#{item}),#{context})"
    ));
    data.file()
}

fn volume(set: &mut ShapeSet) -> KernelResult<f64> {
    let report = exchange::report(set)?;
    assert!(report.valid, "{:?}", report.bodies);
    Ok(report.volume)
}

fn check(expected: f64, build: impl FnOnce(&mut Data) -> u64) -> KernelResult<()> {
    let text = csg_file(build);
    let mut set = exchange::load_bytes(text.as_bytes(), None)?;
    let found = volume(&mut set)?;
    assert!(
        (found - expected).abs() <= 1e-7 * expected,
        "{found} != {expected}\n{text}"
    );
    Ok(())
}

#[test]
fn csg_primitives() -> KernelResult<()> {
    check(24.0, |d| {
        let at = d.axis2([1.0, 2.0, 3.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        d.add(&format!("BLOCK('',#{at},2.,3.,4.)"))
    })?;
    check(PI * 4.0 * 5.0, |d| {
        let at = d.axis1([0.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        d.add(&format!("RIGHT_CIRCULAR_CYLINDER('',#{at},5.,2.)"))
    })?;
    // Radius 1 widening at 45 degrees over height 2.
    check(PI * 2.0 * (1.0 + 3.0 + 9.0) / 3.0, |d| {
        let at = d.axis1([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
        d.add(&format!("RIGHT_CIRCULAR_CONE('',#{at},2.,1.,45.)"))
    })?;
    check(4.0 / 3.0 * PI * 27.0, |d| {
        let c = d.point([1.0, 1.0, 1.0]);
        d.add(&format!("SPHERE('',3.,#{c})"))
    })?;
    check(2.0 * PI * PI * 5.0 * 4.0, |d| {
        let at = d.axis1([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
        d.add(&format!("TORUS('',#{at},5.,2.)"))
    })
}

fn boolean_of_block_and_cylinder(d: &mut Data, operator: &str) -> u64 {
    let at = d.axis2([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let block = d.add(&format!("BLOCK('',#{at},10.,10.,4.)"));
    let axis = d.axis1([5.0, 5.0, -1.0], [0.0, 0.0, 1.0]);
    let hole = d.add(&format!("RIGHT_CIRCULAR_CYLINDER('',#{axis},6.,2.)"));
    let tree = d.add(&format!("BOOLEAN_RESULT('',{operator},#{block},#{hole})"));
    d.add(&format!("CSG_SOLID('',#{tree})"))
}

#[test]
fn csg_booleans() -> KernelResult<()> {
    check(400.0 - 16.0 * PI, |d| {
        boolean_of_block_and_cylinder(d, ".DIFFERENCE.")
    })?;
    check(400.0 + 8.0 * PI, |d| {
        boolean_of_block_and_cylinder(d, ".UNION.")
    })?;
    check(16.0 * PI, |d| {
        boolean_of_block_and_cylinder(d, ".INTERSECTION.")
    })
}

/// A plane bounded by polylines and circles.
fn area(d: &mut Data, outer: u64, holes: &[u64]) -> u64 {
    let at = d.axis2([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let plane = d.add(&format!("PLANE('',#{at})"));
    let mut bounds = vec![outer];
    bounds.extend_from_slice(holes);
    let refs: Vec<String> = bounds
        .iter()
        .enumerate()
        .map(|(i, curve)| {
            let segment = d.add(&format!(
                "COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,.T.,#{curve})"
            ));
            let kind = if i == 0 {
                "OUTER_BOUNDARY_CURVE"
            } else {
                "BOUNDARY_CURVE"
            };
            format!("#{}", d.add(&format!("{kind}('',(#{segment}),.F.)")))
        })
        .collect();
    d.add(&format!(
        "CURVE_BOUNDED_SURFACE('',#{plane},({}),.F.)",
        refs.join(",")
    ))
}

fn circle(d: &mut Data, center: [f64; 3], radius: f64) -> u64 {
    let at = d.axis2(center, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    d.add(&format!("CIRCLE('',#{at},{radius:?})"))
}

#[test]
fn swept_solids() -> KernelResult<()> {
    let square = [
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 10.0, 0.0],
        [0.0, 10.0, 0.0],
    ];
    check(3.0 * (100.0 - 4.0 * PI - 4.0), |d| {
        let outer = d.polyline(&square);
        let round = circle(d, [3.0, 3.0, 0.0], 2.0);
        let inner = d.polyline(&[
            [6.0, 6.0, 0.0],
            [8.0, 6.0, 0.0],
            [8.0, 8.0, 0.0],
            [6.0, 8.0, 0.0],
        ]);
        let face = area(d, outer, &[round, inner]);
        let up = d.direction([0.0, 0.0, 1.0]);
        d.add(&format!("EXTRUDED_AREA_SOLID('',#{face},#{up},3.)"))
    })?;
    check(PI * 9.0 * 7.0 - PI * 7.0, |d| {
        let outer = circle(d, [0.0, 0.0, 0.0], 3.0);
        let inner = circle(d, [0.0, 0.0, 0.0], 1.0);
        let face = area(d, outer, &[inner]);
        let down = d.direction([0.0, 0.0, -1.0]);
        d.add(&format!("EXTRUDED_AREA_SOLID('',#{face},#{down},7.)"))
    })?;
    // A washer: the square 2 <= x <= 4, 0 <= y <= 1 turned about the y axis.
    check(PI * (16.0 - 4.0), |d| {
        let outer = d.polyline(&[
            [2.0, 0.0, 0.0],
            [4.0, 0.0, 0.0],
            [4.0, 1.0, 0.0],
            [2.0, 1.0, 0.0],
        ]);
        let face = area(d, outer, &[]);
        let axis = d.axis1([0.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        d.add(&format!("REVOLVED_AREA_SOLID('',#{face},#{axis},360.)"))
    })
}

#[test]
fn csg_beyond_the_builders_is_refused() {
    let partial = csg_file(|d| {
        let outer = d.polyline(&[[2.0, 0.0, 0.0], [4.0, 0.0, 0.0], [4.0, 1.0, 0.0]]);
        let face = area(d, outer, &[]);
        let axis = d.axis1([0.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        d.add(&format!("REVOLVED_AREA_SOLID('',#{face},#{axis},90.)"))
    });
    let message = exchange::load_bytes(partial.as_bytes(), None)
        .err()
        .map(|e| e.to_string())
        .unwrap_or_default();
    assert!(message.contains("partial revolution"), "{message}");
    // The kernel-level reader says where such a solid can be built.
    let mut store = BRepStore::new();
    let message = read_step_solid(&partial, &mut store)
        .err()
        .map(|e| e.to_string())
        .unwrap_or_default();
    assert!(message.contains("exchange::load_bytes"), "{message}");
    let replica = csg_file(|d| d.add("SOLID_REPLICA('',$,$)"));
    assert!(exchange::load_bytes(replica.as_bytes(), None).is_err());
}
