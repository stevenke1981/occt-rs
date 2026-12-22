//! STEP output of cavities, surface models and protocol product structure.

use occt_rs::core::KernelResult;
use occt_rs::io::{
    StepItem, StepLengthUnit, StepPart, StepProtocol, read_step_shapes, read_step_solid,
    shell_properties, solid_properties, write_step_parts, write_step_solid_with_protocol,
};
use occt_rs::math::Point3;
use occt_rs::prim::{MakeBox, MakeHollowBox};
use occt_rs::topo::{BRepStore, ColorRgb, make_planar_face, make_polygon_wire};

const PROTOCOLS: [StepProtocol; 3] = [
    StepProtocol::Ap203,
    StepProtocol::Ap214,
    StepProtocol::Ap242,
];

/// An 8 x 8 x 8 box with a 6 x 6 x 6 cavity.
const HOLLOW_VOLUME: f64 = 8.0 * 8.0 * 8.0 - 6.0 * 6.0 * 6.0;

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * b.abs().max(1.0)
}

fn volume(text: &str) -> KernelResult<f64> {
    let mut store = BRepStore::new();
    let solid = read_step_solid(text, &mut store)?;
    Ok(solid_properties(&store, solid)?.volume)
}

/// The text as a foreign system would have produced it.
fn foreign(text: &str) -> String {
    text.replace("occt-rs", "other-cad")
}

#[test]
fn cavities_follow_the_standard_orientation() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let solid = MakeHollowBox::new(Point3::ORIGIN, 8.0, 8.0, 8.0, 1.0).build(&mut store)?;
    for protocol in PROTOCOLS {
        let text = write_step_solid_with_protocol(&store, solid, "hollow", protocol)?;
        assert!(text.contains("BREP_WITH_VOIDS"));
        assert!(close(volume(&text)?, HOLLOW_VOLUME), "{protocol}");
        // Without the occt-rs allowances the file must mean the same solid.
        assert!(close(volume(&foreign(&text))?, HOLLOW_VOLUME), "{protocol}");
        // And written again it stays the same.
        let mut again = BRepStore::new();
        let copy = read_step_solid(&text, &mut again)?;
        let second = write_step_solid_with_protocol(&again, copy, "hollow", protocol)?;
        assert!(
            close(volume(&foreign(&second))?, HOLLOW_VOLUME),
            "{protocol}"
        );
    }
    Ok(())
}

#[test]
fn cavities_of_old_files_are_still_read() -> KernelResult<()> {
    let text = include_str!("r12_data/legacy_void.step");
    assert!(text.contains("'occt-rs 0.1'"));
    assert!(close(volume(text)?, 973.0));
    Ok(())
}

#[test]
fn shells_and_loose_faces_round_trip() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let solid = MakeBox::new(Point3::new(10.0, 0.0, 0.0), 1.0, 2.0, 3.0).build(&mut store)?;
    let other = MakeBox::new(Point3::new(20.0, 0.0, 0.0), 2.0, 2.0, 2.0).build(&mut store)?;
    let closed = store.solid(other)?.outer_shell;
    let points = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(4.0, 0.0, 0.0),
        Point3::new(4.0, 5.0, 0.0),
        Point3::new(0.0, 5.0, 0.0),
    ];
    let wire = make_polygon_wire(&mut store, &points)?;
    let face = make_planar_face(&mut store, wire, Vec::new())?;
    let mut parts: Vec<StepPart> = [
        StepItem::Solid(solid),
        StepItem::Shell(closed),
        StepItem::Face(face),
    ]
    .into_iter()
    .map(StepPart::from)
    .collect();
    parts[2].name = "sheet".into();
    parts[2].color = Some(ColorRgb::new(1.0, 0.0, 0.0));
    for protocol in PROTOCOLS {
        let unit = StepLengthUnit::Inch;
        let text = write_step_parts(&store, &parts, "mixed", unit, protocol)?;
        assert!(text.contains("MANIFOLD_SURFACE_SHAPE_REPRESENTATION"));
        assert!(text.contains("SHELL_BASED_SURFACE_MODEL"));
        assert!(text.contains("OPEN_SHELL"));
        let mut read = BRepStore::new();
        let shapes = read_step_shapes(&text, &mut read)?;
        assert_eq!((shapes.solids.len(), shapes.shells.len()), (1, 2));
        assert!(close(
            solid_properties(&read, shapes.solids[0])?.volume,
            6.0
        ));
        let mut areas = Vec::new();
        for shell in shapes.shells {
            areas.push(shell_properties(&read, shell)?.area);
        }
        assert!(close(areas[0], 24.0) && close(areas[1], 20.0), "{areas:?}");
    }
    Ok(())
}

#[test]
fn each_protocol_has_its_product_structure() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let solid = MakeBox::new(Point3::ORIGIN, 1.0, 1.0, 1.0).build(&mut store)?;
    let text = |protocol| write_step_solid_with_protocol(&store, solid, "box", protocol);
    let ap203 = text(StepProtocol::Ap203)?;
    for entity in [
        "MECHANICAL_CONTEXT",
        "DESIGN_CONTEXT",
        "PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE",
        "PRODUCT_CATEGORY_RELATIONSHIP",
        "CC_DESIGN_APPROVAL",
        "APPROVAL_PERSON_ORGANIZATION",
        "APPROVAL_DATE_TIME",
        "CC_DESIGN_PERSON_AND_ORGANIZATION_ASSIGNMENT",
        "CC_DESIGN_DATE_AND_TIME_ASSIGNMENT",
        "CC_DESIGN_SECURITY_CLASSIFICATION",
    ] {
        assert!(ap203.contains(entity), "{entity}");
    }
    for protocol in [StepProtocol::Ap214, StepProtocol::Ap242] {
        let other = text(protocol)?;
        assert!(other.contains("PRODUCT_DEFINITION_CONTEXT"));
        assert!(other.contains("PRODUCT_RELATED_PRODUCT_CATEGORY('part'"));
        assert!(!other.contains("CC_DESIGN_APPROVAL"));
        assert!(other.contains(protocol.application_context()));
    }
    Ok(())
}

#[test]
fn a_spherical_cavity_is_written_again() -> KernelResult<()> {
    // A cylinder of radius 5 and height 10 with a ball of radius 3 cut out.
    let expected = std::f64::consts::PI * (250.0 - 36.0);
    let data = include_bytes!("r12_data/occt_sphere_void.step");
    let mut set = occt_rs::exchange::load_bytes(data, None)?;
    let solid = match set.parts[0].body {
        occt_rs::exchange::Body::Solid(id) => id,
        other => panic!("{other:?}"),
    };
    let text = occt_rs::io::write_step_solid(&set.store, solid, "hollow")?;
    assert!(
        text.contains("VERTEX_LOOP"),
        "the cavity is one face without edges"
    );
    let again = occt_rs::exchange::load_bytes(text.as_bytes(), None)?;
    set = again;
    let report = occt_rs::exchange::report(&mut set)?;
    assert!(report.valid, "{:?}", report.bodies);
    assert!(
        (report.volume - expected).abs() < 1e-9 * expected,
        "{} != {expected}",
        report.volume
    );
    Ok(())
}
