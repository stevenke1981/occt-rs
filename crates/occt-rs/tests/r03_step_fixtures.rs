//! Open CASCADE 7.9 files written by `scripts/step_reader_oracle.py`, with its
//! volume, area and solid count, under all three application protocols.

use occt_rs::core::{KernelResult, TessellationParams};
use occt_rs::io::{read_step_shapes, shell_properties, solid_properties};
use occt_rs::math::Tolerance;
use occt_rs::mesh::{analyze_mesh_quality, compute_mass_properties};
use occt_rs::tessellate_solid;
use occt_rs::topo::{BRepStore, validate_solid};

/// `(file, volume, area, solids)` as Open CASCADE reports them.
const CASES: [(&str, &str, f64, f64, usize); 9] = [
    (
        "sphere",
        include_str!("fixtures/r03/sphere.ap214.stp"),
        1436.7550402417323,
        615.7521601035995,
        1,
    ),
    (
        "cone_apex",
        include_str!("fixtures/r03/cone_apex.ap203.stp"),
        339.2920065873798,
        316.9864567136019,
        1,
    ),
    (
        "sphere_drilled",
        include_str!("fixtures/r03/sphere_drilled.ap242.stp"),
        1264.4666515873944,
        758.6799909524138,
        1,
    ),
    (
        "filleted_cylinder",
        include_str!("fixtures/r03/filleted_cylinder.ap214.stp"),
        983.5026783832438,
        514.9431668259076,
        1,
    ),
    (
        "extruded_spline",
        include_str!("fixtures/r03/extruded_spline.ap203.stp"),
        756.0,
        // Arc length of the extruded profile; OCCT's quadratures give 546.84 and 546.66.
        546.66026761907,
        1,
    ),
    (
        "revolved_spline",
        include_str!("fixtures/r03/revolved_spline.ap242.stp"),
        1388.8761064066712,
        // OCCT's divided, adaptive quadrature; its fixed rule agrees to 2e-7.
        995.8552923715949,
        1,
    ),
    (
        "nurbs_cylinder",
        include_str!("fixtures/r03/nurbs_cylinder.ap214.stp"),
        942.4777960768957,
        534.0707511102493,
        1,
    ),
    (
        "hollow_box",
        include_str!("fixtures/r03/hollow_box.ap203.stp"),
        7000.000000000001,
        3000.0,
        1,
    ),
    (
        "periodic_prism",
        include_str!("fixtures/r03/periodic_prism.ap242.stp"),
        508.9686069687589,
        437.050328955749,
        1,
    ),
];

fn relative(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1.0)
}

#[test]
fn exact_properties_match_open_cascade() -> KernelResult<()> {
    for (name, text, volume, area, count) in CASES {
        let mut store = BRepStore::new();
        let shapes = read_step_shapes(text, &mut store)?;
        assert_eq!(shapes.solids.len(), count, "{name}");
        let (mut v, mut a) = (0.0, 0.0);
        for solid in shapes.solids {
            assert!(validate_solid(&store, solid)?.is_closed_manifold, "{name}");
            let found = solid_properties(&store, solid)?;
            v += found.volume;
            a += found.area;
        }
        assert!(relative(v, volume) < 1e-6, "{name} volume {v} != {volume}");
        assert!(relative(a, area) < 1e-6, "{name} area {a} != {area}");
    }
    Ok(())
}

#[test]
fn imported_solids_mesh_watertight() -> KernelResult<()> {
    let params = TessellationParams {
        linear_deflection: 0.02,
        angular_deflection: 0.2,
        ..TessellationParams::default()
    };
    for (name, text, volume, area, _) in CASES {
        let mut store = BRepStore::new();
        for solid in read_step_shapes(text, &mut store)?.solids {
            let mesh = tessellate_solid(&store, solid, params)?;
            let quality = analyze_mesh_quality(&mesh, Tolerance::STANDARD);
            assert!(quality.is_watertight, "{name} {quality:?}");
            let found = compute_mass_properties(&mesh)?;
            assert!(
                relative(found.volume, volume) < 0.02,
                "{name} {}",
                found.volume
            );
            assert!(
                relative(found.surface_area, area) < 0.02,
                "{name} {}",
                found.surface_area
            );
        }
    }
    Ok(())
}

#[test]
fn an_open_shell_is_a_shell_not_a_solid() -> KernelResult<()> {
    let text = include_str!("fixtures/r03/open_shell.ap214.stp");
    let mut store = BRepStore::new();
    let shapes = read_step_shapes(text, &mut store)?;
    assert!(shapes.solids.is_empty());
    assert_eq!(shapes.shells.len(), 1);
    let area = shell_properties(&store, shapes.shells[0])?.area;
    assert!(relative(area, 521.460183660255) < 1e-6, "{area}");
    Ok(())
}
