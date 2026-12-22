//! Open CASCADE 7.9 files written by `scripts/oracle_iges.py` as trimmed
//! surfaces (mode 0) and B-Rep solids (mode 1), with its volume and area.

use occt_rs::core::{KernelResult, TessellationParams};
use occt_rs::io::{IgesWriteMode, read_iges_shapes, solid_properties, write_iges_shapes};
use occt_rs::math::Tolerance;
use occt_rs::mesh::{analyze_mesh_quality, compute_mass_properties};
use occt_rs::tessellate_solid;
use occt_rs::topo::{BRepStore, validate_solid};

/// `(file, text, solids, volume, area)` as Open CASCADE reports them.
type Case = (&'static str, &'static str, usize, f64, f64);

macro_rules! case {
    ($file:literal, $solids:expr, $volume:expr, $area:expr) => {
        (
            $file,
            include_str!(concat!("fixtures/r08/", $file)),
            $solids,
            $volume,
            $area,
        )
    };
}

const CASES: [Case; 10] = [
    case!("box.1.igs", 1, 6000.0, 2200.0),
    case!("cylinder.0.igs", 1, 785.3981633974481, 471.2388980384691),
    case!("cone_apex.0.igs", 1, 339.2920065876977, 316.986456713734),
    case!("sphere.1.igs", 1, 1436.7550402417319, 615.7521601035994),
    case!("torus.0.igs", 1, 1776.5287921960849, 1184.3525281307225),
    case!("boolean.0.igs", 1, 1846.856922060736, 1249.630498228147),
    case!("boolean.1.igs", 1, 1846.856922060736, 1249.630498228147),
    case!(
        "holed_plate.1.igs",
        1,
        5434.513322353837,
        3250.7964473723096
    ),
    case!("compound.1.igs", 3, 1119.2210221397238, 1079.3872222055409),
    // A NURBS cylinder; Open CASCADE's quadrature is 1.4e-7 short of it.
    case!("nurbs.0.igs", 1, 785.3981633974483, 471.23889803846896),
];

fn relative(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1.0)
}

#[test]
fn exact_properties_match_open_cascade() -> KernelResult<()> {
    for (name, text, solids, volume, area) in CASES {
        let mut store = BRepStore::new();
        let shapes = read_iges_shapes(text, &mut store)?;
        assert_eq!(shapes.solids.len(), solids, "{name}");
        assert!(shapes.shells.is_empty(), "{name}");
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
    for (name, text, _, volume, area) in CASES {
        let mut store = BRepStore::new();
        let (mut v, mut a) = (0.0, 0.0);
        for solid in read_iges_shapes(text, &mut store)?.solids {
            let mesh = tessellate_solid(&store, solid, params)?;
            let quality = analyze_mesh_quality(&mesh, Tolerance::STANDARD);
            assert!(quality.is_watertight, "{name} {quality:?}");
            let found = compute_mass_properties(&mesh)?;
            v += found.volume;
            a += found.surface_area;
        }
        assert!(relative(v, volume) < 0.02, "{name} {v}");
        assert!(relative(a, area) < 0.02, "{name} {a}");
    }
    Ok(())
}

#[test]
fn written_files_read_back_with_the_same_properties() -> KernelResult<()> {
    for (name, text, solids, volume, area) in CASES {
        let mut store = BRepStore::new();
        let shapes = read_iges_shapes(text, &mut store)?;
        for mode in [IgesWriteMode::BrepSolid, IgesWriteMode::TrimmedSurfaces] {
            let written = write_iges_shapes(&store, &shapes.solids, &shapes.shells, mode)?;
            for line in written.lines() {
                assert!(line.len() == 80 && line.is_ascii(), "{name} {line}");
            }
            let mut back = BRepStore::new();
            let again = read_iges_shapes(&written, &mut back)?;
            assert_eq!(again.solids.len(), solids, "{name} {mode:?}");
            let (mut v, mut a) = (0.0, 0.0);
            for solid in again.solids {
                assert!(validate_solid(&back, solid)?.is_closed_manifold, "{name}");
                let found = solid_properties(&back, solid)?;
                v += found.volume;
                a += found.area;
            }
            assert!(relative(v, volume) < 1e-6, "{name} {mode:?} volume {v}");
            assert!(relative(a, area) < 1e-6, "{name} {mode:?} area {a}");
        }
    }
    Ok(())
}
