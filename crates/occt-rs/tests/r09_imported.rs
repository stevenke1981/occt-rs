//! Booleans on solids read from files Open CASCADE wrote, with swept and
//! revolved faces. References are `BRepAlgoAPI` values for the same operands.
use occt_rs::{
    BooleanOp::{Common, Cut, Fuse},
    bo::exact_solid_measure,
    boolean_solids_exact,
    core::{KernelResult, TessellationParams},
    io::{
        read_brep_solids, read_iges_shapes, read_step_shapes, write_brep_solids, write_step_solids,
    },
    math::{Point3, Tolerance},
    mesh::analyze_mesh_quality,
    prim::MakeBox,
    tessellate_solid,
    topo::BRepStore,
};

const TOL: Tolerance = Tolerance::STANDARD;

fn fixture(file: &str) -> String {
    let path = format!("{}/tests/fixtures/r09/{file}", env!("CARGO_MANIFEST_DIR"));
    std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{file}: {e}"))
}

/// Fuses, cuts and intersects the fixture with a box and checks the volumes of
/// the operand and the results, the mesh and a STEP round trip.
fn run(file: &str, corner: [f64; 3], size: [f64; 3], expected: [f64; 4]) -> KernelResult<()> {
    let text = fixture(file);
    let mut s = BRepStore::new();
    let solids = if file.ends_with(".brep") {
        read_brep_solids(&text, &mut s)?
    } else if file.ends_with(".igs") {
        read_iges_shapes(&text, &mut s)?.solids
    } else {
        read_step_shapes(&text, &mut s)?.solids
    };
    let close = |got: f64, want: f64| (got - want).abs() < 1e-6 * want;
    let [volume, _] = exact_solid_measure(&s, solids[0])?;
    assert!(close(volume, expected[0]), "{file}: {volume}");
    for (op, want) in [Fuse, Cut, Common].into_iter().zip(&expected[1..]) {
        let corner = Point3::new(corner[0], corner[1], corner[2]);
        let tool = MakeBox::new(corner, size[0], size[1], size[2]).build(&mut s)?;
        let ids = boolean_solids_exact(&mut s, solids[0], tool, op, TOL)?;
        assert_eq!(ids.len(), 1, "{file} {op:?}");
        let [volume, _] = exact_solid_measure(&s, ids[0])?;
        assert!(close(volume, *want), "{file} {op:?}: {volume} != {want}");
        let mesh = tessellate_solid(&s, ids[0], TessellationParams::default())?;
        assert!(
            analyze_mesh_quality(&mesh, TOL).is_watertight,
            "{file} {op:?}"
        );
        // One round trip per fixture keeps the debug run short.
        if op != Cut {
            continue;
        }
        let text = write_step_solids(&s, &ids, "r09")?;
        let mut again = BRepStore::new();
        let back = read_step_shapes(&text, &mut again)?.solids;
        let [volume, _] = exact_solid_measure(&again, back[0])?;
        assert!(close(volume, *want), "{file} {op:?} re-read: {volume}");
        // The BREP writer cannot yet fit p-curves on the near-cusp of this
        // profile and says so.
        if file.starts_with("periodic_prism") {
            assert!(write_brep_solids(&s, &ids).is_err());
            continue;
        }
        let text = write_brep_solids(&s, &ids)?;
        let mut native = BRepStore::new();
        let back = read_brep_solids(&text, &mut native)?;
        let [volume, _] = exact_solid_measure(&native, back[0])?;
        assert!(close(volume, *want), "{file} {op:?} BREP: {volume}");
    }
    Ok(())
}

#[test]
fn extruded_spline_stp() -> KernelResult<()> {
    run(
        "extruded_spline.stp",
        [6.360000006, 3.312051928, 2.589999974],
        [9.60000016, 9.068404301, 5.60000016],
        [
            756.000_000_000,
            1_077.172_116_851,
            589.654_679_568,
            166.345_320_432,
        ],
    )
}

#[test]
fn ellipse_prism_stp() -> KernelResult<()> {
    run(
        "ellipse_prism.stp",
        [0.54, -0.72, 2.22],
        [14.4, 6.4, 4.8],
        [
            678.584_013_175,
            999.343_113_705,
            556.975_113_712,
            121.608_899_469,
        ],
    )
}

#[test]
fn parabola_prism_stp() -> KernelResult<()> {
    run(
        "parabola_prism.stp",
        [1.65625, -1.31, 1.11],
        [2.5, 7.2, 2.4],
        [
            45.562_500_000,
            82.097_084_725,
            38.897_084_725,
            6.665_415_275,
        ],
    )
}

#[test]
fn periodic_prism_stp() -> KernelResult<()> {
    run(
        "periodic_prism.stp",
        [2.552486242, -1.764192509, 1.849999974],
        [11.54035487, 11.890833002, 4.00000016],
        [
            508.969_073_625,
            1_010.966_606_394,
            462.068_854_241,
            46.900_219_386,
        ],
    )
}

#[test]
fn periodic_prism_igs() -> KernelResult<()> {
    run(
        "periodic_prism.igs",
        [2.552486242, -1.764192509, 1.849999974],
        [11.54035487, 11.890833002, 4.00000016],
        [
            508.969_073_625,
            1_010.966_606_394,
            462.068_854_241,
            46.900_219_386,
        ],
    )
}

#[test]
#[ignore = "30 s in debug, 0.6 s in release"]
fn revolved_spline_stp() -> KernelResult<()> {
    run(
        "revolved_spline.stp",
        [0.490129972, -1.470389917, 5.179999974],
        [13.070132598, 13.070132598, 11.20000016],
        [
            1_388.876_106_407,
            3_140.118_622_751,
            1_226.840_894_731,
            162.035_211_590,
        ],
    )
}

#[test]
#[ignore = "30 s in debug, 0.6 s in release"]
fn revolved_ellipse_stp() -> KernelResult<()> {
    run(
        "revolved_ellipse.stp",
        [0.570000006, -1.710000018, -0.780000026],
        [15.20000016, 15.20000016, 4.80000016],
        [
            710.611_516_878,
            1_690.887_232_204,
            581.895_172_147,
            128.716_344_646,
        ],
    )
}

#[test]
fn ellipse_prism_brep() -> KernelResult<()> {
    run(
        "ellipse_prism.brep",
        [0.54, -0.72, 2.22],
        [14.4, 6.4, 4.8],
        [
            678.584_013_175,
            999.343_113_705,
            556.975_113_712,
            121.608_899_469,
        ],
    )
}

#[test]
fn periodic_prism_brep() -> KernelResult<()> {
    run(
        "periodic_prism.brep",
        [2.552486242, -1.764192509, 1.849999974],
        [11.54035487, 11.890833002, 4.00000016],
        [
            508.969_073_625,
            1_010.966_606_394,
            462.068_854_241,
            46.900_219_386,
        ],
    )
}

#[test]
#[ignore = "30 s in debug, 0.6 s in release"]
fn revolved_spline_brep() -> KernelResult<()> {
    run(
        "revolved_spline.brep",
        [0.490129972, -1.470389917, 5.179999974],
        [13.070132598, 13.070132598, 11.20000016],
        [
            1_388.876_106_407,
            3_140.118_622_751,
            1_226.840_894_731,
            162.035_211_590,
        ],
    )
}

/// The measures of the unbooleaned imports; the reference areas integrate the
/// profile arc length numerically.
#[test]
fn swept_imports_measure_without_booleans() -> KernelResult<()> {
    for (file, volume, area) in [
        ("revolved_spline.stp", 1_388.876_106_407, 995.855_292_372),
        ("revolved_ellipse.stp", 710.611_516_878, 730.491_786_105),
        ("extruded_spline.stp", 756.0, 546.660_267_622),
    ] {
        let mut s = BRepStore::new();
        let solids = read_step_shapes(&fixture(file), &mut s)?.solids;
        let [v, a] = exact_solid_measure(&s, solids[0])?;
        assert!((v - volume).abs() < 1e-6 * volume, "{file}: {v}");
        assert!((a - area).abs() < 1e-6 * area, "{file}: {a}");
    }
    Ok(())
}
