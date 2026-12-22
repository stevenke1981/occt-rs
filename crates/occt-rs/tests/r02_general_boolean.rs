//! General exact Boolean cases, with reference values from Open CASCADE
//! (`scripts/oracle_general_boolean.py`). Setting `R02_EXPORT` to a directory
//! also writes each result as STEP for the script to import.
use occt_rs::{
    BooleanOp::{self, Common, Cut, Fuse},
    bo::{boolean_solids_exact, exact_solid_measure},
    core::{KernelResult, TessellationParams},
    io::write_step_solids,
    math::{Ax3, Dir3, Point3, Tolerance},
    mesh::{analyze_mesh_quality, compute_mass_properties},
    prim::{MakeBox, MakeCone, MakeCylinder, MakeSphere, MakeTorus},
    tessellate_solid,
    topo::{BRepStore, SolidId, validate_solid, validate_solid_geometry},
};

const TOL: Tolerance = Tolerance::STANDARD;

type Pair = fn(&mut BRepStore) -> KernelResult<(SolidId, SolidId)>;

/// Volume, area and solid count of `BRepAlgoAPI` for fuse, A-B, B-A, common.
type Expected = [(f64, f64, usize); 4];

const BOX_SPHERE_FACE: Expected = [
    (1_056.548_667_765, 628.274_333_882, 1),
    (943.451_332_235, 628.274_333_882, 1),
    (56.548_667_765, 84.823_001_647, 1),
    (56.548_667_765, 84.823_001_647, 1),
];
const BOX_SPHERE_EDGE: Expected = [
    (1_071.209_433_824, 642.807_726_821, 1),
    (958.112_097_847, 605.108_614_978, 1),
    (71.209_433_481, 107.988_720_552, 1),
    (41.887_902_050, 70.289_608_708, 1),
];
const BOX_SPHERE_CORNER: Expected = [
    (1_075.529_960_750, 649.524_161_647, 1),
    (962.432_625_235, 592.392_581_934, 1),
    (75.529_960_859, 120.704_753_595, 1),
    (37.567_374_688, 63.573_173_882, 1),
];
const BOX_CONE: Expected = [
    (1_021.991_148_575, 620.378_986_837, 1),
    (940.309_739_582, 665.380_904_597, 1),
    (21.991_148_575, 45.511_728_065, 1),
    (59.690_260_418, 90.513_645_826, 1),
];
const BOX_TORUS: Expected = [
    (1_029.608_813_203, 652.934_441_099, 1),
    (970.391_186_797, 652.934_441_099, 1),
    (29.608_813_203, 65.500_811_714, 1),
    (29.608_813_203, 65.500_811_714, 1),
];
const CYLINDER_SPHERE: Expected = [
    (306.262_002_118, 260.598_006_575, 1),
    (240.812_155_160, 265.605_790_618, 1),
    (23.518_663_303, 57.978_252_701, 1),
    (41.931_183_656, 62.986_036_745, 1),
];
const SPHERE_SPHERE: Expected = [
    (160.961_812_504, 154.428_173_861, 1),
    (95.511_965_439, 115.355_108_577, 1),
    (47.864_476_838, 76.282_043_295, 1),
    (17.585_370_056, 37.208_978_008, 1),
];
const SKEW_CYLINDERS: Expected = [
    (328.251_534_680, 306.671_429_090, 1),
    (243.428_533_034, 279.859_506_087, 1),
    (45.508_195_838, 92.419_223_363, 2),
    (39.314_805_807, 65.607_300_361, 1),
];
const CAP_CYLINDERS: Expected = [
    (316.891_782_394, 281.185_341_528, 1),
    (216.360_817_479, 304.008_185_361, 1),
    (34.148_443_580, 66.699_747_763, 3),
    (66.382_521_334, 89.522_591_596, 1),
];
const CHAINED: Expected = [
    (923.556_490_135, 733.098_057_175, 1),
    (858.106_643_209, 701.873_229_343, 1),
    (49.220_200_469, 77.197_557_733, 1),
    (16.229_646_481, 45.972_729_902, 1),
];

fn frame(x: f64, y: f64, z: f64) -> Ax3 {
    Ax3 {
        origin: Point3::new(x, y, z),
        ..Ax3::STANDARD
    }
}

fn x_frame(x: f64, y: f64, z: f64) -> Ax3 {
    Ax3 {
        origin: Point3::new(x, y, z),
        x_dir: Dir3::Y,
        y_dir: Dir3::Z,
        z_dir: Dir3::X,
    }
}

fn block(s: &mut BRepStore) -> KernelResult<SolidId> {
    MakeBox::new(Point3::ORIGIN, 10., 10., 10.).build(s)
}

fn ball(s: &mut BRepStore, x: f64, y: f64, z: f64, r: f64) -> KernelResult<SolidId> {
    MakeSphere::new(Point3::new(x, y, z), r).build(s)
}

fn box_sphere_face(s: &mut BRepStore) -> KernelResult<(SolidId, SolidId)> {
    Ok((block(s)?, ball(s, 10., 5., 5., 3.)?))
}

fn box_sphere_edge(s: &mut BRepStore) -> KernelResult<(SolidId, SolidId)> {
    Ok((block(s)?, ball(s, 10., 9., 5., 3.)?))
}

fn box_sphere_corner(s: &mut BRepStore) -> KernelResult<(SolidId, SolidId)> {
    Ok((block(s)?, ball(s, 9., 9.5, 9., 3.)?))
}

fn box_cone(s: &mut BRepStore) -> KernelResult<(SolidId, SolidId)> {
    let a = block(s)?;
    Ok((a, MakeCone::new(frame(5., 4., 7.), 3., 1., 6.).build(s)?))
}

fn box_torus(s: &mut BRepStore) -> KernelResult<(SolidId, SolidId)> {
    let a = block(s)?;
    Ok((a, MakeTorus::new(frame(10., 5., 5.), 3., 1.).build(s)?))
}

fn cylinder_sphere(s: &mut BRepStore) -> KernelResult<(SolidId, SolidId)> {
    let a = MakeCylinder::new(Ax3::STANDARD, 3., 10.).build(s)?;
    Ok((a, ball(s, 2., 1., 5., 2.5)?))
}

fn sphere_sphere(s: &mut BRepStore) -> KernelResult<(SolidId, SolidId)> {
    Ok((ball(s, 0., 0., 0., 3.)?, ball(s, 3., 1., 1., 2.5)?))
}

fn skew_cylinders(s: &mut BRepStore) -> KernelResult<(SolidId, SolidId)> {
    let a = MakeCylinder::new(frame(0., 0., -5.), 3., 10.).build(s)?;
    Ok((
        a,
        MakeCylinder::new(x_frame(-6., 0.8, 0.), 1.5, 12.).build(s)?,
    ))
}

fn cap_cylinders(s: &mut BRepStore) -> KernelResult<(SolidId, SolidId)> {
    let a = MakeCylinder::new(Ax3::STANDARD, 3., 10.).build(s)?;
    Ok((
        a,
        MakeCylinder::new(x_frame(-5.5, 0.3, 5.), 2., 8.).build(s)?,
    ))
}

fn chained(s: &mut BRepStore) -> KernelResult<(SolidId, SolidId)> {
    let a = block(s)?;
    let drill = MakeCylinder::new(frame(5., 5., -1.), 2., 12.).build(s)?;
    let holed = boolean_solids_exact(s, a, drill, Cut, TOL)?;
    Ok((holed[0], ball(s, 6.5, 5.2, 10., 2.5)?))
}

const CASES: [(&str, Pair, Expected); 10] = [
    ("box_sphere_face", box_sphere_face, BOX_SPHERE_FACE),
    ("box_sphere_edge", box_sphere_edge, BOX_SPHERE_EDGE),
    ("box_sphere_corner", box_sphere_corner, BOX_SPHERE_CORNER),
    ("box_cone", box_cone, BOX_CONE),
    ("box_torus", box_torus, BOX_TORUS),
    ("cylinder_sphere", cylinder_sphere, CYLINDER_SPHERE),
    ("sphere_sphere", sphere_sphere, SPHERE_SPHERE),
    ("skew_cylinders", skew_cylinders, SKEW_CYLINDERS),
    ("cap_cylinders", cap_cylinders, CAP_CYLINDERS),
    ("chained", chained, CHAINED),
];

/// `[volume, area]`, checking topology and the mesh on the way.
fn check(s: &BRepStore, ids: &[SolidId], label: &str) -> KernelResult<[f64; 2]> {
    let mut out = [0.0, 0.0];
    let params = TessellationParams {
        linear_deflection: 1e-2,
        angular_deflection: 0.2,
        min_subdivisions: 8,
        max_subdivisions: 512,
    };
    for &id in ids {
        assert!(validate_solid(s, id)?.is_closed_manifold, "{label}");
        validate_solid_geometry(s, id, TOL)?;
        let [v, a] = exact_solid_measure(s, id)?;
        assert!(v > 0.0, "{label}: volume {v}");
        let mesh = tessellate_solid(s, id, params)?;
        let report = analyze_mesh_quality(&mesh, TOL);
        assert!(report.is_watertight, "{label}: mesh is not watertight");
        let m = compute_mass_properties(&mesh)?;
        assert!(
            (m.volume - v).abs() < 3e-2 * v.max(1.0),
            "{label}: mesh volume {} against exact {v}",
            m.volume
        );
        out[0] += v;
        out[1] += a;
    }
    Ok(out)
}

/// Runs the four operations and checks `vol(A) + vol(B) = vol(A|B) + vol(A&B)`
/// and the OCCT reference values.
fn run(name: &str, make: Pair, expected: Expected) -> KernelResult<()> {
    let export = std::env::var("R02_EXPORT").ok();
    let mut volumes = [0.0; 4];
    let mut s = BRepStore::new();
    let (a, b) = make(&mut s)?;
    let va = exact_solid_measure(&s, a)?[0];
    let vb = exact_solid_measure(&s, b)?[0];
    let ops: [(&str, BooleanOp, bool); 4] = [
        ("fuse", Fuse, false),
        ("cut_ab", Cut, false),
        ("cut_ba", Cut, true),
        ("common", Common, false),
    ];
    for (i, (op_name, op, swap)) in ops.into_iter().enumerate() {
        let (x, y) = if swap { (b, a) } else { (a, b) };
        let label = format!("{name}/{op_name}");
        let ids = boolean_solids_exact(&mut s, x, y, op, TOL)?;
        let [v, area] = check(&s, &ids, &label)?;
        if let Some(dir) = &export {
            let text = write_step_solids(&s, &ids, "r02")?;
            std::fs::write(format!("{dir}/{name}-{op_name}.step"), text)
                .unwrap_or_else(|e| panic!("{label}: {e}"));
            println!("ROW {name} {op_name} {v:.12} {area:.12} {}", ids.len());
        }
        let (volume, surface, count) = expected[i];
        assert_eq!(ids.len(), count, "{label}: solid count");
        assert!(
            (v - volume).abs() < 1e-7 * volume,
            "{label}: volume {v} != {volume}"
        );
        assert!(
            (area - surface).abs() < 1e-7 * surface,
            "{label}: area {area} != {surface}"
        );
        volumes[i] = v;
    }
    let [fuse, cut_ab, cut_ba, common] = volumes;
    let close = |x: f64, y: f64| (x - y).abs() < 1e-7 * (va + vb);
    assert!(close(va + vb, fuse + common), "{name}: identity");
    assert!(close(va, cut_ab + common), "{name}: A = (A-B) + (A&B)");
    assert!(close(vb, cut_ba + common), "{name}: B = (B-A) + (A&B)");
    Ok(())
}

macro_rules! case {
    ($test:ident, $index:expr) => {
        #[test]
        fn $test() -> KernelResult<()> {
            let (name, make, expected) = CASES[$index];
            run(name, make, expected)
        }
    };
}

case!(box_sphere_face_matches_occt, 0);
case!(box_sphere_edge_matches_occt, 1);
case!(box_sphere_corner_matches_occt, 2);
case!(box_cone_matches_occt, 3);
case!(box_torus_matches_occt, 4);
case!(cylinder_sphere_matches_occt, 5);
case!(sphere_sphere_matches_occt, 6);
case!(skew_cylinders_matches_occt, 7);
case!(cap_cylinders_matches_occt, 8);
case!(chained_matches_occt, 9);
