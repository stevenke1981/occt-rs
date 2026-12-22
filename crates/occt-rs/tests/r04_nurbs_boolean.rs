//! General exact Boolean with NURBS faces, against Open CASCADE reference
//! values from `scripts/oracle_nurbs_boolean.py`.
mod r04_common;

use occt_rs::{
    BooleanOp::{self, Common, Cut, Fuse},
    bo::{exact_solid_measure, general_boolean_solids},
    core::{KernelResult, TessellationParams},
    io::write_step_solids,
    math::{Ax3, Dir3, Point3, Tolerance},
    mesh::{analyze_mesh_quality, compute_mass_properties},
    prim::{MakeBox, MakeCylinder, MakeSphere},
    tessellate_solid,
    topo::{BRepStore, SolidId, validate_solid},
};
use r04_common::{nurbs_cylinder, nurbs_sphere, wavy_box};

const TOL: Tolerance = Tolerance::STANDARD;

type Pair = fn(&mut BRepStore) -> KernelResult<(SolidId, SolidId)>;

/// Volume, area and solid count of `BRepAlgoAPI` for fuse, A-B, B-A, common.
type Expected = [(f64, f64, usize); 4];

const NCYL_BOX: Expected = [
    (329.820_408_762, 294.791_491_892, 1),
    (265.820_408_760, 256.226_948_999, 1),
    (47.077_069_936, 84.817_276_981, 1),
    (16.922_930_065, 46.252_734_088, 1),
];

const NSPHERE_BOX: Expected = [
    (175.174_306_405, 198.753_704_458, 1),
    (111.174_306_369, 115.668_670_385, 1),
    (62.076_970_887, 93.428_664_478, 1),
    (1.923_029_146, 10.343_630_406, 1),
];

const WAVY_BLOCK: Expected = [
    (848.105_944_285, 547.323_045_967, 1),
    (784.105_944_469, 558.669_947_626, 1),
    (25.804_381_303, 58.460_763_165, 1),
    (38.195_618_342, 69.807_664_824, 1),
];

const WAVY_CYLINDER: Expected = [
    (876.730_647_309, 571.257_886_364, 1),
    (755.088_179_777, 581.320_938_884, 1),
    (54.429_084_728, 80.804_450_199, 1),
    (67.213_382_775, 90.867_502_719, 1),
];

const WAVY_SPHERE: Expected = [
    (850.440_507_188, 538.800_369_523, 1),
    (792.534_671_402, 539.531_235_634, 1),
    (28.138_944_623, 53.981_769_896, 1),
    (29.766_891_148, 54.712_636_007, 1),
];

const NSPHERE_SPHERE: Expected = [
    (160.961_812_504, 154.428_173_861, 1),
    (95.511_965_439, 115.355_108_577, 1),
    (47.864_476_838, 76.282_043_295, 1),
    (17.585_370_056, 37.208_978_008, 1),
];

const NCYL_CYLINDER: Expected = [
    (328.251_533_735, 306.671_428_056, 1),
    (243.428_532_076, 279.859_504_979, 1),
    (45.508_195_816, 92.419_223_502, 2),
    (39.314_805_845, 65.607_300_425, 1),
];

const NSPHERE_NCYL: Expected = [
    (306.262_002_247, 260.598_006_803, 1),
    (23.518_663_938, 57.978_254_062, 1),
    (240.812_165_654, 265.605_776_258, 1),
    (41.931_172_504, 62.986_023_571, 1),
];

const WAVY_NSPHERE: Expected = [
    (850.440_507_188, 538.800_369_523, 1),
    (792.534_671_402, 539.531_235_634, 1),
    (28.138_944_623, 53.981_769_896, 1),
    (29.766_891_148, 54.712_636_007, 1),
];

const RWAVY_CYLINDER: Expected = [
    (884.313_225_425, 569.385_650_828, 1),
    (762.670_757_880, 584.807_717_563, 1),
    (51.147_759_382, 78.139_936_034, 1),
    (70.494_708_162, 93.562_002_769, 1),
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

fn block(s: &mut BRepStore, x: f64, y: f64, z: f64, d: f64) -> KernelResult<SolidId> {
    MakeBox::new(Point3::new(x, y, z), d, d, d).build(s)
}

fn ball(s: &mut BRepStore, x: f64, y: f64, z: f64, r: f64) -> KernelResult<SolidId> {
    MakeSphere::new(Point3::new(x, y, z), r).build(s)
}

fn ncyl_box(s: &mut BRepStore) -> KernelResult<(SolidId, SolidId)> {
    let a = nurbs_cylinder(s, Ax3::STANDARD, 3., 10.)?;
    Ok((a, block(s, 1.7, -2.1, 3., 4.)?))
}

fn nsphere_box(s: &mut BRepStore) -> KernelResult<(SolidId, SolidId)> {
    let a = nurbs_sphere(s, Point3::ORIGIN, 3.)?;
    Ok((a, block(s, 0.7, 0.9, 1.1, 4.)?))
}

fn wavy_block(s: &mut BRepStore) -> KernelResult<(SolidId, SolidId)> {
    let a = wavy_box(s, false)?;
    Ok((a, block(s, 3.1, 2.7, 6., 4.)?))
}

fn wavy_cylinder(s: &mut BRepStore) -> KernelResult<(SolidId, SolidId)> {
    let a = wavy_box(s, false)?;
    let b = MakeCylinder::new(frame(4.6, 5.3, 4.), 2.2, 8.).build(s)?;
    Ok((a, b))
}

fn wavy_sphere(s: &mut BRepStore) -> KernelResult<(SolidId, SolidId)> {
    let a = wavy_box(s, false)?;
    Ok((a, ball(s, 5.4, 4.3, 8.3, 2.4)?))
}

fn nsphere_sphere(s: &mut BRepStore) -> KernelResult<(SolidId, SolidId)> {
    let a = nurbs_sphere(s, Point3::ORIGIN, 3.)?;
    Ok((a, ball(s, 3., 1., 1., 2.5)?))
}

fn ncyl_cylinder(s: &mut BRepStore) -> KernelResult<(SolidId, SolidId)> {
    let a = nurbs_cylinder(s, frame(0., 0., -5.), 3., 10.)?;
    let b = MakeCylinder::new(x_frame(-6., 0.8, 0.4), 1.5, 12.).build(s)?;
    Ok((a, b))
}

fn nsphere_ncyl(s: &mut BRepStore) -> KernelResult<(SolidId, SolidId)> {
    let a = nurbs_sphere(s, Point3::new(2., 1., 5.), 2.5)?;
    Ok((a, nurbs_cylinder(s, Ax3::STANDARD, 3., 10.)?))
}

fn wavy_nsphere(s: &mut BRepStore) -> KernelResult<(SolidId, SolidId)> {
    let a = wavy_box(s, false)?;
    Ok((a, nurbs_sphere(s, Point3::new(5.4, 4.3, 8.3), 2.4)?))
}

fn rwavy_cylinder(s: &mut BRepStore) -> KernelResult<(SolidId, SolidId)> {
    let a = wavy_box(s, true)?;
    let b = MakeCylinder::new(frame(4.6, 5.3, 4.), 2.2, 8.).build(s)?;
    Ok((a, b))
}

/// Volume and area of the results, checking topology and the mesh.
fn check(s: &BRepStore, ids: &[SolidId], label: &str) -> KernelResult<[f64; 2]> {
    let params = TessellationParams {
        linear_deflection: 2e-2,
        angular_deflection: 0.25,
        min_subdivisions: 8,
        max_subdivisions: 512,
    };
    let mut out = [0.0; 2];
    for &id in ids {
        assert!(validate_solid(s, id)?.is_closed_manifold, "{label}");
        let [v, area] = exact_solid_measure(s, id)?;
        let mesh = tessellate_solid(s, id, params)?;
        assert!(
            analyze_mesh_quality(&mesh, TOL).is_watertight,
            "{label}: mesh is not watertight"
        );
        let meshed = compute_mass_properties(&mesh)?.volume;
        assert!(
            (meshed - v).abs() < 5e-2 * v.max(1.0),
            "{label}: mesh volume {meshed} against exact {v}"
        );
        out[0] += v;
        out[1] += area;
    }
    Ok(out)
}

/// Runs the four operations and checks `vol(A) + vol(B) = vol(A|B) + vol(A&B)`
/// and the OCCT reference values. `R04_EXPORT` also writes operands and results
/// as STEP for `scripts/oracle_nurbs_boolean.py`.
fn run(name: &str, make: Pair, expected: Expected) -> KernelResult<()> {
    let export = std::env::var("R04_EXPORT").ok();
    let save = |s: &BRepStore, ids: &[SolidId], tag: &str| -> KernelResult<()> {
        if let Some(dir) = &export {
            let text = write_step_solids(s, ids, "r04")?;
            std::fs::write(format!("{dir}/{name}-{tag}.step"), text)
                .unwrap_or_else(|e| panic!("{name}: {e}"));
        }
        Ok(())
    };
    let mut s = BRepStore::new();
    let (a, b) = make(&mut s)?;
    let va = exact_solid_measure(&s, a)?[0];
    let vb = exact_solid_measure(&s, b)?[0];
    save(&s, &[a], "a")?;
    save(&s, &[b], "b")?;
    if export.is_some() {
        println!("OPERAND {name} a {va:.12} 0\nOPERAND {name} b {vb:.12} 0");
    }
    let ops: [(&str, BooleanOp, bool); 4] = [
        ("fuse", Fuse, false),
        ("cut_ab", Cut, false),
        ("cut_ba", Cut, true),
        ("common", Common, false),
    ];
    let mut volumes = [0.0; 4];
    for (i, (op_name, op, swap)) in ops.into_iter().enumerate() {
        let (x, y) = if swap { (b, a) } else { (a, b) };
        let label = format!("{name}/{op_name}");
        let ids = general_boolean_solids(&mut s, x, y, op, TOL)?;
        let [v, area] = check(&s, &ids, &label)?;
        save(&s, &ids, op_name)?;
        if export.is_some() {
            println!("ROW {name} {op_name} {v:.12} {area:.12} {}", ids.len());
        }
        let (volume, surface, count) = expected[i];
        assert_eq!(ids.len(), count, "{label}: solid count");
        assert!(
            (v - volume).abs() < 1e-5 * volume,
            "{label}: volume {v} != {volume}"
        );
        assert!(
            (area - surface).abs() < 1e-5 * surface,
            "{label}: area {area} != {surface}"
        );
        volumes[i] = v;
    }
    let [fuse, cut_ab, cut_ba, common] = volumes;
    let close = |x: f64, y: f64| (x - y).abs() < 1e-6 * (va + vb);
    assert!(close(va + vb, fuse + common), "{name}: identity");
    assert!(close(va, cut_ab + common), "{name}: A = (A-B) + (A&B)");
    assert!(close(vb, cut_ba + common), "{name}: B = (B-A) + (A&B)");
    Ok(())
}

macro_rules! case {
    ($test:ident, $name:ident, $expected:ident $(, $slow:meta)?) => {
        #[test]
        $(#[$slow])?
        fn $test() -> KernelResult<()> {
            run(stringify!($name), $name, $expected)
        }
    };
}

case!(ncyl_box_matches_occt, ncyl_box, NCYL_BOX);
case!(nsphere_box_matches_occt, nsphere_box, NSPHERE_BOX);
case!(
    wavy_block_matches_occt,
    wavy_block,
    WAVY_BLOCK,
    ignore = "15-30 s in a debug build; run with --release -- --ignored"
);
case!(
    wavy_cylinder_matches_occt,
    wavy_cylinder,
    WAVY_CYLINDER,
    ignore = "15-30 s in a debug build; run with --release -- --ignored"
);
case!(
    wavy_sphere_matches_occt,
    wavy_sphere,
    WAVY_SPHERE,
    ignore = "15-30 s in a debug build; run with --release -- --ignored"
);
case!(nsphere_sphere_matches_occt, nsphere_sphere, NSPHERE_SPHERE);
case!(
    ncyl_cylinder_matches_occt,
    ncyl_cylinder,
    NCYL_CYLINDER,
    ignore = "15-30 s in a debug build; run with --release -- --ignored"
);
case!(
    nsphere_ncyl_matches_occt,
    nsphere_ncyl,
    NSPHERE_NCYL,
    ignore = "15-30 s in a debug build; run with --release -- --ignored"
);
case!(
    wavy_nsphere_matches_occt,
    wavy_nsphere,
    WAVY_NSPHERE,
    ignore = "15-30 s in a debug build; run with --release -- --ignored"
);
case!(
    rwavy_cylinder_matches_occt,
    rwavy_cylinder,
    RWAVY_CYLINDER,
    ignore = "15-30 s in a debug build; run with --release -- --ignored"
);
