//! Tangent and coincident configurations of the exact Boolean.
use occt_rs::{
    BooleanOp::{self, Common, Cut, Fuse},
    bo::exact_solid_measure,
    boolean_solids_exact,
    core::{KernelError, KernelResult, TessellationParams},
    io::write_step_solids,
    math::{Ax1, Ax3, Dir3, Point3, Tolerance, Trsf},
    mesh::analyze_mesh_quality,
    prim::{MakeBox, MakeCylinder, MakeSphere},
    tessellate_solid,
    topo::{BRepStore, SolidId, validate_solid},
    transform_solid,
};

const TOL: Tolerance = Tolerance::STANDARD;

/// Volume, area and solid count of fuse, A-B, B-A and common, equal to
/// `BRepAlgoAPI` to 1e-13 (`scripts/oracle_nurbs_boolean.py`). `None` marks a
/// result that would pinch or touch itself and is refused.
type Expected = [Option<(f64, f64, usize)>; 4];

const EXPECTED: &[(&str, Expected)] = &[
    (
        "coplanar_rotated_boxes",
        [
            Some((1_024.182_267_412, 615.219_323_836, 1)),
            Some((704.182_267_412, 687.674_286_997, 1)),
            Some((24.182_267_412, 97.998_619_968, 1)),
            Some((295.817_732_588, 288.780_676_164, 1)),
        ],
    ),
    (
        "stacked_boxes",
        [
            Some((1_096.0, 676.836_453_482, 1)),
            Some((1_000.0, 600.0, 1)),
            Some((96.0, 136.0, 1)),
            Some((0.0, 0.0, 0)),
        ],
    ),
    (
        "cocylindrical",
        [
            Some((424.115_008_235, 339.292_006_588, 1)),
            Some((141.371_669_412, 150.796_447_372, 1)),
            Some((141.371_669_412, 150.796_447_372, 1)),
            Some((141.371_669_412, 150.796_447_372, 1)),
        ],
    ),
    (
        "pin_in_hole",
        [
            Some((987.433_629_386, 687.964_594_301, 1)),
            Some((874.336_293_856, 700.530_964_915, 1)),
            Some((113.097_335_529, 138.230_076_758, 1)),
            Some((0.0, 0.0, 0)),
        ],
    ),
    (
        "cylinder_lying_on_face",
        [
            Some((1_175.929_188_601, 801.061_929_83, 2)),
            Some((1_000.0, 600.0, 1)),
            Some((175.929_188_601, 201.061_929_83, 1)),
            Some((0.0, 0.0, 0)),
        ],
    ),
    (
        "cylinder_beside_face",
        [
            Some((1_062.831_853_072, 687.964_594_301, 2)),
            Some((1_000.0, 600.0, 1)),
            Some((62.831_853_072, 87.964_594_301, 1)),
            Some((0.0, 0.0, 0)),
        ],
    ),
    (
        "sphere_on_face",
        [
            Some((1_113.097_335_529, 713.097_335_529, 2)),
            Some((1_000.0, 600.0, 1)),
            Some((113.097_335_529, 113.097_335_529, 1)),
            Some((0.0, 0.0, 0)),
        ],
    ),
    (
        "sphere_inside_cylinder",
        [
            Some((282.743_338_823, 245.044_226_98, 1)),
            None,
            Some((0.0, 0.0, 0)),
            Some((113.097_335_529, 113.097_335_529, 1)),
        ],
    ),
    (
        "capsule",
        [
            Some((339.292_006_588, 273.318_560_862, 1)),
            Some((226.194_671_058, 273.318_560_862, 1)),
            Some((56.548_667_765, 84.823_001_647, 1)),
            Some((56.548_667_765, 84.823_001_647, 1)),
        ],
    ),
    (
        "slot_end",
        [
            Some((138.849_555_922, 183.415_926_536, 1)),
            Some((101.150_444_078, 158.283_185_307, 1)),
            Some((18.849_555_922, 43.415_926_536, 1)),
            Some((18.849_555_922, 43.415_926_536, 1)),
        ],
    ),
    (
        "boss_on_edge",
        [
            None,
            Some((1_000.0, 600.0, 1)),
            Some((37.699_111_843, 62.831_853_072, 1)),
            Some((0.0, 0.0, 0)),
        ],
    ),
    (
        "sphere_touching_wall_inside",
        [
            Some((1_000.0, 600.0, 1)),
            None,
            Some((0.0, 0.0, 0)),
            Some((113.097_335_529, 113.097_335_529, 1)),
        ],
    ),
    (
        "cylinders_side_by_side",
        [
            Some((245.044_226_98, 270.176_968_209, 2)),
            Some((75.398_223_686, 100.530_964_915, 1)),
            Some((169.646_003_294, 169.646_003_294, 1)),
            Some((0.0, 0.0, 0)),
        ],
    ),
    ("cylinder_touching_wall_inside", [None, None, None, None]),
];

type Pair = fn(&mut BRepStore) -> KernelResult<(SolidId, SolidId)>;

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

fn cases() -> Vec<(&'static str, Pair)> {
    vec![
        ("coplanar_rotated_boxes", |s| {
            let a = block(s)?;
            let b = MakeBox::new(Point3::new(4., 1., 0.), 8., 4., 10.).build(s)?;
            Ok((a, transform_solid(s, b, &Trsf::rotation(Ax1::OZ, 0.3))?))
        }),
        ("stacked_boxes", |s| {
            let a = block(s)?;
            let b = MakeBox::new(Point3::new(4., 1., 10.), 8., 4., 3.).build(s)?;
            Ok((a, transform_solid(s, b, &Trsf::rotation(Ax1::OZ, 0.3))?))
        }),
        ("cocylindrical", |s| {
            let a = MakeCylinder::new(Ax3::STANDARD, 3., 10.).build(s)?;
            let turned = Ax3::try_from_origin_z_x(Point3::new(0., 0., 5.), Dir3::Z, Dir3::Y)
                .unwrap_or(Ax3::STANDARD);
            Ok((a, MakeCylinder::new(turned, 3., 10.).build(s)?))
        }),
        ("pin_in_hole", |s| {
            let a = block(s)?;
            let drill = MakeCylinder::new(frame(5., 5., -1.), 2., 12.).build(s)?;
            let holed = boolean_solids_exact(s, a, drill, Cut, TOL)?[0];
            Ok((
                holed,
                MakeCylinder::new(frame(5., 5., 4.), 2., 9.).build(s)?,
            ))
        }),
        ("cylinder_lying_on_face", |s| {
            let a = block(s)?;
            Ok((
                a,
                MakeCylinder::new(x_frame(-2., 5., 12.), 2., 14.).build(s)?,
            ))
        }),
        ("cylinder_beside_face", |s| {
            let a = block(s)?;
            Ok((a, MakeCylinder::new(frame(12., 5., 2.), 2., 5.).build(s)?))
        }),
        ("sphere_on_face", |s| {
            let a = block(s)?;
            Ok((a, MakeSphere::new(Point3::new(5., 5., 13.), 3.).build(s)?))
        }),
        ("sphere_inside_cylinder", |s| {
            let a = MakeCylinder::new(Ax3::STANDARD, 3., 10.).build(s)?;
            Ok((a, MakeSphere::new(Point3::new(0., 0., 5.), 3.).build(s)?))
        }),
        ("capsule", |s| {
            let a = MakeCylinder::new(Ax3::STANDARD, 3., 10.).build(s)?;
            Ok((a, MakeSphere::new(Point3::new(0., 0., 10.), 3.).build(s)?))
        }),
        ("slot_end", |s| {
            let a = MakeBox::new(Point3::new(0., -2., 0.), 10., 4., 3.).build(s)?;
            Ok((a, MakeCylinder::new(frame(10., 0., 0.), 2., 3.).build(s)?))
        }),
        ("boss_on_edge", |s| {
            let a = block(s)?;
            Ok((a, MakeCylinder::new(frame(5., 2., 10.), 2., 3.).build(s)?))
        }),
        ("sphere_touching_wall_inside", |s| {
            let a = block(s)?;
            Ok((a, MakeSphere::new(Point3::new(3., 5., 5.), 3.).build(s)?))
        }),
        ("cylinders_side_by_side", |s| {
            let a = MakeCylinder::new(Ax3::STANDARD, 2., 6.).build(s)?;
            Ok((a, MakeCylinder::new(frame(5., 0., 1.), 3., 6.).build(s)?))
        }),
        ("cylinder_touching_wall_inside", |s| {
            let a = block(s)?;
            Ok((a, MakeCylinder::new(frame(2., 5., -1.), 2., 12.).build(s)?))
        }),
    ]
}

#[test]
fn tangent_and_coincident_operands_match_occt_or_are_refused() -> KernelResult<()> {
    let export = std::env::var("R05_EXPORT").ok();
    let cases = cases();
    assert_eq!(cases.len(), EXPECTED.len());
    for ((name, make), &(expected_name, expected)) in cases.into_iter().zip(EXPECTED) {
        assert_eq!(name, expected_name);
        let mut s = BRepStore::new();
        let (a, b) = make(&mut s)?;
        let save = |s: &BRepStore, ids: &[SolidId], tag: &str| -> KernelResult<()> {
            if let (Some(dir), false) = (&export, ids.is_empty()) {
                let text = write_step_solids(s, ids, "r05")?;
                std::fs::write(format!("{dir}/{name}-{tag}.step"), text)
                    .unwrap_or_else(|e| panic!("{name}: {e}"));
            }
            Ok(())
        };
        save(&s, &[a], "a")?;
        save(&s, &[b], "b")?;
        for (tag, id) in [("a", a), ("b", b)] {
            let [v, _] = exact_solid_measure(&s, id)?;
            println!("OPERAND {name} {tag} {v:.12} 0");
        }
        let ops: [(&str, BooleanOp, bool); 4] = [
            ("fuse", Fuse, false),
            ("cut_ab", Cut, false),
            ("cut_ba", Cut, true),
            ("common", Common, false),
        ];
        for ((op_name, op, swap), want) in ops.into_iter().zip(expected) {
            let (x, y) = if swap { (b, a) } else { (a, b) };
            let label = format!("{name}/{op_name}");
            let result = boolean_solids_exact(&mut s, x, y, op, TOL);
            let Some((volume, area, count)) = want else {
                assert!(
                    matches!(result, Err(KernelError::UnsupportedOperation { .. })),
                    "{label}: expected a refusal, got {result:?}"
                );
                continue;
            };
            let ids = result.unwrap_or_else(|e| panic!("{label}: {e}"));
            let mut total = [0.0; 2];
            for &id in &ids {
                assert!(validate_solid(&s, id)?.is_closed_manifold, "{label}");
                let [v, surface] = exact_solid_measure(&s, id)?;
                total[0] += v;
                total[1] += surface;
                let mesh = tessellate_solid(&s, id, TessellationParams::default())?;
                assert!(
                    analyze_mesh_quality(&mesh, TOL).is_watertight,
                    "{label}: mesh is not watertight"
                );
            }
            save(&s, &ids, op_name)?;
            println!(
                "ROW {name} {op_name} {:.12} {:.12} {}",
                total[0],
                total[1],
                ids.len()
            );
            assert_eq!(ids.len(), count, "{label}: solid count");
            assert!(
                (total[0] - volume).abs() < 1e-7 && (total[1] - area).abs() < 1e-7,
                "{label}: {total:?} != [{volume}, {area}]"
            );
        }
    }
    Ok(())
}
