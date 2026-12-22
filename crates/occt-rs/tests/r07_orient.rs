//! The outward side chosen for closed shells must agree with every solid
//! builder and exact Boolean of the kernel, which already face outwards.

use occt_rs::{
    BooleanOp::{Common, Cut, Fuse},
    bo::boolean_solids_exact,
    core::KernelResult,
    math::{Ax3, Dir3, Point3, Tolerance, Trsf},
    prim::{
        AxialHole, MakeAngleBracket, MakeBox, MakeChamferBox, MakeCone, MakeCounterboreWasher,
        MakeCylinder, MakeFilletBox, MakeFilletPrism, MakeFlange, MakeHexNut, MakeHollowBox,
        MakeHollowCylinder, MakeLoft, MakePipe, MakePlateWithHoles, MakeRevol,
        MakeRoundedRectPrism, MakeSlotPlate, MakeSphere, MakeTorus, MakeWedge,
    },
    topo::{
        BRepStore, HealOptions, Shell, ShellId, SolidId, heal_solid, mirror_solid, solid_from_shell,
    },
};

const TOL: Tolerance = Tolerance::STANDARD;

fn reversed(store: &mut BRepStore, shell: ShellId) -> KernelResult<ShellId> {
    let faces = store
        .shell(shell)?
        .faces
        .iter()
        .map(|f| f.flipped())
        .collect();
    Ok(store.add_shell(Shell::new(faces, true)))
}

/// Why the outer shell of `solid` is not recognised as facing outwards.
fn disagreement(store: &mut BRepStore, solid: SolidId) -> KernelResult<Option<String>> {
    let shell = store.solid(solid)?.outer_shell;
    let want = store.shell(shell)?.faces.clone();
    for input in [shell, reversed(store, shell)?] {
        match solid_from_shell(store, input, TOL) {
            Ok(found) => {
                let outer = store.solid(found)?.outer_shell;
                if store.shell(outer)?.faces != want {
                    return Ok(Some("faces inwards".to_owned()));
                }
            }
            Err(error) => return Ok(Some(error.to_string())),
        }
    }
    healing_disagreement(store, solid)
}

/// Healing sound input must leave every face pointing the way it did.
fn healing_disagreement(store: &mut BRepStore, solid: SolidId) -> KernelResult<Option<String>> {
    let sides = |store: &BRepStore, solid: SolidId| -> KernelResult<Vec<bool>> {
        store
            .solid_faces(solid)?
            .iter()
            .map(|of| {
                let face = store.face(of.id)?;
                Ok(of.orientation.compose(face.orientation).is_reversed())
            })
            .collect()
    };
    let before = sides(store, solid)?;
    let healed = heal_solid(store, solid, HealOptions::default())?;
    Ok((sides(store, healed.solid)? != before).then(|| "healing turned faces".to_owned()))
}

fn check(cases: Vec<(&str, KernelResult<(BRepStore, SolidId)>)>) -> KernelResult<()> {
    let mut failures = Vec::new();
    for (name, built) in cases {
        let (mut store, solid) = built?;
        if let Some(reason) = disagreement(&mut store, solid)? {
            failures.push(format!("{name}: {reason}"));
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
    Ok(())
}

fn build(
    make: impl FnOnce(&mut BRepStore) -> KernelResult<SolidId>,
) -> KernelResult<(BRepStore, SolidId)> {
    let mut store = BRepStore::new();
    let solid = make(&mut store)?;
    Ok((store, solid))
}

#[test]
fn primitive_solids_face_outwards() -> KernelResult<()> {
    let o = Point3::new(3.0, -2.0, 1.0);
    let frame = Ax3 {
        origin: o,
        ..Ax3::default()
    };
    let square = |z: f64, s: f64| {
        [[0.0, 0.0], [s, 0.0], [s, s], [0.0, s]]
            .map(|[x, y]| Point3::new(x, y, z))
            .to_vec()
    };
    check(vec![
        ("box", build(|s| MakeBox::new(o, 2., 3., 4.).build(s))),
        (
            "cylinder",
            build(|s| MakeCylinder::new(frame, 2., 5.).build(s)),
        ),
        ("cone", build(|s| MakeCone::new(frame, 3., 0., 4.).build(s))),
        (
            "frustum",
            build(|s| MakeCone::new(frame, 1., 3., 4.).build(s)),
        ),
        ("sphere", build(|s| MakeSphere::new(o, 2.).build(s))),
        ("torus", build(|s| MakeTorus::new(frame, 5., 1.).build(s))),
        (
            "fillet_box",
            build(|s| MakeFilletBox::new(o, 6., 7., 8., 1.).build(s)),
        ),
        (
            "chamfer_box",
            build(|s| MakeChamferBox::new(o, 6., 7., 8., 1.).build(s)),
        ),
        (
            "hollow_box",
            build(|s| MakeHollowBox::new(o, 6., 6., 6., 1.).build(s)),
        ),
        (
            "plate",
            build(|s| {
                let hole = AxialHole {
                    cx: 5.,
                    cy: 5.,
                    radius: 2.,
                };
                MakePlateWithHoles::new(Point3::ORIGIN, 10., 10., 2., vec![hole]).build(s)
            }),
        ),
        (
            "hollow_cylinder",
            build(|s| MakeHollowCylinder::new(frame, 3., 2., 5.).build(s)),
        ),
        (
            "revol",
            build(|s| {
                MakeRevol::new(frame, &[[0., 0.], [4., 0.], [4., 1.], [2., 3.], [0., 3.]]).build(s)
            }),
        ),
        (
            "fillet_prism",
            build(|s| {
                let square = [[0., 0.], [8., 0.], [8., 8.], [0., 8.]];
                MakeFilletPrism::new(&square, 3., 1.).build(s)
            }),
        ),
        (
            "rounded_rect",
            build(|s| MakeRoundedRectPrism::new(o, 8., 6., 3., 1., true).build(s)),
        ),
        (
            "hex_nut",
            build(|s| MakeHexNut::new(o, 6., 3., 2.).build(s)),
        ),
        (
            "flange",
            build(|s| MakeFlange::new(10., 3., 2., 7., 4, 1.).build(s)),
        ),
        (
            "washer",
            build(|s| MakeCounterboreWasher::new(frame, 8., 2., 4., 3., 1.).build(s)),
        ),
        (
            "slot_plate",
            build(|s| MakeSlotPlate::new(20., 10., 3., 8., 4.).build(s)),
        ),
        (
            "bracket",
            build(|s| MakeAngleBracket::new(10., 8., 6., 2.).build(s)),
        ),
        (
            "wedge",
            build(|s| MakeWedge::new(o, 4., 3., 2., 1.).build(s)),
        ),
        (
            "loft",
            build(|s| MakeLoft::new(vec![square(0., 4.), square(3., 2.)]).build(s)),
        ),
        (
            "pipe",
            build(|s| {
                let profile = [[-1., -1.], [1., -1.], [1., 1.], [-1., 1.]];
                let spine = [Point3::ORIGIN, Point3::new(0., 0., 5.)];
                MakePipe::new(&profile, &spine).build(s)
            }),
        ),
        (
            "mirrored_cylinder",
            build(|s| {
                let solid = MakeCylinder::new(frame, 2., 5.).build(s)?;
                mirror_solid(s, solid, Point3::ORIGIN, Dir3::X)
            }),
        ),
        (
            "mirrored_sphere",
            build(|s| {
                let solid = MakeSphere::new(o, 2.).build(s)?;
                occt_rs::transform_solid(s, solid, &Trsf::mirror_plane(o, Dir3::Z))
            }),
        ),
    ])
}

#[test]
fn boolean_results_face_outwards() -> KernelResult<()> {
    let mut cases = Vec::new();
    for (name, op) in [("fuse", Fuse), ("cut", Cut), ("common", Common)] {
        for (tool, at) in [("sphere", [10., 9., 5.]), ("cylinder", [5., 5., -1.])] {
            let built = build(|s| {
                let a = MakeBox::new(Point3::ORIGIN, 10., 10., 10.).build(s)?;
                let b = if tool == "sphere" {
                    MakeSphere::new(Point3::new(at[0], at[1], at[2]), 3.).build(s)?
                } else {
                    let frame = Ax3 {
                        origin: Point3::new(at[0], at[1], at[2]),
                        ..Ax3::default()
                    };
                    MakeCylinder::new(frame, 2., 7.).build(s)?
                };
                Ok(boolean_solids_exact(s, a, b, op, TOL)?[0])
            });
            let label: &str = match (name, tool) {
                ("fuse", "sphere") => "fuse_sphere",
                ("fuse", _) => "fuse_cylinder",
                ("cut", "sphere") => "cut_sphere",
                ("cut", _) => "cut_cylinder",
                (_, "sphere") => "common_sphere",
                _ => "common_cylinder",
            };
            cases.push((label, built));
        }
    }
    check(cases)
}
