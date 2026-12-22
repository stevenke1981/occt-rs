//! Kernel-built solids exported for `scripts/verify_brep_oracle.py`, together
//! with our own mesh volume and area for each.
#![allow(clippy::expect_used)]

use occt_core::{KernelResult, TessellationParams};
use occt_geom::BSplineSurface;
use occt_math::{Ax1, Ax3, Dir3, Point3, Tolerance, Trsf, Vec3};
use occt_prim::*;
use occt_rs::{BooleanOp, boolean_solids, boolean_solids_exact};
use occt_topo::{BRepStore, SolidId, mirror_solid, transform_solid};

fn params() -> TessellationParams {
    TessellationParams {
        linear_deflection: 1e-3,
        angular_deflection: 0.02,
        min_subdivisions: 8,
        max_subdivisions: 512,
    }
}

type Build = fn(&mut BRepStore) -> KernelResult<SolidId>;

fn frame() -> Ax3 {
    Ax3 {
        origin: Point3::new(1.0, 2.0, 3.0),
        ..Ax3::STANDARD
    }
}

fn exact(store: &mut BRepStore, a: SolidId, b: SolidId, op: BooleanOp) -> KernelResult<SolidId> {
    let out = boolean_solids_exact(store, a, b, op, Tolerance::STANDARD)?;
    Ok(out[0])
}

fn tilted() -> Trsf {
    let turn = Trsf::rotation(Ax1::new(Point3::new(1.0, 1.0, 0.0), Dir3::X), 0.6);
    Trsf::translation(Vec3::new(4.0, -2.0, 7.0)).compose(&turn)
}

fn cases() -> Vec<(&'static str, Build)> {
    vec![
        ("box", |s| {
            MakeBox::new(Point3::ORIGIN, 4.0, 5.0, 6.0).build(s)
        }),
        ("cylinder", |s| {
            MakeCylinder::new(frame(), 3.0, 7.0).build(s)
        }),
        ("frustum", |s| {
            MakeCone::new(frame(), 4.0, 2.0, 5.0).build(s)
        }),
        ("cone", |s| MakeCone::new(frame(), 3.0, 0.0, 7.0).build(s)),
        ("sphere", |s| {
            MakeSphere::new(Point3::new(1.0, 2.0, 3.0), 5.0).build(s)
        }),
        ("torus", |s| MakeTorus::new(frame(), 10.0, 2.0).build(s)),
        ("tilted_cylinder", |s| {
            let id = MakeCylinder::new(frame(), 3.0, 7.0).build(s)?;
            transform_solid(s, id, &tilted())
        }),
        ("tilted_sphere", |s| {
            let id = MakeSphere::new(Point3::ORIGIN, 2.0).build(s)?;
            transform_solid(s, id, &tilted())
        }),
        ("mirrored_box", |s| {
            let id = MakeBox::new(Point3::ORIGIN, 4.0, 5.0, 6.0).build(s)?;
            mirror_solid(s, id, Point3::new(9.0, 0.0, 0.0), Dir3::X)
        }),
        ("hex_prism", |s| {
            MakeHexPrism::new(Point3::ORIGIN, 8.0, 4.0).build(s)
        }),
        ("hex_nut", |s| {
            MakeHexNut::new(Point3::ORIGIN, 8.0, 4.0, 2.0).build(s)
        }),
        ("flange", |s| {
            MakeFlange::new(20.0, 6.0, 4.0, 13.0, 6, 2.0).build(s)
        }),
        ("fillet_box", |s| {
            MakeFilletBox::new(Point3::ORIGIN, 10.0, 8.0, 6.0, 1.0).build(s)
        }),
        ("chamfer_box", |s| {
            MakeChamferBox::new(Point3::ORIGIN, 10.0, 8.0, 6.0, 1.0).build(s)
        }),
        ("hollow_box", |s| {
            MakeHollowBox::new(Point3::ORIGIN, 10.0, 8.0, 6.0, 1.0).build(s)
        }),
        ("fillet_prism", |s| {
            let poly = [[0.0, 0.0], [10.0, 0.0], [10.0, 6.0], [0.0, 6.0]];
            MakeFilletPrism::new(&poly, 3.0, 1.0).build(s)
        }),
        ("hollow_cylinder", |s| {
            MakeHollowCylinder::new(frame(), 5.0, 3.0, 4.0).build(s)
        }),
        ("plate_holes", |s| {
            MakePlateWithHoles::bolt_plate(20.0, 12.0, 3.0, 3.0, 1.5).build(s)
        }),
        ("rounded_prism", |s| {
            MakeRoundedRectPrism::new(Point3::ORIGIN, 12.0, 8.0, 3.0, 2.0, true).build(s)
        }),
        ("counterbore", |s| {
            MakeCounterboreWasher::new(frame(), 8.0, 2.0, 4.0, 5.0, 2.0).build(s)
        }),
        ("slot_plate", |s| {
            MakeSlotPlate::new(20.0, 10.0, 2.0, 12.0, 4.0).build(s)
        }),
        ("angle_bracket", |s| {
            MakeAngleBracket::new(5.0, 8.0, 6.0, 1.0).build(s)
        }),
        ("revol", |s| {
            let profile = [[0.0, 0.0], [4.0, 0.0], [2.0, 3.0], [2.0, 5.0], [0.0, 5.0]];
            MakeRevol::new(frame(), &profile).build(s)
        }),
        ("revol_ring", |s| {
            let profile = [[2.0, 0.0], [5.0, 0.0], [4.0, 2.0], [2.0, 2.0]];
            MakeRevol::new(Ax3::STANDARD, &profile).build(s)
        }),
        ("boolean_mesh", |s| {
            let a = MakeBox::new(Point3::ORIGIN, 4.0, 4.0, 4.0).build(s)?;
            let b = MakeBox::new(Point3::new(2.0, 2.0, 2.0), 4.0, 4.0, 4.0).build(s)?;
            boolean_solids(s, a, b, BooleanOp::Cut, params(), Tolerance::STANDARD)
        }),
        ("boolean_boss", |s| {
            let a = MakeBox::new(Point3::ORIGIN, 10.0, 10.0, 2.0).build(s)?;
            let top = Ax3 {
                origin: Point3::new(5.0, 5.0, 1.0),
                ..Ax3::STANDARD
            };
            let b = MakeCylinder::new(top, 2.0, 4.0).build(s)?;
            exact(s, a, b, BooleanOp::Fuse)
        }),
        ("boolean_hole", |s| {
            let a = MakeBox::new(Point3::ORIGIN, 10.0, 10.0, 4.0).build(s)?;
            let low = Ax3 {
                origin: Point3::new(5.0, 5.0, -1.0),
                ..Ax3::STANDARD
            };
            let b = MakeCylinder::new(low, 2.0, 6.0).build(s)?;
            exact(s, a, b, BooleanOp::Cut)
        }),
        ("wedge", |s| {
            MakeWedge::new(Point3::ORIGIN, 6.0, 5.0, 4.0, 2.0).build(s)
        }),
        ("loft", |s| {
            let ring = |z: f64, r: f64| {
                vec![
                    Point3::new(-r, -r, z),
                    Point3::new(r, -r, z),
                    Point3::new(r, r, z),
                    Point3::new(-r, r, z),
                ]
            };
            MakeLoft::new(vec![ring(0.0, 3.0), ring(4.0, 1.5)]).build(s)
        }),
        ("pipe", |s| {
            let profile = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
            let spine = [
                Point3::ORIGIN,
                Point3::new(0.0, 0.0, 5.0),
                Point3::new(0.0, 0.0, 9.0),
            ];
            MakePipe::new(&profile, &spine).build(s)
        }),
        ("helix", |s| {
            MakeHelixSweep::new(3.0, 0.35, 1.2, 2.0)
                .with_resolution(6, 10)
                .build(s)
        }),
        ("boolean_tee", |s| cylinders(s, 2.0, BooleanOp::Fuse)),
        ("boolean_tee_cut", |s| cylinders(s, 2.0, BooleanOp::Cut)),
        ("steinmetz", |s| cylinders(s, 3.0, BooleanOp::Common)),
        ("sewn_nurbs", |s| {
            let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
            let make = |point: &dyn Fn(f64, f64) -> Point3| {
                let poles = (0..4)
                    .map(|u| {
                        (0..4)
                            .map(|v| point(f64::from(u) / 3.0, f64::from(v) / 3.0))
                            .collect()
                    })
                    .collect();
                BSplineSurface::new(
                    3,
                    3,
                    knots.clone(),
                    knots.clone(),
                    poles,
                    vec![vec![1.0; 4]; 4],
                )
            };
            let faces = [
                make(&|u, v| {
                    let inner = |t: f64| t > 0.1 && t < 0.9;
                    let z = if inner(u) && inner(v) { 1.5 } else { 1.0 };
                    Point3::new(u, v, z)
                })?,
                make(&|u, v| Point3::new(u, v, 0.0))?,
                make(&|u, v| Point3::new(u, 0.0, v))?,
                make(&|u, v| Point3::new(u, 1.0, v))?,
                make(&|u, v| Point3::new(0.0, u, v))?,
                make(&|u, v| Point3::new(1.0, u, v))?,
            ];
            let (store, solid, _) = sew_nurbs_solid(&faces, Tolerance::STANDARD)?;
            *s = store;
            Ok(solid)
        }),
        ("step_nut", |s| {
            let id = MakeHexNut::new(Point3::ORIGIN, 8.0, 4.0, 2.0).build(s)?;
            through_step(s, id)
        }),
        ("step_sphere", |s| {
            let id = MakeSphere::new(Point3::new(1.0, 2.0, 3.0), 5.0).build(s)?;
            through_step(s, id)
        }),
        ("step_cone", |s| {
            let id = MakeCone::new(Ax3::STANDARD, 3.0, 0.0, 7.0).build(s)?;
            through_step(s, id)
        }),
        ("step_torus", |s| {
            let id = MakeTorus::new(Ax3::STANDARD, 10.0, 2.0).build(s)?;
            through_step(s, id)
        }),
        ("step_cylinder", |s| {
            let id = MakeCylinder::new(Ax3::STANDARD, 3.0, 7.0).build(s)?;
            through_step(s, id)
        }),
        ("step_fillet", |s| {
            let id = MakeFilletBox::new(Point3::ORIGIN, 10.0, 8.0, 6.0, 1.0).build(s)?;
            through_step(s, id)
        }),
        ("step_tee", |s| {
            let id = cylinders(s, 2.0, BooleanOp::Fuse)?;
            through_step(s, id)
        }),
    ]
}

/// The path of an imported model: kernel solid, STEP file, fresh store.
fn through_step(s: &mut BRepStore, id: SolidId) -> KernelResult<SolidId> {
    let text = occt_io::write_step_solids(s, &[id], "oracle")?;
    *s = BRepStore::new();
    Ok(occt_io::read_step_solids(&text, s)?[0])
}

/// A radius-3 cylinder along Z crossed by one along X.
fn cylinders(s: &mut BRepStore, radius: f64, op: BooleanOp) -> KernelResult<SolidId> {
    let upright = Ax3 {
        origin: Point3::new(0.0, 0.0, -6.0),
        ..Ax3::STANDARD
    };
    let across =
        Ax3::try_from_origin_z_x(Point3::new(-6.0, 0.0, 0.0), Dir3::X, Dir3::Y).expect("frame");
    let a = MakeCylinder::new(upright, 3.0, 12.0).build(s)?;
    let b = MakeCylinder::new(across, radius, 12.0).build(s)?;
    exact(s, a, b, op)
}

#[test]
#[ignore = "needs OCCT_BREP_ORACLE set by scripts/verify_brep_oracle.py"]
fn export_kernel_solids() {
    let Ok(dir) = std::env::var("OCCT_BREP_ORACLE") else {
        return;
    };
    let mut report = String::new();
    for (name, build) in cases() {
        let mut store = BRepStore::new();
        let solid = match build(&mut store) {
            Ok(solid) => solid,
            Err(error) => {
                report.push_str(&format!("{name}\tbuild\t{error}\n"));
                continue;
            }
        };
        let props = occt_rs::solid_mass_properties(&store, solid, params()).expect("mesh");
        match occt_io::write_brep_solids(&store, &[solid]) {
            Ok(text) => {
                std::fs::write(format!("{dir}/kernel_{name}.brep"), text).expect("write");
                report.push_str(&format!(
                    "{name}\tok\t{:?}\t{:?}\n",
                    props.volume, props.surface_area
                ));
            }
            Err(error) => report.push_str(&format!("{name}\twrite\t{error}\n")),
        }
    }
    std::fs::write(format!("{dir}/kernel.tsv"), report).expect("write report");
}
