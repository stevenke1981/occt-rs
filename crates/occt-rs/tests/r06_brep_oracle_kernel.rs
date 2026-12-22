//! Kernel-built solids exported for `scripts/verify_brep_oracle.py`, together
//! with our own mesh volume and area for each.
#![allow(clippy::expect_used)]

use occt_core::{KernelResult, TessellationParams};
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
    ]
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
