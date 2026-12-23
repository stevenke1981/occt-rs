//! Lofts through mixed sections.

use std::f64::consts::PI;

use occt_rs::core::KernelResult;
use occt_rs::io::solid_properties;
use occt_rs::math::{Dir3, Point3};
use occt_rs::prim::{MakeThruSections, Profile};
use occt_rs::topo::{BRepStore, validate_solid};

fn square(z: f64, side: f64) -> KernelResult<Profile> {
    let h = side / 2.0;
    Profile::polygon(&[
        Point3::new(-h, -h, z),
        Point3::new(h, -h, z),
        Point3::new(h, h, z),
        Point3::new(-h, h, z),
    ])
}

fn circle(z: f64, r: f64) -> KernelResult<Profile> {
    Profile::circle(Point3::new(0.0, 0.0, z), Dir3::Z, r)
}

fn measure(sections: Vec<Profile>, ruled: bool) -> KernelResult<(f64, f64, usize)> {
    let mut store = BRepStore::new();
    let out = MakeThruSections::new(sections)
        .ruled(ruled)
        .build(&mut store)?;
    let report = validate_solid(&store, out.solid)?;
    assert!(report.is_closed_manifold);
    let props = solid_properties(&store, out.solid)?;
    Ok((props.volume, props.area, report.face_count))
}

/// Expected values are Open CASCADE 7.9.3 `ThruSections` results.
fn close(found: (f64, f64, usize), volume: f64, area: f64, faces: usize) {
    let (v, a, f) = found;
    assert!((v - volume).abs() < 1e-5 * volume, "volume {v} != {volume}");
    assert!((a - area).abs() < 1e-5 * area, "area {a} != {area}");
    assert_eq!(f, faces);
}

#[test]
fn square_to_circle_matches_occt() -> KernelResult<()> {
    let found = measure(vec![square(0.0, 2.0)?, circle(3.0, 1.0)?], false)?;
    close(found, 10.742_857_865_6, 28.239_731_343_7, 7);
    Ok(())
}

#[test]
fn coaxial_circles_make_a_frustum() -> KernelResult<()> {
    let found = measure(vec![circle(0.0, 2.0)?, circle(3.0, 1.0)?], false)?;
    let slant = 10.0_f64.sqrt();
    close(found, 7.0 * PI, PI * (5.0 + 3.0 * slant), 3);
    Ok(())
}

#[test]
fn smooth_circles_match_occt() -> KernelResult<()> {
    let found = measure(
        vec![circle(0.0, 1.0)?, circle(2.0, 2.0)?, circle(5.0, 1.0)?],
        false,
    )?;
    close(found, 45.970_273_534_8, 63.759_783_240_1, 3);
    let found = measure(
        vec![
            circle(0.0, 1.0)?,
            circle(2.0, 2.0)?,
            circle(5.0, 1.0)?,
            circle(6.0, 1.5)?,
        ],
        false,
    )?;
    close(found, 45.921_344_854_7, 74.253_066_549_9, 3);
    Ok(())
}
