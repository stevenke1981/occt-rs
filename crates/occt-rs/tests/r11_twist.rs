//! `twist_rail` of Forma 3D, compared with its Open CASCADE results.

use std::f64::consts::PI;

use occt_rs::bo::exact_solid_measure;
use occt_rs::core::KernelResult;
use occt_rs::geom::BSplineCurve3d;
use occt_rs::math::Point3;
use occt_rs::prim::{MakeTwistedSweep, Profile, Rail};
use occt_rs::topo::{BRepStore, validate_solid};

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn spline() -> KernelResult<Rail> {
    let poles = vec![
        p(0.0, 0.0, 0.0),
        p(10.0, 0.0, 0.0),
        p(10.0, 10.0, 0.0),
        p(20.0, 10.0, 5.0),
        p(25.0, 0.0, 10.0),
    ];
    Ok(Rail::Spline(BSplineCurve3d::clamped_uniform(3, poles)?))
}

fn line() -> KernelResult<Rail> {
    Rail::polyline(&[p(0.0, 0.0, 0.0), p(0.0, 0.0, 10.0)])
}

/// Area of the section times the length of its centroid's path, the exact
/// volume of the ideal sweep along [`spline`].
const ALONG_SPLINE: f64 = 2.0 * 34.873_643_321;

/// Checks a twisted 2 x 1 rectangle against the ideal volume (to 1e-5) and
/// Open CASCADE's volume and area (to `against_occt`).
fn check(
    rail: Rail,
    degrees: [f64; 2],
    ideal: f64,
    occt: [f64; 2],
    against_occt: f64,
) -> KernelResult<()> {
    let rectangle = Profile::polygon(&[
        p(-1.0, -0.5, 0.0),
        p(1.0, -0.5, 0.0),
        p(1.0, 0.5, 0.0),
        p(-1.0, 0.5, 0.0),
    ])?;
    let mut store = BRepStore::new();
    let [roll, twist] = degrees.map(f64::to_radians);
    let out =
        MakeTwistedSweep::new(rectangle, p(0.0, 0.0, 0.0), rail, roll, twist).build(&mut store)?;
    // The loft through 33 or more stations stays this close to the ideal.
    assert!(out.deviation < 2e-3, "{out:?}");
    let report = validate_solid(&store, out.solid)?;
    assert!(report.is_closed_manifold);
    assert_eq!(report.face_count, 6);
    let [v, a] = exact_solid_measure(&store, out.solid)?;
    let [volume, area] = occt;
    assert!((v - ideal).abs() < 1e-5 * ideal, "{v} != {ideal}");
    assert!(
        (v - volume).abs() < against_occt * volume,
        "{v} != {volume}"
    );
    assert!((a - area).abs() < against_occt * area, "{a} != {area}");
    Ok(())
}

// Open CASCADE's end conditions for 33 sections differ slightly on a curved
// rail, and at 180 degrees its volume is itself 3e-5 away from the ideal.

#[test]
fn quarter_twist_along_a_spline() -> KernelResult<()> {
    let occt = [69.747_318_429_6, 213.299_543_409_4];
    check(spline()?, [0.0, 90.0], ALONG_SPLINE, occt, 5e-5)
}

#[test]
#[ignore = "a second spline case; about ten seconds in debug"]
fn half_twist_along_a_spline() -> KernelResult<()> {
    let occt = [69.744_889_562_6, 213.455_065_899_5];
    check(spline()?, [30.0, 180.0], ALONG_SPLINE, occt, 5e-5)
}

#[test]
fn twisted_prisms() -> KernelResult<()> {
    let quarter = [20.000_000_074_7, 64.184_432_706_8];
    check(line()?, [0.0, 90.0], 20.0, quarter, 1e-5)?;
    let full = [19.999_999_984_8, 66.818_842_499_0];
    check(line()?, [0.0, 360.0], 20.0, full, 1e-5)
}

#[test]
fn twisting_a_cornered_rail_is_refused() -> KernelResult<()> {
    let square = Profile::polygon(&[
        p(-1.0, -1.0, 0.0),
        p(1.0, -1.0, 0.0),
        p(1.0, 1.0, 0.0),
        p(-1.0, 1.0, 0.0),
    ])?;
    let bent = Rail::polyline(&[p(0.0, 0.0, 0.0), p(0.0, 0.0, 5.0), p(5.0, 0.0, 5.0)])?;
    let mut store = BRepStore::new();
    let out = MakeTwistedSweep::new(square, p(0.0, 0.0, 0.0), bent, 0.0, PI).build(&mut store);
    assert!(out.is_err());
    Ok(())
}
