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

#[test]
fn twisted_rectangles_match_occt() -> KernelResult<()> {
    let rectangle = Profile::polygon(&[
        p(-1.0, -0.5, 0.0),
        p(1.0, -0.5, 0.0),
        p(1.0, 0.5, 0.0),
        p(-1.0, 0.5, 0.0),
    ])?;
    // Area of the section times the length of its centroid's path, the exact
    // volume of the ideal sweep.
    let along_spline = 2.0 * 34.873_643_321;
    // Open CASCADE's volume and area, and how closely they can be compared: its
    // end conditions for 33 sections differ slightly on a curved rail, and at
    // 180 degrees its volume is itself 3e-5 away from the ideal.
    let cases = [
        (
            spline()?,
            0.0,
            90.0,
            along_spline,
            69.747_318_429_6,
            213.299_543_409_4,
            5e-5,
        ),
        (
            spline()?,
            30.0,
            180.0,
            along_spline,
            69.744_889_562_6,
            213.455_065_899_5,
            5e-5,
        ),
        (
            line()?,
            0.0,
            90.0,
            20.0,
            20.000_000_074_7,
            64.184_432_706_8,
            1e-5,
        ),
        (
            line()?,
            0.0,
            360.0,
            20.0,
            19.999_999_984_8,
            66.818_842_499_0,
            1e-5,
        ),
    ];
    for (rail, roll, twist, ideal, volume, area, against_occt) in cases {
        let mut store = BRepStore::new();
        let out = MakeTwistedSweep::new(
            rectangle.clone(),
            p(0.0, 0.0, 0.0),
            rail,
            f64::to_radians(roll),
            f64::to_radians(twist),
        )
        .build(&mut store)?;
        // The loft through 33 or more stations stays this close to the ideal.
        assert!(out.deviation < 2e-3, "{out:?}");
        let report = validate_solid(&store, out.solid)?;
        assert!(report.is_closed_manifold);
        assert_eq!(report.face_count, 6);
        let [v, a] = exact_solid_measure(&store, out.solid)?;
        assert!((v - ideal).abs() < 1e-5 * ideal, "{v} != {ideal}");
        assert!(
            (v - volume).abs() < against_occt * volume,
            "{v} != {volume}"
        );
        assert!((a - area).abs() < against_occt * area, "{a} != {area}");
    }
    Ok(())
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
