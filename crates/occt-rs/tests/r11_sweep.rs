//! Prisms, revolutions and pipes with curved profiles.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use occt_rs::bo::exact_solid_measure;
use occt_rs::core::KernelResult;
use occt_rs::geom::BSplineCurve3d;
use occt_rs::io::solid_properties;
use occt_rs::math::{Ax1, Dir3, Point3, Vec3};
use occt_rs::prim::{
    MakeExtrusion, MakePipeShell, MakeRevolved, Profile, ProfileEdge, Rail, RailSegment, SweptSolid,
};
use occt_rs::topo::{BRepStore, validate_solid};

fn measure(
    build: impl FnOnce(&mut BRepStore) -> KernelResult<SweptSolid>,
) -> KernelResult<(f64, f64, usize)> {
    let mut store = BRepStore::new();
    let out = build(&mut store)?;
    let report = validate_solid(&store, out.solid)?;
    assert!(report.is_closed_manifold);
    let props = solid_properties(&store, out.solid)?;
    Ok((props.volume, props.area, report.face_count))
}

/// The boolean engine's measure: much faster than boundary integration on
/// faces with many knots.
fn fast(store: &BRepStore, out: &SweptSolid) -> KernelResult<(f64, f64, usize)> {
    let report = validate_solid(store, out.solid)?;
    assert!(report.is_closed_manifold);
    let [volume, area] = exact_solid_measure(store, out.solid)?;
    Ok((volume, area, report.face_count))
}

fn close(found: (f64, f64, usize), volume: f64, area: f64, faces: usize) {
    let (v, a, f) = found;
    assert!((v - volume).abs() < 1e-7 * volume, "volume {v} != {volume}");
    assert!((a - area).abs() < 1e-7 * area, "area {a} != {area}");
    assert_eq!(f, faces);
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn circle(center: Point3, normal: Dir3, r: f64) -> KernelResult<Profile> {
    Profile::circle(center, normal, r)
}

#[test]
fn prisms_of_circles() -> KernelResult<()> {
    let c = || circle(p(0.0, 0.0, 0.0), Dir3::Z, 1.0);
    let straight = measure(|s| MakeExtrusion::new(c()?, Vec3::new(0.0, 0.0, 3.0)).build(s))?;
    close(straight, 3.0 * PI, 8.0 * PI, 3);
    // An oblique prism keeps base area times height.
    let oblique = measure(|s| MakeExtrusion::new(c()?, Vec3::new(2.0, 0.0, -3.0)).build(s))?;
    assert!((oblique.0 - 3.0 * PI).abs() < 1e-7, "{oblique:?}");
    assert_eq!(oblique.2, 3);
    Ok(())
}

#[test]
fn partial_revolutions() -> KernelResult<()> {
    let axis = Ax1 {
        origin: p(0.0, 0.0, 0.0),
        direction: Dir3::Z,
    };
    // Circle of radius 1 whose centre is 3 from the axis, quarter turn.
    let torus = measure(|s| {
        MakeRevolved::new(circle(p(3.0, 0.0, 0.0), Dir3::Y, 1.0)?, axis, FRAC_PI_2).build(s)
    })?;
    close(torus, 1.5 * PI * PI, 3.0 * PI * PI + 2.0 * PI, 3);
    // A half disc on the axis sweeps part of a sphere.
    let wedge = measure(|s| {
        let profile = Profile::new(vec![
            ProfileEdge::arc_through(p(0.0, 0.0, -2.0), p(2.0, 0.0, 0.0), p(0.0, 0.0, 2.0))?,
            ProfileEdge::Line {
                start: p(0.0, 0.0, 2.0),
                end: p(0.0, 0.0, -2.0),
            },
        ])?;
        MakeRevolved::new(profile, axis, 1.0).build(s)
    })?;
    close(wedge, 32.0 * PI / 3.0 / TAU, 16.0 * PI / TAU + 4.0 * PI, 3);
    // A rectangle touching the axis: a slice of a cylinder.
    let slice = measure(|s| {
        let profile = Profile::polygon(&[
            p(0.0, 0.0, 0.0),
            p(2.0, 0.0, 0.0),
            p(2.0, 0.0, 3.0),
            p(0.0, 0.0, 3.0),
        ])?;
        MakeRevolved::new(profile, axis, 1.5).build(s)
    })?;
    close(slice, 9.0, 6.0 + 2.0 * 1.5 * 3.0 + 2.0 * 6.0, 5);
    // A full turn of the same rectangle has no caps and no axis face.
    let full = measure(|s| {
        let profile = Profile::polygon(&[
            p(1.0, 0.0, 0.0),
            p(2.0, 0.0, 0.0),
            p(2.0, 0.0, 3.0),
            p(1.0, 0.0, 3.0),
        ])?;
        MakeRevolved::new(profile, axis, TAU).build(s)
    })?;
    close(full, 9.0 * PI, 18.0 * PI + 6.0 * PI, 4);
    Ok(())
}

#[test]
fn full_turns_take_part_in_booleans() -> KernelResult<()> {
    // A full circle rail: the flat sides are annuli without a seam edge.
    let rail = Rail::Path {
        start: p(0.0, 0.0, 0.0),
        segments: vec![RailSegment::Arc {
            center: p(0.0, 5.0, 0.0),
            axis: Dir3::Z,
            angle: TAU,
        }],
    };
    let square = Profile::polygon(&[
        p(0.0, -1.0, -1.0),
        p(0.0, 1.0, -1.0),
        p(0.0, 1.0, 1.0),
        p(0.0, -1.0, 1.0),
    ])?;
    let mut store = BRepStore::new();
    let ring = MakePipeShell::new(square, rail).build(&mut store)?;
    let (volume, area, faces) = fast(&store, &ring)?;
    close((volume, area, faces), 40.0 * PI, 80.0 * PI, 4);
    Ok(())
}

/// Forma 3D's revolve turns a section drawn at any height about an axis in
/// the XY plane, so the section plane may miss the axis.
#[test]
fn revolution_of_an_offset_section() -> KernelResult<()> {
    let axis = Ax1 {
        origin: p(0.0, 0.0, 0.0),
        direction: Dir3::Y,
    };
    let square = || {
        Profile::polygon(&[
            p(1.0, 0.0, 2.0),
            p(3.0, 0.0, 2.0),
            p(3.0, 1.0, 2.0),
            p(1.0, 1.0, 2.0),
        ])
    };
    for angle in [FRAC_PI_2, TAU] {
        let mut store = BRepStore::new();
        let out = MakeRevolved::new(square()?, axis, angle).build(&mut store)?;
        let report = validate_solid(&store, out.solid)?;
        assert!(report.is_closed_manifold);
        let props = solid_properties(&store, out.solid)?;
        // Pappus: each point sweeps a circle of its own radius.
        let volume = angle * 4.0;
        assert!((props.volume - volume).abs() < 1e-9 * volume, "{props:?}");
    }
    let crossing = Profile::polygon(&[p(-1.0, 0.0, 2.0), p(3.0, 0.0, 2.0), p(3.0, 1.0, 2.0)])?;
    let mut store = BRepStore::new();
    assert!(
        MakeRevolved::new(crossing, axis, 1.0)
            .build(&mut store)
            .is_err()
    );
    Ok(())
}

#[test]
fn mitred_round_pipes() -> KernelResult<()> {
    let found = measure(|s| {
        let rail = Rail::polyline(&[
            p(0.0, 0.0, 0.0),
            p(10.0, 0.0, 0.0),
            p(10.0, 10.0, 0.0),
            p(10.0, 10.0, 10.0),
        ])?;
        MakePipeShell::new(circle(p(0.0, 0.0, 0.0), Dir3::X, 1.0)?, rail).build(s)
    })?;
    // Open CASCADE: three cylinders and two caps.
    assert!((found.0 - 30.0 * PI).abs() < 1e-6, "{found:?}");
    assert!((found.1 - 194.778_744_519_3).abs() < 1e-5, "{found:?}");
    assert_eq!(found.2, 5);
    Ok(())
}

#[test]
fn rails_with_arcs() -> KernelResult<()> {
    let rail = || Rail::Path {
        start: p(0.0, 0.0, 0.0),
        segments: vec![
            RailSegment::Line {
                end: p(5.0, 0.0, 0.0),
            },
            RailSegment::Arc {
                center: p(5.0, 3.0, 0.0),
                axis: Dir3::Z,
                angle: FRAC_PI_2,
            },
            RailSegment::Line {
                end: p(8.0, 8.0, 0.0),
            },
        ],
    };
    let length = 5.0 + 3.0 * FRAC_PI_2 + 5.0;
    let round =
        measure(|s| MakePipeShell::new(circle(p(0.0, 0.0, 0.0), Dir3::X, 1.0)?, rail()).build(s))?;
    close(round, PI * length, TAU * length + 2.0 * PI, 5);
    let square = measure(|s| {
        let profile = Profile::polygon(&[
            p(0.0, -0.5, -0.5),
            p(0.0, 0.5, -0.5),
            p(0.0, 0.5, 0.5),
            p(0.0, -0.5, 0.5),
        ])?;
        MakePipeShell::new(profile, rail()).build(s)
    })?;
    close(square, length, 4.0 * length + 2.0, 14);
    Ok(())
}

#[test]
fn self_intersecting_sweeps_are_refused() {
    let tight = |radius: f64| {
        measure(|s| {
            let rail = Rail::Path {
                start: p(0.0, 0.0, 0.0),
                segments: vec![RailSegment::Arc {
                    center: p(0.0, radius, 0.0),
                    axis: Dir3::Z,
                    angle: PI,
                }],
            };
            MakePipeShell::new(circle(p(0.0, 0.0, 0.0), Dir3::X, 1.0)?, rail).build(s)
        })
    };
    assert!(tight(2.0).is_ok());
    assert!(tight(0.5).is_err());
    // A rail that runs back through the pipe.
    let crossing = measure(|s| {
        let rail = Rail::polyline(&[
            p(0.0, 0.0, 0.0),
            p(10.0, 0.0, 0.0),
            p(10.0, 5.0, 0.0),
            p(5.0, 5.0, 0.0),
            p(5.0, -5.0, 0.0),
        ])?;
        MakePipeShell::new(circle(p(0.0, 0.0, 0.0), Dir3::X, 1.0)?, rail).build(s)
    });
    assert!(crossing.is_err(), "{crossing:?}");
}

fn spline_rail() -> KernelResult<Rail> {
    let poles = vec![
        p(0.0, 0.0, 0.0),
        p(10.0, 0.0, 0.0),
        p(10.0, 10.0, 0.0),
        p(20.0, 10.0, 5.0),
        p(25.0, 0.0, 10.0),
    ];
    Ok(Rail::Spline(BSplineCurve3d::clamped_uniform(3, poles)?))
}

fn placed(profile: Profile) -> KernelResult<Profile> {
    let rail = spline_rail()?;
    profile.transformed(&rail.placement(p(0.0, 0.0, 0.0), 0.0)?)
}

#[test]
fn spline_pipes_keep_area_times_length() -> KernelResult<()> {
    // Length of the rail, integrated independently.
    let length = 34.873_643_321;
    let mut store = BRepStore::new();
    let out = MakePipeShell::new(
        placed(circle(p(0.0, 0.0, 0.0), Dir3::Z, 1.0)?)?,
        spline_rail()?,
    )
    .build(&mut store)?;
    assert!(out.deviation > 0.0 && out.deviation <= 1e-6, "{out:?}");
    let (volume, _, faces) = fast(&store, &out)?;
    assert_eq!(faces, 3);
    assert!(
        (volume - PI * length).abs() < 1e-6 * PI * length,
        "{volume}"
    );
    Ok(())
}

#[test]
fn spline_pipe_of_an_off_centre_triangle() -> KernelResult<()> {
    let triangle = Profile::polygon(&[p(-1.0, -1.0, 0.0), p(1.0, -1.0, 0.0), p(0.0, 1.5, 0.0)])?;
    let mut store = BRepStore::new();
    let out = MakePipeShell::new(placed(triangle)?, spline_rail()?).build(&mut store)?;
    let found = fast(&store, &out)?;
    // Area times length less the bending moment of the off-centre section,
    // integrated independently. Open CASCADE's approximation gives 87.48871.
    let volume = 87.484_963_734;
    assert!((found.0 - volume).abs() < 1e-7 * volume, "{found:?}");
    assert!(
        (found.1 - 263.036_624_715_3).abs() < 1e-4 * found.1,
        "{found:?}"
    );
    assert_eq!(found.2, 5);
    Ok(())
}
