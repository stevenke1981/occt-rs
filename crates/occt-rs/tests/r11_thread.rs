//! The M3 threads of Forma 3D's enclosure hardware.

use std::f64::consts::TAU;

use occt_rs::bo::{BooleanOp, boolean_solids_exact, exact_solid_measure};
use occt_rs::core::KernelResult;
use occt_rs::math::{Ax1, Ax3, Dir3, Point3, Tolerance};
use occt_rs::prim::{MakeCylinder, MakeThread, Profile, SweptSolid};
use occt_rs::topo::{BRepStore, SolidId, validate_solid};

/// Trapezoid from radius 1.16 to `crest`, as in `cad_enclosure.helix`.
fn thread(
    z: f64,
    turns: f64,
    internal: bool,
    store: &mut BRepStore,
    face_turns: f64,
) -> KernelResult<SweptSolid> {
    let (crest, half, flat) = if internal {
        (1.57, 0.233, 0.095)
    } else {
        (1.48, 0.19, 0.042)
    };
    let p = |x: f64, z: f64| Point3::new(x, 0.0, z);
    let profile = Profile::polygon(&[
        p(1.16, z - half),
        p(crest, z - flat),
        p(crest, z + flat),
        p(1.16, z + half),
    ])?;
    let axis = Ax1 {
        origin: Point3::ORIGIN,
        direction: Dir3::Z,
    };
    MakeThread::new(profile, axis, 0.5, turns)
        .face_turns(face_turns)
        .build(store)
}

/// Pappus: meridian area times the path of its centroid.
fn volume(turns: f64, internal: bool) -> f64 {
    let (crest, half, flat) = if internal {
        (1.57, 0.233, 0.095)
    } else {
        (1.48, 0.19, 0.042)
    };
    let height: f64 = crest - 1.16;
    let area = height * (half + flat);
    let centroid = 1.16 + height * (half + 2.0 * flat) / (3.0 * (half + flat));
    area * TAU * centroid * turns
}

#[test]
fn thread_volume_follows_pappus() -> KernelResult<()> {
    for internal in [false, true] {
        let mut store = BRepStore::new();
        let out = thread(-2.95, 1.5, internal, &mut store, 64.0)?;
        assert!(out.deviation <= 1e-7, "{out:?}");
        let report = validate_solid(&store, out.solid)?;
        assert!(report.is_closed_manifold);
        assert_eq!(report.face_count, 6);
        let [found, _] = exact_solid_measure(&store, out.solid)?;
        let expected = volume(1.5, internal);
        assert!(
            (found - expected).abs() < 1e-6 * expected,
            "{found} {expected}"
        );
    }
    Ok(())
}

#[test]
fn threads_longer_than_one_face() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let out = thread(0.0, 4.5, false, &mut store, 1.0)?;
    let report = validate_solid(&store, out.solid)?;
    assert!(report.is_closed_manifold);
    assert_eq!(report.face_count, 4 * 5 + 2);
    Ok(())
}

#[test]
fn overlapping_and_folded_threads_are_refused() {
    let p = |x: f64, z: f64| Point3::new(x, 0.0, z);
    let axis = Ax1 {
        origin: Point3::ORIGIN,
        direction: Dir3::Z,
    };
    let build = |points: [Point3; 4], pitch: f64| {
        let mut store = BRepStore::new();
        Profile::polygon(&points).and_then(|profile| {
            MakeThread::new(profile, axis, pitch, 3.0)
                .build(&mut store)
                .map(|out| out.solid)
        })
    };
    let wide = [p(1.0, 0.0), p(2.0, 0.0), p(2.0, 0.6), p(1.0, 0.6)];
    assert!(build(wide, 0.5).is_err());
    assert!(build(wide, 1.0).is_ok());
    let across = [p(-1.0, 0.0), p(2.0, 0.0), p(2.0, 0.1), p(-1.0, 0.1)];
    assert!(build(across, 0.5).is_err());
}

fn cylinder(store: &mut BRepStore, z: f64, radius: f64, height: f64) -> KernelResult<SolidId> {
    let frame = Ax3 {
        origin: Point3::new(0.0, 0.0, z),
        x_dir: Dir3::X,
        y_dir: Dir3::Y,
        z_dir: Dir3::Z,
    };
    MakeCylinder::new(frame, radius, height).build(store)
}

fn boolean(
    store: &mut BRepStore,
    a: SolidId,
    b: SolidId,
    op: BooleanOp,
) -> KernelResult<(SolidId, f64)> {
    let out = boolean_solids_exact(store, a, b, op, Tolerance::STANDARD)?;
    assert_eq!(out.len(), 1);
    assert!(validate_solid(store, out[0])?.is_closed_manifold);
    let [volume, _] = exact_solid_measure(store, out[0])?;
    Ok((out[0], volume))
}

/// The screw and the threaded post; run with `--release -- --ignored`.
#[test]
#[ignore = "about half a minute of exact booleans in release"]
fn threads_fuse_and_cut_with_the_shaft() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let ridge = thread(-2.95, 4.5, false, &mut store, 1.0)?.solid;
    let shaft = cylinder(&mut store, -3.2, 1.23, 5.2)?;
    let (_, screw) = boolean(&mut store, shaft, ridge, BooleanOp::Fuse)?;
    // Open CASCADE, whose sweep approximates the helix to about 1e-5.
    let expected = 26.593_080_815_9;
    assert!((screw - expected).abs() < 2e-5 * expected, "{screw}");

    let groove = thread(-3.45, 6.0, true, &mut store, 1.0)?.solid;
    let outer = cylinder(&mut store, -4.0, 2.52, 3.2)?;
    let bore = cylinder(&mut store, -4.2, 1.31, 4.0)?;
    let (tube, _) = boolean(&mut store, outer, bore, BooleanOp::Cut)?;
    let (_, post) = boolean(&mut store, tube, groove, BooleanOp::Cut)?;
    let expected = 43.162_186_348_0;
    assert!((post - expected).abs() < 2e-5 * expected, "{post}");
    Ok(())
}
