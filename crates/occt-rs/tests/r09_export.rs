//! Exchange files of Boolean results that another kernel once misread.
use occt_rs::{
    BooleanOp,
    bo::exact_solid_measure,
    boolean_solids_exact,
    core::KernelResult,
    io::{read_step_shapes, write_step_solids},
    math::{Point3, Tolerance},
    prim::{MakeBox, MakeSphere},
    topo::BRepStore,
};

/// A hole across the seam of a sphere. Without both p-curves of the seam Open
/// CASCADE can fill in the complement of the face (stress seeds 403 and 519,
/// checked with `scripts/stress_boolean.py`).
#[test]
fn a_hole_across_a_sphere_seam_names_both_sides_of_the_seam() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let ball = MakeSphere::new(Point3::ORIGIN, 3.0).build(&mut s)?;
    let tool = MakeBox::new(Point3::new(1.0, -1.0, -0.5), 4.0, 2.0, 1.0).build(&mut s)?;
    let ids = boolean_solids_exact(&mut s, ball, tool, BooleanOp::Cut, Tolerance::STANDARD)?;
    let text = write_step_solids(&s, &ids, "seam")?;
    assert!(text.contains("SEAM_CURVE"));
    let [volume, area] = exact_solid_measure(&s, ids[0])?;
    let mut back = BRepStore::new();
    let read = read_step_shapes(&text, &mut back)?.solids;
    let [again, again_area] = exact_solid_measure(&back, read[0])?;
    assert!((again - volume).abs() < 1e-6 * volume, "{again} {volume}");
    assert!(
        (again_area - area).abs() < 1e-6 * area,
        "{again_area} {area}"
    );
    Ok(())
}

/// Another ball cuts the seam into two arcs. The one from the south pole starts
/// at three quarters of its circle, where its p-curve must give the latitude
/// itself and not the latitude plus a turn: Open CASCADE read the complement.
#[test]
fn seam_p_curves_give_latitudes_over_the_circle_parameters() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let ball = MakeSphere::new(Point3::ORIGIN, 6.0).build(&mut s)?;
    let tool = MakeSphere::new(Point3::new(5.0, 2.0, 1.0), 4.0).build(&mut s)?;
    let ids = boolean_solids_exact(&mut s, ball, tool, BooleanOp::Cut, Tolerance::STANDARD)?;
    let text = write_step_solids(&s, &ids, "seam")?;
    // Points of the p-curve lines: (longitude, latitude at circle parameter 0).
    let mut latitudes: Vec<f64> = text
        .lines()
        .filter_map(|line| line.split_once("CARTESIAN_POINT('',(")?.1.split_once(")"))
        .filter_map(
            |(inside, _)| match inside.split(',').collect::<Vec<_>>()[..] {
                [_, latitude] => latitude.parse().ok(),
                _ => None,
            },
        )
        .collect();
    latitudes.sort_by(f64::total_cmp);
    latitudes.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
    let turn = std::f64::consts::TAU;
    assert!(
        latitudes.len() == 2 && (latitudes[0] + turn).abs() < 1e-9 && latitudes[1].abs() < 1e-9,
        "{latitudes:?}"
    );
    Ok(())
}
