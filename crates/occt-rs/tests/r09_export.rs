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
