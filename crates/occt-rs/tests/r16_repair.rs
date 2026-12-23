//! Repair of imperfect files. Every file was written by Open CASCADE and then
//! disturbed (`scripts/repair_cases.py`); `scripts/oracle_repair.py` compares
//! more of them with Open CASCADE's own repair.

use occt_rs::core::KernelResult;
use occt_rs::exchange::{self, Format, RepairReport, ShapeSet};
use occt_rs::io::StepProtocol;

/// Volume of the 10 x 6 x 4 box with all edges rounded by 0.75.
const FILLETED: f64 = 230.907_906_816_13;
/// The same box with a hole of radius 1.5.
const DRILLED: f64 = 240.0 - 9.0 * std::f64::consts::PI;

fn repaired(text: &str, tolerance: f64) -> KernelResult<(ShapeSet, RepairReport)> {
    let mut set = exchange::load_bytes(text.as_bytes(), None)?;
    let report = exchange::repair(&mut set, tolerance)?;
    Ok((set, report))
}

/// Writes the repaired solid, reads it back and returns its volume.
fn volume_after_writing(set: &mut ShapeSet) -> KernelResult<f64> {
    let parts = 0..set.parts.len();
    let text = exchange::write_shapes(set, parts, Format::Step, StepProtocol::Ap214)?;
    let mut again = exchange::load_bytes(text.as_bytes(), None)?;
    let found = exchange::report(&mut again)?;
    assert!(found.valid);
    assert_eq!(found.solids, 1);
    Ok(found.volume)
}

#[test]
fn rounded_box_with_gaps_at_the_sphere_poles_closes() -> KernelResult<()> {
    let cases = [
        (include_str!("r16_data/fillets_gap_1e-7.step"), 1e-7),
        (include_str!("r16_data/gap_fillets.step"), 1e-4),
    ];
    for (text, gap) in cases {
        let (mut set, report) = repaired(text, 1e-3)?;
        assert!(report.closed && report.solids == 1, "{report:?}");
        assert!(report.max_movement <= gap);
        // The surface area times the gap.
        let volume = volume_after_writing(&mut set)?;
        assert!((volume - FILLETED).abs() < 222.0 * gap + 1e-6, "{volume}");
    }
    Ok(())
}

#[test]
fn edges_split_differently_on_both_sides_are_shared() -> KernelResult<()> {
    // One edge cut at 3 and 7, and one at 4.999 and 5.002: the latter's
    // vertices are welded, which needs no cut.
    let cases = [
        (include_str!("r16_data/gap_1e-3_splits.step"), 1e-3, true),
        (include_str!("r16_data/gap_1e-2_splits.step"), 1e-2, false),
    ];
    for (text, gap, cut) in cases {
        let (mut set, report) = repaired(text, 5.0 * gap)?;
        assert!(report.closed && report.solids == 1, "{report:?}");
        assert_eq!(report.split_edges > 0, cut, "{report:?}");
        assert!(report.max_movement <= 5.0 * gap);
        let volume = volume_after_writing(&mut set)?;
        assert!((volume - 240.0).abs() < 248.0 * gap, "{volume}");
    }
    Ok(())
}

#[test]
fn missing_seams_and_reversed_loops_are_restored() -> KernelResult<()> {
    let (mut set, report) = repaired(include_str!("r16_data/no_seam_hole.step"), 1e-4)?;
    assert_eq!(report.added_seams, 1);
    assert!((volume_after_writing(&mut set)? - DRILLED).abs() < 1e-6);
    let (mut set, report) = repaired(include_str!("r16_data/reversed_hole_loop.step"), 1e-4)?;
    assert_eq!(report.reversed_loops, 1);
    assert!((volume_after_writing(&mut set)? - DRILLED).abs() < 1e-6);
    Ok(())
}

#[test]
fn what_cannot_be_closed_is_reported() -> KernelResult<()> {
    let (_, report) = repaired(include_str!("r16_data/missing_face.step"), 1e-4)?;
    assert!(!report.closed && report.solids == 0 && report.open_shells == 1);
    assert_eq!(report.free_boundaries.len(), 1);
    let hole = &report.free_boundaries[0];
    assert!(hole.closed && hole.edges == 4);
    Ok(())
}

#[test]
fn overlapping_faces_are_refused_and_leave_the_set_unchanged() -> KernelResult<()> {
    let text = include_str!("r16_data/overlapping_face.step");
    let mut set = exchange::load_bytes(text.as_bytes(), None)?;
    let before = set.parts.len();
    let Err(error) = exchange::repair(&mut set, 1e-3) else {
        panic!("overlapping faces were accepted");
    };
    assert!(error.to_string().contains("overlap"), "{error}");
    assert_eq!(set.parts.len(), before);
    Ok(())
}
