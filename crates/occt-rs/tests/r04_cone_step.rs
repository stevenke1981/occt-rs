//! A cone that narrows along its axis must export with a positive semi-angle:
//! Open CASCADE reads a negative one as a different solid.
use occt_rs::{
    bo::exact_solid_measure,
    core::KernelResult,
    io::{read_step_solids, write_step_solids},
    math::Ax3,
    prim::MakeCone,
    topo::{BRepStore, validate_solid},
};
use std::f64::consts::PI;

#[test]
fn narrowing_cone_exports_a_positive_semi_angle() -> KernelResult<()> {
    for (bottom, top) in [(3.0_f64, 1.0_f64), (1.0, 3.0)] {
        let mut s = BRepStore::new();
        let cone = MakeCone::new(Ax3::STANDARD, bottom, top, 6.0).build(&mut s)?;
        let text = write_step_solids(&s, &[cone], "cone")?;
        let line = text
            .lines()
            .find(|l| l.contains("CONICAL_SURFACE("))
            .unwrap_or_default();
        let angle = line
            .trim_end_matches(");")
            .rsplit(',')
            .next()
            .and_then(|x| x.parse::<f64>().ok());
        assert!(angle.is_some_and(|a| a > 0.0), "{line}");

        let mut back = BRepStore::new();
        let ids = read_step_solids(&text, &mut back)?;
        assert_eq!(ids.len(), 1);
        assert!(validate_solid(&back, ids[0])?.is_closed_manifold);
        let [volume, area] = exact_solid_measure(&back, ids[0])?;
        let slant = (bottom - top).hypot(6.0);
        let expected = 2.0 * PI * (bottom * bottom + bottom * top + top * top);
        assert!((volume - expected).abs() < 1e-9, "{volume} != {expected}");
        let surface = PI * ((bottom + top) * slant + bottom * bottom + top * top);
        assert!((area - surface).abs() < 1e-9, "{area} != {surface}");
    }
    Ok(())
}
