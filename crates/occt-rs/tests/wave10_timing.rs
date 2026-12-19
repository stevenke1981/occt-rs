//! Manual timings. Run in release mode with --ignored --nocapture.
use occt_rs::{
    BooleanOp, boolean_solids_unified,
    core::KernelResult,
    io::{read_step_solids, write_step_solid},
    math::{Point3, Tolerance},
    prim::MakeBox,
    topo::{BRepStore, SolidId},
};
use std::{hint::black_box, time::Instant};

fn pair(store: &mut BRepStore) -> KernelResult<(SolidId, SolidId)> {
    let a = MakeBox::new(Point3::ORIGIN, 10., 10., 10.).build(store)?;
    let b = MakeBox::new(Point3::new(5., 2., 3.), 10., 6., 12.).build(store)?;
    Ok((a, b))
}

fn measure<T>(name: &str, mut run: impl FnMut() -> KernelResult<T>) -> KernelResult<()> {
    black_box(run()?);
    let mut samples = [0; 21];
    for ns in &mut samples {
        let start = Instant::now();
        for _ in 0..20 {
            black_box(run()?);
        }
        *ns = start.elapsed().as_nanos() / 20;
    }
    samples.sort_unstable();
    println!("{name}: {} ns/op", samples[10]);
    Ok(())
}

#[test]
#[ignore = "manual release timing"]
fn wave10_timings() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let (seed, _) = pair(&mut store)?;
    let text = write_step_solid(&store, seed, "cube")?;
    measure("STEP single box", || {
        read_step_solids(&text, &mut BRepStore::new())
    })?;
    measure("mesh unified cut with construction", || {
        let mut s = BRepStore::new();
        let (a, b) = pair(&mut s)?;
        boolean_solids_unified(
            &mut s,
            a,
            b,
            BooleanOp::Cut,
            Default::default(),
            Tolerance::STANDARD,
        )
    })?;
    measure("exact cut with construction", || {
        let mut s = BRepStore::new();
        let (a, b) = pair(&mut s)?;
        occt_rs::boolean_solids_exact(&mut s, a, b, BooleanOp::Cut, Tolerance::STANDARD)
    })?;
    Ok(())
}
