//! Manual timings. Run in release mode with --ignored --nocapture.
use occt_rs::{
    BooleanOp, boolean_solids_unified,
    core::KernelResult,
    io::{read_step_solids, write_step_solid},
    math::{Point3, Tolerance, Trsf, Vec3},
    prim::MakeBox,
    topo::{BRepStore, SolidId},
    transform_solid,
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

/// Builds two offset 12-step rectilinear combs yielding 49 x 49 x 27 = 64,827 cells
/// (98.9% of the 65,536-cell cap in `exact/orthogonal.rs`).
fn build_staircase_pair(store: &mut BRepStore) -> KernelResult<(SolidId, SolidId)> {
    let build_comb = |store: &mut BRepStore, offset: Vec3, steps: usize| -> KernelResult<SolidId> {
        let base =
            MakeBox::new(Point3::ORIGIN, steps as f64 * 2., steps as f64 * 2., 2.).build(store)?;
        let mut acc = base;
        for i in 0..steps {
            let tooth = MakeBox::new(
                Point3::new(i as f64 * 2., i as f64 * 2., 2.),
                1.,
                1.,
                1. + i as f64,
            )
            .build(store)?;
            let next = occt_rs::boolean_solids_exact(
                store,
                acc,
                tooth,
                BooleanOp::Fuse,
                Tolerance::STANDARD,
            )?;
            acc = next[0];
        }
        transform_solid(store, acc, &Trsf::translation(offset))
    };
    let a = build_comb(store, Vec3::ZERO, 12)?;
    let b = build_comb(store, Vec3::new(0.5, 0.5, 0.5), 12)?;
    Ok((a, b))
}

#[test]
#[ignore = "manual release timing"]
fn wave10_timings() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let (seed, _) = pair(&mut store)?;
    let text_16 = write_step_solid(&store, seed, "cube")?;
    // Compare exact same parser against a shorter 15-digit-rounded representation
    // to separate input byte-length cost from parser overhead.
    let text_15 = text_16.replace("0000000000000000E", "000000000000000E");
    println!(
        "STEP single box bytes: 16-digit={} vs 15-digit={}",
        text_16.len(),
        text_15.len()
    );
    measure("STEP single box (16-digit fixed text)", || {
        read_step_solids(&text_16, &mut BRepStore::new())
    })?;
    measure("STEP single box (15-digit fixed text)", || {
        read_step_solids(&text_15, &mut BRepStore::new())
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

#[test]
#[ignore = "manual release timing"]
fn wave10_orthogonal_large_grid_timing() -> KernelResult<()> {
    let mut store = BRepStore::new();
    let (a, b) = build_staircase_pair(&mut store)?;
    let start = Instant::now();
    let res = occt_rs::boolean_solids_exact(&mut store, a, b, BooleanOp::Cut, Tolerance::STANDARD)?;
    let elapsed = start.elapsed();
    let face_count = res
        .iter()
        .map(|&id| store.solid_faces(id).map_or(0, |f| f.len()))
        .sum::<usize>();
    println!(
        "orthogonal staircase cut (12-step x 2 shifted, 64,827 cells): {} solids, {} faces, {:.2} ms",
        res.len(),
        face_count,
        elapsed.as_secs_f64() * 1000.0
    );
    Ok(())
}
