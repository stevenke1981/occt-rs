//! Manual release timings for Wave 18: zero-heap `MeshBvh::closest_triangle`
//! and chained non-convex planar BSP booleans.
//! Run with: cargo test -p occt-rs --release --test wave18_timing -- --ignored --nocapture
use occt_rs::{
    BooleanOp::{Cut, Fuse},
    boolean_solids_exact,
    core::{KernelResult, TessellationParams},
    math::{Ax1, Point3, Tolerance, Trsf, Vec3},
    mesh::MeshBvh,
    prim::{MakeBox, MakeSphere},
    tessellate_solid,
    topo::BRepStore,
    transform_solid,
};
use std::{f64::consts::FRAC_PI_4, hint::black_box, time::Instant};

#[test]
#[ignore = "manual release timing"]
fn bvh_and_non_convex_bsp_timings() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let sphere = MakeSphere::new(Point3::ORIGIN, 5.).build(&mut s)?;
    let mesh = tessellate_solid(
        &s,
        sphere,
        TessellationParams {
            min_subdivisions: 48,
            max_subdivisions: 64,
            ..Default::default()
        },
    )?;
    let bvh = MeshBvh::build(&mesh);
    let q = Point3::new(6.2, 1.5, -2.3);
    black_box(bvh.closest_triangle(q));
    let mut samples = [0u128; 21];
    for slot in &mut samples {
        let start = Instant::now();
        for _ in 0..500 {
            black_box(bvh.closest_triangle(q));
        }
        *slot = start.elapsed().as_nanos() / 500;
    }
    samples.sort_unstable();
    println!(
        "MeshBvh::closest_triangle ({} tris): {} ns/query",
        mesh.triangle_count(),
        samples[10]
    );

    let run_chain = || -> KernelResult<usize> {
        let mut st = BRepStore::new();
        let a = MakeBox::new(Point3::ORIGIN, 4., 4., 4.).build(&mut st)?;
        let br = MakeBox::new(Point3::new(-2., -2., 0.), 4., 4., 4.).build(&mut st)?;
        let b = transform_solid(
            &mut st,
            br,
            &Trsf::translation(Vec3::new(2., 2., 0.)).compose(&Trsf::rotation(Ax1::OZ, FRAC_PI_4)),
        )?;
        let star = boolean_solids_exact(&mut st, a, b, Fuse, Tolerance::STANDARD)?;
        let half_c = MakeBox::new(Point3::new(-5., -5., 2.), 10., 10., 10.).build(&mut st)?;
        let half = boolean_solids_exact(&mut st, star[0], half_c, Cut, Tolerance::STANDARD)?;
        let ob_r = MakeBox::new(Point3::new(0., -10., -10.), 20., 20., 20.).build(&mut st)?;
        let ob = transform_solid(
            &mut st,
            ob_r,
            &Trsf::translation(Vec3::new(2., 2., 0.)).compose(&Trsf::rotation(Ax1::OZ, 0.5)),
        )?;
        let qres = boolean_solids_exact(&mut st, half[0], ob, Cut, Tolerance::STANDARD)?;
        Ok(qres.len())
    };
    black_box(run_chain()?);
    let mut bsp_samples = [0u128; 21];
    for slot in &mut bsp_samples {
        let start = Instant::now();
        for _ in 0..5 {
            black_box(run_chain()?);
        }
        *slot = start.elapsed().as_nanos() / 5;
    }
    bsp_samples.sort_unstable();
    println!(
        "chained oblique Fuse->Cut->Cut (3 exact booleans): {} us/op",
        bsp_samples[10] / 1000
    );
    Ok(())
}
