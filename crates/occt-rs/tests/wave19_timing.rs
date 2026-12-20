//! Manual release timings for Wave 19: bounded BVH contact checks (`intersects_ball`),
//! pruned `min_distance_between_meshes`, and exact unequal-radius tee vs mesh CSG.
//! Run with: cargo test -p occt-rs --release --test wave19_timing -- --ignored --nocapture
use occt_rs::{
    BooleanOp::Common,
    boolean_solids_exact, boolean_solids_unified,
    core::{KernelResult, TessellationParams},
    math::{Ax3, Dir3, Point3, Tolerance, Trsf, Vec3},
    mesh::{MeshBvh, min_distance_between_meshes},
    prim::{MakeCylinder, MakeSphere},
    tessellate_solid,
    topo::BRepStore,
    transform_solid,
};
use std::{hint::black_box, time::Instant};

#[test]
#[ignore = "manual release timing"]
fn bvh_contact_and_tee_timings() -> KernelResult<()> {
    let mut s = BRepStore::new();
    let sphere = MakeSphere::new(Point3::ORIGIN, 5.).build(&mut s)?;
    let params = TessellationParams {
        min_subdivisions: 48,
        max_subdivisions: 64,
        ..Default::default()
    };
    let mesh = tessellate_solid(&s, sphere, params)?;
    let bvh = MeshBvh::build(&mesh);
    let q = Point3::new(6.2, 1.5, -2.3);
    black_box(bvh.intersects_ball(q, 2.0));
    black_box(bvh.intersects_ball(q, 1.0));
    let mut hit_samples = [0u128; 21];
    let mut miss_samples = [0u128; 21];
    for (samples, radius) in [(&mut hit_samples, 2.0), (&mut miss_samples, 1.0)] {
        for slot in samples.iter_mut() {
            let start = Instant::now();
            for _ in 0..1000 {
                black_box(bvh.intersects_ball(q, radius));
            }
            *slot = start.elapsed().as_nanos() / 1000;
        }
        samples.sort_unstable();
    }
    println!(
        "MeshBvh::intersects_ball ({} tris): hit={} ns/query, miss={} ns/query",
        mesh.triangle_count(),
        hit_samples[10],
        miss_samples[10]
    );

    let sa = MakeSphere::new(Point3::ORIGIN, 2.0).build(&mut s)?;
    let sb = MakeSphere::new(Point3::new(7., 0., 0.), 1.5).build(&mut s)?;
    let mp = TessellationParams {
        min_subdivisions: 24,
        max_subdivisions: 32,
        ..Default::default()
    };
    let (ma, mb) = (tessellate_solid(&s, sa, mp)?, tessellate_solid(&s, sb, mp)?);
    let start = Instant::now();
    let (_, _, dist) = min_distance_between_meshes(&ma, &mb).expect("min dist");
    println!(
        "min_distance_between_meshes ({}x{} tris): {:.2} ms (dist={dist:.4})",
        ma.triangle_count(),
        mb.triangle_count(),
        start.elapsed().as_secs_f64() * 1e3
    );

    let make_tee = |st: &mut BRepStore| -> KernelResult<_> {
        let big_raw = MakeCylinder::new(Ax3::STANDARD, 3.0, 14.0).build(st)?;
        let big = transform_solid(st, big_raw, &Trsf::translation(Vec3::new(0., 0., -7.)))?;
        let xf =
            Ax3::try_from_origin_z_x(Point3::new(-7., 0., 0.), Dir3::X, Dir3::Y).expect("x frame");
        let small = MakeCylinder::new(xf, 1.5, 14.0).build(st)?;
        Ok((big, small))
    };
    let mut exact_samples = [0u128; 21];
    for slot in &mut exact_samples {
        let mut st = BRepStore::new();
        let (big, small) = make_tee(&mut st)?;
        let t = Instant::now();
        black_box(boolean_solids_exact(
            &mut st,
            big,
            small,
            Common,
            Tolerance::STANDARD,
        )?);
        *slot = t.elapsed().as_nanos();
    }
    exact_samples.sort_unstable();
    let mut st = BRepStore::new();
    let (big, small) = make_tee(&mut st)?;
    let t_mesh = Instant::now();
    black_box(boolean_solids_unified(
        &mut st,
        big,
        small,
        Common,
        TessellationParams {
            min_subdivisions: 32,
            max_subdivisions: 64,
            ..Default::default()
        },
        Tolerance::STANDARD,
    )?);
    println!(
        "unequal-radius tee Common: exact={} us/op, mesh unified={:.2} ms",
        exact_samples[10] / 1000,
        t_mesh.elapsed().as_secs_f64() * 1e3
    );
    Ok(())
}
