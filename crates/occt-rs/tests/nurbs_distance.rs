use occt_rs::{
    core::Surface,
    geom::{BSplineSurface, SurfaceClosestPair, closest_bspline_surfaces},
    math::{Point3, Vec3},
    mesh::{SurfaceTessellator, min_distance_between_meshes},
};

fn plane(p: Point3, u: Vec3, v: Vec3) -> BSplineSurface {
    let grid = vec![vec![p, p + v], vec![p + u, p + u + v]];
    BSplineSurface::new(
        1,
        1,
        vec![-2.0, -2.0, 3.0, 3.0],
        vec![2.0, 2.0, 5.0, 5.0],
        grid,
        vec![vec![1.0, 1.0]; 2],
    )
    .unwrap_or_else(|error| panic!("{error}"))
}

fn rational_pair() -> (BSplineSurface, BSplineSurface) {
    let curve = [(1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
    let cylinder = BSplineSurface::new(
        2,
        1,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        curve
            .map(|(x, y)| vec![Point3::new(x, y, 0.0), Point3::new(x, y, 1.0)])
            .to_vec(),
        vec![
            vec![1.0; 2],
            vec![std::f64::consts::FRAC_1_SQRT_2; 2],
            vec![1.0; 2],
        ],
    )
    .unwrap_or_else(|error| panic!("{error}"));
    let p = cylinder.point(0.37, 0.42);
    let radial = Vec3::new(p.x, p.y, 0.0);
    let tangent = Vec3::new(-p.y, p.x, 0.0);
    let b = plane(
        p + radial * 0.3 - tangent * 0.13,
        tangent * 0.29,
        Vec3::Z * 0.19,
    );
    (cylinder, b)
}

fn check_pair(a: &BSplineSurface, b: &BSplineSurface, result: SurfaceClosestPair, expected: f64) {
    let SurfaceClosestPair {
        a: p,
        b: q,
        uv_a: [u, v],
        uv_b: [r, s],
        distance,
    } = result;
    assert!((distance - expected).abs() < 1e-11, "{result:?}");
    assert!(p.distance(a.point(u, v)) < 1e-13);
    assert!(q.distance(b.point(r, s)) < 1e-13);
    assert!((p.distance(q) - distance).abs() < 1e-13);
}

#[test]
fn closest_patch_pair_refines_rational_surface_in_native_domains() {
    let (a, b) = rational_pair();
    let result = closest_bspline_surfaces(&a, &b).expect("rational case");
    assert!((result.uv_a[0] - 0.37).abs() < 1e-7, "{result:?}");
    assert!(
        (result.uv_b[0] - (-2.0 + 5.0 * 0.13 / 0.29)).abs() < 1e-7,
        "{result:?}"
    );
    check_pair(&a, &b, result, 0.3);
    check_pair(
        &b,
        &a,
        closest_bspline_surfaces(&b, &a).expect("reverse order"),
        0.3,
    );
}

#[test]
fn closest_pair_respects_corners_edges_and_crossing_interiors() {
    let a = plane(Point3::ORIGIN, Vec3::X, Vec3::Y);
    let b = plane(Point3::new(2.5, 1.5, 0.3), Vec3::Y, Vec3::Z);
    let result = closest_bspline_surfaces(&a, &b).expect("corners");
    check_pair(&a, &b, result, 2.59_f64.sqrt());
    assert_eq!(result.uv_a, [3.0, 5.0]);
    assert_eq!(result.uv_b, [-2.0, 2.0]);

    let b = plane(Point3::new(1.6, 0.12, -0.25), Vec3::Y * 0.34, Vec3::Z);
    let result = closest_bspline_surfaces(&a, &b).expect("edges");
    check_pair(&a, &b, result, 0.6);
    assert_eq!(result.uv_a[0], 3.0);
    assert!((result.uv_b[1] - 2.75).abs() < 1e-7);

    let b = plane(Point3::new(0.7, 0.11, -0.39), Vec3::Y * 0.74, Vec3::Z);
    check_pair(
        &a,
        &b,
        closest_bspline_surfaces(&a, &b).expect("crossing"),
        0.0,
    );
}

#[test]
fn closest_pair_can_land_on_an_interior_knot_crease() {
    let a = BSplineSurface::new(
        1,
        1,
        vec![0.0, 0.0, 0.173, 1.0, 1.0],
        vec![0.0, 0.0, 1.0, 1.0],
        [(0.0, 1.0), (0.173, 0.0), (1.0, 1.0)]
            .map(|(x, z)| vec![Point3::new(x, 0.0, z), Point3::new(x, 1.0, z)])
            .to_vec(),
        vec![vec![1.0; 2]; 3],
    )
    .expect("crease surface");
    let b = plane(Point3::new(0.11, 0.15, -1.0), Vec3::X * 0.54, Vec3::Y * 0.4);
    let result = closest_bspline_surfaces(&a, &b).expect("crease");
    check_pair(&a, &b, result, 1.0);
    assert!((result.uv_a[0] - 0.173).abs() < 1e-11, "{result:?}");
}

#[test]
fn closest_pair_resolves_crossing_with_unequal_tangent_scales() {
    let a = plane(Point3::ORIGIN, Vec3::X * 1e8, Vec3::Y);
    let b = plane(Point3::new(0.0, 0.37, -0.39), Vec3::X * 1e8, Vec3::Z);
    let forward = closest_bspline_surfaces(&a, &b).expect("crossing");
    check_pair(&a, &b, forward, 0.0);
    assert!((forward.uv_a[1] - (2.0 + 3.0 * 0.37)).abs() < 1e-10);
    assert!((forward.uv_b[1] - (2.0 + 3.0 * 0.39)).abs() < 1e-10);

    let reverse = closest_bspline_surfaces(&b, &a).expect("reversed crossing");
    check_pair(&b, &a, reverse, 0.0);
    assert!((reverse.uv_a[1] - (2.0 + 3.0 * 0.39)).abs() < 1e-10);
    assert!((reverse.uv_b[1] - (2.0 + 3.0 * 0.37)).abs() < 1e-10);
}

#[test]
#[ignore = "release timing; run with --release -- --ignored --nocapture"]
fn benchmark_cached_mesh_and_analytic_nurbs_distance() {
    use std::{hint::black_box, time::Instant};

    const COUNT: u32 = 100;
    let (a, b) = rational_pair();
    for divisions in [4, 32] {
        let ma = SurfaceTessellator::tessellate_surface_with_subdivisions(
            &a, false, divisions, divisions,
        )
        .expect("mesh a");
        let mb = SurfaceTessellator::tessellate_surface_with_subdivisions(
            &b, false, divisions, divisions,
        )
        .expect("mesh b");
        let baseline = min_distance_between_meshes(&ma, &mb).expect("baseline");
        let exact_case = closest_bspline_surfaces(&a, &b).expect("analytic");
        let start = Instant::now();
        for _ in 0..COUNT {
            black_box(
                min_distance_between_meshes(black_box(&ma), black_box(&mb)).expect("mesh query"),
            );
        }
        let mesh_us = start.elapsed().as_secs_f64() * 1e6 / f64::from(COUNT);
        let start = Instant::now();
        for _ in 0..COUNT {
            black_box(
                closest_bspline_surfaces(black_box(&a), black_box(&b)).expect("analytic query"),
            );
        }
        let analytic_us = start.elapsed().as_secs_f64() * 1e6 / f64::from(COUNT);
        println!(
            "{COUNT} queries, {divisions} divisions per axis. mesh {mesh_us:.2} us, analytic {analytic_us:.2} us, expected 0.3, mesh {:.12}, analytic {:.12}",
            baseline.2, exact_case.distance,
        );
    }
}
