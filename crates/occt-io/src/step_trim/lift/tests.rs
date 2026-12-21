use super::*;
use occt_core::{RawNurbsCurve3d, RawNurbsSurface};

fn data() -> (NurbsSurfaceData, NurbsCurveData) {
    let knots = [0.; 4].into_iter().chain([1.; 4]).collect::<Vec<_>>();
    let surface = NurbsSurfaceData {
        degree_u: 3,
        degree_v: 3,
        knots_u: knots.clone(),
        knots_v: knots.clone(),
        control_grid: (0..4)
            .map(|u| {
                (0..4)
                    .map(|v| Point3::new(f64::from(u), f64::from(v), f64::from(u * (v - 1)) / 3.0))
                    .collect()
            })
            .collect(),
        weights: (0..4)
            .map(|u| (0..4).map(|v| 0.4 + f64::from(u + v) / 3.0).collect())
            .collect(),
    };
    let uv = NurbsCurveData {
        degree: 3,
        knots,
        control_points: vec![
            Point3::new(0.9, 0.1, 0.0),
            Point3::new(0.8, 0.9, 0.0),
            Point3::new(0.2, 0.8, 0.0),
            Point3::new(0.1, 0.4, 0.0),
        ],
        weights: vec![0.2, 2.0, 0.8, 3.0],
    };
    (surface, uv)
}

#[test]
fn lifts_rational_uv_curve_exactly() {
    let (data, uv_data) = data();
    let surface = RawNurbsSurface::try_new(data.clone()).expect("surface");
    let uv = RawNurbsCurve3d::try_new(uv_data.clone()).expect("curve");
    let spatial_data = curve(&data, &surface, &uv_data, &uv).expect("lift");
    assert_eq!(spatial_data.degree, 18);
    let spatial = RawNurbsCurve3d::try_new(spatial_data).expect("lifted curve");
    for n in 0..=300 {
        let t = f64::from(n) / 300.0;
        let q = uv.point(t);
        assert!((spatial.point(t) - surface.point(q.x, q.y)).norm() < 1e-13);
    }
}

#[test]
fn spatial_trim_cannot_skip_a_narrow_surface_knot_span() {
    let data = NurbsSurfaceData {
        degree_u: 1,
        degree_v: 1,
        knots_u: vec![0.0, 0.0, 0.4, 0.401, 0.402, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_grid: [0.0, 0.4, 0.401, 0.402, 1.0]
            .into_iter()
            .enumerate()
            .map(|(i, x)| {
                [0.0, 1.0]
                    .map(|y| Point3::new(x, y, if i == 2 { 1.0 } else { 0.0 }))
                    .to_vec()
            })
            .collect(),
        weights: vec![vec![1.0; 2]; 5],
    };
    let uv_data = NurbsCurveData {
        degree: 1,
        knots: vec![0.0, 0.0, 0.65, 1.0, 1.0],
        control_points: [0.0, 0.65, 1.0].map(|u| Point3::new(u, 0.5, 0.0)).to_vec(),
        weights: vec![1.0; 3],
    };
    let surface = RawNurbsSurface::try_new(data.clone()).expect("surface");
    let uv = RawNurbsCurve3d::try_new(uv_data.clone()).expect("curve");
    let spatial_data = curve(&data, &surface, &uv_data, &uv).expect("lift");
    let spatial = RawNurbsCurve3d::try_new(spatial_data).expect("lifted curve");
    assert!((spatial.point(0.401).z - 1.0).abs() < 1e-8);
    for i in 0..=100 {
        let t = 0.399 + 0.004 * f64::from(i) / 100.0;
        let q = uv.point(t);
        assert!(
            (spatial.point(t) - surface.point(q.x, q.y)).norm() < 1e-8,
            "{t}"
        );
    }
}

#[test]
#[ignore = "local release timing"]
fn bench_exact_lift() {
    use std::hint::black_box;
    use std::time::Instant;
    let (data, uv) = data();
    let surface = RawNurbsSurface::try_new(data.clone()).expect("surface");
    let grid = SurfaceBezierGrid::from_nurbs(&data).expect("grid");
    let mut timings_old = Vec::new();
    for _ in 0..9 {
        let start = Instant::now();
        for _ in 0..10_000 {
            let _ = black_box(compose(
                black_box(&surface),
                black_box(&data),
                black_box(&uv),
                18,
            ));
        }
        timings_old.push(start.elapsed().as_secs_f64() * 1000.0);
    }
    timings_old.sort_by(f64::total_cmp);
    let weight_scale = uv.weights.iter().copied().fold(0.0_f64, f64::max);
    let sub = subcurve_bezier(&uv, 0.0, 1.0, weight_scale).expect("sub");
    let patch = grid.patch(0, 0);
    let mut timings_cached = Vec::new();
    for _ in 0..9 {
        let start = Instant::now();
        for _ in 0..10_000 {
            let _ = black_box(compose_patch(black_box(patch), black_box(&sub), 18));
        }
        timings_cached.push(start.elapsed().as_secs_f64() * 1000.0);
    }
    timings_cached.sort_by(f64::total_cmp);
    println!(
        "exact lift legacy compose, median ms {:.3}, {:?}",
        timings_old[4], timings_old
    );
    println!(
        "exact lift cached compose_patch, median ms {:.3}, {:?}",
        timings_cached[4], timings_cached
    );
}
