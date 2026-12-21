use occt_core::uv_polygon::UvPolygon;
use occt_core::{KernelResult, Surface};
use occt_geom::{
    BSplineSurface, BezierFace, BezierTrim, closest_bezier_faces, closest_trimmed_bezier_surfaces,
};
use occt_math::Point3;

fn patch(f: impl Fn(usize, usize) -> (Point3, f64)) -> KernelResult<BSplineSurface> {
    let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let controls: Vec<Vec<_>> = (0..4).map(|u| (0..4).map(|v| f(u, v)).collect()).collect();
    BSplineSurface::new(
        3,
        3,
        knots.clone(),
        knots,
        controls
            .iter()
            .map(|row| row.iter().map(|(p, _)| *p).collect())
            .collect(),
        controls
            .iter()
            .map(|row| row.iter().map(|(_, w)| *w).collect())
            .collect(),
    )
}

#[test]
fn rational_anisotropic_hole_rim_witness_is_feasible_in_both_orders() {
    let a = patch(|u, v| {
        (
            Point3::new(u as f64 / 3.0, 1e5 * v as f64 / 3.0, 0.0),
            1.0 + v as f64 / 3.0,
        )
    })
    .expect("valid unit-domain cubic patch");
    let b = patch(|u, v| {
        (
            Point3::new(
                0.38 + 0.04 * u as f64 / 3.0,
                4e4 + 1e4 * v as f64 / 3.0,
                0.4,
            ),
            1.0,
        )
    })
    .expect("valid unit-domain cubic patch");
    let a_trim = BezierTrim {
        domain: [0.1, 0.1, 0.9, 0.9],
        hole: Some([0.2, 0.2, 0.7, 0.8]),
    };
    let b_trim = BezierTrim::default();
    let expected = 0.18_f64.hypot(0.4);
    for swap in [false, true] {
        let [first, second] = if swap {
            [(&b, b_trim), (&a, a_trim)]
        } else {
            [(&a, a_trim), (&b, b_trim)]
        };
        let bounded =
            closest_trimmed_bezier_surfaces(first, second, 1e-6, 8192).expect("bounded distance");
        assert!(bounded.converged, "{bounded:?}");
        assert!(!bounded.budget_exhausted, "{bounded:?}");
        assert!(
            bounded.lower <= expected && expected <= bounded.upper,
            "{bounded:?}"
        );
        assert!(bounded.upper - bounded.lower <= bounded.tolerance);
        let witness = bounded.witness;
        let [uv_a, uv_b] = if swap {
            [witness.uv_b, witness.uv_a]
        } else {
            [witness.uv_a, witness.uv_b]
        };
        assert_eq!(uv_a[0], 0.2, "{bounded:?}");
        assert!((0.2..=0.8).contains(&uv_a[1]));
        assert!(uv_b[0].abs() < 1e-8, "{bounded:?}");
        assert_eq!(first.0.point(witness.uv_a[0], witness.uv_a[1]), witness.a);
        assert_eq!(second.0.point(witness.uv_b[0], witness.uv_b[1]), witness.b);
        assert!((witness.distance - expected).abs() < 1e-8, "{bounded:?}");
    }
}

#[test]
fn curved_trim_improves_global_lower_bound_and_exposes_budget_exhaustion() {
    // z(u) = 0.5 + (u - 0.39)^2. Its middle controls lie below the surface minimum.
    let a = patch(|u, v| {
        let t = u as f64 / 3.0;
        let z = 0.5 + 0.39_f64.powi(2) - 0.78 * t + (u * u.saturating_sub(1)) as f64 / 6.0;
        (Point3::new(t, 0.001 * v as f64, z), 1.0)
    })
    .expect("valid unit-domain cubic patch");
    let b = patch(|u, v| {
        (
            Point3::new(0.38 + 0.02 * u as f64 / 3.0, 0.001 * v as f64, 0.0),
            1.0,
        )
    })
    .expect("valid unit-domain cubic patch");
    let trim = BezierTrim {
        domain: [0.2, 0.05, 0.85, 0.95],
        hole: None,
    };
    let start =
        closest_trimmed_bezier_surfaces((&a, trim), (&b, trim), 1e-6, 1).expect("initial cell");
    assert!(start.budget_exhausted && !start.converged, "{start:?}");
    assert_eq!(start.cells, 1);
    assert!(start.lower < 0.5 && 0.5 <= start.upper);
    let result =
        closest_trimmed_bezier_surfaces((&a, trim), (&b, trim), 1e-6, 8192).expect("refined cells");
    assert!(result.converged && !result.budget_exhausted, "{result:?}");
    assert!(result.cells > 1 && result.cells <= 8192);
    assert!(result.lower > start.lower);
    assert!(result.lower <= 0.5 && 0.5 <= result.upper, "{result:?}");
    assert!(result.upper - result.lower <= result.tolerance);
}

#[test]
fn projected_hull_certifies_separation_when_world_aabbs_overlap() {
    let [s, c] = [0.55_f64.sin(), 0.55_f64.cos()];
    let surface = |offset| {
        patch(|u, v| {
            let x = u as f64 / 3.0;
            (
                Point3::new(c * x + s * offset, v as f64 / 3.0, -s * x + c * offset),
                1.0,
            )
        })
    };
    let a = surface(0.0).expect("first tilted patch");
    let b = surface(0.1).expect("second tilted patch");
    let trim = BezierTrim {
        domain: [0.1, 0.1, 0.9, 0.9],
        hole: None,
    };
    for (first, second) in [(&a, &b), (&b, &a)] {
        let result = closest_trimmed_bezier_surfaces((first, trim), (second, trim), 1e-6, 1)
            .expect("the projected hulls yield a bounded distance");
        assert!(result.converged && !result.budget_exhausted, "{result:?}");
        assert_eq!(result.cells, 1);
        assert!(result.lower <= 0.1 && 0.1 <= result.upper, "{result:?}");
        assert!(result.upper - result.lower <= result.tolerance);
    }
}

#[test]
fn oblique_trim_keeps_the_nearest_witness_on_the_retained_side() {
    let first =
        patch(|u, v| (Point3::new(u as f64 / 3.0, v as f64 / 3.0, 0.0), 1.0)).expect("valid patch");
    let second = patch(|u, v| {
        (
            Point3::new(0.69 + u as f64 / 150.0, 0.69 + v as f64 / 150.0, 0.2),
            1.0,
        )
    })
    .expect("valid patch");
    let polygon =
        UvPolygon::new(vec![[0., 0.], [1., 0.], [0., 1.]], vec![]).expect("valid triangular trim");
    let result = closest_bezier_faces(
        BezierFace::Polygonal(&first, &polygon),
        BezierFace::Rectangular(&second, BezierTrim::default()),
        1e-4,
        8192,
    )
    .expect("bounded trimmed distance");
    let expected = 0.2_f64.hypot(0.19 * 2.0_f64.sqrt());
    assert!(
        result.lower <= expected && expected <= result.upper,
        "{result:?}"
    );
    assert!(result.converged, "{result:?}");
    assert!(polygon.contains(result.witness.uv_a));
}

#[test]
fn rejects_invalid_trim_and_budget() {
    let a = patch(|u, v| (Point3::new(u as f64, v as f64, 0.0), 1.0))
        .expect("valid unit-domain cubic patch");
    let touching_hole = BezierTrim {
        hole: Some([0.0, 0.4, 0.6, 0.6]),
        ..BezierTrim::default()
    };
    let hole = BezierTrim {
        hole: Some([0.2, 0.4, 0.6, 0.6]),
        ..BezierTrim::default()
    };
    let full = (&a, BezierTrim::default());
    assert!(closest_trimmed_bezier_surfaces((&a, touching_hole), full, 0.1, 16).is_err());
    assert!(closest_trimmed_bezier_surfaces((&a, hole), (&a, hole), 0.1, 15).is_err());
    assert!(closest_trimmed_bezier_surfaces(full, full, f64::NAN, 16).is_err());
}
