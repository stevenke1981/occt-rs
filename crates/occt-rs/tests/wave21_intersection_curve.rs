use occt_rs::core::{Curve3d, ParamRange, UvRange};
use occt_rs::geom::{
    Cylinder, RectangularTrimmedSurface, Sphere, SurfaceIntersectionBranch,
    SurfaceIntersectionFitOptions, fit_intersection_branch, intersect_surfaces_all,
    resample_intersection_branch,
};
use occt_rs::math::{Ax3, Point3, Tolerance};
use std::f64::consts::{PI, TAU};
use std::sync::Arc;

fn uv(u0: f64, u1: f64, v0: f64, v1: f64) -> UvRange {
    UvRange::new(
        ParamRange::try_new(u0, u1).unwrap_or_else(|e| panic!("u range: {e}")),
        ParamRange::try_new(v0, v1).unwrap_or_else(|e| panic!("v range: {e}")),
    )
}

fn cylinder_sphere_branches() -> Vec<SurfaceIntersectionBranch> {
    let cyl = Cylinder::new(Ax3::STANDARD, 3.0, uv(0.0, TAU, -6.0, 6.0))
        .unwrap_or_else(|e| panic!("cyl: {e}"));
    let sph = Sphere::new(Ax3::STANDARD, 5.0, uv(0.0, TAU, -PI / 2.0, PI / 2.0))
        .unwrap_or_else(|e| panic!("sph: {e}"));
    intersect_surfaces_all(&cyl, &sph, Tolerance::STANDARD)
        .unwrap_or_else(|e| panic!("intersect: {e}"))
}

#[test]
fn closed_circle_branch_fits_to_requested_tolerance() {
    let branches = cylinder_sphere_branches();
    assert_eq!(branches.len(), 2);
    for branch in &branches {
        assert!(branch.closed);
        let fit = fit_intersection_branch(
            branch,
            SurfaceIntersectionFitOptions {
                degree: 3,
                tolerance: 1e-4,
                max_control_points: 64,
                samples: 0,
            },
        )
        .expect("fit");
        assert!(fit.closed);
        assert!(fit.max_deviation <= 1e-4, "dev={}", fit.max_deviation);
        assert!(fit.control_points >= 4 && fit.control_points <= 64);
        assert_eq!(fit.curve.degree(), 3);
        let range = fit.curve.domain();
        assert_eq!((range.start, range.end), (0.0, 1.0));
        let first = fit.curve.point(0.0);
        let last = fit.curve.point(1.0);
        assert!(first.distance(last) < 1e-10, "endpoints must meet");
        let knots = fit.curve.knots();
        assert_eq!(knots.iter().filter(|&&k| k == 0.0).count(), 4);
        assert_eq!(knots.iter().filter(|&&k| k == 1.0).count(), 4);
        // The fitted curve should stay close to the analytic circle on the cylinder.
        for i in 0..=64 {
            let p = fit.curve.point(i as f64 / 64.0);
            assert!((p.x.hypot(p.y) - 3.0).abs() < 4e-4, "p={p:?}");
            assert!((p.distance(Point3::ORIGIN) - 5.0).abs() < 4e-4, "p={p:?}");
        }
    }
}

#[test]
fn open_arc_resampling_preserves_domain_endpoints() {
    let full = Arc::new(Cylinder::new(Ax3::STANDARD, 3.0, uv(0.0, TAU, -6.0, 6.0)).expect("cyl"));
    let half = RectangularTrimmedSurface::new(full, uv(0.0, PI, -6.0, 6.0)).expect("half cylinder");
    let sph = Sphere::new(Ax3::STANDARD, 5.0, uv(0.0, TAU, -PI / 2.0, PI / 2.0)).expect("sph");
    let branches = intersect_surfaces_all(&half, &sph, Tolerance::STANDARD).expect("intersect");
    assert!(!branches.is_empty());
    for branch in &branches {
        assert!(!branch.closed);
        let resampled = resample_intersection_branch(branch, 32).expect("resample");
        assert_eq!(resampled.len(), 32);
        assert!(resampled[0].distance(branch.points[0]) < 1e-12);
        assert!(resampled[31].distance(branch.points[branch.points.len() - 1]) < 1e-12);
        for p in &resampled {
            assert!((p.x.hypot(p.y) - 3.0).abs() < 1e-2);
            assert!(p.y >= -1e-5);
        }
        let fit =
            fit_intersection_branch(branch, SurfaceIntersectionFitOptions::default()).expect("fit");
        assert!(!fit.closed);
        assert!(fit.max_deviation <= 1e-4, "dev={}", fit.max_deviation);
        assert_eq!(fit.sample_count, branch.points.len());
        assert!(fit.curve.point(0.0).distance(branch.points[0]) < 1e-12);
        assert!(
            fit.curve
                .point(1.0)
                .distance(branch.points[branch.points.len() - 1])
                < 1e-12
        );
    }
}

#[test]
fn linear_branch_survives_with_full_precision() {
    let points: Vec<Point3> = (0..=20)
        .map(|i| {
            let t = i as f64 / 20.0;
            Point3::new(t, 2.0 * t + 1.0, -3.0 * t + 4.0)
        })
        .collect();
    let branch = SurfaceIntersectionBranch {
        points,
        uv1: Vec::new(),
        uv2: Vec::new(),
        closed: false,
        max_residual: 0.0,
    };
    let fit = fit_intersection_branch(
        &branch,
        SurfaceIntersectionFitOptions {
            degree: 3,
            tolerance: 1e-10,
            max_control_points: 8,
            samples: 21,
        },
    )
    .expect("fit");
    assert!(fit.max_deviation < 1e-9, "dev={}", fit.max_deviation);
    assert!(fit.control_points <= 5);
    let mid = fit.curve.point(0.37);
    assert!(mid.distance(Point3::new(0.37, 1.74, 2.89)) < 1e-9);
}

#[test]
fn invalid_branches_and_options_are_rejected() {
    let branch = SurfaceIntersectionBranch {
        points: vec![Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)],
        uv1: Vec::new(),
        uv2: Vec::new(),
        closed: false,
        max_residual: 0.0,
    };
    let bad_degree = SurfaceIntersectionFitOptions {
        degree: 0,
        ..Default::default()
    };
    assert!(fit_intersection_branch(&branch, bad_degree).is_err());
    let bad_tol = SurfaceIntersectionFitOptions {
        tolerance: 0.0,
        ..Default::default()
    };
    assert!(fit_intersection_branch(&branch, bad_tol).is_err());
    let bad_ctrl = SurfaceIntersectionFitOptions {
        degree: 3,
        max_control_points: 3,
        ..Default::default()
    };
    assert!(fit_intersection_branch(&branch, bad_ctrl).is_err());
    let bad_samples = SurfaceIntersectionFitOptions {
        samples: 1,
        ..Default::default()
    };
    assert!(fit_intersection_branch(&branch, bad_samples).is_err());
    let empty = SurfaceIntersectionBranch {
        points: vec![Point3::ORIGIN],
        uv1: Vec::new(),
        uv2: Vec::new(),
        closed: false,
        max_residual: 0.0,
    };
    assert!(fit_intersection_branch(&empty, SurfaceIntersectionFitOptions::default()).is_err());
}
