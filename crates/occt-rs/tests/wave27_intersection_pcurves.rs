//! Wave 27 tests: paired UV p-curve tracking with periodic seam unwrapping and
//! synchronized 3D/2D B-spline fitting for surface-surface intersection branches.
use occt_rs::{
    core::{Curve2d, ParamRange, Surface, UvRange},
    geom::{
        BSplineSurface, Cylinder, Plane, Sphere, SurfaceIntersectionFitOptions,
        SurfaceIntersectionOptions, fit_intersection_branch_with_pcurves, fit_intersection_pcurve,
        intersect_surfaces_all_with_options, project_point_on_curve,
    },
    math::{Ax3, Point3, Tolerance},
};
use std::f64::consts::{FRAC_PI_2, TAU};

fn uv(u0: f64, u1: f64, v0: f64, v1: f64) -> UvRange {
    UvRange::new(
        ParamRange::try_new(u0, u1).unwrap_or_else(|e| panic!("u range: {e}")),
        ParamRange::try_new(v0, v1).unwrap_or_else(|e| panic!("v range: {e}")),
    )
}

fn wrap(val: f64, start: f64, end: f64, periodic: bool) -> f64 {
    if !periodic {
        return val.clamp(start, end);
    }
    let period = end - start;
    ((val - start).rem_euclid(period) + start).min(end)
}

#[test]
fn cylinder_sphere_branches_produce_unwrapped_paired_pcurves() {
    let cyl = Cylinder::new(Ax3::STANDARD, 3.0, uv(0.0, TAU, -6.0, 6.0))
        .unwrap_or_else(|e| panic!("cyl: {e}"));
    let sph = Sphere::new(Ax3::STANDARD, 5.0, uv(0.0, TAU, -FRAC_PI_2, FRAC_PI_2))
        .unwrap_or_else(|e| panic!("sph: {e}"));
    let opts = SurfaceIntersectionOptions {
        samples_u: 28,
        samples_v: 28,
        step: 0.25,
        max_steps: 256,
    };
    let branches = intersect_surfaces_all_with_options(&cyl, &sph, Tolerance::STANDARD, opts)
        .unwrap_or_else(|e| panic!("intersect: {e}"));
    assert_eq!(
        branches.len(),
        2,
        "expected upper and lower intersection circles"
    );
    let fit_opts = SurfaceIntersectionFitOptions {
        degree: 3,
        tolerance: 1e-3,
        max_control_points: 64,
        samples: 0,
    };
    for branch in &branches {
        assert!(branch.closed);
        assert_eq!(branch.uv1.len(), branch.points.len());
        assert_eq!(branch.uv2.len(), branch.points.len());
        // Unwrapped cylinder U coordinates must vary continuously with no 2*pi jump.
        for pair in branch.uv1.windows(2) {
            assert!(
                (pair[1][0] - pair[0][0]).abs() < 1.0,
                "unwrapped cylinder U jump: {} -> {}",
                pair[0][0],
                pair[1][0]
            );
        }
        let full = fit_intersection_branch_with_pcurves(branch, &cyl, &sph, fit_opts)
            .unwrap_or_else(|e| panic!("fit full: {e}"));
        assert!(full.curve_3d.max_deviation < 1e-3);
        assert!(full.pcurve_s1.max_surface_deviation < 1e-3);
        assert!(full.pcurve_s2.max_surface_deviation < 1e-3);
        // Verify evaluated p-curves stay close to both original surfaces at mid-spans.
        let d1 = full.pcurve_s1.curve.domain();
        let d2 = full.pcurve_s2.curve.domain();
        for k in 0..=24 {
            let a = k as f64 / 24.0;
            let q1 = full.pcurve_s1.curve.point(d1.lerp(a));
            let p1 = cyl.point(wrap(q1.x, 0.0, TAU, true), q1.y.clamp(-6.0, 6.0));
            let q2 = full.pcurve_s2.curve.point(d2.lerp(a));
            let p2 = sph.point(
                wrap(q2.x, 0.0, TAU, true),
                q2.y.clamp(-FRAC_PI_2, FRAC_PI_2),
            );
            let (_, _, d_p1) =
                project_point_on_curve(&full.curve_3d.curve, p1, 48, Tolerance::STANDARD)
                    .unwrap_or_else(|e| panic!("proj p1: {e}"));
            let (_, _, d_p2) =
                project_point_on_curve(&full.curve_3d.curve, p2, 48, Tolerance::STANDARD)
                    .unwrap_or_else(|e| panic!("proj p2: {e}"));
            assert!(
                d_p1 < 1e-2 && d_p2 < 1e-2,
                "surface mismatch at a={a}: d1={d_p1} d2={d_p2}"
            );
        }
    }
}

#[test]
fn bspline_dome_plane_intersection_fits_both_pcurves() {
    let mut grid = Vec::new();
    for i in 0..4 {
        let x = -2.0 + 4.0 * i as f64 / 3.0;
        let mut row = Vec::new();
        for j in 0..4 {
            let y = -2.0 + 4.0 * j as f64 / 3.0;
            let bump = if (i == 1 || i == 2) && (j == 1 || j == 2) {
                3.0
            } else {
                0.0
            };
            row.push(Point3::new(x, y, bump));
        }
        grid.push(row);
    }
    let dome = BSplineSurface::new(
        3,
        3,
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        grid,
        vec![vec![1.0; 4]; 4],
    )
    .unwrap_or_else(|e| panic!("dome: {e}"));
    let plane = Plane::new(
        Ax3 {
            origin: Point3::new(0.0, 0.0, 1.0),
            ..Ax3::STANDARD
        },
        uv(-3.0, 3.0, -3.0, 3.0),
    );
    let branches = intersect_surfaces_all_with_options(
        &dome,
        &plane,
        Tolerance::STANDARD,
        SurfaceIntersectionOptions {
            samples_u: 24,
            samples_v: 24,
            step: 0.15,
            max_steps: 256,
        },
    )
    .unwrap_or_else(|e| panic!("dome-plane intersect: {e}"));
    assert_eq!(branches.len(), 1);
    let branch = &branches[0];
    assert!(branch.closed);
    let full = fit_intersection_branch_with_pcurves(
        branch,
        &dome,
        &plane,
        SurfaceIntersectionFitOptions {
            degree: 3,
            tolerance: 1e-3,
            max_control_points: 64,
            samples: 0,
        },
    )
    .unwrap_or_else(|e| panic!("fit dome-plane: {e}"));
    assert!(full.pcurve_s1.max_surface_deviation < 1e-3);
    assert!(full.pcurve_s2.max_surface_deviation < 1e-3);
}

#[test]
fn pcurve_fitter_rejects_mismatched_lengths() {
    let plane = Plane::new(Ax3::STANDARD, uv(-2.0, 2.0, -2.0, 2.0));
    let opts = SurfaceIntersectionFitOptions::default();
    assert!(fit_intersection_pcurve(&[[0.0, 0.0]], &[Point3::ORIGIN], &plane, opts).is_err());
    assert!(
        fit_intersection_pcurve(&[[0.0, 0.0], [1.0, 0.0]], &[Point3::ORIGIN], &plane, opts,)
            .is_err()
    );
    assert!(
        fit_intersection_pcurve(
            &[[0.0, f64::NAN], [1.0, 0.0]],
            &[Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)],
            &plane,
            opts,
        )
        .is_err()
    );
}
