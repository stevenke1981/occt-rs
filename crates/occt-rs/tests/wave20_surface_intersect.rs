use occt_rs::core::{ParamRange, Surface, UvRange};
use occt_rs::geom::{
    BSplineSurface, Cylinder, Plane, RectangularTrimmedSurface, Sphere, SurfaceIntersectionOptions,
    intersect_surfaces_all, intersect_surfaces_all_with_options,
};
use occt_rs::math::{Ax3, Point3, Tolerance};
use std::f64::consts::TAU;
use std::sync::Arc;

fn uv(u0: f64, u1: f64, v0: f64, v1: f64) -> UvRange {
    UvRange::new(
        ParamRange::try_new(u0, u1).unwrap_or_else(|e| panic!("{e}")),
        ParamRange::try_new(v0, v1).unwrap_or_else(|e| panic!("{e}")),
    )
}

#[test]
fn cylinder_sphere_finds_both_closed_circles() {
    let cyl = Cylinder::new(Ax3::STANDARD, 3.0, uv(0.0, TAU, -6.0, 6.0)).expect("cyl");
    let sph = Sphere::new(
        Ax3::STANDARD,
        5.0,
        uv(
            0.0,
            TAU,
            -std::f64::consts::FRAC_PI_2,
            std::f64::consts::FRAC_PI_2,
        ),
    )
    .expect("sph");
    let branches = intersect_surfaces_all(&cyl, &sph, Tolerance::STANDARD).expect("intersect");
    assert_eq!(branches.len(), 2, "expected two z = +/-4 loops");
    let mut zs: Vec<f64> = branches
        .iter()
        .map(|b| b.points.iter().map(|p| p.z).sum::<f64>() / b.points.len() as f64)
        .collect();
    zs.sort_by(|a, b| a.partial_cmp(b).expect("finite"));
    assert!((zs[0] + 4.0).abs() < 1e-5, "z0={}", zs[0]);
    assert!((zs[1] - 4.0).abs() < 1e-5, "z1={}", zs[1]);
    for branch in &branches {
        assert!(branch.closed, "loop should close");
        assert!(branch.points.len() >= 12, "points={}", branch.points.len());
        assert!(branch.max_residual < 1e-6, "res={}", branch.max_residual);
        assert!(branch.points[0].distance(branch.points[branch.points.len() - 1]) < 1e-5);
        for p in &branch.points {
            assert!((p.x.hypot(p.y) - 3.0).abs() < 1e-5);
            assert!((p.distance(Point3::ORIGIN) - 5.0).abs() < 1e-5);
        }
    }
}

#[test]
fn spline_dome_plane_intersection_closes() {
    let axis = [-2.0, 0.0, 2.0];
    let height = [0.6, 1.4, 0.6];
    let control: Vec<Vec<Point3>> = axis
        .iter()
        .zip(height)
        .map(|(&x, zx)| {
            axis.iter()
                .zip(height)
                .map(|(&y, zy)| Point3::new(x, y, zx + zy - 1.0))
                .collect()
        })
        .collect();
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let dome = BSplineSurface::new(2, 2, knots.clone(), knots, control, vec![vec![1.0; 3]; 3])
        .expect("bspline");
    let plane = Plane::new(
        Ax3 {
            origin: Point3::new(0.0, 0.0, 0.8),
            ..Ax3::STANDARD
        },
        uv(-3.0, 3.0, -3.0, 3.0),
    );
    assert_eq!(az_domain(&dome).0, (0.0, 1.0));
    let branches = intersect_surfaces_all(&dome, &plane, Tolerance::STANDARD).expect("intersect");
    assert_eq!(branches.len(), 1);
    let branch = &branches[0];
    assert!(branch.closed);
    assert!(branch.points.len() >= 16, "points={}", branch.points.len());
    assert!(branch.max_residual < 1e-5, "res={}", branch.max_residual);
    for p in &branch.points {
        assert!((p.z - 0.8).abs() < 1e-5);
        assert!((p.x * p.x + p.y * p.y - 2.0).abs() < 0.08, "p={p:?}");
    }
}

fn az_domain(s: &dyn Surface) -> ((f64, f64), (f64, f64)) {
    let d = s.domain();
    ((d.u.start, d.u.end), (d.v.start, d.v.end))
}

#[test]
fn trimmed_half_cylinder_gives_open_arcs_clipped_to_domain() {
    let full = Arc::new(Cylinder::new(Ax3::STANDARD, 3.0, uv(0.0, TAU, -6.0, 6.0)).expect("cyl"));
    let half = RectangularTrimmedSurface::new(full, uv(0.0, std::f64::consts::PI, -6.0, 6.0))
        .expect("trim");
    let sph = Sphere::new(
        Ax3::STANDARD,
        5.0,
        uv(
            0.0,
            TAU,
            -std::f64::consts::FRAC_PI_2,
            std::f64::consts::FRAC_PI_2,
        ),
    )
    .expect("sph");
    let branches = intersect_surfaces_all(&half, &sph, Tolerance::STANDARD).expect("intersect");
    assert_eq!(branches.len(), 2, "two semicircular arcs");
    for branch in &branches {
        assert!(!branch.closed, "arc ends on trimmed domain boundary");
        assert!(branch.points.len() >= 6);
        for p in &branch.points {
            assert!((p.x.hypot(p.y) - 3.0).abs() < 1e-5);
            assert!((p.distance(Point3::ORIGIN) - 5.0).abs() < 1e-5);
            assert!(p.y >= -1e-5, "arc must stay in half cylinder: {p:?}");
        }
    }
}

#[test]
fn invalid_options_are_rejected() {
    let a = Plane::new(Ax3::STANDARD, uv(-1.0, 1.0, -1.0, 1.0));
    let b = Plane::new(Ax3::STANDARD, uv(-1.0, 1.0, -1.0, 1.0));
    let bad = SurfaceIntersectionOptions {
        step: 0.0,
        ..Default::default()
    };
    assert!(intersect_surfaces_all_with_options(&a, &b, Tolerance::STANDARD, bad).is_err());
}
