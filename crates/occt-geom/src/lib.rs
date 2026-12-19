#![forbid(unsafe_code)]

//! Pure-Rust 3D analytic and NURBS geometry engine replacing Open CASCADE `TKG3d` / `Geom_*`.

pub mod curves;
pub mod nurbs;
pub mod projection;
pub mod surfaces;

pub use curves::{Circle3d, Ellipse3d, Line3d, TrimmedCurve3d};
pub use nurbs::{BSplineCurve3d, BSplineSurface};
pub use projection::project_point_on_curve;
pub use surfaces::{Cone, Cylinder, Plane, Sphere, Torus};

#[inline]
pub(crate) fn frame_vec(frame: &occt_math::Ax3, lx: f64, ly: f64, lz: f64) -> occt_math::Vec3 {
    frame.x_dir * lx + frame.y_dir * ly + frame.z_dir * lz
}

#[cfg(test)]
mod tests {
    use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4, PI, TAU};

    use occt_core::{Curve3d, ParamRange, Surface, UvRange};
    use occt_math::{Ax3, Dir3, Point3, Tolerance, Vec3};

    use crate::{
        BSplineCurve3d, BSplineSurface, Circle3d, Cone, Cylinder, Ellipse3d, Line3d, Plane,
        Sphere, Torus, TrimmedCurve3d, project_point_on_curve,
    };

    fn assert_point_close(actual: Point3, expected: Point3, eps: f64, label: &str) {
        let d = actual.distance(expected);
        assert!(
            d <= eps,
            "{label}: actual {actual:?} vs expected {expected:?} (dist={d:.3e}, eps={eps:.3e})"
        );
    }

    fn assert_vec_close(actual: Vec3, expected: Vec3, eps: f64, label: &str) {
        let d = (actual - expected).norm();
        assert!(
            d <= eps,
            "{label}: actual {actual:?} vs expected {expected:?} (dist={d:.3e}, eps={eps:.3e})"
        );
    }

    fn check_curve_fd(curve: &dyn Curve3d, t: f64, h: f64, eps_d1: f64, eps_d2: f64, label: &str) {
        let p = curve.point(t);
        let d1 = curve.d1(t);
        let d2 = curve.d2(t);
        let pm = curve.point(t - h);
        let pp = curve.point(t + h);
        let fd1 = (pp - pm) / (2.0 * h);
        let fd2 = ((pp - p) - (p - pm)) / (h * h);
        assert_vec_close(d1, fd1, eps_d1, &format!("{label} d1"));
        assert_vec_close(d2, fd2, eps_d2, &format!("{label} d2"));
    }

    fn check_surface_fd(surf: &dyn Surface, u: f64, v: f64, h: f64, eps: f64, label: &str) {
        let (du, dv) = surf.d1(u, v);
        let fd_u = (surf.point(u + h, v) - surf.point(u - h, v)) / (2.0 * h);
        let fd_v = (surf.point(u, v + h) - surf.point(u, v - h)) / (2.0 * h);
        assert_vec_close(du, fd_u, eps, &format!("{label} du"));
        assert_vec_close(dv, fd_v, eps, &format!("{label} dv"));

        if let Some(n) = surf.normal(u, v) {
            let cross = du.cross(dv);
            if let Some(expected_n) = Dir3::try_from_vec(cross) {
                assert_vec_close(n.as_vec(), expected_n.as_vec(), 1e-9, &format!("{label} normal"));
            }
        }
    }

    #[test]
    fn analytic_curves_and_fd() {
        let a = Point3::new(1.0, 2.0, 3.0);
        let b = Point3::new(4.0, 6.0, 3.0);
        let line = Line3d::from_points(a, b).expect("distinct points");
        assert!((line.domain().length() - 5.0).abs() < 1e-12);
        assert_point_close(line.point(0.0), a, 1e-12, "line start");
        assert_point_close(line.point(5.0), b, 1e-12, "line end");
        check_curve_fd(&line, 2.3, 1e-5, 1e-8, 1e-5, "line");
        assert!(Line3d::from_points(a, a).is_err());

        let frame = Ax3::try_from_origin_z_x(Point3::new(1.0, -2.0, 0.5), Dir3::Z, Dir3::X)
            .expect("valid frame");
        let circle = Circle3d::full(frame, 3.5).expect("valid circle");
        assert_point_close(circle.point(0.0), circle.point(TAU), 1e-12, "circle closure");
        check_curve_fd(&circle, 1.1, 1e-5, 1e-7, 1e-4, "circle");
        assert!(Circle3d::full(Ax3::STANDARD, 0.0).is_err());

        let ellipse = Ellipse3d::full(frame, 5.0, 2.0).expect("valid ellipse");
        check_curve_fd(&ellipse, 0.7, 1e-5, 1e-7, 1e-4, "ellipse");
        assert!(Ellipse3d::full(Ax3::STANDARD, 2.0, 5.0).is_err());

        let sub = ParamRange::try_new(0.5, 2.0).expect("valid range");
        let trimmed = TrimmedCurve3d::new(circle, sub).expect("valid trim");
        assert_point_close(trimmed.point(1.2), circle.point(1.2), 1e-12, "trimmed");
        assert!(TrimmedCurve3d::new(circle, ParamRange::try_new(-1.0, 1.0).expect("range")).is_err());
    }

    #[test]
    fn analytic_surfaces_and_fd() {
        let uv = UvRange::new(
            ParamRange::try_new(-5.0, 5.0).expect("u"),
            ParamRange::try_new(-5.0, 5.0).expect("v"),
        );
        let plane = Plane::new(Ax3::STANDARD, uv);
        assert!(!plane.is_u_periodic() && !plane.is_v_periodic());
        check_surface_fd(&plane, 1.2, -0.7, 1e-5, 1e-8, "plane");
        let (pu, pv, pp) = plane.project_point(Point3::new(2.0, -3.0, 7.0));
        assert!((pu - 2.0).abs() < 1e-12 && (pv + 3.0).abs() < 1e-12);
        assert_point_close(pp, Point3::new(2.0, -3.0, 0.0), 1e-12, "plane project");

        let cyl_uv = UvRange::new(
            ParamRange::try_new(0.0, TAU).expect("u"),
            ParamRange::try_new(-2.0, 4.0).expect("v"),
        );
        let cyl = Cylinder::new(Ax3::STANDARD, 2.5, cyl_uv).expect("cyl");
        assert!(cyl.is_u_periodic() && !cyl.is_v_periodic());
        check_surface_fd(&cyl, 1.3, 0.8, 1e-5, 1e-7, "cylinder");

        let cone = Cone::new(Ax3::STANDARD, 2.0, FRAC_PI_4, cyl_uv).expect("cone");
        check_surface_fd(&cone, 0.9, 1.1, 1e-5, 1e-7, "cone");

        let sph_uv = UvRange::new(
            ParamRange::try_new(0.0, TAU).expect("u"),
            ParamRange::try_new(-FRAC_PI_2, FRAC_PI_2).expect("v"),
        );
        let sphere = Sphere::new(Ax3::STANDARD, 3.0, sph_uv).expect("sphere");
        check_surface_fd(&sphere, 0.8, 0.4, 1e-5, 1e-7, "sphere");
        assert_vec_close(
            sphere.normal(0.5, FRAC_PI_2).expect("north").as_vec(),
            Vec3::Z,
            1e-12,
            "sphere north pole",
        );
        assert_vec_close(
            sphere.normal(1.2, -FRAC_PI_2).expect("south").as_vec(),
            -Vec3::Z,
            1e-12,
            "sphere south pole",
        );

        let tor_uv = UvRange::new(
            ParamRange::try_new(0.0, TAU).expect("u"),
            ParamRange::try_new(0.0, TAU).expect("v"),
        );
        let torus = Torus::new(Ax3::STANDARD, 5.0, 1.5, tor_uv).expect("torus");
        assert!(torus.is_u_periodic() && torus.is_v_periodic());
        check_surface_fd(&torus, 0.6, 1.0, 1e-5, 1e-7, "torus");
    }

    #[test]
    fn nurbs_rational_circle_and_boehm_insertion() {
        let w = FRAC_1_SQRT_2;
        let cps = vec![
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(-1.0, 1.0, 0.0),
            Point3::new(-1.0, 0.0, 0.0),
            Point3::new(-1.0, -1.0, 0.0),
            Point3::new(0.0, -1.0, 0.0),
            Point3::new(1.0, -1.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
        ];
        let weights = vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0];
        let knots = vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ];
        let curve = BSplineCurve3d::new(2, knots, cps, weights).expect("valid nurbs circle");

        for i in 0..=40 {
            let t = i as f64 / 40.0;
            let p = curve.point(t);
            let r = (p.x * p.x + p.y * p.y).sqrt();
            assert!((r - 1.0).abs() < 1e-12, "t={t}: radius {r} != 1");
            assert!(p.z.abs() < 1e-12);
        }

        check_curve_fd(&curve, 0.13, 1e-5, 1e-6, 1e-3, "nurbs circle");
        let refined = curve.insert_knot(0.37).expect("knot insertion");
        assert_eq!(refined.control_points().len(), curve.control_points().len() + 1);
        for i in 0..=50 {
            let t = i as f64 / 50.0;
            assert_point_close(refined.point(t), curve.point(t), 1e-12, "boehm point");
        }
    }

    #[test]
    fn nurbs_surface_and_projection() {
        let grid = vec![
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.5),
                Point3::new(0.0, 2.0, 0.0),
            ],
            vec![
                Point3::new(1.0, 0.0, 0.3),
                Point3::new(1.0, 1.0, 1.2),
                Point3::new(1.0, 2.0, 0.2),
            ],
            vec![
                Point3::new(2.0, 0.0, 0.0),
                Point3::new(2.0, 1.0, 0.4),
                Point3::new(2.0, 2.0, -0.2),
            ],
        ];
        let weights = vec![
            vec![1.0, 1.2, 1.0],
            vec![1.0, 2.0, 1.0],
            vec![1.0, 1.1, 1.0],
        ];
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let surf = BSplineSurface::new(2, 2, knots.clone(), knots, grid, weights).expect("surf");
        check_surface_fd(&surf, 0.35, 0.62, 1e-5, 1e-6, "nurbs surface");
        assert!(surf.normal(0.5, 0.5).is_some());

        let circle = Circle3d::full(Ax3::STANDARD, 4.0).expect("circle");
        let angle = PI / 3.0;
        let target = Point3::new(10.0 * angle.cos(), 10.0 * angle.sin(), 2.0);
        let (t, p, dist) =
            project_point_on_curve(&circle, target, 64, Tolerance::STANDARD).expect("proj");
        assert!((t - angle).abs() < 1e-7);
        assert_point_close(
            p,
            Point3::new(4.0 * angle.cos(), 4.0 * angle.sin(), 0.0),
            1e-7,
            "circle proj",
        );
        assert!((dist - 40.0_f64.sqrt()).abs() < 1e-7);
    }
}
