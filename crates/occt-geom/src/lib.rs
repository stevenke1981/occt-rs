#![forbid(unsafe_code)]

//! Pure-Rust 3D analytic and NURBS geometry engine replacing Open CASCADE `TKG3d` / `Geom_*`.

pub mod bounds;
pub mod conics;
pub mod curves;
pub mod curves2d;
pub mod geom_ext;
pub mod interp;
pub mod nurbs;
pub mod nurbs_ops;
pub mod offsets;
pub mod projection;
pub mod surfaces;
pub mod swept;
pub mod trimmed;

pub use bounds::{Ellipse2d, curve_bbox, curve2d_bbox, surface_area_quadrature, surface_bbox};
pub use conics::{Hyperbola3d, Parabola3d, fit_bspline_curve_least_squares};
pub use curves::{Circle3d, Ellipse3d, Line3d, TrimmedCurve3d};
pub use curves2d::{BSplineCurve2d, Circle2d, Line2d};
pub use geom_ext::{
    CylinderPlaneIntersection, curve_curvature, curve_frenet_frame, intersect_cylinder_plane,
    intersect_plane_plane, intersect_plane_sphere, intersect_sphere_sphere,
};
pub use interp::{extrema_curve_curve, interpolate_bspline_curve, uniform_abscissa};
pub use nurbs::{BSplineCurve3d, BSplineSurface};
pub use offsets::{OffsetCurve3d, OffsetSurface, interpolate_bspline_surface};
pub use projection::{
    intersect_line_cylinder, intersect_line_plane, intersect_line_sphere, project_point_on_curve,
    project_point_on_surface,
};
pub use surfaces::{Cone, Cylinder, Plane, Sphere, Torus};
pub use swept::{SurfaceOfLinearExtrusion, SurfaceOfRevolution};
pub use trimmed::{RectangularTrimmedSurface, intersect_surfaces_march};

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
        BSplineCurve3d, BSplineSurface, Circle3d, Cone, Cylinder, Ellipse3d, Line3d, Plane, Sphere,
        Torus, TrimmedCurve3d, project_point_on_curve,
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
                assert_vec_close(
                    n.as_vec(),
                    expected_n.as_vec(),
                    1e-9,
                    &format!("{label} normal"),
                );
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
        assert_point_close(
            circle.point(0.0),
            circle.point(TAU),
            1e-12,
            "circle closure",
        );
        check_curve_fd(&circle, 1.1, 1e-5, 1e-7, 1e-4, "circle");
        assert!(Circle3d::full(Ax3::STANDARD, 0.0).is_err());

        let ellipse = Ellipse3d::full(frame, 5.0, 2.0).expect("valid ellipse");
        check_curve_fd(&ellipse, 0.7, 1e-5, 1e-7, 1e-4, "ellipse");
        assert!(Ellipse3d::full(Ax3::STANDARD, 2.0, 5.0).is_err());

        let sub = ParamRange::try_new(0.5, 2.0).expect("valid range");
        let trimmed = TrimmedCurve3d::new(circle, sub).expect("valid trim");
        assert_point_close(trimmed.point(1.2), circle.point(1.2), 1e-12, "trimmed");
        assert!(
            TrimmedCurve3d::new(circle, ParamRange::try_new(-1.0, 1.0).expect("range")).is_err()
        );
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
        assert_eq!(
            refined.control_points().len(),
            curve.control_points().len() + 1
        );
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

    #[test]
    fn curves_2d_and_swept_surfaces_fd() {
        use crate::{
            BSplineCurve2d, Circle2d, Line2d, SurfaceOfLinearExtrusion, SurfaceOfRevolution,
        };
        use occt_core::Curve2d;
        use occt_math::{Ax1, Point2};
        use std::sync::Arc;

        let l2 = Line2d::from_points(Point2::ORIGIN, Point2::new(3.0, 4.0)).expect("line2d");
        assert!((l2.domain().length() - 5.0).abs() < 1e-12);
        let c2 = Circle2d::full(Point2::new(1.0, -1.0), 2.0).expect("circle2d");
        let h = 1e-5;
        let fd_c2 = (c2.point(0.8 + h) - c2.point(0.8 - h)) * (1.0 / (2.0 * h));
        assert!((c2.d1(0.8) - fd_c2).norm() < 1e-7);

        let b2 = BSplineCurve2d::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![
                Point2::new(0.0, 0.0),
                Point2::new(1.0, 2.0),
                Point2::new(2.0, 0.0),
            ],
            vec![1.0, 1.5, 1.0],
        )
        .expect("bspline2d");
        let fd_b2 = (b2.point(0.4 + h) - b2.point(0.4 - h)) * (1.0 / (2.0 * h));
        assert!((b2.d1(0.4) - fd_b2).norm() < 1e-6);

        let profile: Arc<dyn Curve3d> = Arc::new(
            Line3d::from_points(Point3::new(2.0, 0.0, 0.0), Point3::new(3.0, 0.0, 4.0))
                .expect("prof"),
        );
        let extr = SurfaceOfLinearExtrusion::new(
            Arc::clone(&profile),
            Dir3::Y,
            ParamRange::try_new(0.0, 5.0).expect("v"),
        )
        .expect("extr");
        check_surface_fd(&extr, 1.2, 2.3, 1e-5, 1e-7, "extrusion");

        let rev = SurfaceOfRevolution::full(profile, Ax1::OZ).expect("revol");
        check_surface_fd(&rev, 0.9, 1.5, 1e-5, 1e-6, "revolution");
    }

    #[test]
    fn surface_projection_intersections_and_nurbs_refinement() {
        use crate::{
            intersect_line_cylinder, intersect_line_plane, intersect_line_sphere,
            project_point_on_surface,
        };

        let sph_uv = UvRange::new(
            ParamRange::try_new(0.0, TAU).expect("u"),
            ParamRange::try_new(-FRAC_PI_2, FRAC_PI_2).expect("v"),
        );
        let sphere = Sphere::new(Ax3::STANDARD, 3.0, sph_uv).expect("sphere");
        let (_, _, p, dist) = project_point_on_surface(
            &sphere,
            Point3::new(6.0, 0.0, 0.0),
            16,
            12,
            Tolerance::STANDARD,
        )
        .expect("proj surf");
        assert_point_close(p, Point3::new(3.0, 0.0, 0.0), 1e-6, "sphere proj");
        assert!((dist - 3.0).abs() < 1e-6);

        let ray = Line3d::new(
            Point3::new(-10.0, 0.0, 1.0),
            Dir3::X,
            ParamRange::try_new(0.0, 20.0).expect("r"),
        );
        let hits = intersect_line_sphere(&ray, &sphere, Tolerance::STANDARD);
        assert_eq!(hits.len(), 2);
        let expected_x = 8.0_f64.sqrt();
        assert!((hits[0].1.x + expected_x).abs() < 1e-10);
        assert!((hits[1].1.x - expected_x).abs() < 1e-10);

        let cyl_uv = UvRange::new(
            ParamRange::try_new(0.0, TAU).expect("u"),
            ParamRange::try_new(-5.0, 5.0).expect("v"),
        );
        let cyl = Cylinder::new(Ax3::STANDARD, 2.0, cyl_uv).expect("cyl");
        let chits = intersect_line_cylinder(&ray, &cyl, Tolerance::STANDARD);
        assert_eq!(chits.len(), 2);
        assert!((chits[1].1.x - 2.0).abs() < 1e-10);

        let plane_uv = UvRange::new(
            ParamRange::try_new(-5.0, 5.0).expect("u"),
            ParamRange::try_new(-5.0, 5.0).expect("v"),
        );
        let plane = Plane::new(
            Ax3::from_origin_and_z(Point3::new(0.0, 0.0, 3.0), Dir3::Z),
            plane_uv,
        );
        let vray = Line3d::new(
            Point3::new(1.0, 2.0, 0.0),
            Dir3::Z,
            ParamRange::try_new(0.0, 10.0).expect("r"),
        );
        let (t, _, _, hp) = intersect_line_plane(&vray, &plane, Tolerance::STANDARD).expect("hit");
        assert!((t - 3.0).abs() < 1e-12);
        assert_point_close(hp, Point3::new(1.0, 2.0, 3.0), 1e-12, "plane hit");

        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let grid = vec![
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.5),
                Point3::new(0.0, 2.0, 0.0),
            ],
            vec![
                Point3::new(1.0, 0.0, 0.2),
                Point3::new(1.0, 1.0, 1.0),
                Point3::new(1.0, 2.0, 0.2),
            ],
            vec![
                Point3::new(2.0, 0.0, 0.0),
                Point3::new(2.0, 1.0, 0.4),
                Point3::new(2.0, 2.0, 0.0),
            ],
        ];
        let weights = vec![vec![1.0, 1.2, 1.0]; 3];
        let surf = BSplineSurface::new(2, 2, knots.clone(), knots, grid, weights).expect("surf");
        let refined = surf
            .insert_knot_u(0.4)
            .expect("insert u")
            .insert_knot_v(0.7)
            .expect("insert v");
        assert_point_close(
            refined.point(0.35, 0.62),
            surf.point(0.35, 0.62),
            1e-12,
            "surf refine",
        );
    }

    #[test]
    fn nurbs_circular_arc_split_elevate_iso_and_curvature() {
        use crate::{
            curve_curvature, curve_frenet_frame, intersect_plane_plane, intersect_plane_sphere,
        };

        let arc = BSplineCurve3d::circular_arc(Ax3::STANDARD, 3.0, 0.0, PI).expect("arc");
        for i in 0..=20 {
            let t = PI * i as f64 / 20.0;
            let p = arc.point(t);
            assert!(((p.x * p.x + p.y * p.y).sqrt() - 3.0).abs() < 1e-11);
        }
        let k = curve_curvature(&arc, PI / 3.0).expect("curv");
        assert!((k - (1.0 / 3.0)).abs() < 1e-10);
        assert!(curve_frenet_frame(&arc, PI / 3.0).is_some());

        let (left, right) = arc.split(1.1).expect("split");
        assert_point_close(left.point(0.5), arc.point(0.5), 1e-11, "split left");
        assert_point_close(right.point(2.2), arc.point(2.2), 1e-11, "split right");

        let elevated = arc.elevate_degree().expect("elevate");
        assert_eq!(elevated.degree(), 3);
        for i in 0..=20 {
            let t = PI * i as f64 / 20.0;
            assert_point_close(elevated.point(t), arc.point(t), 1e-11, "elevated");
        }

        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let grid = vec![
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.5),
                Point3::new(0.0, 2.0, 0.0),
            ],
            vec![
                Point3::new(1.0, 0.0, 0.2),
                Point3::new(1.0, 1.0, 1.0),
                Point3::new(1.0, 2.0, 0.2),
            ],
            vec![
                Point3::new(2.0, 0.0, 0.0),
                Point3::new(2.0, 1.0, 0.4),
                Point3::new(2.0, 2.0, 0.0),
            ],
        ];
        let surf = BSplineSurface::new(
            2,
            2,
            knots.clone(),
            knots,
            grid,
            vec![vec![1.0, 1.5, 1.0]; 3],
        )
        .expect("surf");
        let iu = surf.iso_u(0.4).expect("iso_u");
        let iv = surf.iso_v(0.7).expect("iso_v");
        assert_point_close(iu.point(0.7), surf.point(0.4, 0.7), 1e-12, "iso_u");
        assert_point_close(iv.point(0.4), surf.point(0.4, 0.7), 1e-12, "iso_v");

        let uv = UvRange::new(
            ParamRange::try_new(-5.0, 5.0).expect("u"),
            ParamRange::try_new(-5.0, 5.0).expect("v"),
        );
        let px = Plane::new(
            Ax3::from_origin_and_z(Point3::new(2.0, 0.0, 0.0), Dir3::X),
            uv,
        );
        let py = Plane::new(
            Ax3::from_origin_and_z(Point3::new(0.0, 3.0, 0.0), Dir3::Y),
            uv,
        );
        let line = intersect_plane_plane(&px, &py, Tolerance::STANDARD).expect("pp line");
        assert!((line.origin().x - 2.0).abs() < 1e-12 && (line.origin().y - 3.0).abs() < 1e-12);
        assert!(line.dir().dot(Dir3::Z).abs() > 1.0 - 1e-12);

        let pz = Plane::new(
            Ax3::from_origin_and_z(Point3::new(0.0, 0.0, 3.0), Dir3::Z),
            uv,
        );
        let sph = Sphere::new(
            Ax3::STANDARD,
            5.0,
            UvRange::new(
                ParamRange::try_new(0.0, TAU).expect("u"),
                ParamRange::try_new(-FRAC_PI_2, FRAC_PI_2).expect("v"),
            ),
        )
        .expect("sph");
        let circ = intersect_plane_sphere(&pz, &sph, Tolerance::STANDARD).expect("ps circle");
        assert!((circ.radius() - 4.0).abs() < 1e-12);
    }

    #[test]
    fn interpolation_uniform_abscissa_and_extrema() {
        use crate::{extrema_curve_curve, interpolate_bspline_curve, uniform_abscissa};

        let pts = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 1.5, 0.2),
            Point3::new(3.0, 0.5, 1.0),
            Point3::new(4.5, 2.0, 0.4),
            Point3::new(6.0, 0.0, -0.5),
        ];
        let curve = interpolate_bspline_curve(&pts).expect("interp");
        assert_eq!(curve.degree(), 3);
        let ts = uniform_abscissa(&curve, 10).expect("abscissa");
        assert_eq!(ts.len(), 11);
        let chord_lens: Vec<f64> = ts
            .windows(2)
            .map(|w| curve.point(w[0]).distance(curve.point(w[1])))
            .collect();
        let avg = chord_lens.iter().sum::<f64>() / chord_lens.len() as f64;
        assert!(chord_lens.iter().all(|&l| (l - avg).abs() / avg < 0.15));

        // Verify skew lines minimum distance = 3.0
        let l1 = Line3d::from_points(Point3::new(-5.0, 0.0, 0.0), Point3::new(5.0, 0.0, 0.0))
            .expect("l1");
        let l2 = Line3d::from_points(Point3::new(0.0, -5.0, 3.0), Point3::new(0.0, 5.0, 3.0))
            .expect("l2");
        let (_, _, p1, p2, dist) =
            extrema_curve_curve(&l1, &l2, 20, Tolerance::STANDARD).expect("extrema");
        assert!((dist - 3.0).abs() < 1e-8);
        assert_point_close(p1, Point3::new(0.0, 0.0, 0.0), 1e-7, "ext p1");
        assert_point_close(p2, Point3::new(0.0, 0.0, 3.0), 1e-7, "ext p2");
    }

    #[test]
    fn cylinder_plane_and_sphere_sphere_intersections() {
        use crate::{CylinderPlaneIntersection, intersect_cylinder_plane, intersect_sphere_sphere};
        let cyl_uv = UvRange::new(
            ParamRange::try_new(0.0, TAU).expect("u"),
            ParamRange::try_new(-10.0, 10.0).expect("v"),
        );
        let cyl = Cylinder::new(Ax3::STANDARD, 2.0, cyl_uv).expect("cyl");
        let p_uv = UvRange::new(
            ParamRange::try_new(-10.0, 10.0).expect("u"),
            ParamRange::try_new(-10.0, 10.0).expect("v"),
        );
        // 60° tilted plane cuts cylinder in an ellipse with major = 2 / cos(60°) = 4, minor = 2.
        let tilt_n = Dir3::try_new(0.0, (PI / 3.0).sin(), (PI / 3.0).cos()).expect("n");
        let plane = Plane::new(
            Ax3::from_origin_and_z(Point3::new(0.0, 0.0, 1.0), tilt_n),
            p_uv,
        );
        match intersect_cylinder_plane(&cyl, &plane, Tolerance::STANDARD) {
            CylinderPlaneIntersection::Ellipse(e) => {
                assert!((e.major_radius() - 4.0).abs() < 1e-10);
                assert!((e.minor_radius() - 2.0).abs() < 1e-10);
                for i in 0..16 {
                    let pt = e.point(TAU * i as f64 / 16.0);
                    assert!(((pt.x * pt.x + pt.y * pt.y).sqrt() - 2.0).abs() < 1e-10);
                    assert!((pt - Point3::new(0.0, 0.0, 1.0)).dot(tilt_n.as_vec()).abs() < 1e-10);
                }
            }
            other => panic!("expected ellipse, got {other:?}"),
        }

        // Parallel slicing plane at x = 1 intersects r = 2 cylinder in 2 lines.
        let side = Plane::new(
            Ax3::from_origin_and_z(Point3::new(1.0, 0.0, 0.0), Dir3::X),
            p_uv,
        );
        match intersect_cylinder_plane(&cyl, &side, Tolerance::STANDARD) {
            CylinderPlaneIntersection::Lines(lines) => assert_eq!(lines.len(), 2),
            other => panic!("expected 2 lines, got {other:?}"),
        }

        let s_uv = UvRange::new(
            ParamRange::try_new(0.0, TAU).expect("u"),
            ParamRange::try_new(-FRAC_PI_2, FRAC_PI_2).expect("v"),
        );
        let s1 = Sphere::new(Ax3::STANDARD, 5.0, s_uv).expect("s1");
        let s2 = Sphere::new(
            Ax3::from_origin_and_z(Point3::new(6.0, 0.0, 0.0), Dir3::Z),
            5.0,
            s_uv,
        )
        .expect("s2");
        let circ = intersect_sphere_sphere(&s1, &s2, Tolerance::STANDARD).expect("ss circle");
        assert!((circ.frame().origin.x - 3.0).abs() < 1e-12);
        assert!((circ.radius() - 4.0).abs() < 1e-12);
    }

    #[test]
    fn offset_curves_surfaces_and_grid_interpolation() {
        use crate::{OffsetCurve3d, OffsetSurface, interpolate_bspline_surface};
        use std::sync::Arc;

        let circle = Arc::new(Circle3d::full(Ax3::STANDARD, 3.0).expect("circle"));
        let off_c = OffsetCurve3d::new(circle, 1.5, Dir3::Z).expect("off curve");
        assert!((off_c.point(0.0).distance(Point3::new(4.5, 0.0, 0.0))).abs() < 1e-12);
        let d_num = (off_c.point(0.5 + 1e-6) - off_c.point(0.5 - 1e-6)) / 2e-6;
        assert!((off_c.d1(0.5) - d_num).norm() < 1e-6);

        let s_uv = UvRange::new(
            ParamRange::try_new(0.0, TAU).expect("u"),
            ParamRange::try_new(-FRAC_PI_2, FRAC_PI_2).expect("v"),
        );
        let sphere = Arc::new(Sphere::new(Ax3::STANDARD, 2.0, s_uv).expect("sphere"));
        let off_s = OffsetSurface::new(sphere, 0.75).expect("off surf");
        assert!((off_s.point(0.3, 0.4).distance(Point3::ORIGIN) - 2.75).abs() < 1e-12);
        let (du, dv) = off_s.d1(0.4, 0.2);
        let n_off = off_s.normal(0.4, 0.2).expect("normal");
        assert!(n_off.as_vec().dot(du).abs() < 1e-5 && n_off.as_vec().dot(dv).abs() < 1e-5);

        let grid: Vec<Vec<Point3>> = (0..4)
            .map(|i| {
                (0..4)
                    .map(|j| {
                        let (x, y) = (i as f64, j as f64);
                        Point3::new(x, y, 0.1 * x * x - 0.1 * y * y + 0.2 * x * y)
                    })
                    .collect()
            })
            .collect();
        let surf = interpolate_bspline_surface(&grid, 3, 3).expect("interp surf");
        for (i, row) in grid.iter().enumerate() {
            for (j, &target) in row.iter().enumerate() {
                let (_, _, _, d) =
                    crate::project_point_on_surface(&surf, target, 12, 12, Tolerance::STANDARD)
                        .expect("proj");
                assert!(d < 1e-6, "grid({i},{j}) err={d}");
            }
        }
    }

    #[test]
    fn ellipse2d_bndlib_and_surface_area_quadrature() {
        use crate::{Ellipse2d, curve_bbox, curve2d_bbox, surface_area_quadrature, surface_bbox};
        use occt_core::Curve2d;

        let e2 = Ellipse2d::full(occt_math::Point2::new(1.0, -2.0), 4.0, 2.0, 0.0).expect("e2");
        let b2 = curve2d_bbox(&e2, 64).expect("b2");
        assert!((b2.min.x + 3.0).abs() < 1e-2 && (b2.max.x - 5.0).abs() < 1e-2);
        assert!((b2.min.y + 4.0).abs() < 1e-2 && b2.max.y.abs() < 1e-2);
        let d_num = (e2.point(0.6 + 1e-6) - e2.point(0.6 - 1e-6)) * 0.5e6;
        assert!((e2.d1(0.6) - d_num).norm() < 1e-5);

        let circ = Circle3d::full(Ax3::STANDARD, 3.0).expect("c");
        let bc = curve_bbox(&circ, 64).expect("bc");
        assert!((bc.min.x + 3.0).abs() < 1e-2 && (bc.max.x - 3.0).abs() < 1e-2);

        let s_uv = UvRange::new(
            ParamRange::try_new(0.0, TAU).expect("u"),
            ParamRange::try_new(-FRAC_PI_2, FRAC_PI_2).expect("v"),
        );
        let sph = Sphere::new(Ax3::STANDARD, 2.5, s_uv).expect("sph");
        let bs = surface_bbox(&sph, 16, 16).expect("bs");
        assert!((bs.max.z - 2.5).abs() < 1e-12);
        let area = surface_area_quadrature(&sph, 8, 8).expect("area");
        let expected = 4.0 * PI * 2.5 * 2.5;
        assert!((area - expected).abs() / expected < 1e-7, "area={area}");
    }
}
