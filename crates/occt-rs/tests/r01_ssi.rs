//! Contracts of `intersect_surfaces_traced`: parameters, ends, seams, singular
//! points, tangency, overlap and scale invariance.

mod r01_common;

use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use occt_rs::core::{Surface, TransformedSurface};
use occt_rs::geom::{
    BSplineSurface, BranchEnd, BranchKind, Cone, ContactKind, Cylinder, IntersectionStatus, Plane,
    RectangularTrimmedSurface, Sphere, SurfaceIntersectionFitOptions, SurfaceTraceOptions, Torus,
    TracedIntersection, fit_intersection_branch_with_pcurves, intersect_surfaces_traced,
    intersect_surfaces_traced_with_options,
};
use occt_rs::math::{Ax3, Dir3, Point3, Tolerance, Trsf};
use r01_common::{total_length, uv, worst_residual};

fn frame(o: [f64; 3], z: Dir3, x: Dir3) -> Ax3 {
    Ax3::try_from_origin_z_x(Point3::new(o[0], o[1], o[2]), z, x).unwrap_or_else(|| panic!("frame"))
}

fn at(o: [f64; 3]) -> Ax3 {
    frame(o, Dir3::Z, Dir3::X)
}

fn plane(z: f64, half: f64) -> Plane {
    Plane::new(at([0.0, 0.0, z]), uv(-half, half, -half, half))
}

fn rect(u0: f64, u1: f64, v0: f64, v1: f64) -> Plane {
    Plane::new(Ax3::STANDARD, uv(u0, u1, v0, v1))
}

fn cylinder(r: f64, f: Ax3) -> Cylinder {
    Cylinder::new(f, r, uv(0.0, TAU, -5.0, 5.0)).unwrap_or_else(|e| panic!("cylinder: {e}"))
}

fn sphere(o: [f64; 3], r: f64) -> Sphere {
    Sphere::new(at(o), r, uv(0.0, TAU, -FRAC_PI_2, FRAC_PI_2))
        .unwrap_or_else(|e| panic!("sphere: {e}"))
}

fn torus() -> Torus {
    Torus::new(Ax3::STANDARD, 3.0, 1.0, uv(0.0, TAU, 0.0, TAU))
        .unwrap_or_else(|e| panic!("torus: {e}"))
}

/// Exact Bezier patch `z = a x^2 + b y^2 + c` over `[-1, 1]^2` (shifted).
fn quadric(a: f64, b: f64, c: f64, shift: [f64; 2]) -> BSplineSurface {
    let xs = [-1.0, 0.0, 1.0];
    let q = [1.0, -1.0, 1.0];
    let grid = (0..3)
        .map(|i| {
            (0..3)
                .map(|j| Point3::new(xs[i] + shift[0], xs[j] + shift[1], a * q[i] + b * q[j] + c))
                .collect()
        })
        .collect();
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    BSplineSurface::new(2, 2, knots.clone(), knots, grid, vec![vec![1.0; 3]; 3])
        .unwrap_or_else(|e| panic!("patch: {e}"))
}

fn run(a: &dyn Surface, b: &dyn Surface) -> TracedIntersection {
    let result = intersect_surfaces_traced(a, b, Tolerance::STANDARD)
        .unwrap_or_else(|e| panic!("intersection: {e}"));
    assert!(result.complete, "incomplete: {:?}", result.status());
    let residual = worst_residual(&result, a, b);
    assert!(residual <= 1e-7, "residual {residual:e}");
    result
}

#[test]
fn tiny_loops_are_found() {
    let dome = quadric(-1.0, -1.0, 2.0, [0.013, 0.027]);
    for depth in [1e-2_f64, 1e-4, 1e-6] {
        let result = run(&dome, &plane(2.0 - depth, 3.0));
        assert_eq!(result.branches.len(), 1, "depth {depth:e}");
        assert!(result.branches[0].closed);
        let expected = TAU * depth.sqrt();
        let length = result.branches[0].length();
        assert!((length - expected).abs() <= 1e-4 * expected, "{length}");
    }
}

#[test]
fn contact_within_tolerance_and_small_gap_differ() {
    let dome = quadric(-1.0, -1.0, 2.0, [0.013, 0.027]);
    let touch = run(&dome, &plane(2.0, 3.0));
    assert_eq!(touch.status(), IntersectionStatus::Tangential);
    assert_eq!(touch.contacts.len(), 1);
    assert_eq!(touch.contacts[0].kind, ContactKind::Touch);
    let apart = run(&dome, &plane(2.0001, 3.0));
    assert_eq!(apart.status(), IntersectionStatus::Disjoint);
}

#[test]
fn close_branches_stay_separate() {
    let saddle = quadric(1.0, -1.0, 0.0, [0.0, 0.0]);
    for height in [1e-4, 1e-6] {
        let result = run(&saddle, &plane(height, 3.0));
        assert_eq!(result.branches.len(), 2, "height {height:e}");
        // The two arcs lie on opposite sides of the saddle.
        let sides: Vec<f64> = result
            .branches
            .iter()
            .map(|b| b.samples[b.samples.len() / 2].point.x.signum())
            .collect();
        assert_ne!(sides[0], sides[1]);
    }
}

#[test]
fn crossing_point_splits_into_four_arms() {
    let saddle = quadric(1.0, -1.0, 0.0, [0.0, 0.0]);
    let result = run(&saddle, &plane(0.0, 3.0));
    assert_eq!(result.branches.len(), 4);
    assert_eq!(result.contacts.len(), 1);
    assert_eq!(result.contacts[0].kind, ContactKind::Crossing);
    for branch in &result.branches {
        let ends = [branch.start, branch.end];
        assert!(ends.contains(&BranchEnd::Singular), "{ends:?}");
        assert!(ends.contains(&BranchEnd::Boundary), "{ends:?}");
        assert!((branch.length() - 2.0_f64.sqrt()).abs() < 1e-6);
    }
}

#[test]
fn open_ends_land_on_a_domain_boundary() {
    let saddle = quadric(1.0, -1.0, 0.0, [0.0, 0.0]);
    let cut = plane(0.25, 3.0);
    let result = run(&saddle, &cut);
    assert_eq!(result.branches.len(), 2);
    for branch in &result.branches {
        for (end, sample) in [
            (branch.start, branch.samples[0]),
            (branch.end, branch.samples[branch.samples.len() - 1]),
        ] {
            assert_eq!(end, BranchEnd::Boundary);
            let p = sample.uv1;
            let on = p.x == 0.0 || p.x == 1.0 || p.y == 0.0 || p.y == 1.0;
            assert!(on, "not on the boundary: {p:?}");
        }
    }
}

#[test]
fn periodic_parameters_are_continuous_and_split_at_seams() {
    let cyl = cylinder(2.0, Ax3::STANDARD);
    // Tilted plane: an ellipse winding once around the cylinder.
    let normal = Dir3::try_new(0.3, -0.2, 1.0).expect("normal");
    let x = Dir3::try_new(1.0, 0.0, -0.3).expect("x");
    let cut = Plane::new(frame([0.0; 3], normal, x), uv(-6.0, 6.0, -6.0, 6.0));
    let result = run(&cyl, &cut);
    assert_eq!(result.branches.len(), 1);
    let branch = &result.branches[0];
    assert!(branch.closed);
    for pair in branch.samples.windows(2) {
        assert!((pair[1].uv1.x - pair[0].uv1.x).abs() < 0.3);
    }
    let winding = branch.samples[branch.samples.len() - 1].uv1.x - branch.samples[0].uv1.x;
    assert!((winding.abs() - TAU).abs() < 1e-9, "{winding}");

    let pieces = branch
        .split_at_seams(&cyl, &cut, Tolerance::STANDARD)
        .expect("split");
    assert_eq!(pieces.len(), 1, "one seam on a loop gives one open piece");
    let piece = &pieces[0];
    assert!(!piece.closed);
    assert!(
        piece
            .samples
            .iter()
            .all(|s| s.uv1.x >= 0.0 && s.uv1.x <= TAU)
    );
    let (first, last) = (piece.samples[0], piece.samples[piece.samples.len() - 1]);
    assert!((first.uv1.x - last.uv1.x).abs() == TAU);
    assert!(first.point.distance(last.point) < 1e-9);
    assert!((piece.length() - branch.length()).abs() < 1e-6 * branch.length());
}

#[test]
fn traced_branches_feed_the_pcurve_fitter() {
    let tube = cylinder(1.5, Ax3::STANDARD);
    let ball = sphere([1.0, 0.0, 0.0], 3.0);
    let result = run(&tube, &ball);
    assert!(!result.branches.is_empty());
    let options = SurfaceIntersectionFitOptions {
        tolerance: 1e-3,
        max_control_points: 128,
        ..SurfaceIntersectionFitOptions::default()
    };
    for branch in &result.branches {
        let fit = fit_intersection_branch_with_pcurves(
            &branch.to_intersection_branch(),
            &tube,
            &ball,
            options,
        )
        .unwrap_or_else(|e| panic!("fit: {e}"));
        assert!(fit.curve_3d.max_deviation <= options.tolerance);
        assert!(fit.pcurve_s1.max_surface_deviation <= options.tolerance);
        assert!(fit.pcurve_s2.max_surface_deviation <= options.tolerance);
    }
}

#[test]
fn pole_appears_as_a_degenerate_parameter_edge() {
    let ball = sphere([0.0; 3], 2.0);
    let meridian = Plane::new(frame([0.0; 3], Dir3::X, Dir3::Y), uv(-4.0, 4.0, -4.0, 4.0));
    let result = run(&ball, &meridian);
    assert_eq!(result.branches.len(), 1);
    let branch = &result.branches[0];
    assert!(branch.closed);
    let jumps: Vec<_> = branch
        .samples
        .windows(2)
        .filter(|w| (w[1].uv1.x - w[0].uv1.x).abs() > 0.5)
        .collect();
    assert_eq!(jumps.len(), 2);
    for w in jumps {
        assert!(w[0].point.distance(w[1].point) < 1e-9);
        assert!((w[0].uv1.y.abs() - FRAC_PI_2).abs() < 1e-12);
        assert!(((w[1].uv1.x - w[0].uv1.x).abs() - PI).abs() < 1e-6);
    }
}

#[test]
fn tangent_curves_are_labelled() {
    let line = run(
        &cylinder(1.0, Ax3::STANDARD),
        &cylinder(2.0, at([3.0, 0.0, 0.0])),
    );
    let ring = run(&torus(), &plane(1.0, 6.0));
    let belt = run(&sphere([0.0; 3], 2.0), &cylinder(2.0, Ax3::STANDARD));
    for (result, length) in [(line, 10.0), (ring, 6.0 * PI), (belt, 4.0 * PI)] {
        assert_eq!(result.status(), IntersectionStatus::Tangential);
        assert_eq!(result.branches.len(), 1);
        assert_eq!(result.branches[0].kind, BranchKind::Tangent);
        assert!((result.branches[0].length() - length).abs() < 1e-6 * length);
    }
}

#[test]
fn isolated_contacts_are_points() {
    let big = sphere([0.0; 3], 2.0);
    for other in [
        sphere([3.0, 0.0, 0.0], 1.0),
        sphere([1.0, 0.0, 0.0], 1.0),
        sphere([-3.0, 0.0, 0.0], 1.0),
    ] {
        let result = run(&big, &other);
        assert_eq!(result.status(), IntersectionStatus::Tangential);
        assert!(result.branches.is_empty());
        assert_eq!(result.contacts.len(), 1);
    }
    let cone = Cone::new(Ax3::STANDARD, 0.0, 0.5, uv(0.0, TAU, -3.0, 3.0)).expect("cone");
    let apex = run(&cone, &plane(0.0, 3.0));
    assert_eq!(apex.status(), IntersectionStatus::Tangential);
    assert!(apex.contacts[0].sample.point.distance(Point3::ORIGIN) < 1e-6);
}

#[test]
fn coplanar_faces_report_overlap_or_shared_edge() {
    let base = rect(-2.0, 1.0, -2.0, 1.0);
    let partial = run(&base, &rect(-0.3, 3.0, -0.7, 2.0));
    assert_eq!(partial.status(), IntersectionStatus::Overlapping);
    let region = partial.overlaps[0];
    assert!(region.same_orientation);
    assert!((region.uv1_min.x + 0.3).abs() < 0.2 && (region.uv1_max.x - 1.0).abs() < 1e-9);
    assert!((region.uv1_min.y + 0.7).abs() < 0.2 && (region.uv1_max.y - 1.0).abs() < 1e-9);

    let adjacent = run(&base, &rect(1.0, 3.0, -2.0, 1.0));
    assert_eq!(adjacent.status(), IntersectionStatus::Tangential);
    assert!((total_length(&adjacent) - 3.0).abs() < 1e-9);
}

#[test]
fn near_offset_surfaces_are_disjoint() {
    let result = run(&sphere([0.0; 3], 2.0), &sphere([0.0; 3], 2.001));
    assert_eq!(result.status(), IntersectionStatus::Disjoint);
}

#[test]
fn mirrored_and_trimmed_wrappers_are_supported() {
    let ball: Arc<dyn Surface> = Arc::new(sphere([1.0, 0.0, 0.0], 3.0));
    let mirror = Trsf::mirror_plane(Point3::ORIGIN, Dir3::X);
    let mirrored = TransformedSurface::new(ball.clone(), mirror);
    let tube: Arc<dyn Surface> = Arc::new(cylinder(1.5, Ax3::STANDARD));
    let plain = run(ball.as_ref(), tube.as_ref());
    let flipped = run(&mirrored, tube.as_ref());
    assert_eq!(flipped.branches.len(), plain.branches.len());
    assert!((total_length(&flipped) - total_length(&plain)).abs() < 1e-6);

    // A trimmed sphere is not periodic: its parameter range is a hard boundary.
    let trimmed = RectangularTrimmedSurface::new(ball, uv(0.0, PI, -1.0, 1.0)).expect("trim");
    let half = run(&trimmed, tube.as_ref());
    assert!(!half.branches.is_empty());
    for branch in &half.branches {
        assert_eq!(
            [branch.start, branch.end],
            [BranchEnd::Boundary, BranchEnd::Boundary]
        );
        assert!(
            branch
                .samples
                .iter()
                .all(|s| s.uv1.x >= 0.0 && s.uv1.x <= PI)
        );
    }
}

#[test]
fn results_do_not_depend_on_the_model_scale() {
    let mut shapes = Vec::new();
    for scale in [1e-3, 1.0, 1e4] {
        let dom = uv(0.0, TAU, -5.0 * scale, 5.0 * scale);
        let a = Cylinder::new(Ax3::STANDARD, 2.0 * scale, dom).expect("a");
        let side = frame([0.0; 3], Dir3::X, Dir3::Y);
        let b = Cylinder::new(side, 1.2 * scale, dom).expect("b");
        let tol = Tolerance::STANDARD.with_confusion(1e-7 * scale.max(1.0));
        let result = intersect_surfaces_traced(&a, &b, tol).expect("scaled");
        let samples: usize = result.branches.iter().map(|b| b.samples.len()).sum();
        shapes.push((
            result.branches.len(),
            samples,
            total_length(&result) / scale,
        ));
    }
    for (count, samples, length) in &shapes {
        assert_eq!(*count, shapes[1].0);
        assert!(
            samples.abs_diff(shapes[1].1) <= 4,
            "{samples} {}",
            shapes[1].1
        );
        assert!((length - shapes[1].2).abs() < 1e-6 * length);
    }
}

#[test]
fn finer_chord_tolerance_adds_samples() {
    let a = cylinder(2.0, Ax3::STANDARD);
    let b = sphere([1.0, 0.0, 0.0], 3.0);
    let coarse = run(&a, &b);
    let options = SurfaceTraceOptions {
        chord_tolerance: 1e-6,
        ..SurfaceTraceOptions::default()
    };
    let fine =
        intersect_surfaces_traced_with_options(&a, &b, Tolerance::STANDARD, options).expect("fine");
    let count = |r: &TracedIntersection| r.branches.iter().map(|b| b.samples.len()).sum::<usize>();
    assert!(count(&fine) > 2 * count(&coarse));
    let bad = SurfaceTraceOptions {
        resolution: 0,
        ..SurfaceTraceOptions::default()
    };
    assert!(intersect_surfaces_traced_with_options(&a, &b, Tolerance::STANDARD, bad).is_err());
}
