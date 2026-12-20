use std::f64::consts::{FRAC_PI_2, TAU};

use occt_core::{ParamRange, Surface, TessellationParams, TriangleMesh, UvRange};
use occt_math::{Dir3, Point3, Tolerance, Vec3};
use occt_mesh::{
    BooleanOp, MeshBvh, PointClassification, SurfaceTessellator, analyze_mesh_quality,
    boolean_mesh, classify_point_in_mesh, compute_mass_properties, contour_area_2d,
    contour_perimeter, fix_consistent_winding, min_distance_between_meshes, section_mesh_by_plane,
    subdivide_mesh_midpoint,
};

#[derive(Debug)]
struct UnitSphere;
impl Surface for UnitSphere {
    fn domain(&self) -> UvRange {
        UvRange::new(
            ParamRange {
                start: 0.0,
                end: TAU,
            },
            ParamRange {
                start: -FRAC_PI_2,
                end: FRAC_PI_2,
            },
        )
    }
    fn point(&self, u: f64, v: f64) -> Point3 {
        let (su, cu) = u.sin_cos();
        let (sv, cv) = v.sin_cos();
        Point3::new(cv * cu, cv * su, sv)
    }
    fn d1(&self, u: f64, v: f64) -> (Vec3, Vec3) {
        let (su, cu) = u.sin_cos();
        let (sv, cv) = v.sin_cos();
        (
            Vec3::new(-cv * su, cv * cu, 0.0),
            Vec3::new(-sv * cu, -sv * su, cv),
        )
    }
    fn normal(&self, u: f64, v: f64) -> Option<Dir3> {
        let (su, cu) = u.sin_cos();
        let (sv, cv) = v.sin_cos();
        Dir3::try_new(cv * cu, cv * su, sv)
    }
    fn is_u_periodic(&self) -> bool {
        true
    }
}

fn make_box(x0: f64, y0: f64, z0: f64, x1: f64, y1: f64, z1: f64) -> TriangleMesh {
    TriangleMesh {
        positions: vec![
            Point3::new(x0, y0, z0),
            Point3::new(x1, y0, z0),
            Point3::new(x1, y1, z0),
            Point3::new(x0, y1, z0),
            Point3::new(x0, y0, z1),
            Point3::new(x1, y0, z1),
            Point3::new(x1, y1, z1),
            Point3::new(x0, y1, z1),
        ],
        normals: vec![Vec3::Z; 8],
        indices: vec![
            [0, 2, 1],
            [0, 3, 2],
            [4, 5, 6],
            [4, 6, 7],
            [0, 1, 5],
            [0, 5, 4],
            [2, 3, 7],
            [2, 7, 6],
            [1, 2, 6],
            [1, 6, 5],
            [3, 0, 4],
            [3, 4, 7],
        ],
    }
}

#[test]
fn adaptive_sphere_tessellation_is_watertight() {
    let mesh =
        SurfaceTessellator::tessellate_surface(&UnitSphere, false, TessellationParams::default())
            .expect("sphere mesh");
    let report = analyze_mesh_quality(&mesh, Tolerance::STANDARD.with_confusion(1e-5));
    assert!(report.triangle_count > 32);
    assert_eq!(report.degenerate_triangles, 0);
    assert!(report.is_watertight);
    let expected_vol = 4.0 / 3.0 * std::f64::consts::PI;
    assert!((report.signed_volume - expected_vol).abs() < 0.2);
}

#[test]
fn ear_clipping_concave_l_shape() {
    let pts = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(2.0, 0.0, 0.0),
        Point3::new(2.0, 1.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
        Point3::new(1.0, 2.0, 0.0),
        Point3::new(0.0, 2.0, 0.0),
    ];
    let mesh = SurfaceTessellator::tessellate_planar_polygon(&pts, Dir3::Z).expect("L-shape");
    assert_eq!(mesh.triangle_count(), 4);
}

#[test]
fn ear_clipping_square_with_hole_exact_area() {
    let outer = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(4.0, 0.0, 0.0),
        Point3::new(4.0, 4.0, 0.0),
        Point3::new(0.0, 4.0, 0.0),
    ];
    let hole = vec![
        Point3::new(1.0, 1.0, 0.0),
        Point3::new(3.0, 1.0, 0.0),
        Point3::new(3.0, 3.0, 0.0),
        Point3::new(1.0, 3.0, 0.0),
    ];
    let mesh = SurfaceTessellator::tessellate_planar_polygon_with_holes(&outer, &[hole], Dir3::Z)
        .expect("holed square");
    let area: f64 = mesh
        .indices
        .iter()
        .map(|&[a, b, c]| {
            let pa = mesh.positions[a as usize];
            let pb = mesh.positions[b as usize];
            let pc = mesh.positions[c as usize];
            0.5 * (pb - pa).cross(pc - pa).dot(Dir3::Z.as_vec())
        })
        .sum();
    assert!((area - 12.0).abs() < 1e-9);
}

#[test]
fn mass_properties_and_point_classification_for_box() {
    let (a, b, c) = (2.0, 3.0, 4.0);
    let mesh = make_box(0.0, 0.0, 0.0, a, b, c);
    let props = compute_mass_properties(&mesh).expect("props");
    assert!((props.volume - 24.0).abs() < 1e-10);
    assert!((props.surface_area - 52.0).abs() < 1e-10);
    assert!(props.centroid.distance(Point3::new(1.0, 1.5, 2.0)) < 1e-10);
    let expected_ixx = 24.0 / 12.0 * (b * b + c * c);
    assert!((props.inertia[0][0] - expected_ixx).abs() < 1e-10);

    let tol = Tolerance::STANDARD;
    assert_eq!(
        classify_point_in_mesh(&mesh, Point3::new(1.0, 1.5, 2.0), tol),
        PointClassification::Inside
    );
    assert_eq!(
        classify_point_in_mesh(&mesh, Point3::new(5.0, 1.5, 2.0), tol),
        PointClassification::Outside
    );
    assert_eq!(
        classify_point_in_mesh(&mesh, Point3::new(1.0, 0.0, 2.0), tol),
        PointClassification::OnBoundary
    );
}

#[test]
fn csg_boolean_fuse_cut_common_exact_volumes() {
    let a = make_box(0.0, 0.0, 0.0, 2.0, 2.0, 2.0);
    let b = make_box(1.0, 0.0, 0.0, 3.0, 2.0, 2.0);
    assert!(
        (boolean_mesh(&a, &b, BooleanOp::Fuse)
            .expect("fuse")
            .signed_volume()
            - 12.0)
            .abs()
            < 1e-6
    );
    assert!(
        (boolean_mesh(&a, &b, BooleanOp::Cut)
            .expect("cut")
            .signed_volume()
            - 4.0)
            .abs()
            < 1e-6
    );
    assert!(
        (boolean_mesh(&a, &b, BooleanOp::Common)
            .expect("common")
            .signed_volume()
            - 4.0)
            .abs()
            < 1e-6
    );

    let inner = make_box(0.5, 0.5, 0.5, 1.5, 1.5, 1.5);
    assert!(
        (boolean_mesh(&a, &inner, BooleanOp::Cut)
            .expect("hollow")
            .signed_volume()
            - 7.0)
            .abs()
            < 1e-6
    );

    let far = make_box(10.0, 0.0, 0.0, 12.0, 2.0, 2.0);
    assert!(
        (boolean_mesh(&a, &far, BooleanOp::Fuse)
            .expect("disjoint")
            .signed_volume()
            - 16.0)
            .abs()
            < 1e-6
    );
}

#[test]
fn bvh_and_winding_repair_recover_inverted_box() {
    let mut inverted = TriangleMesh {
        positions: make_box(0.0, 0.0, 0.0, 2.0, 2.0, 2.0).positions,
        normals: vec![Vec3::Z; 8],
        indices: vec![
            [0, 1, 2],
            [0, 3, 2],
            [4, 6, 5],
            [4, 7, 6],
            [0, 5, 1],
            [0, 4, 5],
            [2, 7, 3],
            [2, 6, 7],
            [1, 6, 2],
            [1, 5, 6],
            [3, 4, 0],
            [3, 7, 4],
        ],
    };
    inverted.indices[1].swap(1, 2);
    let fixed = fix_consistent_winding(&inverted, Tolerance::STANDARD);
    let qa = analyze_mesh_quality(&fixed, Tolerance::STANDARD);
    assert!(qa.is_watertight);
    assert!((qa.signed_volume - 8.0).abs() < 1e-9);

    let bvh = MeshBvh::build(&fixed);
    assert!((bvh.min_distance_squared(Point3::new(3.0, 1.0, 1.0)) - 1.0).abs() < 1e-12);
    assert_eq!(
        classify_point_in_mesh(&fixed, Point3::new(1.0, 1.0, 1.0), Tolerance::STANDARD),
        PointClassification::Inside
    );
}

#[test]
fn section_plane_and_min_distance_between_meshes() {
    let box_a = make_box(0.0, 0.0, 0.0, 4.0, 3.0, 2.0);
    let loops = section_mesh_by_plane(
        &box_a,
        Point3::new(0.0, 0.0, 1.0),
        Dir3::Z,
        Tolerance::STANDARD,
    );
    assert_eq!(loops.len(), 1);
    assert!((contour_area_2d(&loops[0], Dir3::Z) - 12.0).abs() < 1e-9);
    assert!((contour_perimeter(&loops[0], true) - 14.0).abs() < 1e-9);

    let sphere =
        SurfaceTessellator::tessellate_surface(&UnitSphere, false, TessellationParams::default())
            .expect("sphere");
    let s_loops = section_mesh_by_plane(&sphere, Point3::ORIGIN, Dir3::Z, Tolerance::STANDARD);
    assert_eq!(s_loops.len(), 1);
    assert!((contour_area_2d(&s_loops[0], Dir3::Z) - std::f64::consts::PI).abs() < 0.08);

    let box_b = make_box(7.0, 0.0, 0.0, 9.0, 3.0, 2.0);
    let (pa, pb, dist) = min_distance_between_meshes(&box_a, &box_b).expect("distance");
    assert!((dist - 3.0).abs() < 1e-9);
    assert!((pa.x - 4.0).abs() < 1e-9 && (pb.x - 7.0).abs() < 1e-9);
}

#[test]
fn bvh_raycast_closest_and_midpoint_subdivision() {
    let b = make_box(0.0, 0.0, 0.0, 2.0, 2.0, 2.0);
    let bvh = MeshBvh::build(&b);
    let hit = bvh
        .raycast_closest(Point3::new(-3.0, 1.0, 1.0), Dir3::X)
        .expect("hit");
    assert!((hit.distance - 3.0).abs() < 1e-9);
    assert!(hit.point.distance(Point3::new(0.0, 1.0, 1.0)) < 1e-9);
    assert!((hit.normal - Vec3::new(-1.0, 0.0, 0.0)).norm() < 1e-9);
    assert!(
        bvh.raycast_closest(Point3::new(-3.0, 5.0, 1.0), Dir3::X)
            .is_none()
    );
    let q = Point3::new(3.5, 1.2, 0.8);
    let (cp, d2, tri_idx) = bvh.closest_triangle(q).expect("closest tri");
    let (cp_only, d2_only) = bvh.closest_point(q).expect("closest pt");
    assert_eq!(cp, cp_only);
    assert!((d2 - d2_only).abs() < 1e-12);
    assert!((d2 - 2.25).abs() < 1e-12);
    let tri = b.indices[tri_idx];
    assert!(
        tri.iter()
            .all(|&vi| (b.positions[vi as usize].x - 2.0).abs() < 1e-12)
    );

    let sub = subdivide_mesh_midpoint(&b);
    assert_eq!(sub.triangle_count(), 48);
    let qa = analyze_mesh_quality(&sub, Tolerance::STANDARD);
    assert!(qa.is_watertight);
    assert!((qa.signed_volume - 8.0).abs() < 1e-9);
}
