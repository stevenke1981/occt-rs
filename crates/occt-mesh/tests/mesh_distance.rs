use occt_core::{KernelError, TriangleMesh};
use occt_math::{Point3, Vec3, closest_points_between_triangles};
use occt_mesh::{min_distance_between_meshes, min_distance_between_meshes_with_limit};

fn append_triangle(mesh: &mut TriangleMesh, points: [Point3; 3]) {
    let start = mesh.positions.len() as u32;
    mesh.positions.extend(points);
    mesh.indices.push([start, start + 1, start + 2]);
}

#[test]
fn traverses_both_trees_to_find_piercing_and_ignores_loose_vertices() {
    let mut a = TriangleMesh::new();
    let mut b = TriangleMesh::new();
    for i in 0..35 {
        let x = f64::from(i) * 10.;
        append_triangle(
            &mut a,
            [
                Point3::new(x, 0., 0.),
                Point3::new(x + 2., 0., 0.),
                Point3::new(x, 2., 0.),
            ],
        );
        let z = if i == 19 { -1. } else { 3. };
        append_triangle(
            &mut b,
            [
                Point3::new(x + 0.3, 0.2, z),
                Point3::new(x + 0.3, 0.2, z + 4.),
                Point3::new(x + 0.3, 0.4, z + 4.),
            ],
        );
    }
    let (pa, pb, d) = min_distance_between_meshes(&a, &b).expect("pierces indexed triangle");
    assert_eq!(d, 0.);
    assert_eq!(pa, pb);
    assert_eq!(pa.x, 190.3);
    assert_eq!(pa.z, 0.);

    b.positions[19 * 3].z = 3.;
    b.positions.push(a.positions[0]);
    let (pa, pb, d) = min_distance_between_meshes(&a, &b).expect("disjoint indexed triangles");
    assert_eq!(d, 3.);
    assert_eq!(d, pa.distance(pb));
}

#[test]
fn bvh_distance_matches_an_exhaustive_search_in_both_orders() {
    let mut a = TriangleMesh::new();
    let mut b = TriangleMesh::new();
    for i in 0..35 {
        let x = f64::from(i) * 2.;
        let y = f64::from(i % 7) * 1.43;
        append_triangle(
            &mut a,
            [
                Point3::new(x, y, 0.),
                Point3::new(x + 0.47, y - 0.61, 1.),
                Point3::new(x + 1.12, y + 1.36, 0.26),
            ],
        );
        let origin = Point3::new(70.1 - x, y - 0.83, 1.75 + f64::from(i % 3));
        append_triangle(
            &mut b,
            [
                origin,
                origin + Vec3::new(0.23, 0.37, 1.36),
                origin + Vec3::new(0.53, 0.73, 0.22),
            ],
        );
    }
    let mut exhaustive = f64::INFINITY;
    for ai in &a.indices {
        for bi in &b.indices {
            exhaustive = exhaustive.min(
                closest_points_between_triangles(
                    ai.map(|i| a.positions[i as usize]),
                    bi.map(|i| b.positions[i as usize]),
                )
                .2,
            );
        }
    }
    for (a, b) in [(&a, &b), (&b, &a)] {
        let (pa, pb, d) = min_distance_between_meshes(a, b).expect("valid meshes");
        assert!(d.is_finite() && d > 0.);
        assert!((d - exhaustive.sqrt()).abs() < 1e-13);
        assert!((pa.distance(pb) - d).abs() < 1e-13);
    }
}

#[test]
fn rejects_empty_out_of_bounds_and_nonfinite_meshes() {
    let mut valid = TriangleMesh::new();
    append_triangle(&mut valid, [Point3::ORIGIN; 3]);

    let mut invalid = TriangleMesh::new();
    assert!(min_distance_between_meshes(&valid, &invalid).is_err());
    invalid.indices.push([0, 1, 2]);
    assert!(min_distance_between_meshes(&invalid, &valid).is_err());
    invalid.positions = vec![Point3::new(f64::NAN, 0., 0.); 3];
    assert!(min_distance_between_meshes(&valid, &invalid).is_err());
}

#[test]
fn rescales_distances_that_would_overflow_or_underflow_when_squared() {
    for magnitude in [1e-170, 1e170, f64::from_bits(1)] {
        let mut a = TriangleMesh::new();
        let mut b = TriangleMesh::new();
        append_triangle(&mut a, [Point3::ORIGIN; 3]);
        let target = Point3::new(magnitude, 0.0, 0.0);
        append_triangle(&mut b, [target; 3]);
        let (pa, pb, distance) = min_distance_between_meshes(&a, &b).expect("scaled point pair");
        assert_eq!(pa, Point3::ORIGIN);
        assert_eq!(pb, target);
        assert!(distance.is_finite() && distance > 0.0);
        assert!((distance / magnitude - 1.0).abs() < 1e-15);
    }

    for scale in [1e-170, 1e170] {
        let p = |x, y, z| Point3::new(x * scale, y * scale, z * scale);
        let mut a = TriangleMesh::new();
        let mut b = TriangleMesh::new();
        append_triangle(&mut a, [p(0., 0., 0.), p(4., 0., 0.), p(0., 4., 0.)]);
        append_triangle(&mut b, [p(1., 1., -1.), p(1., 1., 1.), p(1., 2., 1.)]);
        let (pa, pb, distance) = min_distance_between_meshes(&a, &b).expect("scaled piercing");
        assert_eq!((pa, pb, distance), (p(1., 1., 0.), p(1., 1., 0.), 0.0));
    }
}

#[test]
fn reports_unrepresentable_distance_and_coordinate_ranges() {
    let mut a = TriangleMesh::new();
    let mut b = TriangleMesh::new();
    append_triangle(&mut a, [Point3::new(-f64::MAX, 0., 0.); 3]);
    append_triangle(&mut b, [Point3::new(f64::MAX, 0., 0.); 3]);
    assert!(matches!(
        min_distance_between_meshes(&a, &b),
        Err(KernelError::InvalidParameter { .. })
    ));

    a.positions[0] = Point3::new(1e-170, 0., 0.);
    assert!(matches!(
        min_distance_between_meshes(&a, &b),
        Err(KernelError::InvalidParameter { .. })
    ));
}

#[test]
fn enforces_the_leaf_pair_budget_without_returning_an_approximation() {
    let mut a = TriangleMesh::new();
    let mut b = TriangleMesh::new();
    append_triangle(
        &mut a,
        [
            Point3::ORIGIN,
            Point3::new(4., 0., 0.),
            Point3::new(0., 4., 0.),
        ],
    );
    append_triangle(
        &mut b,
        [
            Point3::new(1., 1., -1.),
            Point3::new(1., 1., 1.),
            Point3::new(1., 2., 1.),
        ],
    );
    assert!(matches!(
        min_distance_between_meshes_with_limit(&a, &b, 0),
        Err(KernelError::UnsupportedOperation { .. })
    ));
    let expected = (Point3::new(1., 1., 0.), Point3::new(1., 1., 0.), 0.);
    assert_eq!(
        min_distance_between_meshes_with_limit(&a, &b, 1),
        Ok(expected)
    );
    assert_eq!(min_distance_between_meshes(&a, &b), Ok(expected));
    assert_eq!(
        min_distance_between_meshes_with_limit(&a, &a, 0),
        Ok((Point3::ORIGIN, Point3::ORIGIN, 0.))
    );
}
