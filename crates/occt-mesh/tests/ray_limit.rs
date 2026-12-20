use occt_core::TriangleMesh;
use occt_math::{Dir3, Point3};
use occt_mesh::MeshBvh;

fn layers(count: u32) -> TriangleMesh {
    let mut m = TriangleMesh::new();
    for i in 0..count {
        let z = f64::from(i + 1);
        m.positions.extend([
            Point3::new(0., 0., z),
            Point3::new(1., 0., z),
            Point3::new(0., 1., z),
        ]);
        m.indices.push([3 * i, 3 * i + 1, 3 * i + 2]);
    }
    m
}
#[test]
fn bounded_hits_agree_with_filtered_rays() {
    for count in [0, 1, 32, 57] {
        let m = layers(count);
        let tree = MeshBvh::build(&m);
        for x in [-1., 0., 0.2, 1.] {
            for z in [0., 1., 1.75, 40.] {
                let p = Point3::new(x, 0., z);
                for d in [Dir3::Z, Dir3::NEG_Z, Dir3::X] {
                    let reference = tree.raycast_closest(p, d);
                    for r in [f64::NAN, -1., 0., 0.25, 0.99, 1., 1.01, 20., f64::INFINITY] {
                        assert_eq!(
                            tree.raycast_nearest_within(p, d, r),
                            reference.filter(|h| h.distance <= r)
                        );
                        assert_eq!(
                            tree.raycast_closest_within(p, d, r),
                            reference.filter(|h| h.distance <= r)
                        );
                    }
                }
            }
        }
    }
    let m = layers(32);
    let tree = MeshBvh::build(&m);
    let o = Point3::new(0.2, 0.1, 0.);
    let hit = tree
        .raycast_closest_within(o, Dir3::Z, 1.)
        .expect("inclusive endpoint");
    assert_eq!(hit.triangle_index, 0);
    assert_eq!(hit.distance, 1.);
    assert!(tree.raycast_closest_within(o, Dir3::Z, 0.999).is_none());
}

#[test]
#[ignore = "manual timing of bounded versus post-filtered depth queries"]
fn ray_timing() {
    let m = layers(512);
    let tree = MeshBvh::build(&m);
    let mut samples = [Vec::new(), Vec::new()];
    for i in 0..12 {
        for k in [i % 2, 1 - i % 2] {
            let t = std::time::Instant::now();
            let mut hits = 0;
            for n in 0..2000 {
                let p = Point3::new(f64::from(n) * 0.0003, 0.1, 0.);
                let limit = if n % 2 == 0 { 0.5 } else { 2. };
                let result = if k == 0 {
                    tree.raycast_closest(p, Dir3::Z)
                        .filter(|h| h.distance <= limit)
                } else {
                    tree.raycast_closest_within(p, Dir3::Z, limit)
                };
                if std::hint::black_box(result).is_some() {
                    hits += 1
                }
            }
            assert_eq!(hits, 1000);
            if i != 0 {
                samples[k].push(t.elapsed().as_micros())
            }
        }
    }
    for data in &mut samples {
        data.sort_unstable();
    }
    println!(
        "2000 rays, 512 layers, 11 samples, median us filtered {} bounded {}",
        samples[0][5], samples[1][5]
    );
}

#[test]
fn oblique_skinny_and_tied_faces() {
    let mut mesh = TriangleMesh::new();
    mesh.positions.extend([
        Point3::new(0., 0., 1.),
        Point3::new(1., 0., 1.),
        Point3::new(0., 1e-5, 1.),
    ]);
    mesh.indices = vec![[0, 1, 2]; 18];
    let b = MeshBvh::build(&mesh);
    let p = Point3::new(-0.75, 1e-6, 0.);
    let d = Dir3::try_from_vec(occt_math::Vec3::new(1., 0., 1.)).expect("direction");
    let hit = b.raycast_closest(p, d).expect("skinny hit");
    assert_eq!(
        b.raycast_nearest_within(p, d, hit.distance)
            .expect("tie")
            .triangle_index,
        0
    );
    assert_eq!(b.raycast_closest_within(p, d, hit.distance), Some(hit));
    assert!(
        b.raycast_closest_within(p, d, hit.distance - 1e-7)
            .is_none()
    );
}
#[test]
#[ignore = "manual timing of bounded versus near-first depth queries"]
fn near_ray_timing() {
    let m = layers(512);
    let tree = MeshBvh::build(&m);
    let mut samples = [Vec::new(), Vec::new()];
    for i in 0..12 {
        for k in [i % 2, 1 - i % 2] {
            let t = std::time::Instant::now();
            let mut hits = 0;
            for n in 0..2000 {
                let p = Point3::new(f64::from(n) * 0.0003, 0.1, 0.);
                let limit = if n % 2 == 0 { 512. } else { 250. };
                let result = if k == 0 {
                    tree.raycast_closest_within(p, Dir3::Z, limit)
                } else {
                    tree.raycast_nearest_within(p, Dir3::Z, limit)
                };
                if std::hint::black_box(result).is_some() {
                    hits += 1
                }
            }
            assert_eq!(hits, 2000);
            if i != 0 {
                samples[k].push(t.elapsed().as_micros())
            }
        }
    }
    for data in &mut samples {
        data.sort_unstable();
    }
    println!(
        "2000 rays, 512 layers, 11 samples, median us bounded {} near {}",
        samples[0][5], samples[1][5]
    );
}

#[test]
fn rounded_hit_must_not_cull_equal_sibling() {
    let mut mesh = TriangleMesh::new();
    for scale in [1., 2.] {
        let i = mesh.positions.len() as u32;
        mesh.positions.extend([
            Point3::new(0., 0., 0.3),
            Point3::new(scale, scale, 0.3),
            Point3::new(scale, scale * 1.0001, 0.3),
        ]);
        mesh.indices.extend([[i, i + 1, i + 2]; 8]);
    }
    let b = MeshBvh::build(&mesh);
    let p = Point3::new(0.25, 0.2500125, 0.);
    let hit = b.raycast_nearest_within(p, Dir3::Z, 1.).expect("hit");
    assert_eq!(hit.triangle_index, 0);
    assert_eq!(
        b.raycast_nearest_within(p, Dir3::Z, hit.distance),
        Some(hit)
    );
}

#[test]
fn deferred_entries_match_unordered_traversal() {
    let mesh = layers(257);
    let b = MeshBvh::build(&mesh);
    for i in 0..1024 {
        let origin = Point3::new(
            f64::from(i % 19) * 0.08 - 0.25,
            0.125,
            f64::from(i % 271) - 4.25,
        );
        for z in [1., -1.] {
            let d = Dir3::try_from_vec(occt_math::Vec3::new(0.012, -0.0001, z)).expect("direction");
            let reference = b.raycast_closest(origin, d);
            for r in [0.1, 1., 9., reference.map_or(f64::INFINITY, |h| h.distance)] {
                assert_eq!(
                    b.raycast_nearest_within(origin, d, r),
                    reference.filter(|h| h.distance <= r)
                );
            }
        }
    }
}

#[test]
fn sphere_queries_match_nearest() {
    for count in [0, 1, 7, 9, 41, 512] {
        let mesh = layers(count);
        let tree = MeshBvh::build(&mesh);
        for k in 0..512 {
            let q = Point3::new(
                f64::from(k % 17) / 13.,
                f64::from(k % 23) / 19.,
                f64::from(k) + 0.5,
            );
            let d = tree.min_distance_squared(q);
            for r in [-1., 0., 0.5, 0.7, 1., f64::INFINITY, f64::NAN] {
                assert_eq!(
                    tree.intersects_ball(q, r),
                    r >= 0. && d.is_finite() && d <= r * r
                );
            }
        }
    }
}

#[test]
#[ignore = "local throughput comparison"]
fn sphere_timing() {
    use std::{hint::black_box, time::Instant};
    let mesh = layers(8192);
    let tree = MeshBvh::build(&mesh);
    let qs: Vec<_> = (0..32768)
        .map(|i| Point3::new(0.2, 0.2, f64::from(i * 73 % 8192) + 0.125))
        .collect();
    for radius in [0.01, 0.25, 3.5] {
        let mut times = Vec::new();
        for _ in 0..11 {
            let t = Instant::now();
            let hits = qs
                .iter()
                .filter(|&&p| tree.intersects_ball(black_box(p), radius))
                .count();
            times.push(t.elapsed().as_micros());
            assert_eq!(
                hits,
                if radius < 0.125 {
                    0
                } else {
                    32764 + 4 * usize::from(radius >= 1.)
                }
            );
        }
        times.sort_unstable();
        println!("radius {radius} median_us {}", times[5]);
    }
}

#[test]
fn nearest_layers_match_analytic_distance() {
    for count in [0, 1, 8, 31, 512] {
        let mesh = layers(count);
        let tree = MeshBvh::build(&mesh);
        for i in 0..1024 {
            let z = f64::from(i) * 0.5;
            let q = Point3::new(0.25, 0.25, z);
            let d = (z.round().min(f64::from(count)).max(1.) - z).powi(2);
            for radius in [0., 0.49, 0.5, 5., f64::INFINITY] {
                let actual = tree.closest_triangle_within(q, radius);
                let expected = (count != 0 && d <= radius * radius).then_some(d);
                assert_eq!(actual.map(|(_, d, _)| d), expected);
                if let Some((p, _, ix)) = actual {
                    assert_eq!(p, Point3::new(q.x, q.y, (ix + 1) as f64));
                }
            }
        }
    }
}

#[test]
#[ignore = "local throughput comparison"]
fn nearest_timing() {
    use std::{hint::black_box, time::Instant};
    let mesh = layers(8192);
    let tree = MeshBvh::build(&mesh);
    let qs: Vec<_> = (0..32768)
        .map(|i| Point3::new(0.2, 0.2, f64::from(i * 73 % 8192) + 0.125))
        .collect();
    for radius in [0.01, 0.25, f64::INFINITY] {
        let mut times = Vec::new();
        for _ in 0..7 {
            let t = Instant::now();
            let hits = qs
                .iter()
                .filter(|&&p| tree.closest_triangle_within(black_box(p), radius).is_some())
                .count();
            times.push(t.elapsed().as_micros());
            assert_eq!(
                hits,
                if radius < 0.125 {
                    0
                } else if radius.is_finite() {
                    32764
                } else {
                    32768
                }
            );
        }
        times.sort_unstable();
        println!("radius {radius} median_us {}", times[3]);
    }
}
