//! Plane-mesh sectioning (`BRepAlgoAPI_Section`) and minimum mesh-to-mesh distance
//! (`BRepExtrema_DistShapeShape`).

use std::collections::{HashMap, HashSet};

use occt_core::{KernelError, KernelResult, TriangleMesh};
use occt_math::{Dir3, Point3, Tolerance, Vec3};

use crate::bvh::MeshBvh;

const MAX_EXACT_EDGE_PAIRS: usize = 200_000;

/// Intersects `mesh` with the plane `(origin, normal)` and stitches resulting segments
/// into ordered contour polylines (closed loops omit the repeated closing vertex).
#[must_use]
pub fn section_mesh_by_plane(
    mesh: &TriangleMesh,
    plane_origin: Point3,
    plane_normal: Dir3,
    tol: Tolerance,
) -> Vec<Vec<Point3>> {
    let eps = tol.confusion.max(1e-9);
    let n = plane_normal.as_vec();
    let segments = collect_plane_segments(mesh, plane_origin, n, eps);
    stitch_segments(segments, eps.max(1e-7))
}

/// Computes the unsigned area of a planar closed contour projected onto `normal`.
#[must_use]
pub fn contour_area_2d(loop_pts: &[Point3], normal: Dir3) -> f64 {
    if loop_pts.len() < 3 {
        return 0.0;
    }
    let u = normal.any_orthogonal();
    let v = Dir3::try_from_vec(normal.cross(u)).unwrap_or(Dir3::Y);
    let origin = loop_pts[0];
    let mut sum = 0.0;
    for i in 0..loop_pts.len() {
        let a = loop_pts[i] - origin;
        let b = loop_pts[(i + 1) % loop_pts.len()] - origin;
        let (ax, ay) = (a.dot(u.as_vec()), a.dot(v.as_vec()));
        let (bx, by) = (b.dot(u.as_vec()), b.dot(v.as_vec()));
        sum += ax * by - bx * ay;
    }
    (0.5 * sum).abs()
}

/// Computes the Euclidean perimeter (closed or open) of a contour polyline.
#[must_use]
pub fn contour_perimeter(loop_pts: &[Point3], closed: bool) -> f64 {
    if loop_pts.len() < 2 {
        return 0.0;
    }
    let mut len = 0.0;
    for pair in loop_pts.windows(2) {
        len += pair[0].distance(pair[1]);
    }
    if closed && loop_pts.len() >= 3 {
        len += loop_pts[loop_pts.len() - 1].distance(loop_pts[0]);
    }
    len
}

/// Computes the minimum Euclidean distance and closest point pair `(p_a, p_b, dist)`
/// between two non-empty triangle meshes.
pub fn min_distance_between_meshes(
    a: &TriangleMesh,
    b: &TriangleMesh,
) -> KernelResult<(Point3, Point3, f64)> {
    if a.indices.is_empty() || b.indices.is_empty() {
        return Err(KernelError::InvalidParameter {
            context: "min_distance_between_meshes",
            detail: "both meshes must contain at least one triangle".to_owned(),
        });
    }
    let bvh_a = MeshBvh::build(a);
    let bvh_b = MeshBvh::build(b);
    let mut best = (a.positions[0], b.positions[0], f64::INFINITY);

    update_from_vertices(a, &bvh_b, false, &mut best);
    update_from_vertices(b, &bvh_a, true, &mut best);

    if best.2 > 0.0 {
        let edges_a = unique_edges(a);
        let edges_b = unique_edges(b);
        if edges_a.len().saturating_mul(edges_b.len()) <= MAX_EXACT_EDGE_PAIRS {
            update_from_edge_pairs(a, &edges_a, b, &edges_b, &mut best);
        } else {
            update_from_edge_samples(a, &edges_a, &bvh_b, false, &mut best);
            update_from_edge_samples(b, &edges_b, &bvh_a, true, &mut best);
        }
    }

    Ok((best.0, best.1, best.2.sqrt()))
}

fn collect_plane_segments(
    mesh: &TriangleMesh,
    origin: Point3,
    normal: Vec3,
    eps: f64,
) -> Vec<(Point3, Point3)> {
    let mut seen: HashSet<[i64; 6]> = HashSet::new();
    let mut segs = Vec::new();
    let inv = 1.0 / (eps * 10.0).max(1e-7);

    for &[ia, ib, ic] in &mesh.indices {
        let pts = [
            mesh.positions[ia as usize],
            mesh.positions[ib as usize],
            mesh.positions[ic as usize],
        ];
        let ds = [
            (pts[0] - origin).dot(normal),
            (pts[1] - origin).dot(normal),
            (pts[2] - origin).dot(normal),
        ];
        let Some((p0, p1)) = intersect_triangle_plane(pts, ds, eps) else {
            continue;
        };
        if p0.distance_squared(p1) <= eps * eps {
            continue;
        }
        let key = segment_key(p0, p1, inv);
        if seen.insert(key) {
            segs.push((p0, p1));
        }
    }
    segs
}

fn intersect_triangle_plane(pts: [Point3; 3], ds: [f64; 3], eps: f64) -> Option<(Point3, Point3)> {
    let mut hits = Vec::with_capacity(3);
    let mut has_pos = false;
    let mut has_neg = false;
    for i in 0..3 {
        let d = ds[i];
        if d > eps {
            has_pos = true;
        } else if d < -eps {
            has_neg = true;
        } else {
            hits.push(pts[i]);
        }
    }
    if !has_pos && !has_neg {
        return None;
    }
    if hits.len() == 2 {
        return if has_pos {
            Some((hits[0], hits[1]))
        } else {
            None
        };
    }
    if !has_pos || !has_neg {
        return None;
    }
    for (i, j) in [(0, 1), (1, 2), (2, 0)] {
        let (d0, d1) = (ds[i], ds[j]);
        if (d0 > eps && d1 < -eps) || (d0 < -eps && d1 > eps) {
            let t = d0 / (d0 - d1);
            let p = pts[i] + (pts[j] - pts[i]) * t;
            hits.push(p);
        }
    }
    if hits.len() >= 2 {
        Some((hits[0], hits[1]))
    } else {
        None
    }
}

fn segment_key(a: Point3, b: Point3, inv: f64) -> [i64; 6] {
    let qa = quantize(a, inv);
    let qb = quantize(b, inv);
    if qa <= qb {
        [qa[0], qa[1], qa[2], qb[0], qb[1], qb[2]]
    } else {
        [qb[0], qb[1], qb[2], qa[0], qa[1], qa[2]]
    }
}

fn quantize(p: Point3, inv: f64) -> [i64; 3] {
    [
        (p.x * inv).round() as i64,
        (p.y * inv).round() as i64,
        (p.z * inv).round() as i64,
    ]
}

fn stitch_segments(segments: Vec<(Point3, Point3)>, tol: f64) -> Vec<Vec<Point3>> {
    if segments.is_empty() {
        return Vec::new();
    }
    let cell = tol.max(1e-7);
    let inv = 1.0 / cell;
    let tol_sq = cell * cell * 4.0;
    let mut adj: HashMap<[i64; 3], Vec<(usize, bool)>> = HashMap::new();
    for (si, &(a, b)) in segments.iter().enumerate() {
        adj.entry(quantize(a, inv)).or_default().push((si, false));
        adj.entry(quantize(b, inv)).or_default().push((si, true));
    }

    let mut used = vec![false; segments.len()];
    let mut loops = Vec::new();
    for start_idx in 0..segments.len() {
        if used[start_idx] {
            continue;
        }
        used[start_idx] = true;
        let (p0, p1) = segments[start_idx];
        let mut chain = vec![p0, p1];
        extend_chain(&segments, &adj, &mut used, &mut chain, inv, tol_sq, false);
        if chain[chain.len() - 1].distance_squared(chain[0]) <= tol_sq {
            chain.pop();
        } else {
            extend_chain(&segments, &adj, &mut used, &mut chain, inv, tol_sq, true);
            if chain.len() > 2 && chain[chain.len() - 1].distance_squared(chain[0]) <= tol_sq {
                chain.pop();
            }
        }
        if chain.len() >= 2 {
            loops.push(chain);
        }
    }
    loops
}

fn extend_chain(
    segments: &[(Point3, Point3)],
    adj: &HashMap<[i64; 3], Vec<(usize, bool)>>,
    used: &mut [bool],
    chain: &mut Vec<Point3>,
    inv: f64,
    tol_sq: f64,
    prepend: bool,
) {
    loop {
        let tip = if prepend {
            chain[0]
        } else {
            chain[chain.len() - 1]
        };
        let Some((seg_idx, hit_end)) = find_next_segment(tip, segments, adj, used, inv, tol_sq)
        else {
            break;
        };
        used[seg_idx] = true;
        let next_pt = if hit_end {
            segments[seg_idx].0
        } else {
            segments[seg_idx].1
        };
        if prepend {
            chain.insert(0, next_pt);
        } else {
            chain.push(next_pt);
        }
    }
}

fn find_next_segment(
    tip: Point3,
    segments: &[(Point3, Point3)],
    adj: &HashMap<[i64; 3], Vec<(usize, bool)>>,
    used: &[bool],
    inv: f64,
    tol_sq: f64,
) -> Option<(usize, bool)> {
    let base = quantize(tip, inv);
    let mut best: Option<(f64, usize, bool)> = None;
    for dx in -1..=1 {
        for dy in -1..=1 {
            for dz in -1..=1 {
                let key = [base[0] + dx, base[1] + dy, base[2] + dz];
                let Some(bucket) = adj.get(&key) else {
                    continue;
                };
                for &(si, is_end) in bucket {
                    if used[si] {
                        continue;
                    }
                    let cand = if is_end {
                        segments[si].1
                    } else {
                        segments[si].0
                    };
                    let d2 = tip.distance_squared(cand);
                    if d2 <= tol_sq && best.is_none_or(|b| d2 < b.0) {
                        best = Some((d2, si, is_end));
                    }
                }
            }
        }
    }
    best.map(|(_, si, is_end)| (si, is_end))
}

fn cutoff_radius(best_sq: f64) -> f64 {
    if !best_sq.is_finite() {
        return f64::INFINITY;
    }
    let r = best_sq.sqrt();
    if r * r < best_sq {
        f64::from_bits(r.to_bits() + 1)
    } else {
        r
    }
}

fn update_from_vertices(
    src: &TriangleMesh,
    target_bvh: &MeshBvh<'_>,
    swap: bool,
    best: &mut (Point3, Point3, f64),
) {
    for &p in &src.positions {
        if best.2 == 0.0 {
            return;
        }
        let Some((q, d2, _)) = target_bvh.closest_triangle_within(p, cutoff_radius(best.2)) else {
            continue;
        };
        if d2 < best.2 {
            *best = if swap { (q, p, d2) } else { (p, q, d2) };
        }
    }
}

fn update_from_edge_samples(
    src: &TriangleMesh,
    edges: &[(u32, u32)],
    target_bvh: &MeshBvh<'_>,
    swap: bool,
    best: &mut (Point3, Point3, f64),
) {
    for &(u, v) in edges {
        let (a, b) = (src.positions[u as usize], src.positions[v as usize]);
        for t in [0.25, 0.5, 0.75] {
            if best.2 == 0.0 {
                return;
            }
            let p = a + (b - a) * t;
            if let Some((q, d2, _)) = target_bvh
                .closest_triangle_within(p, cutoff_radius(best.2))
                .filter(|(_, d2, _)| *d2 < best.2)
            {
                *best = if swap { (q, p, d2) } else { (p, q, d2) };
            }
        }
    }
}

fn update_from_edge_pairs(
    a: &TriangleMesh,
    edges_a: &[(u32, u32)],
    b: &TriangleMesh,
    edges_b: &[(u32, u32)],
    best: &mut (Point3, Point3, f64),
) {
    for &(au, av) in edges_a {
        let (a0, a1) = (a.positions[au as usize], a.positions[av as usize]);
        for &(bu, bv) in edges_b {
            let (b0, b1) = (b.positions[bu as usize], b.positions[bv as usize]);
            let (pa, pb, d2) = closest_points_segments(a0, a1, b0, b1);
            if d2 < best.2 {
                *best = (pa, pb, d2);
            }
        }
    }
}

fn unique_edges(mesh: &TriangleMesh) -> Vec<(u32, u32)> {
    let mut set = HashSet::new();
    for &[a, b, c] in &mesh.indices {
        for (u, v) in [(a, b), (b, c), (c, a)] {
            let key = if u < v { (u, v) } else { (v, u) };
            set.insert(key);
        }
    }
    set.into_iter().collect()
}

/// Closest points between closed segments `[p1, q1]` and `[p2, q2]` (Ericson §5.1.9).
fn closest_points_segments(
    p1: Point3,
    q1: Point3,
    p2: Point3,
    q2: Point3,
) -> (Point3, Point3, f64) {
    let d1 = q1 - p1;
    let d2 = q2 - p2;
    let r = p1 - p2;
    let a = d1.dot(d1);
    let e = d2.dot(d2);
    let f = d2.dot(r);
    let (s, t) = if a <= 1e-18 && e <= 1e-18 {
        (0.0, 0.0)
    } else if a <= 1e-18 {
        (0.0, (f / e).clamp(0.0, 1.0))
    } else {
        let c = d1.dot(r);
        if e <= 1e-18 {
            ((-c / a).clamp(0.0, 1.0), 0.0)
        } else {
            let b = d1.dot(d2);
            let denom = a * e - b * b;
            let mut s = if denom != 0.0 {
                ((b * f - c * e) / denom).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let mut t = (b * s + f) / e;
            if t < 0.0 {
                t = 0.0;
                s = (-c / a).clamp(0.0, 1.0);
            } else if t > 1.0 {
                t = 1.0;
                s = ((b - c) / a).clamp(0.0, 1.0);
            }
            (s, t)
        }
    };
    let c1 = p1 + d1 * s;
    let c2 = p2 + d2 * t;
    (c1, c2, c1.distance_squared(c2))
}
