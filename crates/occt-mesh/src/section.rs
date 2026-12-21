//! Plane-mesh sectioning (`BRepAlgoAPI_Section`) and minimum mesh-to-mesh distance
//! (`BRepExtrema_DistShapeShape`).

use std::collections::{HashMap, HashSet};

use occt_core::{KernelError, KernelResult, TriangleMesh};
use occt_math::{Dir3, Point3, Tolerance, Vec3};

use crate::bvh::MeshBvh;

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
/// between the surfaces of two non-empty indexed triangle meshes.
///
/// Overlapping surfaces return a shared witness and zero distance. Unreferenced
/// positions are excluded from the distance search.
///
/// Coordinates must be finite. Extreme magnitudes are rescaled when possible.
/// Returns an error when the coordinate range or result cannot be represented
/// reliably with the available floating-point precision.
pub fn min_distance_between_meshes(
    a: &TriangleMesh,
    b: &TriangleMesh,
) -> KernelResult<(Point3, Point3, f64)> {
    min_distance_between_meshes_with_limit(a, b, usize::MAX)
}

const DISTANCE_CONTEXT: &str = "min_distance_between_meshes";
// Leave room for squared cross products of coordinate differences and for
// roundoff in near-parallel edges. Zero coordinates need no rescaling.
const MIN_COORDINATE: f64 = 1e-50;
const MAX_COORDINATE: f64 = 1e70;

/// Computes the same surface distance as [`min_distance_between_meshes`] with
/// a limit on candidate triangle pairs in visited leaf nodes. Pairs rejected
/// by a triangle bounding box count towards `max_pairs`. A search that cannot
/// prove the minimum with this budget returns [`KernelError::UnsupportedOperation`].
pub fn min_distance_between_meshes_with_limit(
    a: &TriangleMesh,
    b: &TriangleMesh,
    max_pairs: usize,
) -> KernelResult<(Point3, Point3, f64)> {
    let mut needs_scaling = false;
    for mesh in [a, b] {
        if mesh.indices.is_empty() {
            return Err(distance_error(
                "both meshes must contain at least one triangle",
            ));
        }
        if mesh
            .indices
            .iter()
            .flatten()
            .any(|&i| i as usize >= mesh.positions.len())
        {
            return Err(distance_error("triangle index is out of bounds"));
        }
        for &point in &mesh.positions {
            if !point.is_finite() {
                return Err(distance_error("mesh positions must be finite"));
            }
            needs_scaling =
                needs_scaling || point.to_array().into_iter().any(outside_distance_range);
        }
    }
    if !needs_scaling {
        return surface_distance(a, b, max_pairs, 1.0);
    }
    let scale = distance_scale(a, b)?;
    if scale == 1.0 {
        return surface_distance(a, b, max_pairs, scale);
    }
    let a = scaled_mesh(a, scale);
    let b = scaled_mesh(b, scale);
    surface_distance(&a, &b, max_pairs, scale)
}

fn distance_error(detail: &str) -> KernelError {
    KernelError::InvalidParameter {
        context: DISTANCE_CONTEXT,
        detail: detail.to_owned(),
    }
}

fn outside_distance_range(value: f64) -> bool {
    value != 0.0 && !(MIN_COORDINATE..=MAX_COORDINATE).contains(&value.abs())
}

fn distance_scale(a: &TriangleMesh, b: &TriangleMesh) -> KernelResult<f64> {
    let (mut min, mut max) = (f64::INFINITY, 0.0_f64);
    for mesh in [a, b] {
        for &i in mesh.indices.iter().flatten() {
            for x in mesh.positions[i as usize].to_array().map(f64::abs) {
                if x > 0.0 {
                    min = min.min(x);
                    max = max.max(x);
                }
            }
        }
    }
    if max == 0.0 || (min >= MIN_COORDINATE && max <= MAX_COORDINATE) {
        return Ok(1.0);
    }
    // Center the used coordinates in the working range using an exact,
    // finite power-of-two multiplier, even for subnormal source values.
    let target = (MIN_COORDINATE.log2() + MAX_COORDINATE.log2()) * 0.5;
    let center = (min.log2() + max.log2()) * 0.5;
    let shift = ((target - center).round() as i32).clamp(-1022, 1023);
    let scale = f64::from_bits(((shift + 1023) as u64) << 52);
    if min * scale < MIN_COORDINATE || max * scale > MAX_COORDINATE {
        return Err(distance_error(
            "mesh coordinate magnitudes cannot be safely rescaled",
        ));
    }
    Ok(scale)
}

fn scaled_mesh(mesh: &TriangleMesh, scale: f64) -> TriangleMesh {
    TriangleMesh {
        positions: mesh
            .positions
            .iter()
            .map(|p| Point3::new(p.x * scale, p.y * scale, p.z * scale))
            .collect(),
        normals: Vec::new(),
        indices: mesh.indices.clone(),
    }
}

fn surface_distance(
    a: &TriangleMesh,
    b: &TriangleMesh,
    max_pairs: usize,
    scale: f64,
) -> KernelResult<(Point3, Point3, f64)> {
    let (pa, pb, squared) = MeshBvh::build(a)
        .closest_surface_points(&MeshBvh::build(b), max_pairs)
        .ok_or_else(|| KernelError::UnsupportedOperation {
            detail: format!("mesh distance exceeded the limit of {max_pairs} leaf triangle pairs"),
        })?;
    let distance = squared.sqrt() / scale;
    let pa = Point3::new(pa.x / scale, pa.y / scale, pa.z / scale);
    let pb = Point3::new(pb.x / scale, pb.y / scale, pb.z / scale);
    if !distance.is_finite()
        || !pa.is_finite()
        || !pb.is_finite()
        || (distance == 0.0) != (pa == pb)
        || (distance == 0.0 && squared != 0.0)
    {
        return Err(distance_error(
            "mesh distance or its closest points are out of range",
        ));
    }
    Ok((pa, pb, distance))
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
