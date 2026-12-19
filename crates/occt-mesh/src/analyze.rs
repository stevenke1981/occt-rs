//! Mesh interference/collision detection (`BRepExtrema_SelfIntersection` / clash check),
//! Taubin shrinkage-free smoothing, and symmetric Hausdorff deviation metrics.

use std::collections::HashSet;

use occt_core::TriangleMesh;
use occt_math::{BBox3, Dir3, Point3, Tolerance, Vec3};

use crate::bvh::MeshBvh;
use crate::props::{PointClassification, classify_with_bvh};
use crate::repair::recompute_vertex_normals;

/// Tests for interior overlap of closed, outward-wound meshes. Boundary contact alone
/// is excluded. Uses triangle SAT and containment samples, not an exact B-Rep Boolean.
#[must_use]
pub fn meshes_intersect(a: &TriangleMesh, b: &TriangleMesh, tol: Tolerance) -> bool {
    if a.indices.is_empty() || b.indices.is_empty() {
        return false;
    }
    let Some(ba) = BBox3::from_points(a.positions.iter().copied()) else {
        return false;
    };
    let Some(bb) = BBox3::from_points(b.positions.iter().copied()) else {
        return false;
    };
    if !ba.overlaps(&bb, -tol.confusion) {
        return false;
    }

    // 1. Crossing triangles or overlapping, equally oriented boundary patches.
    for &[a0, a1, a2] in &a.indices {
        let ta = [
            a.positions[a0 as usize],
            a.positions[a1 as usize],
            a.positions[a2 as usize],
        ];
        let Some(tba) = BBox3::from_points(ta) else {
            continue;
        };
        if !tba.overlaps(&bb, tol.confusion) {
            continue;
        }
        for &[b0, b1, b2] in &b.indices {
            let tb = [
                b.positions[b0 as usize],
                b.positions[b1 as usize],
                b.positions[b2 as usize],
            ];
            let Some(tbb) = BBox3::from_points(tb) else {
                continue;
            };
            if tba.overlaps(&tbb, tol.confusion) && triangles_intersect_sat(ta, tb, tol.confusion) {
                return true;
            }
        }
    }

    // 2. Interior containment (catches nested solids and axis-aligned face-overlapping boxes).
    has_point_strictly_inside(a, b, &bb, tol) || has_point_strictly_inside(b, a, &ba, tol)
}

fn has_point_strictly_inside(
    src: &TriangleMesh,
    target: &TriangleMesh,
    target_bb: &BBox3,
    tol: Tolerance,
) -> bool {
    let bvh = MeshBvh::build(target);
    let inside = |p| {
        target_bb.contains_point(p, -tol.confusion)
            && classify_with_bvh(&bvh, p, tol) == PointClassification::Inside
    };
    // Only indexed vertices belong to the solid. Test centroids as well when
    // all the vertices lie on the other mesh's boundary.
    let mut seen = vec![false; src.positions.len()];
    for &tri in &src.indices {
        for i in tri {
            if !std::mem::replace(&mut seen[i as usize], true) && inside(src.positions[i as usize])
            {
                return true;
            }
        }
        let [a, b, c] = tri.map(|i| src.positions[i as usize]);
        if inside(a + ((b - a) + (c - a)) / 3.0) {
            return true;
        }
    }
    false
}

/// Computes symmetric vertex-to-surface `(mean_distance, max_distance)` deviation between `a` and `b`.
#[must_use]
pub fn mesh_deviation(a: &TriangleMesh, b: &TriangleMesh) -> (f64, f64) {
    if a.positions.is_empty()
        || b.positions.is_empty()
        || a.indices.is_empty()
        || b.indices.is_empty()
    {
        return (0.0, 0.0);
    }
    let bvh_a = MeshBvh::build(a);
    let bvh_b = MeshBvh::build(b);
    let (mut sum, mut max_d, mut count) = (0.0_f64, 0.0_f64, 0usize);
    for &p in &a.positions {
        if let Some((_, d2)) = bvh_b.closest_point(p) {
            let d = d2.sqrt();
            sum += d;
            max_d = max_d.max(d);
            count += 1;
        }
    }
    for &p in &b.positions {
        if let Some((_, d2)) = bvh_a.closest_point(p) {
            let d = d2.sqrt();
            sum += d;
            max_d = max_d.max(d);
            count += 1;
        }
    }
    let mean = if count > 0 { sum / count as f64 } else { 0.0 };
    (mean, max_d)
}

/// Shrinkage-free Taubin (`λ`/`μ`) smoothing returning a new mesh with recomputed normals.
#[must_use]
pub fn smooth_mesh_taubin(
    mesh: &TriangleMesh,
    iterations: usize,
    lambda: f64,
    mu: f64,
) -> TriangleMesh {
    let n = mesh.positions.len();
    let mut adj: Vec<HashSet<usize>> = vec![HashSet::new(); n];
    for &[a, b, c] in &mesh.indices {
        let (a, b, c) = (a as usize, b as usize, c as usize);
        adj[a].insert(b);
        adj[a].insert(c);
        adj[b].insert(a);
        adj[b].insert(c);
        adj[c].insert(a);
        adj[c].insert(b);
    }
    let neighbors: Vec<Vec<usize>> = adj.into_iter().map(|s| s.into_iter().collect()).collect();
    let mut pos = mesh.positions.clone();
    let mut scratch = pos.clone();

    for _ in 0..iterations {
        laplacian_step(&pos, &neighbors, lambda, &mut scratch);
        laplacian_step(&scratch, &neighbors, mu, &mut pos);
    }
    let out = TriangleMesh {
        positions: pos,
        normals: mesh.normals.clone(),
        indices: mesh.indices.clone(),
    };
    recompute_vertex_normals(&out)
}

fn laplacian_step(src: &[Point3], neighbors: &[Vec<usize>], factor: f64, dst: &mut [Point3]) {
    for (i, &p) in src.iter().enumerate() {
        let nbrs = &neighbors[i];
        if nbrs.is_empty() {
            dst[i] = p;
            continue;
        }
        let mut avg = Vec3::ZERO;
        for &j in nbrs {
            avg = avg + (src[j] - p);
        }
        avg = avg / nbrs.len() as f64;
        dst[i] = p + avg * factor;
    }
}

/// Separating-Axis-Theorem test for two 3D triangles `(a, b)`.
fn triangles_intersect_sat(a: [Point3; 3], b: [Point3; 3], eps: f64) -> bool {
    let ea = [a[1] - a[0], a[2] - a[1], a[0] - a[2]];
    let eb = [b[1] - b[0], b[2] - b[1], b[0] - b[2]];
    let na = ea[0].cross(a[2] - a[0]);
    let nb = eb[0].cross(b[2] - b[0]);

    let (Some(na), Some(nb)) = (
        na.try_normalize().map(Dir3::as_vec),
        nb.try_normalize().map(Dir3::as_vec),
    ) else {
        return false;
    };
    // Identical solids have no strictly interior surface samples. Coincident
    // outward normals imply material on the same side. Opposing normals only touch.
    if na.cross(nb).norm() <= Tolerance::STANDARD.angular {
        return na.dot(nb) > 0.0
            && (b[0] - a[0]).dot(na).abs() <= eps
            && ea
                .iter()
                .chain(&eb)
                .all(|edge| !separated_on_axis(a, b, na.cross(*edge), eps));
    }
    if separated_on_axis(a, b, na, eps) || separated_on_axis(a, b, nb, eps) {
        return false;
    }
    for &u in &ea {
        for &v in &eb {
            let axis = u.cross(v);
            if separated_on_axis(a, b, axis, eps) {
                return false;
            }
        }
    }
    true
}

fn separated_on_axis(a: [Point3; 3], b: [Point3; 3], axis: Vec3, eps: f64) -> bool {
    let len = axis.norm();
    if len <= 1e-12 {
        return false;
    }
    let dir = axis / len;
    let project = |pts: [Point3; 3]| -> (f64, f64) {
        let mut mn = f64::INFINITY;
        let mut mx = f64::NEG_INFINITY;
        for p in pts {
            let v = (p - a[0]).dot(dir);
            mn = mn.min(v);
            mx = mx.max(v);
        }
        (mn, mx)
    };
    let (a0, a1) = project(a);
    let (b0, b1) = project(b);
    // Strict interior overlap only: flush contact and coplanar grazing do not count as clash.
    a1 <= b0 + eps || b1 <= a0 + eps
}

/// Summary report of mold/die-casting draft angle analysis relative to a pull direction.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DraftReport {
    pub positive_draft_triangles: usize,
    pub insufficient_draft_triangles: usize,
    pub undercut_triangles: usize,
    pub degenerate_triangles: usize,
    pub total_triangles: usize,
}

/// Classifies triangle normals against `pull_dir`. Degeneracies are counted separately.
/// Thresholds are clamped to 0..=90 degrees (NaN defaults to zero).
/// - `positive_draft`: `n · pull_dir >= sin(min_draft_deg)`
/// - `insufficient_draft`: `0 <= n · pull_dir < sin(min_draft_deg)`
/// - `undercut`: `n · pull_dir < 0`
#[must_use]
pub fn analyze_draft_angles(
    mesh: &TriangleMesh,
    pull_dir: Dir3,
    min_draft_deg: f64,
) -> DraftReport {
    let min_draft_deg = if min_draft_deg.is_nan() {
        0.0
    } else {
        min_draft_deg
    };
    let thresh = min_draft_deg.clamp(0.0, 90.0).to_radians().sin();
    let pvec = pull_dir.as_vec();
    let (mut pos, mut insuf, mut under) = (0usize, 0usize, 0usize);
    for &[a, b, c] in &mesh.indices {
        let pa = mesh.positions[a as usize];
        let pb = mesh.positions[b as usize];
        let pc = mesh.positions[c as usize];
        let Some(n) = Dir3::try_from_vec((pb - pa).cross(pc - pa)) else {
            continue;
        };
        let d = n.as_vec().dot(pvec);
        if d < -Tolerance::STANDARD.angular {
            under += 1;
        } else if d + Tolerance::STANDARD.angular < thresh {
            insuf += 1;
        } else {
            pos += 1;
        }
    }
    DraftReport {
        positive_draft_triangles: pos,
        insufficient_draft_triangles: insuf,
        undercut_triangles: under,
        degenerate_triangles: mesh.indices.len() - pos - insuf - under,
        total_triangles: mesh.indices.len(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn box_mesh(x0: f64, y0: f64, z0: f64, x1: f64, y1: f64, z1: f64) -> TriangleMesh {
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
    fn interference_deviation_and_taubin_smoothing() {
        let a = box_mesh(0.0, 0.0, 0.0, 2.0, 2.0, 2.0);
        let overlap = box_mesh(1.0, 0.0, 0.0, 3.0, 2.0, 2.0);
        let inside = box_mesh(0.5, 0.5, 0.5, 1.5, 1.5, 1.5);
        let far = box_mesh(5.0, 0.0, 0.0, 7.0, 2.0, 2.0);

        let tol = Tolerance::STANDARD;
        assert!(meshes_intersect(&a, &overlap, tol));
        assert!(meshes_intersect(&a, &inside, tol));
        assert!(!meshes_intersect(&a, &far, tol));
        // Flush contact sharing x = 2.0 must NOT report interference.
        let flush = box_mesh(2.0, 0.0, 0.0, 4.0, 2.0, 2.0);
        assert!(!meshes_intersect(&a, &flush, tol));

        assert!(meshes_intersect(&a, &a, tol));
        let draft = analyze_draft_angles(&a, Dir3::Z, 2.0);
        assert_eq!(draft.total_triangles, 12);
        assert_eq!(draft.positive_draft_triangles, 2); // +Z cap
        assert_eq!(draft.insufficient_draft_triangles, 8); // 4 vertical walls
        assert_eq!(draft.undercut_triangles, 2); // -Z cap

        let (mean, max_d) = mesh_deviation(&a, &far);
        assert!(mean > 3.0 && max_d >= 5.0 - 1e-6);

        let smoothed = smooth_mesh_taubin(&a, 2, 0.5, -0.53);
        assert_eq!(smoothed.triangle_count(), a.triangle_count());
        assert!(smoothed.signed_volume() > 0.0);
    }
}
