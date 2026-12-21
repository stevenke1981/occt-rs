//! Iterative axis-aligned Bounding Volume Hierarchy (BVH) accelerating ray-cast parity
//! checks and closest-point queries on triangle meshes.

use occt_core::TriangleMesh;
use occt_math::{BBox3, Dir3, Point3, Vec3};

mod distance;

/// Closest ray-triangle intersection record returned by [`MeshBvh::raycast_closest`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RayHit {
    pub distance: f64,
    pub point: Point3,
    pub normal: Vec3,
    pub triangle_index: usize,
}

const LEAF_SIZE: usize = 8;
// Splits halve the index range. Depth-first traversal retains at most
// one sibling per depth plus the active node. No heap traffic per query.
struct Traversal<T: Copy> {
    slots: [T; usize::BITS as usize + 1],
    len: usize,
}
impl<T: Copy> Traversal<T> {
    fn root(root: T) -> Self {
        Self {
            slots: [root; usize::BITS as usize + 1],
            len: 1,
        }
    }
    fn push(&mut self, item: T) {
        self.slots[self.len] = item;
        self.len += 1;
    }
    fn pop(&mut self) -> Option<T> {
        self.len = self.len.checked_sub(1)?;
        Some(self.slots[self.len])
    }
}

#[derive(Debug, Clone)]
struct BvhNode {
    bbox: BBox3,
    left_or_first: usize,
    count: usize, // 0 => internal node (children: left_or_first, left_or_first + 1)
}

/// Flattened median-split BVH over triangle indices.
#[derive(Debug, Clone)]
pub struct MeshBvh<'a> {
    mesh: &'a TriangleMesh,
    tri_indices: Vec<usize>,
    nodes: Vec<BvhNode>,
}

impl<'a> MeshBvh<'a> {
    #[must_use]
    pub fn build(mesh: &'a TriangleMesh) -> Self {
        let count = mesh.indices.len();
        let mut tri_indices: Vec<usize> = (0..count).collect();
        let mut nodes = Vec::with_capacity(count.div_ceil(LEAF_SIZE).next_power_of_two() * 2 - 1);
        if count == 0 {
            return Self {
                mesh,
                tri_indices,
                nodes,
            };
        }
        let centroids: Vec<Point3> = mesh
            .indices
            .iter()
            .map(|&[a, b, c]| {
                let (pa, pb, pc) = (
                    mesh.positions[a as usize],
                    mesh.positions[b as usize],
                    mesh.positions[c as usize],
                );
                Point3::new(
                    (pa.x + pb.x + pc.x) / 3.0,
                    (pa.y + pb.y + pc.y) / 3.0,
                    (pa.z + pb.z + pc.z) / 3.0,
                )
            })
            .collect();

        nodes.push(BvhNode {
            bbox: range_bbox(mesh, &tri_indices),
            left_or_first: 0,
            count,
        });
        let mut stack = Traversal::root(0usize);
        while let Some(node_idx) = stack.pop() {
            let start = nodes[node_idx].left_or_first;
            let len = nodes[node_idx].count;
            if len <= LEAF_SIZE {
                continue;
            }
            let size = nodes[node_idx].bbox.size();
            let axis = if size.x >= size.y && size.x >= size.z {
                0
            } else if size.y >= size.z {
                1
            } else {
                2
            };
            let slice = &mut tri_indices[start..start + len];
            let mid = len / 2;
            slice.select_nth_unstable_by(mid, |&lhs, &rhs| {
                let la = centroids[lhs].to_array()[axis];
                let rb = centroids[rhs].to_array()[axis];
                la.total_cmp(&rb)
            });

            let left_idx = nodes.len();
            let right_idx = left_idx + 1;
            nodes.push(BvhNode {
                bbox: range_bbox(mesh, &tri_indices[start..start + mid]),
                left_or_first: start,
                count: mid,
            });
            nodes.push(BvhNode {
                bbox: range_bbox(mesh, &tri_indices[start + mid..start + len]),
                left_or_first: start + mid,
                count: len - mid,
            });
            nodes[node_idx].left_or_first = left_idx;
            nodes[node_idx].count = 0;
            stack.push(right_idx);
            stack.push(left_idx);
        }

        Self {
            mesh,
            tri_indices,
            nodes,
        }
    }

    /// Counts strictly forward Möller-Trumbore ray-triangle hits (`t > 1e-12`).
    #[must_use]
    pub fn ray_hit_count(&self, origin: Point3, dir: Vec3) -> usize {
        if self.nodes.is_empty() {
            return 0;
        }
        let inv_dir = Vec3::new(
            if dir.x.abs() > 1e-15 {
                1.0 / dir.x
            } else {
                f64::INFINITY
            },
            if dir.y.abs() > 1e-15 {
                1.0 / dir.y
            } else {
                f64::INFINITY
            },
            if dir.z.abs() > 1e-15 {
                1.0 / dir.z
            } else {
                f64::INFINITY
            },
        );
        let mut hits = 0usize;
        let mut stack = Traversal::root(0usize);
        while let Some(ni) = stack.pop() {
            let node = &self.nodes[ni];
            if !ray_hits_bbox(origin, inv_dir, &node.bbox, f64::INFINITY) {
                continue;
            }
            if node.count == 0 {
                stack.push(node.left_or_first);
                stack.push(node.left_or_first + 1);
            } else {
                let end = node.left_or_first + node.count;
                for &ti in &self.tri_indices[node.left_or_first..end] {
                    let [a, b, c] = self.mesh.indices[ti];
                    if crate::props::ray_intersects_triangle(
                        origin,
                        dir,
                        self.mesh.positions[a as usize],
                        self.mesh.positions[b as usize],
                        self.mesh.positions[c as usize],
                    ) {
                        hits += 1;
                    }
                }
            }
        }
        hits
    }

    /// Returns the closest forward ray-mesh hit (`t > 1e-12`) along unit direction `dir`.
    #[must_use]
    pub fn raycast_closest(&self, origin: Point3, dir: Dir3) -> Option<RayHit> {
        self.raycast_closest_within(origin, dir, f64::INFINITY)
    }

    /// Closest forward hit up to and including a world-space distance.
    /// NaN or negative limits miss. Positive infinity retains the traversal
    /// order and tie behaviour of [Self::raycast_closest].
    #[must_use]
    pub fn raycast_closest_within(&self, origin: Point3, dir: Dir3, limit: f64) -> Option<RayHit> {
        self.closest::<false>(origin, dir, limit)
    }

    /// Closest forward hit within an inclusive radius, visiting nearer boxes first.
    /// Exact distance ties prefer the smallest original triangle index.
    /// Invalid limits have the same semantics as [Self::raycast_closest_within].
    #[must_use]
    pub fn raycast_nearest_within(&self, origin: Point3, dir: Dir3, limit: f64) -> Option<RayHit> {
        self.closest::<true>(origin, dir, limit)
    }

    fn closest<const ORDERED: bool>(
        &self,
        origin: Point3,
        dir: Dir3,
        limit: f64,
    ) -> Option<RayHit> {
        if self.nodes.is_empty() || limit.is_nan() || limit <= 1e-12 {
            return None;
        }
        let dvec = dir.as_vec();
        let inv_dir = Vec3::new(
            if dvec.x.abs() > 1e-15 {
                1.0 / dvec.x
            } else {
                f64::INFINITY
            },
            if dvec.y.abs() > 1e-15 {
                1.0 / dvec.y
            } else {
                f64::INFINITY
            },
            if dvec.z.abs() > 1e-15 {
                1.0 / dvec.z
            } else {
                f64::INFINITY
            },
        );
        let mut best: Option<RayHit> = None;
        // In the ordered traversal, both children have already passed the slab
        // test. Keep their entry distances so a closer hit can prune a
        // deferred sibling without intersecting its box a second time.
        let mut stack = Traversal::root((0usize, 0.0));
        while let Some((ni, entry_t)) = stack.pop() {
            let node = &self.nodes[ni];
            let bound = if ORDERED {
                // Skinny triangles can round t below the entry of an equal sibling.
                // Pad the broad phase only. Exact t comparisons still enforce limit.
                let r = best.map_or(limit, |h| h.distance);
                r + r.max(1.) * 1e-9
            } else {
                limit
            };
            if ORDERED && ni != 0 {
                if entry_t > slab_limit(bound) {
                    continue;
                }
            } else if !ray_hits_bbox(origin, inv_dir, &node.bbox, bound) {
                continue;
            }
            if node.count == 0 {
                let left = node.left_or_first;
                let right = left + 1;
                if ORDERED {
                    let entry = |i: usize| ray_entry(origin, inv_dir, &self.nodes[i].bbox, bound);
                    match (entry(left), entry(right)) {
                        (Some(a), Some(b)) if a < b => {
                            stack.push((right, b));
                            stack.push((left, a));
                        }
                        (Some(a), Some(b)) => {
                            stack.push((left, a));
                            stack.push((right, b));
                        }
                        (Some(a), None) => stack.push((left, a)),
                        (None, Some(b)) => stack.push((right, b)),
                        _ => {}
                    }
                } else {
                    stack.push((left, 0.));
                    stack.push((right, 0.));
                }
            } else {
                let end = node.left_or_first + node.count;
                for &ti in &self.tri_indices[node.left_or_first..end] {
                    let [a, b, c] = self.mesh.indices[ti];
                    let (pa, pb, pc) = (
                        self.mesh.positions[a as usize],
                        self.mesh.positions[b as usize],
                        self.mesh.positions[c as usize],
                    );
                    if let Some(t) = crate::props::ray_hit_distance(origin, dvec, pa, pb, pc)
                        .filter(|t| {
                            *t <= limit
                                && best.is_none_or(|b| {
                                    *t < b.distance
                                        || (ORDERED && *t == b.distance && ti < b.triangle_index)
                                })
                        })
                    {
                        let n = Dir3::try_from_vec((pb - pa).cross(pc - pa))
                            .map_or(Vec3::Z, Dir3::as_vec);
                        best = Some(RayHit {
                            distance: t,
                            point: origin + dvec * t,
                            normal: n,
                            triangle_index: ti,
                        });
                    }
                }
            }
        }
        best
    }

    /// Returns the squared distance from `query` to the closest triangle on the mesh.
    #[must_use]
    pub fn min_distance_squared(&self, query: Point3) -> f64 {
        self.closest_point(query)
            .map_or(f64::INFINITY, |(_, d2)| d2)
    }

    /// Returns `(closest_point, squared_distance)` on the mesh to `query`.
    #[must_use]
    pub fn closest_point(&self, query: Point3) -> Option<(Point3, f64)> {
        self.closest_triangle(query).map(|(p, d, _)| (p, d))
    }

    /// Nearest point, distance squared and original source triangle index.
    #[must_use]
    pub fn closest_triangle(&self, query: Point3) -> Option<(Point3, f64, usize)> {
        self.closest_triangle_within(query, f64::INFINITY)
    }

    /// Tests closed-ball contact without finding the closest triangle.
    /// Stop at the first hit. A negative or NaN radius never hits.
    #[must_use]
    pub fn intersects_ball(&self, query: Point3, radius: f64) -> bool {
        if self.nodes.is_empty() || radius.is_nan() || radius < 0. {
            return false;
        }
        let r2 = radius * radius;
        if point_bbox_dist_sq(query, &self.nodes[0].bbox) > r2 {
            return false;
        }
        let mut stack = Traversal::root(0usize);
        // Descend directly to the nearer child. Only the other intersecting
        // sibling needs stack space, and a missed pair skips the whole branch.
        'next: while let Some(mut ni) = stack.pop() {
            loop {
                let node = &self.nodes[ni];
                if node.count == 0 {
                    let l = node.left_or_first;
                    let r = l + 1;
                    let dl = point_bbox_dist_sq(query, &self.nodes[l].bbox);
                    let dr = point_bbox_dist_sq(query, &self.nodes[r].bbox);
                    match (dl <= r2, dr <= r2) {
                        (false, false) => continue 'next,
                        (true, false) => ni = l,
                        (false, true) => ni = r,
                        (true, true) => {
                            let (near, far) = if dl < dr { (l, r) } else { (r, l) };
                            stack.push(far);
                            ni = near;
                        }
                    }
                    continue;
                }
                for &i in &self.tri_indices[node.left_or_first..node.left_or_first + node.count] {
                    let [a, b, c] = self.mesh.indices[i].map(|v| self.mesh.positions[v as usize]);
                    let d = crate::props::closest_point_on_triangle(query, a, b, c)
                        .distance_squared(query);
                    if d.is_finite() && d <= r2 {
                        return true;
                    }
                }
                break;
            }
        }
        false
    }

    /// Like closest_triangle but ignores candidates outside an inclusive radius.
    /// Negative or NaN radii return None. Positive infinity removes the limit.
    #[must_use]
    pub fn closest_triangle_within(
        &self,
        query: Point3,
        radius: f64,
    ) -> Option<(Point3, f64, usize)> {
        if self.nodes.is_empty() || radius.is_nan() || radius < 0. {
            return None;
        }
        let mut best = None;
        let mut best_sq = radius * radius;
        let mut stack = Traversal::root((0usize, point_bbox_dist_sq(query, &self.nodes[0].bbox)));
        // Preserve the previous right-first tie order. Descend straight into
        // the near child, storing only siblings whose bounds still qualify.
        'next: while let Some((mut ni, bound_sq)) = stack.pop() {
            if bound_sq > best_sq {
                continue;
            }
            loop {
                let node = &self.nodes[ni];
                if node.count == 0 {
                    let li = node.left_or_first;
                    let ri = li + 1;
                    let ld = point_bbox_dist_sq(query, &self.nodes[li].bbox);
                    let rd = point_bbox_dist_sq(query, &self.nodes[ri].bbox);
                    match (ld <= best_sq, rd <= best_sq) {
                        (false, false) => continue 'next,
                        (true, false) => ni = li,
                        (false, true) => ni = ri,
                        (true, true) => {
                            let (near, far) = if ld < rd {
                                (li, (ri, rd))
                            } else {
                                (ri, (li, ld))
                            };
                            stack.push(far);
                            ni = near;
                        }
                    }
                    continue;
                }
                let end = node.left_or_first + node.count;
                for &ti in &self.tri_indices[node.left_or_first..end] {
                    let [a, b, c] = self.mesh.indices[ti];
                    let cp = crate::props::closest_point_on_triangle(
                        query,
                        self.mesh.positions[a as usize],
                        self.mesh.positions[b as usize],
                        self.mesh.positions[c as usize],
                    );
                    let d2 = cp.distance_squared(query);
                    if d2 < best_sq || (best.is_none() && d2 == best_sq && d2.is_finite()) {
                        best_sq = d2;
                        best = Some((cp, d2, ti));
                    }
                }
                break;
            }
        }
        best
    }
}

fn range_bbox(mesh: &TriangleMesh, tris: &[usize]) -> BBox3 {
    let first = mesh.indices[tris[0]];
    let mut bbox = BBox3::from_point(mesh.positions[first[0] as usize]);
    for &ti in tris {
        for vi in mesh.indices[ti] {
            bbox.expand_point(mesh.positions[vi as usize]);
        }
    }
    bbox
}

fn point_bbox_dist_sq(p: Point3, b: &BBox3) -> f64 {
    let dx = if p.x < b.min.x {
        b.min.x - p.x
    } else if p.x > b.max.x {
        p.x - b.max.x
    } else {
        0.0
    };
    let dy = if p.y < b.min.y {
        b.min.y - p.y
    } else if p.y > b.max.y {
        p.y - b.max.y
    } else {
        0.0
    };
    let dz = if p.z < b.min.z {
        b.min.z - p.z
    } else if p.z > b.max.z {
        p.z - b.max.z
    } else {
        0.0
    };
    dx * dx + dy * dy + dz * dz
}

fn ray_hits_bbox(orig: Point3, inv_dir: Vec3, b: &BBox3, limit: f64) -> bool {
    ray_entry(orig, inv_dir, b, limit).is_some()
}
fn slab_limit(limit: f64) -> f64 {
    limit * (1. + 8. * f64::EPSILON)
}
fn ray_entry(orig: Point3, inv_dir: Vec3, b: &BBox3, limit: f64) -> Option<f64> {
    // Expand only the box test for endpoint roundoff. The hit test is exact.
    let (mut tmin, mut tmax) = (0.0_f64, slab_limit(limit));
    for (o, inv, lo, hi) in [
        (orig.x, inv_dir.x, b.min.x, b.max.x),
        (orig.y, inv_dir.y, b.min.y, b.max.y),
        (orig.z, inv_dir.z, b.min.z, b.max.z),
    ] {
        if !inv.is_finite() {
            if o < lo || o > hi {
                return None;
            }
            continue;
        }
        let mut t1 = (lo - o) * inv;
        let mut t2 = (hi - o) * inv;
        if t1 > t2 {
            std::mem::swap(&mut t1, &mut t2);
        }
        tmin = tmin.max(t1);
        tmax = tmax.min(t2);
        if tmax < tmin {
            return None;
        }
    }
    Some(tmin)
}

#[cfg(test)]
mod bounded_tests {
    use super::*;
    #[test]
    fn inclusive_cutoff_matches_unbounded() {
        let mut m = TriangleMesh::new();
        for n in 0..32 {
            let i = n * 3;
            let x = f64::from(n);
            m.positions.extend([
                Point3::new(x, 0., 0.),
                Point3::new(x + 1., 0., 0.),
                Point3::new(x, 1., 0.),
            ]);
            m.indices.push([i, i + 1, i + 2]);
        }
        let b = MeshBvh::build(&m);
        for n in 0..160 {
            let p = Point3::new(f64::from(n) * 0.25, 0., 0.5);
            for r in [-1., 0., 0.49, 0.5, 0.6, 1., 2., f64::INFINITY, f64::NAN] {
                let expected = b
                    .closest_triangle(p)
                    .filter(|(_, d, _)| r >= 0. && *d <= r * r);
                assert_eq!(b.closest_triangle_within(p, r), expected);
                assert_eq!(b.intersects_ball(p, r), expected.is_some());
            }
        }
        assert!(
            b.closest_triangle_within(Point3::new(0., 0., 0.), 0.)
                .is_some()
        );
    }
}
