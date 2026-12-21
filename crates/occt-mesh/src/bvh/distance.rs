use occt_math::{BBox3, Point3, closest_points_between_triangles};

use super::{BvhNode, MeshBvh};

type ClosestPair = (Point3, Point3, f64);

impl MeshBvh<'_> {
    /// Searches two non-empty BVHs, returning `None` if the pair budget is exhausted.
    pub(crate) fn closest_surface_points(
        &self,
        other: &MeshBvh<'_>,
        mut remaining_pairs: usize,
    ) -> Option<ClosestPair> {
        let a = self.triangle(0)[0];
        let b = other.triangle(0)[0];
        let mut best = (a, b, a.distance_squared(b));
        let lower_bound = bbox_distance_squared(&self.nodes[0].bbox, &other.nodes[0].bbox);
        // Each branch splits only one BVH. Pending siblings are bounded by the
        // combined depths, and the same stack allocation serves the whole query.
        let mut stack = Vec::with_capacity(32);
        stack.push((0, 0, lower_bound));
        while let Some((ai, bi, bound)) = stack.pop() {
            if bound >= best.2 {
                continue;
            }
            let a = &self.nodes[ai];
            let b = &other.nodes[bi];
            if a.count > 0 && b.count > 0 {
                self.compare_leaf_pair(a, other, b, bound, &mut best, &mut remaining_pairs)?;
                if best.2 == 0.0 {
                    return Some(best);
                }
                continue;
            }
            let split_a = a.count == 0 && (b.count != 0 || extent(&a.bbox) >= extent(&b.bbox));
            let (mut near, mut far) = if split_a {
                let left = a.left_or_first;
                (
                    (
                        left,
                        bi,
                        bbox_distance_squared(&self.nodes[left].bbox, &b.bbox),
                    ),
                    (
                        left + 1,
                        bi,
                        bbox_distance_squared(&self.nodes[left + 1].bbox, &b.bbox),
                    ),
                )
            } else {
                let left = b.left_or_first;
                (
                    (
                        ai,
                        left,
                        bbox_distance_squared(&a.bbox, &other.nodes[left].bbox),
                    ),
                    (
                        ai,
                        left + 1,
                        bbox_distance_squared(&a.bbox, &other.nodes[left + 1].bbox),
                    ),
                )
            };
            if near.2 > far.2 {
                std::mem::swap(&mut near, &mut far);
            }
            if far.2 < best.2 {
                stack.push(far);
            }
            if near.2 < best.2 {
                stack.push(near);
            }
        }
        Some(best)
    }

    fn triangle(&self, index: usize) -> [Point3; 3] {
        self.mesh.indices[index].map(|vi| self.mesh.positions[vi as usize])
    }

    fn compare_leaf_pair(
        &self,
        a: &BvhNode,
        other: &MeshBvh<'_>,
        b: &BvhNode,
        bound: f64,
        best: &mut ClosestPair,
        remaining_pairs: &mut usize,
    ) -> Option<()> {
        let aslice = &self.tri_indices[a.left_or_first..a.left_or_first + a.count];
        let bslice = &other.tri_indices[b.left_or_first..b.left_or_first + b.count];
        for &ai in aslice {
            let ap = self.triangle(ai);
            let abox = triangle_bbox(ap);
            if bbox_distance_squared(&abox, &b.bbox) >= best.2 {
                *remaining_pairs = remaining_pairs.checked_sub(bslice.len())?;
                continue;
            }
            for &bi in bslice {
                *remaining_pairs = remaining_pairs.checked_sub(1)?;
                let bp = other.triangle(bi);
                let bbox = triangle_bbox(bp);
                if bbox_distance_squared(&abox, &bbox) >= best.2 {
                    continue;
                }
                let candidate = closest_points_between_triangles(ap, bp);
                if candidate.2 < best.2 {
                    *best = candidate;
                    if best.2 <= bound {
                        return Some(());
                    }
                }
            }
        }
        Some(())
    }
}

fn extent(b: &BBox3) -> f64 {
    let size = b.size();
    size.x.max(size.y).max(size.z)
}

fn triangle_bbox([a, b, c]: [Point3; 3]) -> BBox3 {
    let mut bbox = BBox3::from_point(a);
    bbox.expand_point(b);
    bbox.expand_point(c);
    bbox
}

fn bbox_distance_squared(a: &BBox3, b: &BBox3) -> f64 {
    let dx = (a.min.x - b.max.x).max(b.min.x - a.max.x).max(0.0);
    let dy = (a.min.y - b.max.y).max(b.min.y - a.max.y).max(0.0);
    let dz = (a.min.z - b.max.z).max(b.min.z - a.max.z).max(0.0);
    dx * dx + dy * dy + dz * dz
}
