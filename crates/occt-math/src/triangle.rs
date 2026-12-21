//! Closest points between two closed triangles.

use crate::{Point3, Vec3};

type ClosestPair = (Point3, Point3, f64);

/// Returns the closest points on `a` and `b` and their squared Euclidean distance.
///
/// Inputs must have finite coordinates. Intersecting triangles share a witness
/// point with zero distance. Collinear or repeated vertices describe segments
/// or points. The exact witness may vary when several pairs attain the minimum.
///
/// The calculation uses unscaled `f64` arithmetic. Callers working at extreme
/// coordinate magnitudes should rescale both triangles together so squared
/// distances and products of edge components stay within the floating-point range.
#[must_use]
pub fn closest_points_between_triangles(a: [Point3; 3], b: [Point3; 3]) -> (Point3, Point3, f64) {
    let a = Triangle::new(a);
    let b = Triangle::new(b);
    let mut best = (
        a.points[0],
        b.points[0],
        a.points[0].distance_squared(b.points[0]),
    );

    if let Some(contact) = a.check_face(&b, false, &mut best) {
        return (contact, contact, 0.0);
    }
    if let Some(contact) = b.check_face(&a, true, &mut best) {
        return (contact, contact, 0.0);
    }
    // For disjoint triangles a minimizer is a vertex/face or edge/edge pair.
    // Coplanar intersections with no enclosed vertices also occur at edges.
    for (p, u) in a.points.into_iter().zip(a.edges) {
        for (q, v) in b.points.into_iter().zip(b.edges) {
            let candidate = closest_points_between_segments(p, u, q, v);
            if candidate.2 < best.2 {
                best = candidate;
            }
            if best.2 == 0.0 {
                return best;
            }
        }
    }
    best
}

struct Triangle {
    points: [Point3; 3],
    edges: [Vec3; 3],
    normal: Vec3,
    normal_squared: f64,
}

impl Triangle {
    fn new(points: [Point3; 3]) -> Self {
        let [a, b, c] = points;
        let edges = [b - a, c - b, a - c];
        let mut normal = edges[0].cross(-edges[2]);
        let normal_squared = normal.norm_squared();
        // Scaling the normal leaves the plane and all edge half-planes unchanged.
        let normal_squared = if normal_squared.is_normal() {
            normal_squared
        } else {
            let scale = normal.x.abs().max(normal.y.abs()).max(normal.z.abs());
            if scale > 0.0 && scale.is_finite() {
                normal = normal / scale;
            }
            normal.norm_squared()
        };
        Self {
            points,
            edges,
            normal,
            normal_squared,
        }
    }

    /// Projects vertices to this face and tests the edges of the other triangle
    /// for crossings through the face. Both use coordinates relative to this face.
    fn check_face(&self, other: &Self, reverse: bool, best: &mut ClosestPair) -> Option<Point3> {
        if self.normal_squared == 0.0 {
            return None;
        }
        let offsets = other.points.map(|point| point - self.points[0]);
        let heights = offsets.map(|offset| offset.dot(self.normal));
        for i in 0..3 {
            let height = heights[i];
            let point = other.points[i];
            if self.contains_projection(offsets[i]) {
                if height == 0.0 {
                    return Some(point);
                }
                let projected = point - self.normal * (height / self.normal_squared);
                let d2 = projected.distance_squared(point);
                if d2 < best.2 {
                    *best = if reverse {
                        (point, projected, d2)
                    } else {
                        (projected, point, d2)
                    };
                }
            }

            let next_height = heights[(i + 1) % 3];
            if (height < 0.0 && next_height > 0.0) || (height > 0.0 && next_height < 0.0) {
                let edge = other.edges[i] * (height / (height - next_height));
                if self.contains_projection(offsets[i] + edge) {
                    return Some(point + edge);
                }
            }
        }
        None
    }

    fn contains_projection(&self, offset: Vec3) -> bool {
        let [ab, bc, ca] = self.edges;
        // The normal component of an offset does not affect these half-plane tests.
        ab.cross(offset).dot(self.normal) >= 0.0
            && bc.cross(offset - ab).dot(self.normal) >= 0.0
            && ca.cross(offset + ca).dot(self.normal) >= 0.0
    }
}

fn closest_points_between_segments(p: Point3, u: Vec3, q: Point3, v: Vec3) -> ClosestPair {
    let r = p - q;
    let uu = u.norm_squared();
    let vv = v.norm_squared();
    let vr = v.dot(r);
    let (s, t) = if vv == 0.0 {
        (
            if uu == 0.0 {
                0.0
            } else {
                (-u.dot(r) / uu).clamp(0.0, 1.0)
            },
            0.0,
        )
    } else if uu == 0.0 {
        (0.0, (vr / vv).clamp(0.0, 1.0))
    } else {
        let normal = u.cross(v);
        // |u x v|² avoids cancellation from |u|²|v|² - (u·v)².
        let denom = normal.norm_squared();
        let mut s = 0.0;
        if denom > 0.0 {
            let line_s = v.cross(r).dot(normal) / denom;
            s = line_s.clamp(0.0, 1.0);
            if (0.0..=1.0).contains(&line_s) && normal.dot(r) == 0.0 {
                let t = u.cross(r).dot(normal) / denom;
                if (0.0..=1.0).contains(&t) {
                    let contact = p + u * line_s;
                    return (contact, contact, 0.0);
                }
            }
        }
        let uv = u.dot(v);
        let t = (uv * s + vr) / vv;
        if t < 0.0 {
            ((-u.dot(r) / uu).clamp(0.0, 1.0), 0.0)
        } else if t > 1.0 {
            (((uv - u.dot(r)) / uu).clamp(0.0, 1.0), 1.0)
        } else {
            (s, t)
        }
    };
    let pa = p + u * s;
    let pb = q + v * t;
    (pa, pb, pa.distance_squared(pb))
}

#[cfg(test)]
mod tests {
    use super::*;

    const BASE: [Point3; 3] = [p(0., 0., 0.), p(4., 0., 0.), p(0., 4., 0.)];

    const fn p(x: f64, y: f64, z: f64) -> Point3 {
        Point3::new(x, y, z)
    }

    #[test]
    fn skew_edges_have_an_interior_minimum() {
        let a = [p(-1., 0., 0.), p(1., 0., 0.), p(0., 0., -1.)];
        let b = [p(0., -1., 2.), p(0., 1., 2.), p(0., 0., 3.)];
        let expected = (Point3::ORIGIN, p(0., 0., 2.), 4.);
        assert_eq!(closest_points_between_triangles(a, b), expected);
        assert_eq!(
            closest_points_between_triangles(b, a),
            (expected.1, expected.0, expected.2)
        );
    }

    #[test]
    fn triangle_edge_pierces_face_interior() {
        for b in [
            [p(0.5, 0.75, -2.), p(0.5, 0.75, 2.), p(0.75, 0.75, 2.)],
            [p(0.5, 0.75, -2.), p(0.5, 0.75, 2.), p(0.5, 0.75, 1.)],
        ] {
            for (a, b) in [(BASE, b), (b, BASE)] {
                let (a, b, d2) = closest_points_between_triangles(a, b);
                assert_eq!(d2, 0.);
                assert_eq!(a, b);
                assert_eq!(a.z, 0.);
                assert_eq!(a.y, 0.75);
                assert!((0.5..=0.625).contains(&a.x));
            }
        }
    }

    #[test]
    fn coplanar_crossing_has_no_enclosed_vertices() {
        let a = [p(-2., -1., 0.), p(2., -1., 0.), p(0., 2., 0.)];
        let b = [p(-2., 1., 0.), p(2., 1., 0.), p(0., -2., 0.)];
        let (pa, pb, d2) = closest_points_between_triangles(a, b);
        assert_eq!(d2, 0.);
        assert_eq!(pa, pb);
        assert_eq!(pa.y, -1.);
        assert!((pa.x.abs() - 2. / 3.).abs() < 1e-15);
    }

    #[test]
    fn repeated_vertices_and_collinear_edges() {
        let point = p(0.5, 0.75, 2.);
        assert_eq!(
            closest_points_between_triangles(BASE, [point; 3]),
            (p(0.5, 0.75, 0.), point, 4.)
        );
        let a = [p(0., 0., 0.), p(4., 0., 0.), p(2., 0., 0.)];
        let b = [p(1., 0., 0.), p(3., 0., 0.), p(1., 0., 0.)];
        let (pa, pb, d2) = closest_points_between_triangles(a, b);
        assert_eq!(d2, 0.);
        assert_eq!(pa, pb);
        assert!((1. ..=3.).contains(&pa.x));

        let b = [p(5., 0., 0.), p(7., 0., 0.), p(6., 0., 0.)];
        assert_eq!(closest_points_between_triangles(a, b), (a[1], b[0], 1.));
    }

    #[test]
    fn narrow_face_and_small_nonzero_gap() {
        let a = [p(0., 0., 0.), p(1., 0., 0.), p(1., 1e-14, 0.)];
        let point = p(0.75, 2.5e-15, 1e-13);
        let (pa, pb, d2) = closest_points_between_triangles(a, [point; 3]);
        assert_eq!(pa, p(point.x, point.y, 0.));
        assert_eq!(pb, point);
        assert_eq!(d2, point.z * point.z);
        let b = [p(point.x, point.y, -1e-13), point, point];
        assert_eq!(closest_points_between_triangles(a, b), (pa, pa, 0.));
    }
}
