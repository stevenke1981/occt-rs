//! Exact prism recognition for sewn straight-edged planar faces.

use occt_core::{
    KernelError, KernelResult,
    uv_polygon::{UvPolygon, uv_signed_area_twice},
};
use occt_math::{Ax3, Dir3, Point3, Tolerance, Vec3};
use occt_topo::{BRepStore, SolidId, validate_solid, validate_solid_geometry};

use crate::MakePrism;

/// A planar face, defined by one outer boundary and zero or more hole boundaries.
/// Rings omit the repeated closing vertex and may use either winding.
#[derive(Clone, Debug)]
pub struct PolygonFace {
    pub outer: Vec<Point3>,
    pub holes: Vec<Vec<Point3>>,
}

/// Accepts the complete boundary of one straight-edged prism, including concave caps
/// and through-holes. Both caps and every wall must match one translation of the same
/// simple profile, within the requested tolerance. Disconnected, subdivided, extra,
/// or missing faces are rejected. Returns the solid and its volume in model units.
pub fn sew_polygon_prism(
    faces: &[PolygonFace],
    tolerance: Tolerance,
) -> KernelResult<(BRepStore, SolidId, f64)> {
    let eps = tolerance.confusion;
    if !(5..=64).contains(&faces.len()) || !eps.is_finite() || eps < 1e-9 {
        return Err(invalid(
            "a prism requires 5–64 faces and a finite tolerance >= 1e-9",
        ));
    }
    if faces
        .iter()
        .flat_map(rings)
        .any(|ring| !(3..=64).contains(&ring.len()) || ring.iter().any(|p| !p.is_finite()))
    {
        return Err(invalid("each boundary requires 3–64 finite vertices"));
    }

    for (i, base) in faces.iter().enumerate() {
        let walls = rings(base).map(<[_]>::len).sum::<usize>();
        if walls + 2 != faces.len() {
            continue;
        }
        for (j, top) in faces.iter().enumerate().skip(i + 1) {
            if top.outer.len() != base.outer.len() || top.holes.len() != base.holes.len() {
                continue;
            }
            for delta in translation_candidates(&base.outer, &top.outer, eps) {
                if !face_matches(base, top, delta, eps) {
                    continue;
                }
                let Some(area_height) = profile_volume(base, delta, eps) else {
                    continue;
                };
                if !walls_match(base, delta, faces, [i, j], eps) {
                    continue;
                }
                let mut store = BRepStore::new();
                let solid = MakePrism::extrude_polygon_with_holes(&base.outer, &base.holes, delta)
                    .build(&mut store)?;
                if !validate_solid(&store, solid)?.is_closed_manifold {
                    return Err(invalid("sewn prism has invalid oriented topology"));
                }
                validate_solid_geometry(&store, solid, tolerance)?;
                return Ok((store, solid, area_height));
            }
        }
    }
    Err(invalid(
        "no pair of congruent caps and complete matching prism walls",
    ))
}

fn rings(face: &PolygonFace) -> impl Iterator<Item = &[Point3]> {
    std::iter::once(face.outer.as_slice()).chain(face.holes.iter().map(Vec::as_slice))
}

fn translation_candidates<'a>(
    base: &'a [Point3],
    top: &'a [Point3],
    eps: f64,
) -> impl Iterator<Item = Vec3> + 'a {
    top.iter().enumerate().flat_map(move |(start, &end)| {
        let anchor = end - base[0];
        let balanced = [false, true].into_iter().filter_map(move |reverse| {
            // Center the spread from corresponding vertices. Anchoring at one
            // vertex can double the residual when both ends deviate in
            // opposite directions. Every candidate still has to fit all faces.
            let mut min = anchor.to_array();
            let mut max = min;
            for (index, &point) in base.iter().enumerate().skip(1) {
                let other = top[ring_index(start, index, top.len(), reverse)];
                let delta = (other - point).to_array();
                for (axis, coordinate) in delta.into_iter().enumerate() {
                    min[axis] = min[axis].min(coordinate);
                    max[axis] = max[axis].max(coordinate);
                    if max[axis] - min[axis] > 2.0 * eps {
                        return None;
                    }
                }
            }
            let [x, y, z] = std::array::from_fn(|axis| min[axis].midpoint(max[axis]));
            let center = Vec3::new(x, y, z);
            (center != anchor).then_some(center)
        });
        std::iter::once(anchor).chain(balanced)
    })
}

fn ring_index(start: usize, index: usize, len: usize, reverse: bool) -> usize {
    (start + if reverse { len - index } else { index }) % len
}

fn ring_matches(a: &[Point3], b: &[Point3], delta: Vec3, eps: f64) -> bool {
    if a.len() != b.len() {
        return false;
    }
    let close = |p: Point3, q: Point3| (p + delta).distance_squared(q) <= eps * eps;
    (0..b.len()).any(|start| {
        close(a[0], b[start])
            && [false, true].into_iter().any(|reverse| {
                a.iter()
                    .enumerate()
                    .skip(1)
                    .all(|(i, &p)| close(p, b[ring_index(start, i, b.len(), reverse)]))
            })
    })
}

fn face_matches(base: &PolygonFace, top: &PolygonFace, delta: Vec3, eps: f64) -> bool {
    if !ring_matches(&base.outer, &top.outer, delta, eps) {
        return false;
    }
    let mut matched = vec![false; top.holes.len()];
    for hole in &base.holes {
        let Some(i) = top
            .holes
            .iter()
            .enumerate()
            .position(|(i, other)| !matched[i] && ring_matches(hole, other, delta, eps))
        else {
            return false;
        };
        matched[i] = true;
    }
    true
}

fn walls_match(
    base: &PolygonFace,
    delta: Vec3,
    faces: &[PolygonFace],
    caps: [usize; 2],
    eps: f64,
) -> bool {
    let mut used = vec![false; faces.len()];
    used[caps[0]] = true;
    used[caps[1]] = true;
    for ring in rings(base) {
        for (&a, &b) in ring.iter().zip(ring.iter().cycle().skip(1)) {
            let wall = [a, b, b + delta, a + delta];
            let Some(i) = faces.iter().enumerate().position(|(i, face)| {
                !used[i]
                    && face.holes.is_empty()
                    && ring_matches(&wall, &face.outer, Vec3::ZERO, eps)
            }) else {
                return false;
            };
            used[i] = true;
        }
    }
    true
}

fn profile_volume(face: &PolygonFace, delta: Vec3, eps: f64) -> Option<f64> {
    let origin = face.outer[0];
    let area = face.outer[1..].windows(2).fold(Vec3::ZERO, |area, pair| {
        area + (pair[0] - origin).cross(pair[1] - origin)
    });
    let normal = Dir3::try_from_vec(area)?;
    let frame = Ax3::from_origin_and_z(origin, normal);
    let height = delta.dot(normal.as_vec()).abs();
    let clearance = eps.max(Tolerance::STANDARD.confusion);
    if height <= 2.0 * clearance {
        return None;
    }
    let mut projected = Vec::new();
    let mut lo = [0.0_f64; 2];
    let mut hi = lo;
    for ring in rings(face) {
        let mut points = Vec::new();
        for &p in ring {
            let (x, y, z) = frame.to_local_coords(p);
            if z.abs() > eps.min(Tolerance::STANDARD.confusion) {
                return None;
            }
            lo[0] = lo[0].min(x);
            lo[1] = lo[1].min(y);
            hi[0] = hi[0].max(x);
            hi[1] = hi[1].max(y);
            points.push([x, y]);
        }
        projected.push(points);
    }
    let extent = (hi[0] - lo[0]).max(hi[1] - lo[1]);
    if !extent.is_finite() || extent <= 2.0 * clearance {
        return None;
    }
    for p in projected.iter_mut().flatten() {
        *p = std::array::from_fn(|i| (p[i] - lo[i]) / extent);
    }
    let holes = projected.split_off(1);
    let polygon = UvPolygon::new(projected.pop()?, holes).ok()?;
    if !has_clearance(&polygon, 2.0 * clearance / extent) {
        return None;
    }
    let area_twice = polygon.rings().map(uv_signed_area_twice).sum::<f64>();
    let volume = 0.5 * area_twice * extent * extent * height;
    (volume.is_finite() && volume > eps.powi(3)).then_some(volume)
}

// For disjoint 2D segments, the closest approach includes an endpoint.
// UvPolygon has already rejected intersections, so vertex-to-edge distances
// guard narrow regions without testing segment intersections again.
fn has_clearance(polygon: &UvPolygon, clearance: f64) -> bool {
    let limit = clearance * clearance;
    for ring in polygon.rings() {
        for (&a, &b) in ring.iter().zip(ring.iter().cycle().skip(1)) {
            let [dx, dy] = [b[0] - a[0], b[1] - a[1]];
            let length_sq = dx * dx + dy * dy;
            if length_sq <= limit {
                return false;
            }
            if polygon.vertices().filter(|&p| p != a && p != b).any(|p| {
                let [x, y] = [p[0] - a[0], p[1] - a[1]];
                let t = ((x * dx + y * dy) / length_sq).clamp(0.0, 1.0);
                (x - t * dx).powi(2) + (y - t * dy).powi(2) <= limit
            }) {
                return false;
            }
        }
    }
    true
}

fn invalid(detail: &str) -> KernelError {
    KernelError::InvalidTopology {
        detail: detail.into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn prism(hole: Vec<Point3>) -> Vec<PolygonFace> {
        let outer = [
            [0.0, 0.0],
            [6.0, 0.0],
            [6.0, 2.0],
            [3.0, 2.0],
            [3.0, 5.0],
            [0.0, 5.0],
        ]
        .map(|[x, y]| Point3::new(x, y, 0.0));
        let delta = Vec3::new(0.6, 0.4, 2.0);
        let translated = |ring: &[Point3]| ring.iter().rev().map(|&p| p + delta).collect();
        let faces = [
            PolygonFace {
                outer: outer.to_vec(),
                holes: vec![hole.clone()],
            },
            PolygonFace {
                outer: translated(&outer),
                holes: vec![translated(&hole)],
            },
        ];
        let mut faces = Vec::from(faces);
        for ring in [outer.as_slice(), hole.as_slice()] {
            for (&a, &b) in ring.iter().zip(ring.iter().cycle().skip(1)) {
                faces.push(PolygonFace {
                    outer: vec![a, b, b + delta, a + delta],
                    holes: Vec::new(),
                });
            }
        }
        faces
    }

    #[test]
    fn sews_oblique_concave_prism_from_unordered_faces() {
        let hole = [[0.5, 0.5], [1.5, 0.5], [0.5, 1.5]].map(|[x, y]| Point3::new(x, y, 0.0));
        let mut faces = prism(hole.to_vec());
        faces.rotate_left(5);
        let (store, solid, volume) =
            sew_polygon_prism(&faces, Tolerance::STANDARD).expect("valid oblique prism");
        let topology = validate_solid(&store, solid).expect("valid topology");
        assert!(topology.is_closed_manifold);
        assert!((volume - 41.0).abs() < 1e-9);
        assert_eq!(
            (
                topology.face_count,
                topology.vertex_count,
                topology.edge_count
            ),
            (11, 18, 27)
        );
    }

    #[test]
    fn balances_cap_matching_within_the_original_tolerance() {
        let hole = [[0.5, 0.5], [1.5, 0.5], [0.5, 1.5]].map(|[x, y]| Point3::new(x, y, 0.0));
        let distorted = |amount: f64| {
            let mut faces = prism(hole.to_vec());
            let top = &mut faces[1];
            for point in top.outer.iter_mut().chain(top.holes.iter_mut().flatten()) {
                point.x += (point.x - 3.6) * (amount / 3.0);
            }
            faces
        };
        let tolerance = Tolerance::STANDARD.with_confusion(1e-6);
        let (_, _, volume) =
            sew_polygon_prism(&distorted(7.5e-7), tolerance).expect("balanced cap fits");
        assert!((volume - 41.0).abs() < 1e-8);
        assert!(sew_polygon_prism(&distorted(1.05e-6), tolerance).is_err());
    }

    #[test]
    fn rejects_incomplete_crossing_and_unresolved_profiles() {
        let hole = [[0.5, 0.5], [1.5, 0.5], [0.5, 1.5]].map(|[x, y]| Point3::new(x, y, 0.0));
        let mut faces = prism(hole.to_vec());
        assert!(sew_polygon_prism(&faces[1..], Tolerance::STANDARD).is_err());
        faces[3] = faces[5].clone();
        assert!(sew_polygon_prism(&faces, Tolerance::STANDARD).is_err());
        let crossing = hole.map(|p| p + Vec3::new(5.0, 0.0, 0.0));
        assert!(sew_polygon_prism(&prism(crossing.to_vec()), Tolerance::STANDARD).is_err());
        let near = hole.map(|p| p + Vec3::new(0.0, -0.499_999_99, 0.0));
        assert!(sew_polygon_prism(&prism(near.to_vec()), Tolerance::STANDARD).is_err());
    }
}
