//! Point-in-face tests in 3D. A mesh of the face tells inside from outside away
//! from the boundary; near it the exact edge curve and the surface normal do.
//! No parameter-space convention of the source file is relied on.

use std::collections::HashMap;
use std::sync::Arc;

use occt_core::{Curve3d, KernelResult, Surface, TessellationParams};
use occt_math::{BBox3, Point3, Vec3};
use occt_topo::{BRepStore, Oriented};

use super::facemesh::mesh_face;
use super::load::unsupported;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Where {
    Inside,
    Boundary,
    Outside,
}

/// A bounding edge of a face. Seams and degenerate edges are not boundaries.
pub(super) struct Rim {
    pub curve: Arc<dyn Curve3d>,
    pub a: f64,
    pub b: f64,
    /// `(parameter, point)` samples including both ends.
    pub samples: Vec<(f64, Point3)>,
}

impl Rim {
    /// Closest point parameter, point and distance.
    pub fn closest(&self, p: Point3) -> (f64, Point3, f64) {
        let mut best = (self.a, self.curve.point(self.a), f64::INFINITY);
        let n = self.samples.len();
        let mut near: Vec<(f64, usize)> = (0..n.saturating_sub(1))
            .map(|i| {
                let (a, b) = (self.samples[i].1, self.samples[i + 1].1);
                (segment_distance(p, a, b), i)
            })
            .collect();
        near.sort_by(|x, y| x.0.total_cmp(&y.0));
        for &(_, i) in near.iter().take(3) {
            let (lo, hi) = (self.samples[i].0, self.samples[i + 1].0);
            let mut t = minimize(lo, hi, |t| self.curve.point(t).distance_squared(p));
            for _ in 0..3 {
                let (q, v) = (self.curve.point(t), self.curve.d1(t));
                let next = (t - (q - p).dot(v) / v.dot(v)).clamp(lo.min(hi), hi.max(lo));
                if self.curve.point(next).distance_squared(p) < q.distance_squared(p) {
                    t = next;
                }
            }
            let q = self.curve.point(t);
            if q.distance(p) < best.2 {
                best = (t, q, q.distance(p));
            }
        }
        best
    }
}

/// Golden-section minimum of a unimodal function on `[a, b]`.
pub(super) fn minimize(mut a: f64, mut b: f64, f: impl Fn(f64) -> f64) -> f64 {
    const R: f64 = 0.618_033_988_749_894_9;
    let (lo, hi) = (a, b);
    let mut c = b - R * (b - a);
    let mut d = a + R * (b - a);
    let (mut fc, mut fd) = (f(c), f(d));
    for _ in 0..80 {
        if fc < fd {
            b = d;
            d = c;
            fd = fc;
            c = b - R * (b - a);
            fc = f(c);
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + R * (b - a);
            fd = f(d);
        }
        if (b - a).abs() <= 1e-14 * (1.0 + a.abs()) {
            break;
        }
    }
    let mid = 0.5 * (a + b);
    let mut best = (f(mid), mid);
    for t in [lo, hi] {
        let value = f(t);
        if value < best.0 {
            best = (value, t);
        }
    }
    best.1
}

pub(super) fn segment_distance(p: Point3, a: Point3, b: Point3) -> f64 {
    let d = b - a;
    let length = d.dot(d);
    let s = if length > 0.0 {
        ((p - a).dot(d) / length).clamp(0.0, 1.0)
    } else {
        0.0
    };
    p.distance(a + d * s)
}

/// Closest point of a triangle.
fn closest_on_triangle(p: Point3, [a, b, c]: [Point3; 3]) -> Point3 {
    let (ab, ac, ap) = (b - a, c - a, p - a);
    let (d1, d2) = (ab.dot(ap), ac.dot(ap));
    if d1 <= 0.0 && d2 <= 0.0 {
        return a;
    }
    let bp = p - b;
    let (d3, d4) = (ab.dot(bp), ac.dot(bp));
    if d3 >= 0.0 && d4 <= d3 {
        return b;
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        return a + ab * (d1 / (d1 - d3));
    }
    let cp = p - c;
    let (d5, d6) = (ab.dot(cp), ac.dot(cp));
    if d6 >= 0.0 && d5 <= d6 {
        return c;
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        return a + ac * (d2 / (d2 - d6));
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && d4 - d3 >= 0.0 && d5 - d6 >= 0.0 {
        return b + (c - b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6)));
    }
    let denom = 1.0 / (va + vb + vc);
    a + ab * (vb * denom) + ac * (vc * denom)
}

pub(super) struct FaceRegion {
    pub surface: Arc<dyn Surface>,
    pub rims: Vec<Rim>,
    pub bbox: BBox3,
    triangles: Vec<[Point3; 3]>,
    /// Boundary mesh segments and the third vertex of their triangle.
    border: Vec<[Point3; 3]>,
    /// Upper bound on the distance between the mesh and the face.
    margin: f64,
}

fn key(p: Point3, cell: f64) -> [i64; 3] {
    [p.x, p.y, p.z].map(|x| (x / cell).round() as i64)
}

impl FaceRegion {
    pub fn new(
        store: &mut BRepStore,
        face: Oriented<occt_topo::Face>,
        size: f64,
    ) -> KernelResult<Self> {
        let deflection = 1e-3 * size;
        let params = TessellationParams {
            linear_deflection: deflection,
            angular_deflection: 0.1,
            ..TessellationParams::default()
        };
        let mesh = mesh_face(store, face, params)?;
        let data = store.face(face.id)?;
        let mut uses = HashMap::new();
        let wires: Vec<_> = std::iter::once(data.outer_wire)
            .chain(data.inner_wires.iter().copied())
            .collect();
        for &wire in &wires {
            for oriented in &store.wire(wire)?.edges {
                *uses.entry(oriented.id).or_insert(0) += 1;
            }
        }
        let mut rims = Vec::new();
        for &wire in &wires {
            for oriented in &store.wire(wire)?.edges {
                if uses.get(&oriented.id) != Some(&1) {
                    continue;
                }
                let edge = store.edge(oriented.id)?;
                if edge.is_degenerated {
                    continue;
                }
                let Some(curve) = edge.curve.clone() else {
                    return Err(unsupported("a face edge has no 3D curve"));
                };
                let (a, b) = (edge.range.start, edge.range.end);
                let samples = (0..=64)
                    .map(|i| {
                        let t = a + (b - a) * f64::from(i) / 64.0;
                        (t, curve.point(t))
                    })
                    .collect();
                rims.push(Rim {
                    curve,
                    a,
                    b,
                    samples,
                });
            }
        }
        let triangles: Vec<[Point3; 3]> = mesh
            .indices
            .iter()
            .map(|t| t.map(|i| mesh.positions[i as usize]))
            .collect();
        let Some(&first) = mesh.positions.first() else {
            return Err(unsupported("a face produced no triangles"));
        };
        let mut bbox = BBox3::from_point(first);
        for &p in &mesh.positions {
            bbox.expand_point(p);
        }
        for rim in &rims {
            for &(_, p) in &rim.samples {
                bbox.expand_point(p);
            }
        }
        let margin = 3.0 * deflection;
        let grow = Vec3::new(margin, margin, margin);
        bbox.expand_point(bbox.min + grow * -1.0);
        bbox.expand_point(bbox.max + grow);
        // Weld by position so that seams do not look like boundaries.
        let cell = 1e-7 * size.max(1.0);
        let mut ids: HashMap<[i64; 3], usize> = HashMap::new();
        let mut id = |p: Point3| {
            let next = ids.len();
            *ids.entry(key(p, cell)).or_insert(next)
        };
        let welded: Vec<[usize; 3]> = triangles.iter().map(|t| t.map(&mut id)).collect();
        let mut count: HashMap<(usize, usize), usize> = HashMap::new();
        for t in &welded {
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                *count.entry((a.min(b), a.max(b))).or_insert(0) += 1;
            }
        }
        let mut border = Vec::new();
        for (t, points) in welded.iter().zip(&triangles) {
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                if a != b && count.get(&(a.min(b), a.max(b))) == Some(&1) {
                    border.push([points[k], points[(k + 1) % 3], points[(k + 2) % 3]]);
                }
            }
        }
        Ok(Self {
            surface: data.surface.clone(),
            rims,
            bbox,
            triangles,
            border,
            margin,
        })
    }

    /// Up to about `count` mesh points spread over the face.
    pub fn interior_points(&self, count: usize) -> Vec<Point3> {
        let step = (self.triangles.len() / count).max(1);
        self.triangles.iter().step_by(step).map(|t| t[0]).collect()
    }

    /// Normal of the underlying surface near `p`, from the mesh and surface.
    fn normal_at(&self, p: Point3) -> Option<Vec3> {
        let (u, v) = super::section::surface_parameters(self.surface.as_ref(), p)?;
        self.surface.normal(u, v).map(|n| n.as_vec())
    }

    /// Classifies a point that lies on the underlying surface.
    pub fn classify(&self, p: Point3, tol: f64) -> Where {
        let mut nearest: Vec<(f64, f64, usize)> = Vec::new();
        for (i, rim) in self.rims.iter().enumerate() {
            let (t, _, d) = rim.closest(p);
            nearest.push((d, t, i));
        }
        nearest.sort_by(|a, b| a.0.total_cmp(&b.0));
        let distance = nearest.first().map_or(f64::INFINITY, |n| n.0);
        if distance <= tol {
            return Where::Boundary;
        }
        if distance <= 2.0 * self.margin {
            if let Some(found) = self.side(p, &nearest, tol) {
                return found;
            }
        }
        let close = self
            .triangles
            .iter()
            .any(|&t| closest_on_triangle(p, t).distance(p) <= self.margin);
        if close { Where::Inside } else { Where::Outside }
    }

    /// Which side of the nearest rim the point is on, compared with the side the
    /// material is on according to the mesh.
    fn side(&self, p: Point3, nearest: &[(f64, f64, usize)], tol: f64) -> Option<Where> {
        let distance = nearest.first()?.0;
        let mut best: Option<(f64, bool)> = None;
        // At a corner two rims are equally near; the clearer one decides.
        for &(_, t, i) in nearest.iter().take_while(|n| n.0 <= distance + tol) {
            let rim = &self.rims[i];
            let across_at = |t: f64| {
                let q = rim.curve.point(t);
                let across = self.normal_at(q)?.cross(rim.curve.d1(t));
                Some((q, across * (1.0 / across.norm().max(f64::MIN_POSITIVE))))
            };
            // Which way the material lies is read off the mesh away from the
            // corners, where only this rim's own boundary segments are near.
            let inset = 0.02 * (rim.b - rim.a);
            let (inner, across) = across_at(t.clamp(rim.a + inset, rim.b - inset))?;
            let [a, b, c] = *self.border.iter().min_by(|x, y| {
                segment_distance(inner, x[0], x[1]).total_cmp(&segment_distance(inner, y[0], y[1]))
            })?;
            let mid = a + (b - a) * 0.5;
            let material = (c - mid).dot(across);
            let (q, across) = across_at(t)?;
            let value = (p - q).dot(across);
            if best.is_none_or(|b| value.abs() > b.0) {
                best = Some((value.abs(), value * material > 0.0));
            }
        }
        let (_, inside) = best?;
        Some(if inside {
            Where::Inside
        } else {
            Where::Outside
        })
    }
}
