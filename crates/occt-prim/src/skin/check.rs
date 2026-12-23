//! Sampled validity checks: orientation and self-intersection of the boundary.

use std::collections::HashMap;

use occt_core::KernelResult;
use occt_math::{Dir3, Point3, Vec3};

use super::invalid;

/// Triangle soup with positions merged into shared vertex ids.
#[derive(Default)]
pub(super) struct Mesh {
    points: Vec<Point3>,
    cells: HashMap<[i64; 3], Vec<usize>>,
    triangles: Vec<[usize; 3]>,
}

/// Positions closer than this are one vertex.
const MERGE: f64 = 1e-6;

impl Mesh {
    fn vertex(&mut self, p: Point3) -> usize {
        let key = [p.x, p.y, p.z].map(|c| (c / (4.0 * MERGE)).floor() as i64);
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let near = [key[0] + dx, key[1] + dy, key[2] + dz];
                    for &id in self.cells.get(&near).map_or(&[][..], Vec::as_slice) {
                        if self.points[id].distance(p) <= MERGE {
                            return id;
                        }
                    }
                }
            }
        }
        self.points.push(p);
        self.cells
            .entry(key)
            .or_default()
            .push(self.points.len() - 1);
        self.points.len() - 1
    }

    fn triangle(&mut self, a: Point3, b: Point3, c: Point3) {
        let ids = [self.vertex(a), self.vertex(b), self.vertex(c)];
        if ids[0] != ids[1] && ids[1] != ids[2] && ids[2] != ids[0] {
            self.triangles.push(ids);
        }
    }

    /// Triangles of `samples[s][t]` with normals along `ds x dt`.
    pub fn add_grid(&mut self, samples: &[Vec<Point3>]) {
        for s in samples.windows(2) {
            for t in 0..s[0].len() - 1 {
                self.triangle(s[0][t], s[1][t], s[1][t + 1]);
                self.triangle(s[0][t], s[1][t + 1], s[0][t + 1]);
            }
        }
    }

    /// Ear clipping of a simple planar polygon wound around `normal`.
    pub fn add_polygon(&mut self, polygon: &[Point3], normal: Dir3) -> KernelResult<()> {
        let x = normal.any_orthogonal().as_vec();
        let y = normal.as_vec().cross(x);
        let flat: Vec<[f64; 2]> = polygon
            .iter()
            .map(|&p| {
                let d = p - polygon[0];
                [d.dot(x), d.dot(y)]
            })
            .collect();
        let turn = |a: [f64; 2], b: [f64; 2], c: [f64; 2]| {
            (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
        };
        let count = flat.len();
        for i in 0..count {
            let (a, b) = (flat[i], flat[(i + 1) % count]);
            for j in i + 2..count {
                if (j + 1) % count == i {
                    continue;
                }
                let (c, d) = (flat[j], flat[(j + 1) % count]);
                if turn(a, b, c) * turn(a, b, d) < -1e-20 && turn(c, d, a) * turn(c, d, b) < -1e-20
                {
                    return Err(invalid("self-intersecting end section"));
                }
            }
        }
        let mut left: Vec<usize> = (0..count).collect();
        while left.len() > 3 {
            let m = left.len();
            let ear = (0..m).find(|&k| {
                let [a, b, c] = [left[(k + m - 1) % m], left[k], left[(k + 1) % m]];
                turn(flat[a], flat[b], flat[c]) > 0.0
                    && left.iter().all(|&o| {
                        o == a
                            || o == b
                            || o == c
                            || turn(flat[a], flat[b], flat[o]) < 0.0
                            || turn(flat[b], flat[c], flat[o]) < 0.0
                            || turn(flat[c], flat[a], flat[o]) < 0.0
                    })
            });
            // Collinear samples leave only flat corners; drop one of those.
            let k = match ear {
                Some(k) => k,
                None => (0..m)
                    .find(|&k| {
                        let [a, b, c] = [left[(k + m - 1) % m], left[k], left[(k + 1) % m]];
                        turn(flat[a], flat[b], flat[c]).abs() <= 1e-12
                    })
                    .ok_or_else(|| invalid("self-intersecting end section"))?,
            };
            let [a, b, c] = [left[(k + m - 1) % m], left[k], left[(k + 1) % m]];
            self.triangle(polygon[a], polygon[b], polygon[c]);
            left.remove(k);
        }
        if let [a, b, c] = left[..] {
            self.triangle(polygon[a], polygon[b], polygon[c]);
        }
        Ok(())
    }

    pub fn signed_volume(&self) -> f64 {
        let Some(&origin) = self.points.first() else {
            return 0.0;
        };
        self.triangles
            .iter()
            .map(|t| {
                let [a, b, c] = t.map(|i| self.points[i] - origin);
                a.dot(b.cross(c)) / 6.0
            })
            .sum()
    }
}

/// Whether the open segment `a b` passes through the interior of `tri`.
fn crosses(a: Point3, b: Point3, tri: [Point3; 3]) -> bool {
    const EPS: f64 = 1e-7;
    let (e1, e2, dir): (Vec3, Vec3, Vec3) = (tri[1] - tri[0], tri[2] - tri[0], b - a);
    let p = dir.cross(e2);
    let det = e1.dot(p);
    if det.abs() <= 1e-12 * e1.norm() * e2.norm() * dir.norm() {
        return false;
    }
    let s = a - tri[0];
    let u = s.dot(p) / det;
    let q = s.cross(e1);
    let v = dir.dot(q) / det;
    let t = e2.dot(q) / det;
    u > EPS && v > EPS && u + v < 1.0 - EPS && t > EPS && t < 1.0 - EPS
}

/// Refuses boundaries whose non-adjacent triangles pass through each other.
pub(super) fn self_intersection(mesh: &Mesh) -> KernelResult<()> {
    let mut boxes: Vec<([f64; 3], [f64; 3], usize)> = mesh
        .triangles
        .iter()
        .enumerate()
        .map(|(id, t)| {
            let pts = t.map(|i| mesh.points[i].to_array());
            let lo = std::array::from_fn(|k| pts[0][k].min(pts[1][k]).min(pts[2][k]));
            let hi = std::array::from_fn(|k| pts[0][k].max(pts[1][k]).max(pts[2][k]));
            (lo, hi, id)
        })
        .collect();
    boxes.sort_by(|a, b| a.0[0].total_cmp(&b.0[0]));
    for (i, a) in boxes.iter().enumerate() {
        for b in boxes[i + 1..].iter().take_while(|b| b.0[0] <= a.1[0]) {
            if (1..3).any(|k| a.0[k] > b.1[k] || b.0[k] > a.1[k]) {
                continue;
            }
            let (ta, tb) = (mesh.triangles[a.2], mesh.triangles[b.2]);
            if ta.iter().any(|v| tb.contains(v)) {
                continue;
            }
            let (pa, pb) = (ta.map(|i| mesh.points[i]), tb.map(|i| mesh.points[i]));
            if (0..3)
                .any(|k| crosses(pa[k], pa[(k + 1) % 3], pb) || crosses(pb[k], pb[(k + 1) % 3], pa))
            {
                return Err(invalid("the swept boundary intersects itself"));
            }
        }
    }
    Ok(())
}
