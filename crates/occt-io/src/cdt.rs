//! Constrained Delaunay triangulation of a parameter-space polygon with holes and
//! interior points: incremental insertion with Lawson flips, constraint recovery
//! by edge flipping, and even-odd classification.

use std::collections::{HashSet, VecDeque};

use occt_core::{KernelError, KernelResult};

type P = [f64; 2];

const EPS: f64 = 1e-14;
const NONE: usize = usize::MAX;

fn fail(context: &'static str) -> KernelError {
    KernelError::DegenerateGeometry { context }
}

fn orient(a: P, b: P, c: P) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

/// Positive when `d` lies inside the circle of the counterclockwise triangle `abc`.
fn in_circle(a: P, b: P, c: P, d: P) -> f64 {
    let row = |p: P| {
        let (x, y) = (p[0] - d[0], p[1] - d[1]);
        (x, y, x * x + y * y)
    };
    let ((ax, ay, az), (bx, by, bz), (cx, cy, cz)) = (row(a), row(b), row(c));
    ax * (by * cz - bz * cy) - ay * (bx * cz - bz * cx) + az * (bx * cy - by * cx)
}

#[derive(Clone, Copy)]
struct Triangle {
    v: [usize; 3],
    /// Neighbour across the edge opposite each corner.
    n: [usize; 3],
}

struct Mesh {
    points: Vec<P>,
    triangles: Vec<Triangle>,
    /// One triangle incident to each vertex.
    incident: Vec<usize>,
}

impl Mesh {
    fn corner(&self, t: usize, v: usize) -> usize {
        let tri = &self.triangles[t];
        (0..3).find(|&i| tri.v[i] == v).unwrap_or(0)
    }

    fn opposite(&self, t: usize, neighbour: usize) -> usize {
        let tri = &self.triangles[t];
        (0..3).find(|&i| tri.n[i] == neighbour).unwrap_or(0)
    }

    fn set(&mut self, t: usize, v: [usize; 3], n: [usize; 3]) {
        self.triangles[t] = Triangle { v, n };
        for vertex in v {
            self.incident[vertex] = t;
        }
    }

    fn relink(&mut self, t: usize, from: usize, to: usize) {
        if t != NONE {
            let i = self.opposite(t, from);
            self.triangles[t].n[i] = to;
        }
    }

    fn locate(&self, start: usize, p: P) -> KernelResult<usize> {
        let mut t = start;
        for step in 0..4 * self.triangles.len() + 16 {
            let tri = self.triangles[t];
            let mut next = NONE;
            // Rotating the first tested edge avoids cycles in the walk.
            for k in 0..3 {
                let i = (k + step) % 3;
                let a = self.points[tri.v[(i + 1) % 3]];
                let b = self.points[tri.v[(i + 2) % 3]];
                if orient(a, b, p) < -EPS {
                    next = tri.n[i];
                    break;
                }
            }
            if next == NONE {
                return Ok(t);
            }
            t = next;
        }
        Err(fail("triangulation point location"))
    }

    /// Replaces the diagonal of the two triangles sharing the edge opposite corner `i`.
    fn flip(&mut self, t: usize, i: usize) -> (usize, usize) {
        let s = self.triangles[t].n[i];
        let j = self.opposite(s, t);
        let (old_t, old_s) = (self.triangles[t], self.triangles[s]);
        let (p, a, b) = (old_t.v[i], old_t.v[(i + 1) % 3], old_t.v[(i + 2) % 3]);
        let q = old_s.v[j];
        let beyond_bp = old_t.n[(i + 1) % 3];
        let beyond_pa = old_t.n[(i + 2) % 3];
        let beyond_aq = old_s.n[self.corner(s, b)];
        let beyond_qb = old_s.n[self.corner(s, a)];
        self.set(t, [p, a, q], [beyond_aq, s, beyond_pa]);
        self.set(s, [p, q, b], [beyond_qb, beyond_bp, t]);
        self.relink(beyond_aq, s, t);
        self.relink(beyond_bp, t, s);
        (t, s)
    }

    fn legalize(&mut self, p: usize, mut stack: Vec<usize>) {
        let mut budget = 16 * self.triangles.len() + 64;
        while let Some(t) = stack.pop() {
            let i = self.corner(t, p);
            let s = self.triangles[t].n[i];
            if s == NONE || budget == 0 {
                continue;
            }
            budget -= 1;
            let q = self.triangles[s].v[self.opposite(s, t)];
            let tri = self.triangles[t].v;
            let value = in_circle(
                self.points[tri[0]],
                self.points[tri[1]],
                self.points[tri[2]],
                self.points[q],
            );
            if value > EPS {
                let (a, b) = self.flip(t, i);
                stack.push(a);
                stack.push(b);
            }
        }
    }

    fn insert(&mut self, p: usize, start: usize) -> KernelResult<usize> {
        let point = self.points[p];
        let t = self.locate(start, point)?;
        let old = self.triangles[t];
        let on: Vec<usize> = (0..3)
            .filter(|&i| {
                let a = self.points[old.v[(i + 1) % 3]];
                let b = self.points[old.v[(i + 2) % 3]];
                orient(a, b, point).abs() <= EPS
            })
            .collect();
        if on.len() > 1 {
            return Err(fail("coincident triangulation points"));
        }
        if let Some(&i) = on.first() {
            // Split the edge and both triangles sharing it.
            let s = old.n[i];
            if s == NONE {
                return Err(fail("point on the triangulation hull"));
            }
            let j = self.opposite(s, t);
            let other = self.triangles[s];
            let (apex, a, b) = (old.v[i], old.v[(i + 1) % 3], old.v[(i + 2) % 3]);
            let q = other.v[j];
            let beyond_bp = old.n[(i + 1) % 3];
            let beyond_pa = old.n[(i + 2) % 3];
            let beyond_aq = other.n[self.corner(s, b)];
            let beyond_qb = other.n[self.corner(s, a)];
            let (u, w) = (self.triangles.len(), self.triangles.len() + 1);
            self.triangles.push(old);
            self.triangles.push(other);
            self.set(t, [p, apex, a], [beyond_pa, w, u]);
            self.set(u, [p, b, apex], [beyond_bp, t, s]);
            self.set(s, [p, q, b], [beyond_qb, u, w]);
            self.set(w, [p, a, q], [beyond_aq, s, t]);
            self.relink(beyond_bp, t, u);
            self.relink(beyond_aq, s, w);
            self.legalize(p, vec![t, u, s, w]);
        } else {
            let [a, b, c] = old.v;
            let (u, w) = (self.triangles.len(), self.triangles.len() + 1);
            self.triangles.push(old);
            self.triangles.push(old);
            self.set(t, [p, b, c], [old.n[0], u, w]);
            self.set(u, [p, c, a], [old.n[1], w, t]);
            self.set(w, [p, a, b], [old.n[2], t, u]);
            self.relink(old.n[1], t, u);
            self.relink(old.n[2], t, w);
            self.legalize(p, vec![t, u, w]);
        }
        Ok(self.incident[p])
    }

    /// Triangles around `v`; interior vertices have a closed fan.
    fn fan(&self, v: usize) -> Vec<usize> {
        let start = self.incident[v];
        let mut out = vec![start];
        let mut t = start;
        while out.len() <= self.triangles.len() {
            let i = self.corner(t, v);
            t = self.triangles[t].n[(i + 1) % 3];
            if t == NONE || t == start {
                break;
            }
            out.push(t);
        }
        out
    }

    /// The triangle and corner opposite the directed edge `u -> w`.
    fn edge(&self, u: usize, w: usize) -> Option<(usize, usize)> {
        self.fan(u).into_iter().find_map(|t| {
            let i = self.corner(t, u);
            let tri = self.triangles[t];
            (tri.v[(i + 1) % 3] == w).then_some((t, (i + 2) % 3))
        })
    }

    fn crosses(&self, a: usize, b: usize, u: usize, w: usize) -> bool {
        if [u, w].contains(&a) || [u, w].contains(&b) {
            return false;
        }
        let p = |i: usize| self.points[i];
        orient(p(a), p(b), p(u)) * orient(p(a), p(b), p(w)) < 0.0
            && orient(p(u), p(w), p(a)) * orient(p(u), p(w), p(b)) < 0.0
    }

    /// Makes `a-b` an edge by flipping every edge that crosses it.
    fn recover(&mut self, a: usize, b: usize) -> KernelResult<()> {
        if self.edge(a, b).is_some() || self.edge(b, a).is_some() {
            return Ok(());
        }
        // March from `a` towards `b`, collecting crossed edges.
        let mut crossed = VecDeque::new();
        let mut current = None;
        for t in self.fan(a) {
            let i = self.corner(t, a);
            let tri = self.triangles[t];
            let (u, w) = (tri.v[(i + 1) % 3], tri.v[(i + 2) % 3]);
            if self.crosses(a, b, u, w) {
                current = Some((t, i));
                break;
            }
        }
        let (mut t, mut i) = current.ok_or_else(|| fail("constraint passes through a point"))?;
        for _ in 0..=self.triangles.len() {
            let tri = self.triangles[t];
            let (u, w) = (tri.v[(i + 1) % 3], tri.v[(i + 2) % 3]);
            crossed.push_back((u, w));
            let s = tri.n[i];
            if s == NONE {
                return Err(fail("constraint leaves the triangulation"));
            }
            let q = self.triangles[s].v[self.opposite(s, t)];
            if q == b {
                break;
            }
            // Continue through the side of `s` that the segment leaves by.
            let next = if self.crosses(a, b, u, q) { w } else { u };
            (t, i) = (s, self.corner(s, next));
        }
        let mut budget = 20 * crossed.len() * crossed.len() + 100;
        while let Some((u, w)) = crossed.pop_front() {
            budget = budget
                .checked_sub(1)
                .ok_or_else(|| fail("constraint recovery"))?;
            let Some((t, i)) = self.edge(u, w) else {
                continue;
            };
            let s = self.triangles[t].n[i];
            if s == NONE {
                return Err(fail("constraint leaves the triangulation"));
            }
            let p = self.triangles[t].v[i];
            let q = self.triangles[s].v[self.opposite(s, t)];
            let at = |i: usize| self.points[i];
            let convex = orient(at(p), at(q), at(u)) * orient(at(p), at(q), at(w)) < 0.0;
            if !convex {
                crossed.push_back((u, w));
                continue;
            }
            self.flip(t, i);
            if self.crosses(a, b, p, q) {
                crossed.push_back((p, q));
            }
        }
        if self.edge(a, b).is_none() && self.edge(b, a).is_none() {
            return Err(fail("constraint could not be recovered"));
        }
        Ok(())
    }
}

/// Triangulates the region enclosed by the closed `constraints` (holes by even-odd
/// parity), using every point. Returns counterclockwise corner indices.
pub(crate) fn triangulate(
    points: &[[f64; 2]],
    constraints: &[(usize, usize)],
) -> KernelResult<Vec<[usize; 3]>> {
    let count = points.len();
    let mut lo = [f64::INFINITY; 2];
    let mut hi = [f64::NEG_INFINITY; 2];
    for p in points {
        for i in 0..2 {
            lo[i] = lo[i].min(p[i]);
            hi[i] = hi[i].max(p[i]);
        }
    }
    let size = (hi[0] - lo[0]).max(hi[1] - lo[1]);
    if count < 3 || !(size.is_finite() && size > 0.0) {
        return Err(fail("empty parameter polygon"));
    }
    // Quantise so that points on one straight boundary stay exactly collinear.
    let snap = |x: f64| (x * 1e10).round() * 1e-10;
    let mut scaled: Vec<P> = points
        .iter()
        .map(|p| [snap((p[0] - lo[0]) / size), snap((p[1] - lo[1]) / size)])
        .collect();
    scaled.extend([[-20.0, -20.0], [50.0, -20.0], [-20.0, 50.0]]);
    let mut mesh = Mesh {
        points: scaled,
        triangles: vec![Triangle {
            v: [count, count + 1, count + 2],
            n: [NONE; 3],
        }],
        incident: vec![0; count + 3],
    };
    let mut last = 0;
    for p in 0..count {
        last = mesh.insert(p, last)?;
    }
    let mut walls = HashSet::new();
    for &(a, b) in constraints {
        mesh.recover(a, b)?;
        walls.insert((a.min(b), a.max(b)));
    }
    let mut parity: Vec<Option<bool>> = vec![None; mesh.triangles.len()];
    let outside = mesh.incident[count];
    parity[outside] = Some(false);
    let mut queue = VecDeque::from([outside]);
    while let Some(t) = queue.pop_front() {
        let tri = mesh.triangles[t];
        for i in 0..3 {
            let s = tri.n[i];
            if s == NONE || parity[s].is_some() {
                continue;
            }
            let (u, w) = (tri.v[(i + 1) % 3], tri.v[(i + 2) % 3]);
            let wall = walls.contains(&(u.min(w), u.max(w)));
            parity[s] = parity[t].map(|inside| inside != wall);
            queue.push_back(s);
        }
    }
    Ok(mesh
        .triangles
        .iter()
        .zip(parity)
        .filter(|(t, inside)| *inside == Some(true) && t.v.iter().all(|&v| v < count))
        .map(|(t, _)| t.v)
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn area(points: &[P], triangles: &[[usize; 3]]) -> f64 {
        triangles
            .iter()
            .map(|t| 0.5 * orient(points[t[0]], points[t[1]], points[t[2]]))
            .sum()
    }

    fn ring(start: usize, len: usize) -> impl Iterator<Item = (usize, usize)> {
        (0..len).map(move |i| (start + i, start + (i + 1) % len))
    }

    #[test]
    fn square_with_hole_and_collinear_grid() {
        let mut points = Vec::new();
        for i in 0..10 {
            points.push([f64::from(i), 0.0]);
        }
        for i in 0..10 {
            points.push([10.0, f64::from(i)]);
        }
        for i in 0..10 {
            points.push([10.0 - f64::from(i), 10.0]);
        }
        for i in 0..10 {
            points.push([0.0, 10.0 - f64::from(i)]);
        }
        points.extend([[3.0, 3.0], [3.0, 7.0], [7.0, 7.0], [7.0, 3.0]]);
        points.extend([[1.5, 1.5], [2.0, 5.0], [8.0, 8.0]]);
        let edges: Vec<_> = ring(0, 40).chain(ring(40, 4)).collect();
        let triangles = triangulate(&points, &edges).expect("triangulate");
        assert!((area(&points, &triangles) - 84.0).abs() < 1e-9);
        assert!(
            triangles
                .iter()
                .all(|t| orient(points[t[0]], points[t[1]], points[t[2]]) > 0.0)
        );
    }

    #[test]
    fn recovers_long_concave_edges() {
        // A comb: constraints that plain Delaunay would not contain.
        let mut points = vec![[0.0, 0.0], [20.0, 0.0], [20.0, 5.0]];
        for i in (0..10).rev() {
            let x = 2.0 * f64::from(i);
            points.extend([
                [x + 1.0, 5.0],
                [x + 1.0, 0.5],
                [x + 0.9, 0.5],
                [x + 0.9, 5.0],
            ]);
        }
        points.push([0.0, 5.0]);
        let edges: Vec<_> = ring(0, points.len()).collect();
        let triangles = triangulate(&points, &edges).expect("triangulate");
        assert!((area(&points, &triangles) - (100.0 - 4.5)).abs() < 1e-9);
    }
}
