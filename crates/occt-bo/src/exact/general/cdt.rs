//! Small constrained Delaunay triangulation for parameter-space regions.

use std::collections::{HashMap, HashSet};

type P = [f64; 2];

fn orient(a: P, b: P, c: P) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

fn length(a: P, b: P) -> f64 {
    (b[0] - a[0]).hypot(b[1] - a[1])
}

/// Signed distance of `c` from the line `a -> b`.
fn side(a: P, b: P, c: P) -> f64 {
    orient(a, b, c) / length(a, b).max(1e-300)
}

struct Mesh {
    points: Vec<P>,
    /// Directed edge to the opposite vertex of its counter-clockwise triangle.
    edges: HashMap<(usize, usize), usize>,
    last: (usize, usize),
    eps: f64,
}

impl Mesh {
    /// True if `a b c` is not safely counter-clockwise: flips must not create
    /// slivers, or collinear boundary samples would enclose empty triangles.
    fn thin(&self, a: usize, b: usize, c: usize) -> bool {
        let (p, q, r) = (self.points[a], self.points[b], self.points[c]);
        let longest = length(p, q).max(length(q, r)).max(length(r, p));
        orient(p, q, r) <= self.eps * longest
    }

    fn add(&mut self, a: usize, b: usize, c: usize) {
        self.edges.insert((a, b), c);
        self.edges.insert((b, c), a);
        self.edges.insert((c, a), b);
        self.last = (a, b);
    }

    fn remove(&mut self, a: usize, b: usize, c: usize) {
        self.edges.remove(&(a, b));
        self.edges.remove(&(b, c));
        self.edges.remove(&(c, a));
    }

    fn locate(&self, p: P) -> Option<[usize; 3]> {
        let (mut a, mut b) = self.last;
        for step in 0..4 * self.edges.len() + 16 {
            let c = *self.edges.get(&(a, b))?;
            let t = [a, b, c];
            let mut moved = false;
            for k in 0..3 {
                let i = (k + step) % 3;
                let (u, v) = (t[i], t[(i + 1) % 3]);
                if side(self.points[u], self.points[v], p) < -self.eps
                    && self.edges.contains_key(&(v, u))
                {
                    (a, b) = (v, u);
                    moved = true;
                    break;
                }
            }
            if !moved {
                return Some(t);
            }
        }
        None
    }

    /// True if `d` is strictly inside the circumcircle of `a b c`.
    fn in_circle(&self, a: usize, b: usize, c: usize, d: usize) -> bool {
        let o = self.points[d];
        let rel = |i: usize| {
            let p = self.points[i];
            [p[0] - o[0], p[1] - o[1]]
        };
        let (a, b, c) = (rel(a), rel(b), rel(c));
        let sq = |p: P| p[0] * p[0] + p[1] * p[1];
        let det = sq(a) * (b[0] * c[1] - b[1] * c[0]) - sq(b) * (a[0] * c[1] - a[1] * c[0])
            + sq(c) * (a[0] * b[1] - a[1] * b[0]);
        det > 1e-12 * (sq(a) + sq(b) + sq(c)).powi(2)
    }

    /// Replaces the diagonal `a b` of the two adjacent triangles.
    fn flip(&mut self, a: usize, b: usize, c: usize, d: usize) {
        self.remove(a, b, c);
        self.remove(b, a, d);
        self.add(a, d, c);
        self.add(d, b, c);
    }

    fn legalize(&mut self, p: usize, mut stack: Vec<(usize, usize)>) {
        let mut budget = 8 * self.points.len() + 64;
        while let Some((a, b)) = stack.pop() {
            if budget == 0 {
                break;
            }
            let (Some(&c), Some(&d)) = (self.edges.get(&(a, b)), self.edges.get(&(b, a))) else {
                continue;
            };
            if c != p || !self.in_circle(a, b, c, d) {
                continue;
            }
            if self.thin(a, d, c) || self.thin(d, b, c) {
                continue;
            }
            budget -= 1;
            self.flip(a, b, c, d);
            stack.push((a, d));
            stack.push((d, b));
        }
    }

    fn insert(&mut self, p: usize) -> Option<()> {
        let q = self.points[p];
        let [a, b, c] = self.locate(q)?;
        for (u, v, w) in [(a, b, c), (b, c, a), (c, a, b)] {
            if side(self.points[u], self.points[v], q).abs() > self.eps {
                continue;
            }
            let Some(&d) = self.edges.get(&(v, u)) else {
                continue;
            };
            self.remove(u, v, w);
            self.remove(v, u, d);
            self.add(u, p, w);
            self.add(p, v, w);
            self.add(v, p, d);
            self.add(p, u, d);
            self.legalize(p, vec![(w, u), (v, w), (d, v), (u, d)]);
            return Some(());
        }
        self.remove(a, b, c);
        self.add(a, b, p);
        self.add(b, c, p);
        self.add(c, a, p);
        self.legalize(p, vec![(a, b), (b, c), (c, a)]);
        Some(())
    }

    fn crosses(&self, a: usize, b: usize, u: usize, v: usize) -> bool {
        if u == a || u == b || v == a || v == b {
            return false;
        }
        let p = &self.points;
        side(p[a], p[b], p[u]) * side(p[a], p[b], p[v]) < 0.0
            && side(p[u], p[v], p[a]) * side(p[u], p[v], p[b]) < 0.0
    }

    /// Flips edges until `a b` is present.
    fn recover(&mut self, a: usize, b: usize) -> Option<()> {
        if self.edges.contains_key(&(a, b)) || self.edges.contains_key(&(b, a)) {
            return Some(());
        }
        let mut queue: std::collections::VecDeque<(usize, usize)> = self
            .edges
            .keys()
            .filter(|&&(u, v)| u < v && self.crosses(a, b, u, v))
            .copied()
            .collect();
        let mut budget = 40 * queue.len() + 100;
        while let Some((u, v)) = queue.pop_front() {
            if budget == 0 {
                return None;
            }
            budget -= 1;
            let (Some(&c), Some(&d)) = (self.edges.get(&(u, v)), self.edges.get(&(v, u))) else {
                continue;
            };
            if self.thin(u, d, c) || self.thin(d, v, c) {
                queue.push_back((u, v));
                continue;
            }
            self.flip(u, v, c, d);
            if self.crosses(a, b, c, d) {
                queue.push_back((c.min(d), c.max(d)));
            }
        }
        (self.edges.contains_key(&(a, b)) || self.edges.contains_key(&(b, a))).then_some(())
    }
}

/// Triangulates the region enclosed (even-odd) by the constraint segments.
/// All points must be distinct. Triangles are counter-clockwise.
pub(super) fn triangulate(points: &[P], segments: &[(usize, usize)]) -> Option<Vec<[usize; 3]>> {
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for p in points {
        for k in 0..2 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    let size = (hi[0] - lo[0]).max(hi[1] - lo[1]);
    if !size.is_finite() || size <= 0.0 {
        return None;
    }
    let n = points.len();
    let mid = [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])];
    let mut mesh = Mesh {
        points: points.to_vec(),
        edges: HashMap::new(),
        last: (0, 0),
        eps: 1e-11 * size,
    };
    mesh.points.extend([
        [mid[0] - 20.0 * size, mid[1] - 10.0 * size],
        [mid[0] + 20.0 * size, mid[1] - 10.0 * size],
        [mid[0], mid[1] + 20.0 * size],
    ]);
    mesh.add(n, n + 1, n + 2);
    // A scattered insertion order keeps point location and flipping cheap.
    let stride = (1..=n).rev().find(|s| gcd(*s, n) == 1 && *s <= n / 2 + 1);
    let stride = stride.unwrap_or(1);
    for i in 0..n {
        mesh.insert((i * stride) % n)?;
    }
    let mut fixed = HashSet::new();
    for &(a, b) in segments {
        mesh.recover(a, b)?;
        fixed.insert((a.min(b), a.max(b)));
    }
    let mut depth: HashMap<(usize, usize), bool> = HashMap::new();
    let start = (n, n + 1);
    let mut stack = vec![(start, false)];
    let mut out = Vec::new();
    while let Some(((a, b), inside)) = stack.pop() {
        let Some(&c) = mesh.edges.get(&(a, b)) else {
            continue;
        };
        if depth.contains_key(&(a, b)) {
            continue;
        }
        for e in [(a, b), (b, c), (c, a)] {
            depth.insert(e, inside);
        }
        if inside && a < n && b < n && c < n {
            out.push([a, b, c]);
        }
        for (u, v) in [(a, b), (b, c), (c, a)] {
            let toggle = fixed.contains(&(u.min(v), u.max(v)));
            stack.push(((v, u), inside != toggle));
        }
    }
    Some(out)
}

fn gcd(a: usize, b: usize) -> usize {
    if b == 0 { a } else { gcd(b, a % b) }
}
