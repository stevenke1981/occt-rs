//! Branch and bound for the closest pair of two prepared shapes: a bounding
//! volume hierarchy over vertices, edges and faces, then over pieces of each
//! candidate pair with a Newton minimisation on the surviving pieces.

use std::cmp::Ordering;
use std::collections::BinaryHeap;

use occt_math::{Point3, Vec3};

use super::analytic::{self, Full};
use super::cell::{Cell, Geometry, separation};
use super::model::{Bounds, FaceModel, Item, Model, bounds_distance};
use super::solve::{Limits, dimension, minimise};
use super::trim::Place;

/// Largest number of piece pairs examined for one pair of entities.
const BUDGET: usize = 6000;
/// A piece this fraction of its entity is not split further.
const LEAF: f64 = 1.0 / 12.0;
/// Separations below this are contact and end the search.
const TOUCHING: f64 = 1e-10;

#[derive(Debug, Clone, Copy)]
pub(super) struct Closest {
    pub distance: f64,
    pub a: (Point3, Item, [f64; 2]),
    pub b: (Point3, Item, [f64; 2]),
}

struct Entry<T> {
    bound: f64,
    item: T,
}

impl<T> PartialEq for Entry<T> {
    fn eq(&self, other: &Self) -> bool {
        self.bound == other.bound
    }
}
impl<T> Eq for Entry<T> {}
impl<T> PartialOrd for Entry<T> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl<T> Ord for Entry<T> {
    // Reversed: the heap pops the smallest bound.
    fn cmp(&self, other: &Self) -> Ordering {
        other.bound.total_cmp(&self.bound)
    }
}

pub(super) struct Entity<'a> {
    item: Item,
    pub geometry: Geometry,
    limits: Limits,
    pub cells: Vec<Cell>,
    bounds: Bounds,
    /// Parameter widths of the whole entity.
    width: [f64; 2],
    face: Option<&'a FaceModel>,
    full: Full,
}

pub(super) fn entity(model: &Model, item: Item) -> Entity<'_> {
    match item {
        Item::Vertex(i) => {
            let p = model.vertices[i].point;
            Entity {
                item,
                geometry: Geometry::Point(p),
                limits: [[0.0; 2]; 2],
                cells: vec![Cell::Point(p)],
                bounds: [(p.x, p.x), (p.y, p.y), (p.z, p.z)],
                width: [0.0; 2],
                face: None,
                full: Full::Point(p),
            }
        }
        Item::Edge(i) => {
            let e = &model.edges[i];
            Entity {
                item,
                geometry: e.geometry.clone(),
                limits: e.limits,
                cells: e.cells.clone(),
                bounds: e.bounds,
                width: [e.range[1] - e.range[0], 0.0],
                face: None,
                full: analytic::full(&e.geometry, Some(e.range)),
            }
        }
        Item::Face(i) => {
            let f = &model.faces[i];
            Entity {
                item,
                geometry: f.geometry.clone(),
                limits: f.limits,
                cells: f.cells.clone(),
                bounds: f.bounds,
                width: [f.uv[0][1] - f.uv[0][0], f.uv[1][1] - f.uv[1][0]],
                face: Some(f),
                full: analytic::full(&f.geometry, None),
            }
        }
    }
}

impl Entity<'_> {
    fn small(&self, cell: &Cell) -> bool {
        match cell {
            Cell::Point(_) => true,
            Cell::Curve { t, .. } => t[1] - t[0] <= LEAF * self.width[0],
            Cell::Surface { u, v, .. } => {
                u[1] - u[0] <= LEAF * self.width[0] && v[1] - v[0] <= LEAF * self.width[1]
            }
        }
    }

    /// Halves a cell, never refining a surface direction that is fine enough
    /// while the other is not (near a pole the lengths mislead).
    fn split(&self, cell: &Cell) -> Option<[Cell; 2]> {
        let direction = match cell {
            Cell::Surface { u, v, .. } => {
                match (
                    u[1] - u[0] <= LEAF * self.width[0],
                    v[1] - v[0] <= LEAF * self.width[1],
                ) {
                    (true, false) => Some(1),
                    (false, true) => Some(0),
                    _ => None,
                }
            }
            _ => None,
        };
        self.geometry.split(cell, direction)
    }

    fn outside(&self, cell: &Cell) -> bool {
        match (self.face, cell) {
            (Some(f), Cell::Surface { u, v, .. }) => f.outside(*u, *v),
            _ => false,
        }
    }

    /// Whether the parameters are on the trimmed entity.
    fn holds(&self, p: Point3, uv: [f64; 2]) -> bool {
        self.face.is_none_or(|f| f.place(p, uv) != Place::Out)
    }
}

/// A point where two entities meet, with the parameters on each.
#[derive(Debug, Clone, Copy)]
pub(super) struct Meeting {
    pub point: Point3,
    pub a: [f64; 2],
    pub b: [f64; 2],
}

/// Largest number of piece pairs examined to list the meetings of two entities.
const MEETING_BUDGET: usize = 20_000;
/// Meetings kept for one pair; more than this is a shared stretch.
const MEETINGS: usize = 48;

/// Points where the two entities come within `tolerance`, spread at least
/// `apart` from each other. `false` when the search was cut short.
pub(super) fn meetings(
    a: &Entity<'_>,
    b: &Entity<'_>,
    tolerance: f64,
    apart: f64,
) -> (Vec<Meeting>, bool) {
    let mut found: Vec<Meeting> = Vec::new();
    let far = |x: &Cell, y: &Cell| {
        let (p, uv) = a.geometry.center(x);
        let (q, st) = b.geometry.center(y);
        let directions = [
            q - p,
            a.geometry.normal(uv).unwrap_or(Vec3::ZERO),
            b.geometry.normal(st).unwrap_or(Vec3::ZERO),
        ];
        let boxes = (&a.geometry.bounds(x), &b.geometry.bounds(y));
        separation((&a.geometry, x), (&b.geometry, y), boxes, &directions) > tolerance
    };
    let mut stack: Vec<(Cell, Cell)> = a
        .cells
        .iter()
        .flat_map(|x| b.cells.iter().map(move |y| (x.clone(), y.clone())))
        .collect();
    let mut visited = 0;
    while let Some((x, y)) = stack.pop() {
        if far(&x, &y) {
            continue;
        }
        visited += 1;
        if visited > MEETING_BUDGET || found.len() >= MEETINGS {
            return (found, false);
        }
        if a.small(&x) && b.small(&y) {
            let (_, start_a) = a.geometry.center(&x);
            let (_, start_b) = b.geometry.center(&y);
            let s = minimise(
                (&a.geometry, &a.limits),
                (&b.geometry, &b.limits),
                start_a,
                start_b,
            );
            if s.distance <= tolerance
                && found.iter().all(|m| m.point.distance(s.p) > apart)
                && a.holds(s.p, s.a)
                && b.holds(s.q, s.b)
            {
                found.push(Meeting {
                    point: s.p,
                    a: s.a,
                    b: s.b,
                });
            }
            continue;
        }
        let first = !a.small(&x);
        let parts = if first { a.split(&x) } else { b.split(&y) };
        let Some(parts) = parts else {
            continue;
        };
        for part in parts {
            let pair = if first {
                (part, y.clone())
            } else {
                (x.clone(), part)
            };
            if (first && a.outside(&pair.0)) || (!first && b.outside(&pair.1)) {
                continue;
            }
            stack.push(pair);
        }
    }
    (found, true)
}

pub(super) struct Search {
    pub best: Option<Closest>,
    /// Only pairs closer than this are of interest.
    limit: f64,
    slack: f64,
}

impl Search {
    pub fn new(limit: f64, scale: f64) -> Self {
        Self {
            best: None,
            limit,
            slack: 1e-10 + 1e-12 * scale,
        }
    }

    fn cutoff(&self) -> f64 {
        self.best
            .map_or(self.limit, |b| (b.distance - self.slack).min(self.limit))
    }

    fn offer(&mut self, a: &Entity<'_>, b: &Entity<'_>, found: Closest) {
        let better = self
            .best
            .is_none_or(|best| found.distance < best.distance - 1e-13)
            && found.distance <= self.limit;
        if better && a.holds(found.a.0, found.a.2) && b.holds(found.b.0, found.b.2) {
            self.best = Some(found);
        }
    }

    fn done(&self) -> bool {
        self.best.is_some_and(|b| b.distance <= TOUCHING)
    }

    /// Pairs of vertices and edges first, so that faces only have to beat the
    /// nearest boundary with an interior critical point.
    pub fn run(&mut self, a: &Model, b: &Model) {
        for faces in 0..3 {
            self.sweep(a, b, faces);
        }
    }

    fn sweep(&mut self, a: &Model, b: &Model, faces: usize) {
        if a.nodes.is_empty() || b.nodes.is_empty() {
            return;
        }
        let mut heap = BinaryHeap::new();
        heap.push(Entry {
            bound: bounds_distance(&a.bounds(), &b.bounds()),
            item: (0usize, 0usize),
        });
        let diagonal = |x: &Bounds| x.iter().map(|r| (r.1 - r.0).powi(2)).sum::<f64>();
        while let Some(Entry {
            bound,
            item: (i, j),
        }) = heap.pop()
        {
            if self.done() || bound >= self.cutoff() {
                break;
            }
            let (x, y) = (&a.nodes[i], &b.nodes[j]);
            let next: Vec<(usize, usize)> = match (&x.content, &y.content) {
                (&Ok(p), &Ok(q)) => {
                    let count = [p, q].iter().filter(|t| matches!(t, Item::Face(_))).count();
                    if count == faces {
                        self.pair(&entity(a, p), &entity(b, q));
                    }
                    continue;
                }
                (&Err([l, r]), &Err([s, t])) => {
                    if diagonal(&x.bounds) >= diagonal(&y.bounds) {
                        vec![(l, j), (r, j)]
                    } else {
                        vec![(i, s), (i, t)]
                    }
                }
                (&Err([l, r]), _) => vec![(l, j), (r, j)],
                (_, &Err([s, t])) => vec![(i, s), (i, t)],
            };
            for (p, q) in next {
                let bound = bounds_distance(&a.nodes[p].bounds, &b.nodes[q].bounds);
                if bound < self.cutoff() {
                    heap.push(Entry {
                        bound,
                        item: (p, q),
                    });
                }
            }
        }
    }

    fn bound(&self, a: (&Entity<'_>, &Cell), b: (&Entity<'_>, &Cell)) -> f64 {
        let boxes = (&a.0.geometry.bounds(a.1), &b.0.geometry.bounds(b.1));
        let (p, uv) = a.0.geometry.center(a.1);
        let (q, st) = b.0.geometry.center(b.1);
        let mut directions = [Vec3::ZERO; 4];
        directions[0] = q - p;
        if let Some(n) = a.0.geometry.normal(uv) {
            directions[1] = n;
        }
        if let Some(n) = b.0.geometry.normal(st) {
            directions[2] = n;
        }
        if let Some(best) = self.best {
            directions[3] = best.b.0 - best.a.0;
        }
        let bound = separation(
            (&a.0.geometry, a.1),
            (&b.0.geometry, b.1),
            (boxes.0, boxes.1),
            &directions,
        );
        // Apart pieces only matter if a segment between them can be normal to
        // both; minima on their boundaries belong to lower-dimensional pairs.
        if bound > TOUCHING && !critical_possible((&a.0.geometry, a.1), (&b.0.geometry, b.1)) {
            return f64::INFINITY;
        }
        bound
    }

    fn newton(&mut self, a: (&Entity<'_>, &Cell), b: (&Entity<'_>, &Cell)) {
        let (_, start_a) = a.0.geometry.center(a.1);
        let (_, start_b) = b.0.geometry.center(b.1);
        let s = minimise(
            (&a.0.geometry, &a.0.limits),
            (&b.0.geometry, &b.0.limits),
            start_a,
            start_b,
        );
        self.offer(
            a.0,
            b.0,
            Closest {
                distance: s.distance,
                a: (s.p, a.0.item, s.a),
                b: (s.q, b.0.item, s.b),
            },
        );
    }

    fn pair(&mut self, a: &Entity<'_>, b: &Entity<'_>) {
        let floor = analytic::lower_bound(a.full, b.full);
        if floor >= self.cutoff() || bounds_distance(&a.bounds, &b.bounds) >= self.cutoff() {
            return;
        }
        if dimension(&a.geometry) == 0 && dimension(&b.geometry) == 0 {
            let (p, _) = a.geometry.center(&a.cells[0]);
            let (q, _) = b.geometry.center(&b.cells[0]);
            let found = Closest {
                distance: p.distance(q),
                a: (p, a.item, [0.0; 2]),
                b: (q, b.item, [0.0; 2]),
            };
            self.offer(a, b, found);
            return;
        }
        let mut heap = BinaryHeap::new();
        for x in &a.cells {
            for y in &b.cells {
                let bound = self.bound((a, x), (b, y)).max(floor);
                if bound < self.cutoff() {
                    heap.push(Entry {
                        bound,
                        item: (x.clone(), y.clone(), 0u32),
                    });
                }
            }
        }
        let mut visited = 0;
        while let Some(Entry {
            bound,
            item: (x, y, depth),
        }) = heap.pop()
        {
            visited += 1;
            if self.done() || bound >= self.cutoff() || visited > BUDGET {
                break;
            }
            let leaf = a.small(&x) && b.small(&y);
            if leaf || depth % 3 == 0 {
                self.newton((a, &x), (b, &y));
            }
            if leaf || floor >= self.cutoff() {
                continue;
            }
            // Split the larger piece that may still be split.
            let size = |e: &Entity<'_>, c: &Cell| {
                if e.small(c) {
                    -1.0
                } else {
                    e.geometry
                        .bounds(c)
                        .iter()
                        .map(|r| (r.1 - r.0).powi(2))
                        .sum::<f64>()
                }
            };
            let first = size(a, &x) >= size(b, &y);
            let parts = if first { a.split(&x) } else { b.split(&y) };
            let Some(parts) = parts else {
                continue;
            };
            for part in parts {
                let (x, y) = if first {
                    (part, y.clone())
                } else {
                    (x.clone(), part)
                };
                if (first && a.outside(&x)) || (!first && b.outside(&y)) {
                    continue;
                }
                let bound = self.bound((a, &x), (b, &y)).max(floor);
                if bound < self.cutoff() {
                    heap.push(Entry {
                        bound,
                        item: (x, y, depth + 1),
                    });
                }
            }
        }
    }
}

/// The mean tangent line of a curve piece or normal line of a surface piece,
/// with the half angle holding all sampled directions.
fn cone(g: &Geometry, cell: &Cell) -> Option<(Vec3, f64, bool)> {
    let mut samples = Vec::with_capacity(25);
    let surface = match (g, cell) {
        (Geometry::Curve { curve, .. }, Cell::Curve { t, .. }) => {
            for i in 0..=4 {
                samples.push(curve.d1(t[0] + (t[1] - t[0]) * f64::from(i) / 4.0));
            }
            false
        }
        (Geometry::Surface { surface, .. }, Cell::Surface { u, v, hull }) => {
            let n = if hull.is_some() { 4 } else { 2 };
            for i in 0..=n {
                for j in 0..=n {
                    let at =
                        |r: &[f64; 2], k: i32| r[0] + (r[1] - r[0]) * f64::from(k) / f64::from(n);
                    let (du, dv) = surface.d1(at(u, i), at(v, j));
                    let normal = du.cross(dv);
                    if normal.norm() <= 1e-9 * du.norm() * dv.norm() {
                        return None;
                    }
                    samples.push(normal);
                }
            }
            true
        }
        _ => return None,
    };
    let middle = samples[samples.len() / 2];
    let axis = middle.try_normalize()?.as_vec();
    let mut spread = 0.0_f64;
    for s in samples {
        let s = s.try_normalize()?.as_vec();
        spread = spread.max(axis.cross(s).norm().atan2(axis.dot(s)));
    }
    let margin = if surface { 1.3 } else { 1.2 };
    let angle = spread * margin + 1e-7;
    (angle < 1.2).then_some((axis, angle, surface))
}

/// Whether some segment from `a` to `b` can be normal to both pieces.
fn critical_possible(a: (&Geometry, &Cell), b: (&Geometry, &Cell)) -> bool {
    let (x, y) = (cone(a.0, a.1), cone(b.0, b.1));
    let gap = |n: Vec3| {
        let (p, q) = (a.0.interval(a.1, n), b.0.interval(b.1, n));
        (q.0 - p.1, q.1 - p.0)
    };
    let longest = [Vec3::X, Vec3::Y, Vec3::Z]
        .into_iter()
        .map(|n| {
            let (lo, hi) = gap(n);
            lo.abs().max(hi.abs()).powi(2)
        })
        .sum::<f64>()
        .sqrt();
    let least = |n: Vec3| {
        let (lo, hi) = gap(n);
        lo.max(-hi).max(0.0)
    };
    for &(axis, angle, surface) in [x, y].iter().flatten() {
        let off = if surface {
            let helper = if axis.x.abs() < 0.6 { Vec3::X } else { Vec3::Y };
            let e1 = axis.cross(helper) / axis.cross(helper).norm();
            least(e1).hypot(least(axis.cross(e1)))
        } else {
            least(axis)
        };
        if off > longest * angle.sin() + 1e-12 {
            return false;
        }
    }
    if let (Some((n, s, f)), Some((m, t, g))) = (x, y) {
        let between = n.cross(m).norm().atan2(n.dot(m).abs());
        // Two normals must be parallel; a tangent is square to a normal.
        let slack = s + t + 1e-7;
        if f && g && between > slack {
            return false;
        }
        if f != g && (std::f64::consts::FRAC_PI_2 - between).abs() > slack {
            return false;
        }
    }
    true
}
