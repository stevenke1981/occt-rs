//! Free-form (rational B-spline) face carrier: evaluation with wrapped
//! parameters, closest-point projection and curve-surface crossings.

use std::sync::Arc;

use occt_core::{Curve3d, KernelResult, NurbsSurfaceData, Surface};
use occt_geom::{BSplineCurve3d, BSplineSurface};
use occt_math::{BBox3, Point3, Vec3};

use super::curve::Roots;
use super::unsupported;

#[derive(Debug)]
pub(super) struct Nurbs {
    pub surface: Arc<dyn Surface>,
    spline: Arc<BSplineSurface>,
    pub data: NurbsSurfaceData,
    pub lo: [f64; 2],
    pub hi: [f64; 2],
    pub closed: [bool; 2],
    /// `v` values whose whole isoline is one point, with that point.
    pub poles: Vec<(f64, Point3)>,
    pub size: f64,
    /// Control hull box; the surface lies inside it.
    hull: BBox3,
    seeds: Vec<([f64; 2], Point3)>,
}

impl Nurbs {
    pub fn new(data: NurbsSurfaceData) -> KernelResult<Self> {
        let mut points = data.control_grid.iter().flatten();
        let first = *points
            .next()
            .ok_or_else(|| unsupported("empty NURBS control grid"))?;
        let mut bbox = BBox3::from_point(first);
        for &p in points {
            bbox.expand_point(p);
        }
        let size = bbox.max.distance(bbox.min);
        let spline = Arc::new(BSplineSurface::new(
            data.degree_u,
            data.degree_v,
            data.knots_u.clone(),
            data.knots_v.clone(),
            data.control_grid.clone(),
            data.weights.clone(),
        )?);
        let surface: Arc<dyn Surface> = spline.clone();
        // The data's own parameters: the source surface may count differently.
        let domain = surface.domain();
        let lo = [domain.u.start, domain.v.start];
        let hi = [domain.u.end, domain.v.end];
        let at = |i: usize, k: usize| lo[k] + (hi[k] - lo[k]) * i as f64 / 16.0;
        let gap = 1e-8 * size.max(1.0);
        let closed = [
            (0..=16).all(|j| {
                surface
                    .point(lo[0], at(j, 1))
                    .distance(surface.point(hi[0], at(j, 1)))
                    < gap
            }),
            (0..=16).all(|i| {
                surface
                    .point(at(i, 0), lo[1])
                    .distance(surface.point(at(i, 0), hi[1]))
                    < gap
            }),
        ];
        let collapsed = |v: f64| {
            let p = surface.point(lo[0], v);
            (1..=16)
                .all(|i| surface.point(at(i, 0), v).distance(p) < gap)
                .then_some((v, p))
        };
        let poles: Vec<(f64, Point3)> = [lo[1], hi[1]].into_iter().filter_map(collapsed).collect();
        for u in [lo[0], hi[0]] {
            let p = surface.point(u, lo[1]);
            if (1..=16).all(|j| surface.point(u, at(j, 1)).distance(p) < gap) {
                return Err(unsupported("NURBS surface collapses along a u boundary"));
            }
        }
        let cells = |knots: &[f64]| {
            let mut spans = 0;
            for w in knots.windows(2) {
                spans += usize::from(w[1] > w[0]);
            }
            (spans * 6).clamp(20, 40)
        };
        let (n, m) = (cells(&data.knots_u), cells(&data.knots_v));
        let mut seeds = Vec::with_capacity((n + 1) * (m + 1));
        for i in 0..=n {
            for j in 0..=m {
                let q = [
                    lo[0] + (hi[0] - lo[0]) * i as f64 / n as f64,
                    lo[1] + (hi[1] - lo[1]) * j as f64 / m as f64,
                ];
                seeds.push((q, surface.point(q[0], q[1])));
            }
        }
        Ok(Self {
            surface,

            spline,
            data,
            lo,
            hi,
            closed,
            poles,
            size,
            hull: bbox,
            seeds,
        })
    }

    pub fn wrap(&self, mut q: [f64; 2]) -> [f64; 2] {
        for (k, value) in q.iter_mut().enumerate() {
            let (lo, hi) = (self.lo[k], self.hi[k]);
            let span = hi - lo;
            let outside = *value < lo - 1e-12 * span || *value > hi + 1e-12 * span;
            *value = if self.closed[k] && outside {
                lo + (*value - lo).rem_euclid(span)
            } else {
                value.clamp(lo, hi)
            };
        }
        q
    }

    pub fn point(&self, u: f64, v: f64) -> Point3 {
        let q = self.wrap([u, v]);
        self.surface.point(q[0], q[1])
    }

    pub fn point_d1(&self, u: f64, v: f64) -> (Point3, Vec3, Vec3) {
        let q = self.wrap([u, v]);
        self.spline.point_d1(q[0], q[1])
    }

    pub fn d1(&self, u: f64, v: f64) -> (Vec3, Vec3) {
        let q = self.wrap([u, v]);
        self.surface.d1(q[0], q[1])
    }

    pub fn normal(&self, u: f64, v: f64) -> Vec3 {
        let q = self.wrap([u, v]);
        let toward = if q[1] < 0.5 * (self.lo[1] + self.hi[1]) {
            1.0
        } else {
            -1.0
        };
        for step in [0.0, 1e-7, 1e-5, 1e-3] {
            let v = q[1] + toward * step * (self.hi[1] - self.lo[1]);
            let (a, b) = self.surface.d1(q[0], v);
            let n = a.cross(b);
            if n.norm() > 1e-9 * a.norm().max(b.norm()).powi(2).max(1e-12) {
                return n / n.norm();
            }
        }
        Vec3::Z
    }

    pub fn pole(&self, p: Point3) -> bool {
        self.poles.iter().any(|x| x.1.distance(p) < 1e-7)
    }

    /// Damped Gauss-Newton descent on the squared distance to `p`.
    fn descend(&self, p: Point3, mut q: [f64; 2]) -> ([f64; 2], f64) {
        let mut at = self.point(q[0], q[1]);
        let mut value = at.distance_squared(p);
        let mut lambda = 1e-8;
        for _ in 0..60 {
            if value < 1e-22 {
                break;
            }
            let (su, sv) = self.d1(q[0], q[1]);
            let r = at - p;
            let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
            let (g, h) = (su.dot(r), sv.dot(r));
            let damp = lambda * (a + c).max(1e-12);
            let (aa, cc) = (a + damp, c + damp);
            let det = aa * cc - b * b;
            if det.abs() < 1e-300 {
                break;
            }
            let mut next = [q[0] - (cc * g - b * h) / det, q[1] - (aa * h - b * g) / det];
            next = self.wrap(next);
            if (next[0] - q[0]).abs() + (next[1] - q[1]).abs() < 1e-13 {
                break;
            }
            let there = self.point(next[0], next[1]);
            let trial = there.distance_squared(p);
            if trial < value {
                let done = value - trial < 1e-16 * value;
                (q, at, value) = (next, there, trial);
                lambda *= 0.2;
                if done {
                    break;
                }
            } else {
                lambda = (lambda * 10.0).max(1e-6);
                if lambda > 1e6 {
                    break;
                }
            }
        }
        (q, value.sqrt())
    }

    /// Closest parameters and distance, continuing from `hint` when it reaches
    /// the surface point.
    pub fn project(&self, p: Point3, hint: Option<[f64; 2]>) -> ([f64; 2], f64) {
        if let Some(hint) = hint {
            let found = self.descend(p, self.wrap(hint));
            if found.1 < 1e-7 {
                return found;
            }
        }
        // Neighbouring seeds fall into the same valley, so start from seeds
        // that are apart in the parameters.
        let apart = |a: [f64; 2], b: [f64; 2]| {
            (0..2).any(|k| (a[k] - b[k]).abs() > 0.12 * (self.hi[k] - self.lo[k]))
        };
        let distances: Vec<f64> = self
            .seeds
            .iter()
            .map(|&(_, s)| s.distance_squared(p))
            .collect();
        let mut out = ([0.0; 2], f64::INFINITY);
        let mut tried: Vec<[f64; 2]> = Vec::new();
        // Picking the nearest remaining seed each time beats sorting them all:
        // the first start usually reaches the point.
        while tried.len() < 8 {
            let next = self
                .seeds
                .iter()
                .zip(&distances)
                .filter(|((q, _), d)| {
                    tried.iter().all(|&t| apart(t, *q)) && d.total_cmp(&f64::INFINITY).is_lt()
                })
                .min_by(|a, b| a.1.total_cmp(b.1));
            let Some((&(q, _), _)) = next else {
                break;
            };
            tried.push(q);
            let found = self.descend(p, q);
            if found.1 < out.1 {
                out = found;
            }
            if out.1 < 1e-9 {
                break;
            }
        }
        out
    }

    pub fn implicit(&self, p: Point3) -> f64 {
        let (q, d) = self.project(p, None);
        if (p - self.point(q[0], q[1])).dot(self.normal(q[0], q[1])) < 0.0 {
            -d
        } else {
            d
        }
    }

    /// Solves `curve(t) = S(u, v)` from a nearby start; returns `t` and the gap.
    fn solve(&self, curve: &dyn Curve3d, t: f64, a: f64, b: f64) -> (f64, [f64; 2], f64) {
        let mut t = t;
        let mut q = self.project(curve.point(t), None).0;
        let mut gap = curve.point(t).distance(self.point(q[0], q[1]));
        for _ in 0..40 {
            if gap < 1e-12 {
                break;
            }
            let (su, sv) = self.d1(q[0], q[1]);
            let c = curve.d1(t);
            let r = curve.point(t) - self.point(q[0], q[1]);
            let det = c.dot(su.cross(sv));
            if det.abs() < 1e-14 * c.norm() * su.norm() * sv.norm() {
                break;
            }
            // c dt - su du - sv dv = -r, by Cramer's rule.
            let dt = -r.dot(su.cross(sv)) / det;
            let du = c.dot(r.cross(sv)) / det;
            let dv = c.dot(su.cross(r)) / det;
            let nt = (t + dt).clamp(a, b);
            let nq = self.wrap([q[0] + du, q[1] + dv]);
            let next = curve.point(nt).distance(self.point(nq[0], nq[1]));
            if next >= gap {
                break;
            }
            (t, q, gap) = (nt, nq, next);
        }
        (t, q, gap)
    }

    fn outside(&self, p: Point3, margin: f64) -> bool {
        let (lo, hi) = (self.hull.min, self.hull.max);
        p.x < lo.x - margin
            || p.y < lo.y - margin
            || p.z < lo.z - margin
            || p.x > hi.x + margin
            || p.y > hi.y + margin
            || p.z > hi.z + margin
    }

    /// Parameters where `curve` meets the surface patch.
    pub fn crossings(&self, curve: &dyn Curve3d, speed: f64, a: f64, b: f64) -> Roots {
        let distance = |t: f64| self.project(curve.point(t), None).1;
        if (0..=8).all(|i| distance(a + (b - a) * (f64::from(i) + 0.013) / 8.1) < 1e-7) {
            return Roots::Coincident;
        }
        let leaf = 2e-3 * self.size.max(1e-3);
        let mut stack = vec![(a, b)];
        let mut cross: Vec<f64> = Vec::new();
        let mut touch: Vec<f64> = Vec::new();
        let mut budget = 20_000usize;
        while let Some((x, y)) = stack.pop() {
            let mid = 0.5 * (x + y);
            let reach = speed * 0.5 * (y - x);
            // The control hull gives a cheap lower bound of the distance.
            if budget == 0 || self.outside(curve.point(mid), 1.05 * reach + 1e-6) {
                continue;
            }
            let d = distance(mid);
            if d > 1.05 * reach + 1e-7 {
                continue;
            }
            budget -= 1;
            if reach > leaf {
                stack.push((x, mid));
                stack.push((mid, y));
                continue;
            }
            let (t, q, gap) = self.solve(curve, mid, a, b);
            if gap > 1e-8 {
                // Grazing without reaching the surface within tolerance.
                if d < 1e-6 && !touch.iter().any(|&o| (o - mid).abs() * speed < 4.0 * leaf) {
                    touch.push(mid);
                }
                continue;
            }
            if cross
                .iter()
                .chain(&touch)
                .any(|&o| (o - t).abs() * speed < 1e-6)
            {
                continue;
            }
            let c = curve.d1(t);
            if self.normal(q[0], q[1]).dot(c).abs() < 1e-4 * c.norm() {
                touch.push(t);
            } else {
                cross.push(t);
            }
        }
        cross.sort_by(f64::total_cmp);
        Roots::Isolated { cross, touch }
    }

    /// The isoline at the start of closed direction `k`.
    pub fn seam(&self, k: usize) -> KernelResult<BSplineCurve3d> {
        let d = &self.data;
        let (degree, knots, points, weights) = if k == 0 {
            (
                d.degree_v,
                d.knots_v.clone(),
                d.control_grid[0].clone(),
                d.weights[0].clone(),
            )
        } else {
            (
                d.degree_u,
                d.knots_u.clone(),
                d.control_grid.iter().map(|row| row[0]).collect(),
                d.weights.iter().map(|row| row[0]).collect(),
            )
        };
        BSplineCurve3d::new(degree, knots, points, weights)
    }
}
