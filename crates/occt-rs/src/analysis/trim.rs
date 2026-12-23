//! The trimmed region of a face: boundary curves with their parameter images,
//! and on/inside/outside tests in parameter space.

use std::sync::Arc;

use occt_core::Curve3d;
use occt_math::{Point3, Vec3};
use occt_topo::EdgeId;

use super::param::Carrier;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Place {
    In,
    On,
    Out,
}

/// One boundary edge of a face.
#[derive(Debug)]
pub(super) struct Side {
    pub edge: EdgeId,
    pub curve: Arc<dyn Curve3d>,
    pub range: [f64; 2],
    pub loop_index: usize,
    /// The face lies to the left when the curve runs towards larger `t`.
    pub forward: bool,
    /// Unwrapped samples in traversal order and their curve parameters.
    pub uv: Vec<[f64; 2]>,
    t: Vec<f64>,
    points: Vec<Point3>,
    /// Largest distance between the curve and its polyline.
    sag: f64,
    low: Point3,
    high: Point3,
}

fn chord_miss(p: Point3, a: Point3, b: Point3) -> f64 {
    let d = b - a;
    let s = (p - a).dot(d) / d.norm_squared().max(1e-300);
    p.distance(a + d * s.clamp(0.0, 1.0))
}

/// Curve parameters fine enough for a polyline within `1e-5` of the length.
fn sample(curve: &dyn Curve3d, a: f64, b: f64) -> (Vec<f64>, Vec<Point3>, f64) {
    const START: usize = 16;
    let coarse: Vec<Point3> = (0..=START)
        .map(|i| curve.point(a + (b - a) * i as f64 / START as f64))
        .collect();
    let length: f64 = coarse.windows(2).map(|w| w[0].distance(w[1])).sum();
    let target = (2e-5 * length).max(1e-7);
    let mut t = vec![a];
    let mut p = vec![coarse[0]];
    let mut worst = 0.0_f64;
    for i in 0..START {
        let lo = a + (b - a) * i as f64 / START as f64;
        let hi = a + (b - a) * (i + 1) as f64 / START as f64;
        let mut stack = vec![(lo, coarse[i], hi, coarse[i + 1], 0)];
        while let Some((lo, from, hi, to, depth)) = stack.pop() {
            let mid = 0.5 * (lo + hi);
            let q = curve.point(mid);
            let miss = chord_miss(q, from, to);
            if miss > target && depth < 7 {
                stack.push((mid, q, hi, to, depth + 1));
                stack.push((lo, from, mid, q, depth + 1));
            } else {
                worst = worst.max(miss);
                t.push(hi);
                p.push(to);
            }
        }
    }
    (t, p, worst)
}

impl Side {
    pub fn new(
        carrier: &Carrier,
        edge: EdgeId,
        curve: Arc<dyn Curve3d>,
        range: [f64; 2],
        loop_index: usize,
        forward: bool,
        near: Option<[f64; 2]>,
    ) -> Self {
        let (mut t, mut points, sag) = sample(curve.as_ref(), range[0], range[1]);
        if !forward {
            t.reverse();
            points.reverse();
        }
        let n = points.len();
        let bad: Vec<bool> = points.iter().map(|&p| carrier.singular(p)).collect();
        let mut uv: Vec<[f64; 2]> = Vec::with_capacity(n);
        let mut hint = near;
        for (i, &p) in points.iter().enumerate() {
            let found = carrier.invert(p, hint);
            uv.push(found);
            if !bad[i] {
                hint = Some(found);
            }
        }
        // At a pole the azimuth is that of the neighbouring samples.
        for i in 0..n {
            if bad[i] {
                let good = (1..n).find_map(|d| {
                    if i >= d && !bad[i - d] {
                        Some(uv[i - d][0])
                    } else if i + d < n && !bad[i + d] {
                        Some(uv[i + d][0])
                    } else {
                        None
                    }
                });
                if let Some(u) = good {
                    uv[i][0] = u;
                }
            }
        }
        for i in 1..n {
            let previous = uv[i - 1];
            carrier.unwrap_near(&mut uv[i], previous);
        }
        let mut low = points[0];
        let mut high = points[0];
        for p in &points {
            low = Point3::new(low.x.min(p.x), low.y.min(p.y), low.z.min(p.z));
            high = Point3::new(high.x.max(p.x), high.y.max(p.y), high.z.max(p.z));
        }
        Self {
            edge,
            curve,
            range,
            loop_index,
            forward,
            uv,
            t,
            points,
            sag,
            low,
            high,
        }
    }

    pub fn reverse(&mut self) {
        self.forward = !self.forward;
        self.uv.reverse();
        self.t.reverse();
        self.points.reverse();
    }

    fn box_distance(&self, p: Point3) -> f64 {
        let gap = |v: f64, lo: f64, hi: f64| (lo - v).max(v - hi).max(0.0);
        gap(p.x, self.low.x, self.high.x)
            .hypot(gap(p.y, self.low.y, self.high.y))
            .hypot(gap(p.z, self.low.z, self.high.z))
    }

    /// Nearest curve parameter and distance, searched from the polyline.
    fn project(&self, p: Point3) -> (f64, f64) {
        let mut best = (self.t[0], f64::INFINITY);
        let mut segment = 0;
        for i in 1..self.points.len() {
            let d = chord_miss(p, self.points[i - 1], self.points[i]);
            if d < best.1 {
                best.1 = d;
                segment = i;
            }
        }
        let (a, b) = (self.points[segment - 1], self.points[segment]);
        let d = b - a;
        let s = ((p - a).dot(d) / d.norm_squared().max(1e-300)).clamp(0.0, 1.0);
        let mut t = self.t[segment - 1] + (self.t[segment] - self.t[segment - 1]) * s;
        let (lo, hi) = (self.range[0], self.range[1]);
        for _ in 0..30 {
            let delta = self.curve.point(t) - p;
            let d1 = self.curve.d1(t);
            let slope = d1.dot(d1) + delta.dot(self.curve.d2(t));
            let slope = if slope > 0.0 { slope } else { d1.dot(d1) };
            if slope <= 1e-300 {
                break;
            }
            let next = (t - delta.dot(d1) / slope).clamp(lo, hi);
            if (next - t).abs() <= 1e-15 * (1.0 + t.abs()) {
                t = next;
                break;
            }
            t = next;
        }
        let mut found = (t, self.curve.point(t).distance(p));
        for end in [lo, hi] {
            let d = self.curve.point(end).distance(p);
            if d < found.1 {
                found = (end, d);
            }
        }
        found
    }
}

#[derive(Debug, Default)]
pub(super) struct Trim {
    pub sides: Vec<Side>,
}

/// Outcome of one ray through the boundary.
enum Ray {
    Hit(bool),
    Degenerate,
}

impl Trim {
    /// Parity of the boundary segments crossed by a ray towards
    /// `direction * v`, over one loop or all of them.
    pub fn parity(
        &self,
        carrier: &Carrier,
        q: [f64; 2],
        direction: f64,
        loop_index: Option<usize>,
    ) -> bool {
        let mut odd = false;
        let chosen = |s: &&Side| loop_index.is_none_or(|l| s.loop_index == l);
        for side in self.sides.iter().filter(chosen) {
            for w in side.uv.windows(2) {
                let (mut a, mut b) = (w[0], w[1]);
                if let Some(period) = carrier.period[0] {
                    let shift = period * ((q[0] - 0.5 * (a[0] + b[0])) / period).round();
                    a[0] += shift;
                    b[0] += shift;
                }
                if (a[0] > q[0]) == (b[0] > q[0]) {
                    continue;
                }
                let v = a[1] + (b[1] - a[1]) * (q[0] - a[0]) / (b[0] - a[0]);
                if (v - q[1]) * direction > 0.0 {
                    odd = !odd;
                }
            }
        }
        odd
    }

    /// Whether the face is left of the loop as stored, judged by ray parity
    /// towards a side of the surface where nothing is inside.
    pub fn left_is_inside(&self, carrier: &Carrier, loop_index: usize, direction: f64) -> bool {
        let mut segments: Vec<(f64, [f64; 2], [f64; 2])> = Vec::new();
        for side in self.sides.iter().filter(|s| s.loop_index == loop_index) {
            for w in side.uv.windows(2) {
                let length = (w[1][0] - w[0][0]).abs();
                segments.push((length, w[0], w[1]));
            }
        }
        segments.sort_by(|a, b| b.0.total_cmp(&a.0));
        let mut votes = 0;
        for &(_, a, b) in segments.iter().step_by(segments.len() / 7 + 1).take(5) {
            let e = [b[0] - a[0], b[1] - a[1]];
            let q = [
                a[0] + 0.5037 * e[0] - 1e-6 * e[1],
                a[1] + 0.5037 * e[1] + 1e-6 * e[0],
            ];
            votes += if self.parity(carrier, q, direction, None) {
                1
            } else {
                -1
            };
        }
        votes >= 0
    }

    fn ray(&self, carrier: &Carrier, q: [f64; 2], target: [f64; 2]) -> Ray {
        let d = [target[0] - q[0], target[1] - q[1]];
        let span = [
            carrier.period[0].unwrap_or(0.0),
            carrier.period[1].unwrap_or(0.0),
        ];
        let shifts = |k: usize| if span[k] > 0.0 { -1..=1 } else { 0..=0 };
        let mut first: Option<(f64, bool, bool)> = None;
        for side in &self.sides {
            for w in side.uv.windows(2) {
                let mut base = [0.0; 2];
                for k in 0..2 {
                    if span[k] > 0.0 {
                        base[k] = span[k] * ((q[k] - 0.5 * (w[0][k] + w[1][k])) / span[k]).round();
                    }
                }
                let e = [w[1][0] - w[0][0], w[1][1] - w[0][1]];
                for ku in shifts(0) {
                    for kv in shifts(1) {
                        let a = [
                            w[0][0] + base[0] + span[0] * f64::from(ku) - q[0],
                            w[0][1] + base[1] + span[1] * f64::from(kv) - q[1],
                        ];
                        let det = d[0] * e[1] - d[1] * e[0];
                        if det.abs() <= 1e-15 * d[0].hypot(d[1]) * e[0].hypot(e[1]) {
                            continue;
                        }
                        let s = (a[0] * e[1] - a[1] * e[0]) / det;
                        let t = (a[0] * d[1] - a[1] * d[0]) / det;
                        if s <= 0.0 || s > 1.0 + 1e-9 || !(-1e-9..=1.0 + 1e-9).contains(&t) {
                            continue;
                        }
                        // cross(e, -a) > 0: the query is left of the segment.
                        let left = det > 0.0;
                        let corner = !(1e-7..=1.0 - 1e-7).contains(&t);
                        match first {
                            Some((best, was, c)) if (s - best).abs() <= 1e-10 => {
                                first = Some((best.min(s), was, c || corner || was != left));
                            }
                            Some((best, ..)) if s > best => {}
                            _ => first = Some((s, left, corner)),
                        }
                    }
                }
            }
        }
        match first {
            Some((_, left, false)) => Ray::Hit(left),
            _ => Ray::Degenerate,
        }
    }

    /// Classifies a point of the surface with parameters `uv`; `On` within
    /// `tol` of a boundary curve.
    pub fn place(&self, carrier: &Carrier, p: Point3, uv: [f64; 2], tol: f64) -> Place {
        if self.sides.is_empty() {
            return Place::In;
        }
        let mut best: Option<(f64, f64, usize)> = None;
        for (i, side) in self.sides.iter().enumerate() {
            let margin = 3.0 * side.sag + 10.0 * tol;
            if side.box_distance(p) > margin {
                continue;
            }
            let (t, d) = side.project(p);
            if d <= margin && best.is_none_or(|b| d < b.0) {
                best = Some((d, t, i));
            }
        }
        if let Some((d, t, i)) = best {
            if d <= tol {
                return Place::On;
            }
            let side = &self.sides[i];
            let edge = 1e-6 * (side.range[1] - side.range[0]);
            if t > side.range[0] + edge && t < side.range[1] - edge {
                let c = side.curve.point(t);
                let mut tangent = side.curve.d1(t);
                if !side.forward {
                    tangent = -tangent;
                }
                let at = carrier.invert(c, Some(uv));
                let (du, dv) = carrier.surface.d1(at[0], at[1]);
                let normal: Vec3 = du.cross(dv);
                let inward = normal.cross(tangent);
                let s = (p - c).dot(inward);
                if s.abs() > 0.5 * d * inward.norm() && inward.norm() > 0.0 {
                    return if s > 0.0 { Place::In } else { Place::Out };
                }
            }
        }
        for (step, fraction) in [0.5037, 0.2719, 0.7793, 0.1193, 0.9041].iter().enumerate() {
            for (i, side) in self.sides.iter().enumerate() {
                let n = side.uv.len();
                let at = ((n - 1) as f64 * fraction) as usize;
                let at = (at + step + i).min(n - 2);
                let (a, b) = (side.uv[at], side.uv[at + 1]);
                let mut target = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
                carrier.unwrap_near(&mut target, uv);
                if let Ray::Hit(left) = self.ray(carrier, uv, target) {
                    return if left { Place::In } else { Place::Out };
                }
            }
        }
        Place::On
    }

    /// Whether any boundary segment passes through the parameter rectangle.
    pub fn crosses(&self, carrier: &Carrier, u: [f64; 2], v: [f64; 2]) -> bool {
        let rect = [u, v];
        for side in &self.sides {
            for w in side.uv.windows(2) {
                let mut a = w[0];
                let mut b = w[1];
                for k in 0..2 {
                    if let Some(period) = carrier.period[k] {
                        let mid = 0.5 * (rect[k][0] + rect[k][1]);
                        let shift = period * ((mid - 0.5 * (a[k] + b[k])) / period).round();
                        a[k] += shift;
                        b[k] += shift;
                    }
                }
                // Clip the segment to the rectangle.
                let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
                for k in 0..2 {
                    let d = b[k] - a[k];
                    let pad = 1e-9 * (rect[k][1] - rect[k][0]);
                    let (from, to) = (rect[k][0] - pad, rect[k][1] + pad);
                    if d.abs() <= 1e-300 {
                        if a[k] < from || a[k] > to {
                            lo = 2.0;
                        }
                        continue;
                    }
                    let (x, y) = ((from - a[k]) / d, (to - a[k]) / d);
                    lo = lo.max(x.min(y));
                    hi = hi.min(x.max(y));
                }
                if lo <= hi {
                    return true;
                }
            }
        }
        false
    }
}
