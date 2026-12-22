//! Predictor-corrector tracing with curvature-controlled steps, exact domain
//! boundary termination, pole crossing and singular-point capture.

use occt_math::{Point3, Vec3};

use super::BranchEnd;
use super::critical::{self, basis, numeric_jacobian};
use super::seeds::project;
use super::surf::{Pair, Params, Surf, exceeds, newton, uv1, uv2};

#[derive(Clone, Copy)]
pub(crate) struct Sample {
    pub x: Params,
    pub p: Point3,
    /// Unit curve tangent in the direction of travel.
    pub t: Vec3,
}

/// A point where branches cross.
#[derive(Clone, Copy)]
pub(crate) struct Singular {
    pub x: Params,
    pub p: Point3,
}

/// A collapsed domain edge (sphere pole) lying on the other surface.
#[derive(Clone, Copy)]
pub(crate) struct Pole {
    /// Surface owning the edge (0 or 1) and the parameter held on it.
    pub side: usize,
    pub k: usize,
    pub bound: f64,
    pub p: Point3,
    pub other_uv: [f64; 2],
}

pub(crate) struct Walk {
    pub samples: Vec<Sample>,
    pub end: BranchEnd,
}

/// Tangent breaks stepped over per walk.
const MAX_CORNERS: usize = 4096;

pub(crate) struct Marcher<'a> {
    pub pair: Pair<'a>,
    pub scale: f64,
    pub tol: f64,
    pub max_step: f64,
    pub chord: f64,
    pub max_angle: f64,
    pub max_points: usize,
}

enum Step {
    Next(Sample),
    Boundary(Sample),
    Reject,
}

fn param_rate(surf: &Surf<'_>, uv: [f64; 2], t: Vec3) -> [f64; 2] {
    let (_, du, dv) = surf.eval(uv);
    let (a, b, c) = (du.dot(du), du.dot(dv), dv.dot(dv));
    let ridge = 1e-12 * (a + c);
    let (a, c) = (a + ridge, c + ridge);
    let det = a * c - b * b;
    if det > 0.0 {
        let (g, h) = (du.dot(t), dv.dot(t));
        [(c * g - b * h) / det, (a * h - b * g) / det]
    } else {
        [0.0; 2]
    }
}

/// `x` moved by whole periods to the values closest to `near`.
pub(crate) fn unwrap_near(pair: &Pair<'_>, mut x: Params, near: &Params) -> Params {
    let periodic = [
        pair.a.periodic[0],
        pair.a.periodic[1],
        pair.b.periodic[0],
        pair.b.periodic[1],
    ];
    let span = pair.span();
    for k in 0..4 {
        if periodic[k] {
            x[k] += span[k] * ((near[k] - x[k]) / span[k]).round();
        }
    }
    x
}

impl Marcher<'_> {
    /// Accuracy asked from Newton; `tol` is the acceptance bound.
    pub fn target(&self) -> f64 {
        (1e-13 * self.scale).min(0.1 * self.tol)
    }

    fn min_len(&self) -> f64 {
        (10.0 * self.tol).max(1e-9 * self.scale)
    }

    fn capture(&self) -> f64 {
        4e-3 * self.scale
    }

    fn clamped(&self, x: Params) -> Params {
        let a = self.pair.a.clamp_bounded(uv1(&x));
        let b = self.pair.b.clamp_bounded(uv2(&x));
        [a[0], a[1], b[0], b[1]]
    }

    fn sample(&self, x: Params, t: Vec3) -> Sample {
        let x = self.clamped(x);
        Sample {
            x,
            p: self.pair.mid(&x),
            t,
        }
    }

    /// Parameters outside a bounded range, with the violated bound.
    fn violations(&self, x: &Params) -> Vec<(usize, f64)> {
        let len = self.tol.max(1e-9 * self.scale);
        let mut out = Vec::new();
        for (side, surf) in [self.pair.a, self.pair.b].iter().enumerate() {
            for k in 0..2 {
                let i = 2 * side + k;
                if surf.periodic[k] {
                    continue;
                }
                let uv = if side == 0 { uv1(x) } else { uv2(x) };
                let t = surf.param_tol(uv, k, len);
                if x[i] < surf.lo[k] - t {
                    out.push((i, surf.lo[k]));
                } else if x[i] > surf.hi[k] + t {
                    out.push((i, surf.hi[k]));
                }
            }
        }
        out
    }

    /// Whether the step `a -> b` passes from one nappe of a surface to the
    /// other (a cone apex inside the parameter range) away from the curve's
    /// only way through: an apex lying on the other surface.
    fn skips_apex(&self, a: &Sample, b: &Sample) -> bool {
        let sides = [(self.pair.a, self.pair.b), (self.pair.b, self.pair.a)];
        sides.iter().enumerate().any(|(side, (surf, other))| {
            let uv = |x: &Params| if side == 0 { uv1(x) } else { uv2(x) };
            // Signed `|du|`: negative where the declared normal opposes `du x dv`.
            let signed = |at: [f64; 2]| {
                let (_, du, dv) = surf.eval(at);
                let c = surf.canon(at);
                let n = surf.s.normal(c[0], c[1])?;
                Some(du.norm() * du.cross(dv).dot(n.as_vec()).signum())
            };
            let (from, to) = (uv(&a.x), uv(&b.x));
            let Some((ra, rb)) = signed(from).zip(signed(to)) else {
                return false;
            };
            if ra * rb >= 0.0 {
                return false;
            }
            let s = ra / (ra - rb);
            let apex = surf.point([from[0], from[1] + s * (to[1] - from[1])]);
            let chord = b.p - a.p;
            let t = ((apex - a.p).dot(chord) / chord.norm_squared()).clamp(0.0, 1.0);
            let beside = (a.p + chord * t).distance(apex);
            let near = 2.0 * self.chord + 10.0 * self.tol;
            let start = if side == 0 { uv2(&a.x) } else { uv1(&a.x) };
            beside > near || project(other, apex, start).1 > self.tol
        })
    }

    /// Checks that the parameter path between two samples stays on the chord.
    fn continuous(&self, a: &Sample, b: &Sample, h: f64) -> bool {
        let m: Params = std::array::from_fn(|k| 0.5 * (a.x[k] + b.x[k]));
        let mid = a.p.midpoint(b.p);
        let limit = (0.2 * h).max(10.0 * self.tol);
        self.pair.a.point(uv1(&m)).distance(mid) <= limit
            && self.pair.b.point(uv2(&m)).distance(mid) <= limit
    }

    fn step(&self, cur: &Sample, sign: f64, h: f64) -> Step {
        let r1 = param_rate(&self.pair.a, uv1(&cur.x), cur.t);
        let r2 = param_rate(&self.pair.b, uv2(&cur.x), cur.t);
        let rate = [r1[0], r1[1], r2[0], r2[1]];
        let span = self.pair.span();
        let over = (0..4)
            .map(|k| (h * rate[k]).abs() / (0.25 * span[k]))
            .fold(1.0_f64, f64::max);
        let mut x = cur.x;
        for k in 0..4 {
            x[k] += h * rate[k] / over;
        }
        let pred = cur.p + cur.t * h;
        let gap = self
            .pair
            .solve(&mut x, [true; 4], Some((pred, cur.t)), self.target());
        let out = self.violations(&x);
        if !out.is_empty() {
            return self.to_boundary(cur, &x, &out, h);
        }
        if exceeds(gap, self.tol) {
            return Step::Reject;
        }
        let Some((dir, _)) = self.pair.direction(&self.clamped(x)) else {
            return Step::Reject;
        };
        let next = self.sample(x, dir * sign);
        let chord = next.p - cur.p;
        let turn = cur.t.dot(next.t).clamp(-1.0, 1.0).acos();
        if turn > self.max_angle
            || chord.dot(cur.t) <= 0.0
            || next.p.distance(pred) > 0.25 * h + self.tol
            || h * turn / 8.0 > self.chord
            || !self.continuous(cur, &next, h)
            || !self.on_chord(cur, &next)
            || self.skips_apex(cur, &next)
        {
            return Step::Reject;
        }
        Step::Next(next)
    }

    /// Whether the curve really follows the chord `a -> b`. Matching end
    /// tangents alone cannot tell a step along one branch from a jump onto a
    /// branch passing close by (near a saddle or a cone apex).
    fn on_chord(&self, a: &Sample, b: &Sample) -> bool {
        let chord = b.p - a.p;
        let len = chord.norm();
        if len <= self.min_len() {
            return true;
        }
        let n = chord / len;
        [0.5, 0.25, 0.75].iter().all(|&s| {
            let target = a.p + chord * s;
            let mut x: Params = std::array::from_fn(|k| a.x[k] + s * (b.x[k] - a.x[k]));
            let gap = self
                .pair
                .solve(&mut x, [true; 4], Some((target, n)), self.target());
            gap <= self.tol && self.pair.mid(&x).distance(target) <= 2.0 * self.chord + self.tol
        })
    }

    /// Solves for the point where the curve leaves the domain.
    fn to_boundary(&self, cur: &Sample, x: &Params, out: &[(usize, f64)], h: f64) -> Step {
        let mut best: Option<(f64, Sample)> = None;
        for &(i, bound) in out {
            let alpha = ((bound - cur.x[i]) / (x[i] - cur.x[i])).clamp(0.0, 1.0);
            let mut y = cur.x;
            for k in 0..4 {
                y[k] += alpha * (x[k] - cur.x[k]);
            }
            y[i] = bound;
            let mut free = [true; 4];
            free[i] = false;
            let gap = self.pair.solve(&mut y, free, None, self.target());
            if exceeds(gap, self.tol) || !self.violations(&y).is_empty() {
                continue;
            }
            if self.skips_apex(cur, &self.sample(y, cur.t)) {
                continue;
            }
            let p = self.pair.mid(&y);
            let chord = p - cur.p;
            let ahead = chord.dot(cur.t) >= -self.min_len();
            let short = chord.norm() <= 1.6 * h + self.min_len();
            if ahead && short && best.as_ref().is_none_or(|b| alpha < b.0) {
                best = Some((alpha, self.sample(y, cur.t)));
            }
        }
        match best {
            Some((_, s)) => Step::Boundary(s),
            None => Step::Reject,
        }
    }

    /// Connects `cur` to a known crossing point if the curve really runs into it.
    fn reaches(&self, cur: &Sample, s: &Singular) -> Option<Sample> {
        let chord = s.p - cur.p;
        let d = chord.norm();
        let x = unwrap_near(&self.pair, s.x, &cur.x);
        if d <= self.min_len() {
            return Some(Sample {
                x,
                p: s.p,
                t: cur.t,
            });
        }
        let n = chord / d;
        let mid = cur.p + chord * 0.5;
        let mut m = [0.0; 4];
        for k in 0..4 {
            m[k] = 0.5 * (cur.x[k] + x[k]);
        }
        let gap = self
            .pair
            .solve(&mut m, [true; 4], Some((mid, n)), self.target());
        let off = self.pair.mid(&m).distance(mid);
        (gap <= self.tol && off <= (0.1 * d).min(4.0 * self.chord).max(10.0 * self.tol))
            .then_some(Sample { x, p: s.p, t: n })
    }

    /// Continues a curve through a pole: returns the pole sample with the
    /// outgoing parameters and the first point beyond it.
    fn cross_pole(&self, cur: &Sample, sign: f64, pole: &Pole) -> Option<(Sample, Sample)> {
        let d = 1e-3 * self.scale;
        let target = pole.p + cur.t * d;
        let surf = if pole.side == 0 {
            self.pair.a
        } else {
            self.pair.b
        };
        let free_k = 1 - pole.k;
        let inward = if pole.bound >= surf.hi[pole.k] {
            -1.0
        } else {
            1.0
        };
        let held = 2 * pole.side + pole.k;
        let moving = 2 * pole.side + free_k;
        let o = 2 * (1 - pole.side);
        for i in 0..12 {
            let mut x = cur.x;
            x[o] = pole.other_uv[0];
            x[o + 1] = pole.other_uv[1];
            x = unwrap_near(&self.pair, x, &cur.x);
            x[held] = pole.bound + inward * 2e-3 * surf.range(pole.k);
            x[moving] = surf.lo[free_k] + surf.range(free_k) * (i as f64 + 0.5) / 12.0;
            let gap = self
                .pair
                .solve(&mut x, [true; 4], Some((target, cur.t)), self.target());
            if exceeds(gap, self.tol) || !self.violations(&x).is_empty() {
                continue;
            }
            let x = unwrap_near(&self.pair, x, &cur.x);
            let p = self.pair.mid(&x);
            if p.distance(target) > 0.3 * d {
                continue;
            }
            let (dir, _) = self.pair.direction(&x)?;
            let next = self.sample(x, dir * sign);
            if next.t.dot(cur.t) < 0.8 {
                continue;
            }
            let mut at_pole = next;
            at_pole.x[o] = pole.other_uv[0];
            at_pole.x[o + 1] = pole.other_uv[1];
            at_pole.x = unwrap_near(&self.pair, at_pole.x, &next.x);
            at_pole.x[held] = pole.bound;
            at_pole.p = pole.p;
            return Some((at_pole, next));
        }
        None
    }

    /// Sample closing the loop if segment `a -> b` passes the start point.
    fn closes(&self, first: &Sample, a: &Sample, b: &Sample) -> Option<Sample> {
        let along = b.t.dot(first.t);
        if along < -0.5 {
            return None;
        }
        let seg = b.p - a.p;
        let len2 = seg.norm_squared();
        if len2 <= 0.0 {
            return None;
        }
        let s = (first.p - a.p).dot(seg) / len2;
        if s <= 0.0 || s > 1.0 {
            return None;
        }
        let near = (a.p + seg * s).distance(first.p);
        // Exact passage closes even at a corner; otherwise the tangents must agree.
        let exact = near <= self.min_len();
        if !exact
            && (along < (2.0 * self.max_angle).cos()
                || near > (3.0 * self.chord).min(0.2 * len2.sqrt()))
        {
            return None;
        }
        let at: Params = std::array::from_fn(|k| a.x[k] + s * (b.x[k] - a.x[k]));
        let x = unwrap_near(&self.pair, first.x, &at);
        let span = self.pair.span();
        (0..4)
            .all(|k| (x[k] - at[k]).abs() <= (b.x[k] - a.x[k]).abs() + 0.02 * span[k])
            .then_some(Sample {
                x,
                p: first.p,
                t: first.t,
            })
    }

    /// Traces from `samples` (one seed, or a crossing point plus the first point
    /// of one of its arms) until the curve ends or closes. `sign` relates the
    /// travel direction to `n1 x n2`.
    pub fn walk(
        &self,
        mut samples: Vec<Sample>,
        sign: f64,
        from: Option<usize>,
        singular: &[Singular],
        poles: &[Pole],
    ) -> Walk {
        let h_min = 1e-7 * self.scale;
        let mut h = self.max_step / 16.0;
        let first = samples[0];
        let mut travelled = 0.0;
        let mut corners = 0;
        let finish = |samples: Vec<Sample>, end| Walk { samples, end };
        loop {
            let Some(&cur) = samples.last() else {
                return finish(samples, BranchEnd::Stalled);
            };
            if samples.len() >= self.max_points {
                return finish(samples, BranchEnd::Stalled);
            }
            for (i, s) in singular.iter().enumerate() {
                if from == Some(i) && travelled < 3.0 * self.capture() {
                    continue;
                }
                let v = s.p - cur.p;
                let d = v.norm();
                if d > 4.0 * h.max(self.capture()) {
                    continue;
                }
                let ahead = if d > 0.0 { v.dot(cur.t) / d } else { 1.0 };
                if d <= h.max(self.capture()) && (ahead > 0.6 || d <= self.min_len()) {
                    if let Some(end) = self.reaches(&cur, s) {
                        samples.push(end);
                        return finish(samples, BranchEnd::Singular);
                    }
                } else if ahead > 0.0 {
                    h = h.min((0.5 * d).max(0.5 * self.capture()));
                }
            }
            let near_pole = poles.iter().find(|pole| {
                let v = pole.p - cur.p;
                let d = v.norm();
                d <= h.max(self.capture()) && d > self.min_len() && v.dot(cur.t) > 0.9 * d
            });
            if let Some(pole) = near_pole {
                let mut x = cur.x;
                let o = 2 * (1 - pole.side);
                x[o] = pole.other_uv[0];
                x[o + 1] = pole.other_uv[1];
                x = unwrap_near(&self.pair, x, &cur.x);
                x[2 * pole.side + pole.k] = pole.bound;
                let at = Sample {
                    x,
                    p: pole.p,
                    t: cur.t,
                };
                if self.reaches(&cur, &Singular { x, p: pole.p }).is_some() {
                    samples.push(at);
                    match self.cross_pole(&at, sign, pole) {
                        Some((out, next)) => {
                            if from.is_none() && samples.len() >= 4 {
                                let before = samples[samples.len() - 2];
                                if let Some(last) = self.closes(&first, &before, &at) {
                                    samples.pop();
                                    samples.push(last);
                                    return finish(samples, BranchEnd::Closed);
                                }
                                if let Some(last) = self.closes(&first, &out, &next) {
                                    samples.push(out);
                                    samples.push(last);
                                    return finish(samples, BranchEnd::Closed);
                                }
                            }
                            travelled += cur.p.distance(next.p);
                            samples.push(out);
                            samples.push(next);
                            continue;
                        }
                        None => return finish(samples, BranchEnd::Boundary),
                    }
                }
            }
            match self.step(&cur, sign, h) {
                Step::Next(next) => {
                    let turn = cur.t.dot(next.t).clamp(-1.0, 1.0).acos();
                    if from.is_none() && samples.len() >= 3 {
                        if let Some(last) = self.closes(&first, &cur, &next) {
                            samples.push(last);
                            return finish(samples, BranchEnd::Closed);
                        }
                    }
                    travelled += cur.p.distance(next.p);
                    samples.push(next);
                    if turn < self.max_angle / 3.0 && h * turn / 8.0 < self.chord / 3.0 {
                        h = (1.5 * h).min(self.max_step);
                    }
                }
                Step::Boundary(end) => {
                    if end.p.distance(cur.p) <= self.min_len() && samples.len() > 1 {
                        samples.pop();
                    }
                    if end.p.distance(cur.p) <= self.min_len() && samples.len() == 1 {
                        samples[0].x = end.x;
                    } else {
                        samples.push(end);
                    }
                    return finish(samples, BranchEnd::Boundary);
                }
                Step::Reject => {
                    h *= 0.5;
                    if h < h_min {
                        match self.cross_corner(&cur, sign) {
                            Some(next) if corners < MAX_CORNERS => {
                                corners += 1;
                                travelled += cur.p.distance(next.p);
                                samples.push(next);
                                h = self.max_step / 16.0;
                            }
                            _ => return self.stalled(samples),
                        }
                    }
                }
            }
        }
    }

    /// Steps over a tangent break (a `C0` knot line): the direction is taken
    /// from just beyond it.
    fn cross_corner(&self, cur: &Sample, sign: f64) -> Option<Sample> {
        let r1 = param_rate(&self.pair.a, uv1(&cur.x), cur.t);
        let r2 = param_rate(&self.pair.b, uv2(&cur.x), cur.t);
        let rate = [r1[0], r1[1], r2[0], r2[1]];
        for reach in [1e-6, 1e-5, 1e-4] {
            let d = reach * self.scale;
            let beyond: Params = std::array::from_fn(|k| cur.x[k] + d * rate[k]);
            let Some((dir, _)) = self.pair.direction(&self.clamped(beyond)) else {
                continue;
            };
            let t = dir * sign;
            let target = cur.p + t * d;
            let mut x = beyond;
            let gap = self
                .pair
                .solve(&mut x, [true; 4], Some((target, t)), self.target());
            if exceeds(gap, self.tol) || !self.violations(&x).is_empty() {
                continue;
            }
            let Some((dir, _)) = self.pair.direction(&self.clamped(x)) else {
                continue;
            };
            let next = self.sample(x, dir * sign);
            let chord = next.p - cur.p;
            if chord.dot(t) > 0.5 * d
                && chord.norm() < 3.0 * d
                && self.continuous(cur, &next, d)
                && !self.skips_apex(cur, &next)
            {
                return Some(next);
            }
        }
        None
    }

    /// Last resort for an unexpected singularity: end on it if one is ahead.
    fn stalled(&self, mut samples: Vec<Sample>) -> Walk {
        let mut end = BranchEnd::Stalled;
        if let Some(&cur) = samples.last() {
            if let Some(c) = critical::find(&self.pair, cur.x, self.scale, self.tol) {
                let v = c.p - cur.p;
                if c.f.abs() <= self.tol && v.norm() <= 0.02 * self.scale {
                    if v.norm() > self.min_len() {
                        samples.push(Sample {
                            x: unwrap_near(&self.pair, c.x, &cur.x),
                            p: c.p,
                            t: cur.t,
                        });
                    }
                    end = BranchEnd::Singular;
                }
            }
        }
        Walk { samples, end }
    }

    /// Traces a curve of tangential contact from `start` along `dir`.
    pub fn walk_tangent(&self, start: Sample, dir: Vec3) -> Walk {
        let mut samples = vec![Sample { t: dir, ..start }];
        let mut h = self.max_step / 4.0;
        let first = samples[0];
        let pair = self.pair;
        let residual = |x: &Params, e: (Vec3, Vec3)| -> [f64; 4] {
            let (Some(n1), Some(n2)) = (pair.a.normal(uv1(x)), pair.b.normal(uv2(x))) else {
                return [f64::INFINITY; 4];
            };
            let c = n1.cross(n2);
            let r = pair.b.point(uv2(x)) - pair.a.point(uv1(x));
            [
                c.dot(e.0),
                c.dot(e.1),
                r.dot(e.0) / self.scale,
                r.dot(e.1) / self.scale,
            ]
        };
        let on_contact = |x: &Params| {
            pair.gap(x) <= self.tol
                && pair
                    .a
                    .normal(uv1(x))
                    .zip(pair.b.normal(uv2(x)))
                    .is_some_and(|(a, b)| a.cross(b).norm() <= 1e-5)
        };
        while samples.len() < self.max_points {
            let cur = samples[samples.len() - 1];
            let Some(n) = pair.a.normal(uv1(&cur.x)) else {
                break;
            };
            let e = basis(n);
            let pred = cur.p + cur.t * h;
            let r1 = param_rate(&pair.a, uv1(&cur.x), cur.t);
            let r2 = param_rate(&pair.b, uv2(&cur.x), cur.t);
            let rate = [r1[0], r1[1], r2[0], r2[1]];
            let mut x = cur.x;
            for k in 0..4 {
                x[k] += h * rate[k];
            }
            let with_plane = |x: &Params| -> [f64; 5] {
                let r = residual(x, e);
                let d = cur.t.dot(pair.mid(x) - pred) / self.scale;
                [r[0], r[1], r[2], r[3], d]
            };
            newton::<5>(
                &mut x,
                [true; 4],
                pair.span(),
                with_plane,
                |x| numeric_jacobian(x, pair.span(), with_plane),
                1e-13,
                30,
            );
            if let Some(&(i, bound)) = self.violations(&x).first() {
                let mut y = x;
                y[i] = bound;
                let mut free = [true; 4];
                free[i] = false;
                newton::<4>(
                    &mut y,
                    free,
                    pair.span(),
                    |y| residual(y, e),
                    |y| numeric_jacobian(y, pair.span(), |z| residual(z, e)),
                    1e-13,
                    30,
                );
                if self.violations(&y).is_empty() && on_contact(&y) {
                    let s = self.sample(y, cur.t);
                    if s.p.distance(cur.p) > self.min_len() {
                        samples.push(s);
                    }
                    return Walk {
                        samples,
                        end: BranchEnd::Boundary,
                    };
                }
                h *= 0.5;
            } else {
                let p = pair.mid(&x);
                let chord = p - cur.p;
                let len = chord.norm();
                let turn = (chord.dot(cur.t) / len).clamp(-1.0, 1.0).acos();
                if on_contact(&x)
                    && len > 0.0
                    && turn <= self.max_angle
                    && p.distance(pred) <= 0.25 * h + self.tol
                    && h * turn / 4.0 <= self.chord
                {
                    // Secant direction, corrected for the turn it lags behind.
                    let t = chord * (2.0 / len) - cur.t;
                    let next = self.sample(x, t / t.norm());
                    if samples.len() >= 3 {
                        if let Some(last) = self.closes(&first, &cur, &next) {
                            samples.push(last);
                            return Walk {
                                samples,
                                end: BranchEnd::Closed,
                            };
                        }
                    }
                    samples.push(next);
                    if turn < self.max_angle / 3.0 {
                        h = (1.5 * h).min(self.max_step);
                    }
                    continue;
                }
                h *= 0.5;
            }
            if h < 1e-5 * self.scale {
                break;
            }
        }
        Walk {
            samples,
            end: BranchEnd::Singular,
        }
    }
}
