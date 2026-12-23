//! Curve utilities: exact piecewise-Bezier section curves, NURBS restriction,
//! closest-point projection and guaranteed scalar root isolation.

use std::sync::Arc;

use occt_core::{Curve3d, KernelResult, NurbsCurveData, ParamRange};
use occt_geom::BSplineCurve3d;
use occt_math::{BBox3, Point3, Vec3};

use super::unsupported;

/// C1 piecewise cubic Bezier curve; `knots` are the segment boundaries.
#[derive(Debug, Clone)]
pub(super) struct Bezier {
    knots: Vec<f64>,
    ctrl: Vec<Point3>,
}

impl Bezier {
    /// Hermite interpolation of `(point, unit tangent)` samples.
    pub fn hermite(samples: &[(Point3, Vec3)]) -> Option<Self> {
        if samples.len() < 2 {
            return None;
        }
        let mut knots = vec![0.0];
        let mut ctrl = vec![samples[0].0];
        let mut s = 0.0;
        for w in samples.windows(2) {
            let ((p, a), (q, b)) = (w[0], w[1]);
            let chord = p.distance(q);
            let angle = a.cross(b).norm().atan2(a.dot(b));
            let h = chord * (1.0 + angle * angle / 24.0);
            ctrl.extend([p + a * (h / 3.0), q - b * (h / 3.0), q]);
            s += h;
            knots.push(s);
        }
        Some(Self { knots, ctrl })
    }

    fn span(&self, t: f64) -> (usize, f64, f64) {
        let n = self.knots.len() - 1;
        let i = self
            .knots
            .partition_point(|&k| k <= t)
            .clamp(1, n)
            .saturating_sub(1);
        let h = self.knots[i + 1] - self.knots[i];
        (i, ((t - self.knots[i]) / h).clamp(0.0, 1.0), h)
    }
}

fn lerp(a: Point3, b: Point3, t: f64) -> Point3 {
    a + (b - a) * t
}

impl Curve3d for Bezier {
    fn domain(&self) -> ParamRange {
        ParamRange {
            start: self.knots[0],
            end: self.knots[self.knots.len() - 1],
        }
    }

    fn point(&self, t: f64) -> Point3 {
        let (i, s, _) = self.span(t);
        let c = &self.ctrl[3 * i..3 * i + 4];
        let (a, b, d) = (
            lerp(c[0], c[1], s),
            lerp(c[1], c[2], s),
            lerp(c[2], c[3], s),
        );
        lerp(lerp(a, b, s), lerp(b, d, s), s)
    }

    fn d1(&self, t: f64) -> Vec3 {
        let (i, s, h) = self.span(t);
        let c = &self.ctrl[3 * i..3 * i + 4];
        let r = 1.0 - s;
        ((c[1] - c[0]) * (r * r) + (c[2] - c[1]) * (2.0 * r * s) + (c[3] - c[2]) * (s * s))
            * (3.0 / h)
    }

    fn d2(&self, t: f64) -> Vec3 {
        let (i, s, h) = self.span(t);
        let c = &self.ctrl[3 * i..3 * i + 4];
        let a = (c[2] - c[1]) - (c[1] - c[0]);
        let b = (c[3] - c[2]) - (c[2] - c[1]);
        (a * (1.0 - s) + b * s) * (6.0 / (h * h))
    }

    fn nurbs_curve_data(&self) -> Option<NurbsCurveData> {
        let n = self.knots.len() - 1;
        let mut knots = vec![self.knots[0]; 4];
        for &k in &self.knots[1..n] {
            knots.extend([k; 3]);
        }
        knots.extend([self.knots[n]; 4]);
        Some(NurbsCurveData {
            degree: 3,
            knots,
            weights: vec![1.0; self.ctrl.len()],
            control_points: self.ctrl.clone(),
        })
    }
}

/// Parameters at which the curve may lose smoothness, for quadrature.
pub(super) fn breaks(curve: &dyn Curve3d, a: f64, b: f64) -> Vec<f64> {
    let mut out = vec![a];
    if curve.descriptor().is_none() {
        if let Some(data) = curve.nurbs_curve_data() {
            for &k in &data.knots {
                if k > a + 1e-12 && k < b - 1e-12 && out.last().is_none_or(|&l| k > l + 1e-12) {
                    out.push(k);
                }
            }
        }
    }
    out.push(b);
    out
}

/// Exact sub-curve with its end control points at `a` and `b`, so that edge
/// vertices coincide with curve ends. Analytic curves are returned unchanged.
pub(super) fn restrict(curve: &Arc<dyn Curve3d>, a: f64, b: f64) -> KernelResult<Arc<dyn Curve3d>> {
    let domain = curve.domain();
    let Some(data) = curve.nurbs_curve_data() else {
        return Ok(curve.clone());
    };
    if curve.descriptor().is_some()
        || ((a - domain.start).abs() < 1e-12 && (b - domain.end).abs() < 1e-12)
    {
        return Ok(curve.clone());
    }
    let p = data.degree;
    let mut knots = data.knots.clone();
    let mut poles: Vec<[f64; 4]> = data
        .control_points
        .iter()
        .zip(&data.weights)
        .map(|(c, &w)| [c.x * w, c.y * w, c.z * w, w])
        .collect();
    let mut cut = [a, b];
    for t in &mut cut {
        if let Some(&k) = knots.iter().find(|&&k| (k - *t).abs() < 1e-10) {
            *t = k;
        }
        let t = *t;
        // Periodic-form splines are not clamped, so the domain ends need
        // knots as well.
        while knots.iter().filter(|&&k| k == t).count() < p && t >= domain.start && t <= domain.end
        {
            let k = if t < domain.end {
                knots.partition_point(|&x| x <= t) - 1
            } else {
                knots.partition_point(|&x| x < t) - 1
            };
            let mut next = poles.clone();
            next.insert(k, poles[k]);
            for i in (k - p + 1)..=k {
                let alpha = (t - knots[i]) / (knots[i + p] - knots[i]);
                for j in 0..4 {
                    next[i][j] = (1.0 - alpha) * poles[i - 1][j] + alpha * poles[i][j];
                }
            }
            poles = next;
            knots.insert(k + 1, t);
        }
    }
    let [a, b] = cut;
    let first = knots.partition_point(|&k| k <= a).saturating_sub(p + 1);
    let last = (knots.partition_point(|&k| k < b) - 1).min(poles.len() - 1);
    if last < first + p {
        return Err(unsupported("cannot restrict a spline edge"));
    }
    let mut new_knots = vec![a; p + 1];
    new_knots.extend(knots.iter().copied().filter(|&k| k > a && k < b));
    new_knots.extend(std::iter::repeat_n(b, p + 1));
    let selected = &poles[first..=last];
    let points = selected
        .iter()
        .map(|h| Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]))
        .collect();
    let weights = selected.iter().map(|h| h[3]).collect();
    Ok(Arc::new(BSplineCurve3d::new(
        p, new_knots, points, weights,
    )?))
}

/// Upper bound on `|C'(t)|` over `[a, b]`, from dense sampling with margin.
pub(super) fn speed(curve: &dyn Curve3d, a: f64, b: f64) -> f64 {
    let n = if curve.descriptor().is_some() {
        32
    } else {
        512
    };
    let mut max: f64 = 0.0;
    for i in 0..=n {
        max = max.max(curve.d1(a + (b - a) * i as f64 / n as f64).norm());
    }
    max * 1.25
}

pub(super) fn bbox(curve: &dyn Curve3d, a: f64, b: f64) -> BBox3 {
    let n = if curve.descriptor().is_some() {
        64
    } else {
        256
    };
    let mut bb = BBox3::from_point(curve.point(a));
    for i in 1..=n {
        bb.expand_point(curve.point(a + (b - a) * i as f64 / n as f64));
    }
    let pad = 2.0 * speed(curve, a, b) * (b - a) / n as f64;
    let d = Vec3::new(pad, pad, pad);
    bb.expand_point(bb.min - d);
    bb.expand_point(bb.max + d);
    bb
}

/// Closest parameter on `[a, b]` to `p`, with the distance.
pub(super) fn project(curve: &dyn Curve3d, a: f64, b: f64, p: Point3) -> (f64, f64) {
    let n: usize = if curve.descriptor().is_some() {
        64
    } else {
        256
    };
    let at = |i: usize| a + (b - a) * i as f64 / n as f64;
    let dist: Vec<f64> = (0..=n).map(|i| curve.point(at(i)).distance(p)).collect();
    let mut best = (a, f64::INFINITY);
    for i in 0..=n {
        let lower = i == 0 || dist[i] <= dist[i - 1];
        let upper = i == n || dist[i] <= dist[i + 1];
        if !lower || !upper {
            continue;
        }
        let mut t = at(i);
        for _ in 0..40 {
            let r = curve.point(t) - p;
            let d1 = curve.d1(t);
            let d2 = curve.d2(t);
            let mut h = d1.dot(d1) + r.dot(d2);
            if h <= 0.0 {
                h = d1.dot(d1);
            }
            if h <= 0.0 {
                break;
            }
            let next = (t - r.dot(d1) / h).clamp(a, b);
            let done = (next - t).abs() < 1e-15 * (1.0 + t.abs());
            t = next;
            if done {
                break;
            }
        }
        let d = curve.point(t).distance(p);
        if d < best.1 {
            best = (t, d);
        }
        if dist[i] < best.1 {
            best = (at(i), dist[i]);
        }
    }
    best
}

/// Outcome of isolating the zeros of a Lipschitz function.
pub(super) enum Roots {
    /// The function vanishes over the whole interval.
    Coincident,
    /// Sign-changing zeros and tangential (touching) zeros.
    Isolated { cross: Vec<f64>, touch: Vec<f64> },
}

/// Finds all zeros of `f` on `[a, b]` given `|f'| <= lip`.
pub(super) fn roots(f: &dyn Fn(f64) -> f64, lip: f64, a: f64, b: f64) -> Roots {
    const ON: f64 = 1e-8;
    const TOUCH: f64 = 2e-7;
    if (0..=16).all(|i| f(a + (b - a) * i as f64 / 16.0).abs() < TOUCH) {
        return Roots::Coincident;
    }
    let leaf = (1e-3 / lip.max(1e-9))
        .min((b - a) / 64.0)
        .max((b - a) * 1e-7);
    let mut stack = vec![(a, b)];
    let mut cells: Vec<(f64, f64)> = Vec::new();
    while let Some((lo, hi)) = stack.pop() {
        let mid = 0.5 * (lo + hi);
        if f(mid).abs() > lip * 0.5 * (hi - lo) + TOUCH {
            continue;
        }
        if hi - lo <= leaf || cells.len() > 4096 {
            cells.push((lo, hi));
        } else {
            stack.push((mid, hi));
            stack.push((lo, mid));
        }
    }
    cells.sort_by(|x, y| x.0.total_cmp(&y.0));
    let mut groups: Vec<(f64, f64)> = Vec::new();
    for (lo, hi) in cells {
        match groups.last_mut() {
            Some(g) if lo - g.1 <= leaf * 0.5 => g.1 = g.1.max(hi),
            _ => groups.push((lo, hi)),
        }
    }
    let (mut cross, mut touch) = (Vec::new(), Vec::new());
    for (lo, hi) in groups {
        let n = (((hi - lo) / leaf).ceil() as usize * 4).clamp(16, 4096);
        let at = |i: usize| lo + (hi - lo) * i as f64 / n as f64;
        let values: Vec<f64> = (0..=n).map(|i| f(at(i))).collect();
        let mut found = false;
        for i in 0..=n {
            if values[i].abs() <= ON && (i == 0 || values[i - 1].abs() > ON) {
                // Exact or endpoint zero.
                if i == 0 || i == n || (i < n && values[i - 1] * values[i + 1] < 0.0) {
                    cross.push(at(i));
                    found = true;
                }
            }
            if i < n && values[i] * values[i + 1] < 0.0 {
                let (mut l, mut h, fl) = (at(i), at(i + 1), values[i]);
                for _ in 0..80 {
                    let m = 0.5 * (l + h);
                    if m <= l || m >= h {
                        break;
                    }
                    if f(m) * fl > 0.0 {
                        l = m;
                    } else {
                        h = m;
                    }
                }
                cross.push(0.5 * (l + h));
                found = true;
            }
        }
        if !found {
            let mut best = 0;
            for i in 1..=n {
                if values[i].abs() < values[best].abs() {
                    best = i;
                }
            }
            let (mut l, mut h) = (at(best.saturating_sub(1)), at((best + 1).min(n)));
            for _ in 0..80 {
                let (m1, m2) = (l + (h - l) / 3.0, h - (h - l) / 3.0);
                if f(m1).abs() < f(m2).abs() {
                    h = m2;
                } else {
                    l = m1;
                }
            }
            let t = 0.5 * (l + h);
            let value = f(t).abs();
            if value < TOUCH {
                if t - a < leaf * 1e-3 || b - t < leaf * 1e-3 || value < ON && (t <= a || t >= b) {
                    cross.push(t);
                } else {
                    touch.push(t);
                }
            }
        }
    }
    cross.sort_by(f64::total_cmp);
    cross.dedup_by(|x, y| (*x - *y).abs() < 1e-9);
    Roots::Isolated { cross, touch }
}
