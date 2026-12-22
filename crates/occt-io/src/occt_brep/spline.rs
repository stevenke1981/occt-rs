//! Exact B-spline forms: periodic unrolling, trimming by knot insertion and
//! rational conic arcs.

use std::f64::consts::FRAC_PI_2;

use occt_core::nurbs_data::eval_basis_ders;
use occt_core::{KernelResult, NurbsCurveData, find_knot_span};
use occt_math::{Point3, Vec3};

use super::geom::{CurveDef, KnotsDef, Pole, SplineDef};
use super::lex::{bad, unsupported};

/// Largest number of periods or conic arcs added to cover a parameter range.
const MAX_PERIODS: f64 = 4.0;

/// A clamped or unclamped non-periodic B-spline with homogeneous poles.
#[derive(Clone, Debug)]
pub(super) struct Flat {
    pub degree: usize,
    pub knots: Vec<f64>,
    pub poles: Vec<Pole>,
}

/// Flat knots and the source pole index of every basis function, covering
/// `[lo, hi]` for periodic bases.
pub(super) fn flat_knots(
    def: &KnotsDef,
    poles: usize,
    lo: f64,
    hi: f64,
) -> KernelResult<(Vec<f64>, Vec<usize>)> {
    let expanded: Vec<f64> = def
        .knots
        .iter()
        .zip(&def.mults)
        .flat_map(|(&k, &m)| std::iter::repeat_n(k, m))
        .collect();
    if !def.periodic {
        return Ok((expanded, (0..poles).collect()));
    }
    let (first, last) = (def.knots[0], def.knots[def.knots.len() - 1]);
    let period = last - first;
    let below = ((first - lo) / period - 1e-9).ceil().max(0.0);
    let above = ((hi - last) / period - 1e-9).ceil().max(0.0);
    if below > MAX_PERIODS || above > MAX_PERIODS {
        return Err(bad("parameter range spans too many periods"));
    }
    let (n, p, m1) = (poles as i64, def.degree as i64, def.mults[0] as i64);
    let knot = |j: i64| expanded[j.rem_euclid(n) as usize] + j.div_euclid(n) as f64 * period;
    let start = -(below as i64) * n;
    let end = n + p - m1 + above as i64 * n;
    let knots = (start..=end + p + 1)
        .map(|i| knot(i + m1 - p - 1))
        .collect();
    let order = (start..=end).map(|i| i.rem_euclid(n) as usize).collect();
    Ok((knots, order))
}

/// Extends periodic unrolling past both ends so that trimming stays interior.
pub(super) fn margin(def: &KnotsDef) -> f64 {
    if def.periodic {
        (def.knots[def.knots.len() - 1] - def.knots[0]) * 1e-3
    } else {
        0.0
    }
}

pub(super) fn flatten(def: &SplineDef, lo: f64, hi: f64) -> KernelResult<Flat> {
    let (knots, order) = flat_knots(&def.basis, def.poles.len(), lo, hi)?;
    Ok(Flat {
        degree: def.basis.degree,
        knots,
        poles: order.iter().map(|&i| def.poles[i]).collect(),
    })
}

impl Flat {
    pub fn domain(&self) -> (f64, f64) {
        (self.knots[self.degree], self.knots[self.poles.len()])
    }

    pub fn eval(&self, t: f64) -> Point3 {
        let (lo, hi) = self.domain();
        let t = t.clamp(lo, hi);
        let p = self.degree;
        let span = find_knot_span(self.poles.len(), p, t, &self.knots);
        let basis = eval_basis_ders(span, t, p, 0, &self.knots);
        let mut h = [0.0; 4];
        for (j, &b) in basis[0].iter().enumerate() {
            for (sum, value) in h.iter_mut().zip(self.poles[span - p + j]) {
                *sum += b * value;
            }
        }
        Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3])
    }

    pub fn to_data(&self) -> NurbsCurveData {
        NurbsCurveData {
            degree: self.degree,
            knots: self.knots.clone(),
            control_points: self
                .poles
                .iter()
                .map(|p| Point3::new(p[0] / p[3], p[1] / p[3], p[2] / p[3]))
                .collect(),
            weights: self.poles.iter().map(|p| p[3]).collect(),
        }
    }

    /// The part over `[a, b]`; returns `self` when that already is the domain.
    pub fn restrict(mut self, a: f64, b: f64) -> KernelResult<Self> {
        let (lo, hi) = self.domain();
        let eps = (hi - lo) * 1e-9;
        let (a, b) = (self.snap(a.max(lo), eps), self.snap(b.min(hi), eps));
        if a <= lo + eps && b >= hi - eps {
            return Ok(self);
        }
        if b - a <= eps {
            return Err(bad("face trims a B-spline to an empty range"));
        }
        let p = self.degree;
        let last = self.knots.len() - 1;
        // An end that stays must already be clamped.
        if a > lo + eps {
            self.saturate(a);
        } else if self.knots[0] != self.knots[p] {
            return Err(unsupported("trim of an unclamped B-spline"));
        }
        if b < hi - eps {
            self.saturate(b);
        } else if self.knots[last] != self.knots[last - p] {
            return Err(unsupported("trim of an unclamped B-spline"));
        }
        let a = if a > lo + eps { a } else { lo };
        let b = if b < hi - eps { b } else { hi };
        // Poles that act on [a, b]: from the span starting at `a` to the one ending at `b`.
        let start = find_knot_span(self.poles.len(), p, a, &self.knots) - p;
        let end = self
            .knots
            .iter()
            .position(|&k| k >= b)
            .unwrap_or(self.poles.len())
            .min(self.poles.len());
        if end <= start + p {
            return Err(unsupported("trim of a discontinuous B-spline"));
        }
        let mut knots = vec![a; p + 1];
        knots.extend(self.knots.iter().copied().filter(|&k| k > a && k < b));
        knots.extend(std::iter::repeat_n(b, p + 1));
        let poles = self.poles[start..end].to_vec();
        if knots.len() != poles.len() + p + 1 {
            return Err(unsupported("trim of an unclamped B-spline"));
        }
        Ok(Self {
            degree: p,
            knots,
            poles,
        })
    }

    fn snap(&self, t: f64, eps: f64) -> f64 {
        self.knots
            .iter()
            .copied()
            .find(|&k| (k - t).abs() <= eps)
            .unwrap_or(t)
    }

    /// Boehm insertion of `u` until its multiplicity reaches the degree.
    fn saturate(&mut self, u: f64) {
        let p = self.degree;
        let have = self.knots.iter().filter(|&&k| k == u).count();
        for _ in have..p {
            let k = find_knot_span(self.poles.len(), p, u, &self.knots);
            let mut poles = Vec::with_capacity(self.poles.len() + 1);
            poles.extend_from_slice(&self.poles[..=k - p]);
            for i in k - p + 1..=k {
                let span = self.knots[i + p] - self.knots[i];
                let alpha = if span > 0.0 {
                    (u - self.knots[i]) / span
                } else {
                    0.0
                };
                let mut q = [0.0; 4];
                for (c, v) in q.iter_mut().enumerate() {
                    *v = alpha * self.poles[i][c] + (1.0 - alpha) * self.poles[i - 1][c];
                }
                poles.push(q);
            }
            poles.extend_from_slice(&self.poles[k..]);
            self.knots.insert(k + 1, u);
            self.poles = poles;
        }
    }
}

fn homogeneous(p: Vec3, w: f64) -> Pole {
    [p.x * w, p.y * w, p.z * w, w]
}

/// Rational quadratic pieces of a circle/ellipse (`hyperbolic == false`) or
/// hyperbola. Parameters agree with the conic at every knot.
fn conic(center: Point3, x: Vec3, y: Vec3, a: f64, b: f64, hyperbolic: bool) -> KernelResult<Flat> {
    let arcs = ((b - a) / FRAC_PI_2 - 1e-9).ceil().max(1.0);
    if arcs > 4.0 * MAX_PERIODS {
        return Err(bad("conic parameter range is too long"));
    }
    let arcs = arcs as usize;
    let step = (b - a) / arcs as f64;
    let c = Vec3::new(center.x, center.y, center.z);
    let at = |t: f64| {
        if hyperbolic {
            c + x * t.cosh() + y * t.sinh()
        } else {
            c + x * t.cos() + y * t.sin()
        }
    };
    let weight = if hyperbolic {
        (0.5 * step).cosh()
    } else {
        (0.5 * step).cos()
    };
    let mut knots = vec![a; 3];
    let mut poles = vec![homogeneous(at(a), 1.0)];
    for i in 0..arcs {
        let t0 = a + step * i as f64;
        let t1 = if i + 1 == arcs { b } else { t0 + step };
        let shoulder = c + (at(0.5 * (t0 + t1)) - c) / weight;
        poles.push(homogeneous(shoulder, weight));
        poles.push(homogeneous(at(t1), 1.0));
        knots.extend([t1, t1]);
    }
    knots.push(b);
    Ok(Flat {
        degree: 2,
        knots,
        poles,
    })
}

/// Any curve over `[a, b]` as a B-spline.
pub(super) fn curve_spline(curve: &CurveDef, a: f64, b: f64) -> KernelResult<Flat> {
    if b.partial_cmp(&a) != Some(std::cmp::Ordering::Greater) {
        return Err(bad("empty curve parameter range"));
    }
    match *curve {
        CurveDef::Line { origin, dir } => {
            let o = Vec3::new(origin.x, origin.y, origin.z);
            Ok(Flat {
                degree: 1,
                knots: vec![a, a, b, b],
                poles: vec![homogeneous(o + dir * a, 1.0), homogeneous(o + dir * b, 1.0)],
            })
        }
        CurveDef::Circle { frame, radius } => conic(
            frame.origin,
            frame.x_dir * radius,
            frame.y_dir * radius,
            a,
            b,
            false,
        ),
        CurveDef::Ellipse {
            frame,
            major,
            minor,
        } => conic(
            frame.origin,
            frame.x_dir * major,
            frame.y_dir * minor,
            a,
            b,
            false,
        ),
        CurveDef::Hyperbola {
            frame,
            major,
            minor,
        } => conic(
            frame.origin,
            frame.x_dir * major,
            frame.y_dir * minor,
            a,
            b,
            true,
        ),
        CurveDef::Parabola { frame, focal } => {
            let o = Vec3::new(frame.origin.x, frame.origin.y, frame.origin.z);
            let at = |t: f64| o + frame.x_dir * (t * t / (4.0 * focal)) + frame.y_dir * t;
            let tangent = frame.x_dir * (a / (2.0 * focal)) + frame.y_dir.as_vec();
            Ok(Flat {
                degree: 2,
                knots: vec![a, a, a, b, b, b],
                poles: vec![
                    homogeneous(at(a), 1.0),
                    homogeneous(at(a) + tangent * (0.5 * (b - a)), 1.0),
                    homogeneous(at(b), 1.0),
                ],
            })
        }
        CurveDef::Spline(ref def) => {
            let margin = margin(&def.basis);
            flatten(def, a - margin, b + margin)?.restrict(a, b)
        }
        CurveDef::Unsupported(name) => Err(unsupported(format!("unsupported geometry: {name}"))),
    }
}
