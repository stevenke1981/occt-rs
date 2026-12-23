//! Real roots of low-degree polynomials by bracketing between the roots of the
//! derivative.

/// Coefficients from the constant term upwards.
pub(super) fn value(c: &[f64], x: f64) -> f64 {
    c.iter().rev().fold(0.0, |acc, &k| acc * x + k)
}

/// Size of the terms at `x`, the scale of rounding in [`value`].
fn magnitude(c: &[f64], x: f64) -> f64 {
    c.iter().rev().fold(0.0, |acc, &k| acc * x.abs() + k.abs())
}

#[derive(Debug, Default)]
pub(super) struct Roots {
    /// Simple sign changes.
    pub cross: Vec<f64>,
    /// Places where the value vanishes within rounding without a sign change.
    pub touch: Vec<f64>,
}

pub(super) fn roots(c: &[f64]) -> Roots {
    let mut c = c.to_vec();
    let top = c.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    while c.len() > 1 && c.last().is_some_and(|v| v.abs() <= 1e-14 * top) {
        c.pop();
    }
    let mut out = Roots::default();
    if c.len() < 2 {
        return out;
    }
    let lead = c[c.len() - 1];
    // Cauchy bound.
    let reach = 1.0
        + c.iter()
            .take(c.len() - 1)
            .fold(0.0_f64, |m, v| m.max((v / lead).abs()));
    if c.len() == 2 {
        out.cross.push(-c[0] / c[1]);
        return out;
    }
    let derivative: Vec<f64> = c
        .iter()
        .enumerate()
        .skip(1)
        .map(|(i, &k)| i as f64 * k)
        .collect();
    let inner = roots(&derivative);
    let mut stops = vec![-reach];
    stops.extend(inner.cross.iter().copied().filter(|x| x.abs() < reach));
    stops.push(reach);
    stops.sort_by(f64::total_cmp);
    let zero = |x: f64| value(&c, x).abs() <= 1e-11 * magnitude(&c, x);
    for &x in &stops {
        if zero(x) {
            out.touch.push(x);
        }
    }
    out.touch
        .extend(inner.touch.iter().copied().filter(|&x| zero(x)));
    for pair in stops.windows(2) {
        let (mut lo, mut hi) = (pair[0], pair[1]);
        let (a, b) = (value(&c, lo), value(&c, hi));
        if zero(lo) || zero(hi) || a * b >= 0.0 {
            continue;
        }
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if mid <= lo || mid >= hi {
                break;
            }
            if value(&c, mid) * a > 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        out.cross.push(0.5 * (lo + hi));
    }
    out
}
