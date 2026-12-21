//! Locate every surface knot crossed by a UV spline using Bernstein control bounds.
use super::{MAX_DEGREE, invalid};
use occt_core::{KernelResult, NurbsCurveData, NurbsSurfaceData};

pub(super) fn parameters(
    surface: &NurbsSurfaceData,
    uv: &NurbsCurveData,
) -> KernelResult<Vec<f64>> {
    let p = uv.degree;
    let mut cuts = vec![uv.knots[p]];
    for span in p..uv.control_points.len() {
        let a = uv.knots[span];
        let b = uv.knots[span + 1];
        if a == b {
            continue;
        }
        for (axis, knots) in [&surface.knots_u, &surface.knots_v].into_iter().enumerate() {
            let mut previous = knots[0];
            for &value in knots {
                if value == previous || value == knots[knots.len() - 1] {
                    continue;
                }
                previous = value;
                let controls = &uv.control_points[span - p..=span];
                let coord = |i: usize| {
                    if axis == 0 {
                        controls[i].x
                    } else {
                        controls[i].y
                    }
                };
                if !(0..=p).any(|i| coord(i) < value) || !(0..=p).any(|i| coord(i) > value) {
                    continue;
                }
                let weights = &uv.weights[span - p..=span];
                let scale = weights.iter().copied().fold(0.0, f64::max);
                let mut scalar = [0.0; MAX_DEGREE + 1];
                for i in 0..=p {
                    scalar[i] = (coord(i) - value) * (weights[i] / scale);
                    if !scalar[i].is_finite() || (scalar[i] == 0.0 && coord(i) != value) {
                        return Err(invalid("surface knot crossing cannot be resolved"));
                    }
                }
                let mut bernstein = [0.0; MAX_DEGREE + 1];
                for (i, coefficient) in bernstein.iter_mut().enumerate().take(p + 1) {
                    // The i-th Bézier coefficient is the local blossom
                    // evaluated at p-i copies of a and i copies of b.
                    let mut scratch = scalar;
                    for r in 1..=p {
                        let t = if r <= p - i { a } else { b };
                        for j in (r..=p).rev() {
                            let base = span - p + j;
                            let l = uv.knots[base];
                            let h = uv.knots[base + p + 1 - r];
                            let alpha = (t - l) / (h - l);
                            scratch[j] = (1.0 - alpha) * scratch[j - 1] + alpha * scratch[j];
                        }
                    }
                    *coefficient = scratch[p];
                }
                isolate(&bernstein[..=p], a, b, &mut cuts, 0)?;
            }
        }
        cuts.push(b);
    }
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    Ok(cuts)
}

fn isolate(bernstein: &[f64], a: f64, b: f64, cuts: &mut Vec<f64>, depth: u8) -> KernelResult<()> {
    if !bernstein.iter().any(|&x| x < 0.0) || !bernstein.iter().any(|&x| x > 0.0) {
        return Ok(());
    }
    let middle = a.midpoint(b);
    if middle == a || middle == b {
        cuts.push(middle);
        return Ok(());
    }
    if depth == 60 || cuts.len() >= 4096 {
        return Err(invalid(
            "surface knot crossing exceeded the isolation budget",
        ));
    }
    let p = bernstein.len() - 1;
    let mut left = [0.0; MAX_DEGREE + 1];
    let mut right = [0.0; MAX_DEGREE + 1];
    let mut work = [0.0; MAX_DEGREE + 1];
    work[..=p].copy_from_slice(bernstein);
    left[0] = work[0];
    right[p] = work[p];
    for i in 1..=p {
        for j in 0..=p - i {
            work[j] = work[j].midpoint(work[j + 1]);
        }
        left[i] = work[0];
        right[p - i] = work[p - i];
    }
    if work[0] == 0.0 {
        cuts.push(middle);
    }
    isolate(&left[..=p], a, middle, cuts, depth + 1)?;
    isolate(&right[..=p], middle, b, cuts, depth + 1)
}
