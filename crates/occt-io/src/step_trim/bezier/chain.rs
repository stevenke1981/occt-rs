use super::*;
use occt_core::NurbsCurveData;

/// Extracts the exact homogeneous rational Bézier segment of `curve` on `[a, b]`
/// using de Boor blossom evaluation on the single knot span containing `a.midpoint(b)`.
/// Preserves the caller's global `weight_scale` so adjacent segments share weights.
pub(in super::super) fn subcurve_bezier(
    curve: &NurbsCurveData,
    a: f64,
    b: f64,
    weight_scale: f64,
) -> KernelResult<HCurve> {
    let p = curve.degree;
    if p == 0 || p > MAX_DEGREE || !valid_weight(weight_scale) {
        return Err(invalid("invalid curve degree or weight scale for subcurve"));
    }
    let n = curve.control_points.len();
    let mut poles = [HPoint::default(); MAX_DEGREE + 1];
    if n == p + 1 && a <= curve.knots[p] + KNOT_TOL && b >= curve.knots[n] - KNOT_TOL {
        for (i, slot) in poles.iter_mut().enumerate().take(p + 1) {
            *slot = HPoint::from_point(curve.control_points[i], curve.weights[i] / weight_scale);
        }
        return Ok(HCurve {
            degree: p,
            start: curve.knots[p],
            end: curve.knots[n],
            poles,
        });
    }
    let mid = a.midpoint(b);
    let span = occt_core::find_knot_span(n, p, mid, &curve.knots);
    let lo = curve.knots[span];
    let hi = curve.knots[span + 1];
    if hi <= lo {
        return Err(invalid("zero-width knot span during subcurve extraction"));
    }
    let ta = a.clamp(lo, hi);
    let tb = b.clamp(lo, hi);
    if tb <= ta {
        return Err(invalid("degenerate subcurve parameter interval"));
    }
    let mut base_poles = [HPoint::default(); MAX_DEGREE + 1];
    for (i, slot) in base_poles.iter_mut().enumerate().take(p + 1) {
        let idx = span - p + i;
        *slot = HPoint::from_point(curve.control_points[idx], curve.weights[idx] / weight_scale);
    }
    for (i, out) in poles.iter_mut().enumerate().take(p + 1) {
        let mut scratch = base_poles;
        for r in 1..=p {
            let t = if r <= p - i { ta } else { tb };
            for j in (r..=p).rev() {
                let idx = span - p + j;
                let left = curve.knots[idx];
                let right = curve.knots[idx + p + 1 - r];
                let denom = right - left;
                let alpha = (t - left) / denom;
                scratch[j] = scratch[j - 1].lerp(scratch[j], alpha);
            }
        }
        *out = scratch[p];
    }
    Ok(HCurve {
        degree: p,
        start: ta,
        end: tb,
        poles,
    })
}

/// Converts a sequence of homogeneous Bézier curves (already sharing degree `D`
/// and continuous endpoint weights) over `[0, 1]` into one `NurbsCurveData`.
pub(in super::super) fn assemble_bezier_chain(
    segments: &[HCurve],
    eps: f64,
) -> KernelResult<NurbsCurveData> {
    if segments.is_empty() {
        return Err(invalid("cannot assemble empty curve chain"));
    }
    let degree = segments[0].degree;
    if segments.len() == 1 {
        let seg = &segments[0];
        let max_w = seg.as_slice().iter().map(|p| p.w).fold(0.0_f64, f64::max);
        if !valid_weight(max_w) {
            return Err(invalid("lifted curve has invalid weight scale"));
        }
        let mut control_points = Vec::with_capacity(degree + 1);
        let mut weights = Vec::with_capacity(degree + 1);
        for hp in seg.as_slice() {
            let p = hp
                .project()
                .ok_or_else(|| invalid("lifted curve control point is non-finite"))?;
            let w = hp.w / max_w;
            if !valid_weight(w) {
                return Err(invalid("lifted curve weight is invalid"));
            }
            control_points.push(p);
            weights.push(w);
        }
        let knots = [0.0, 1.0]
            .into_iter()
            .flat_map(|t| std::iter::repeat_n(t, degree + 1))
            .collect();
        return Ok(NurbsCurveData {
            degree,
            knots,
            control_points,
            weights,
        });
    }

    let mut scaled_poles = Vec::with_capacity(1 + segments.len() * degree);
    let mut knots = Vec::with_capacity(degree * (segments.len() + 1) + 2);
    knots.extend(std::iter::repeat_n(0.0, degree + 1));

    let mut prev_end = segments[0].poles[degree];
    scaled_poles.extend_from_slice(segments[0].as_slice());

    let mut max_w = prev_end.w;
    for hp in segments[0].as_slice() {
        max_w = max_w.max(hp.w);
    }

    for seg in &segments[1..] {
        let start = seg.poles[0];
        if !valid_weight(start.w) || !valid_weight(prev_end.w) {
            return Err(invalid("lifted curve junction has invalid weight"));
        }
        let junction_a = prev_end
            .project()
            .ok_or_else(|| invalid("lifted curve junction point is invalid"))?;
        let junction_b = start
            .project()
            .ok_or_else(|| invalid("lifted curve junction point is invalid"))?;
        let coord_scale = junction_a
            .x
            .abs()
            .max(junction_a.y.abs())
            .max(junction_a.z.abs())
            .max(1.0);
        if junction_a.distance(junction_b) > eps.max(1e-9 * coord_scale) {
            return Err(invalid(
                "lifted curve spans are discontinuous at surface knot",
            ));
        }
        let factor = prev_end.w / start.w;
        if !valid_weight(factor) {
            return Err(invalid("lifted curve junction weight ratio is invalid"));
        }
        knots.extend(std::iter::repeat_n(seg.start, degree));
        for hp in &seg.poles[1..=degree] {
            let s = hp.scaled(factor);
            if !s.is_valid() {
                return Err(invalid("lifted curve pole overflowed during assembly"));
            }
            max_w = max_w.max(s.w);
            scaled_poles.push(s);
        }
        prev_end = seg.poles[degree].scaled(factor);
    }
    knots.extend(std::iter::repeat_n(1.0, degree + 1));

    if !valid_weight(max_w) {
        return Err(invalid("assembled lifted curve has invalid global weight"));
    }
    if knots
        .windows(2)
        .any(|w| w[0] != w[1] && w[1] - w[0] <= KNOT_TOL)
    {
        return Err(invalid(
            "assembled lifted curve has knots closer than 1e-12",
        ));
    }

    let mut control_points = Vec::with_capacity(scaled_poles.len());
    let mut weights = Vec::with_capacity(scaled_poles.len());
    for hp in scaled_poles {
        let p = hp
            .project()
            .ok_or_else(|| invalid("assembled lifted curve pole is invalid"))?;
        let w = hp.w / max_w;
        if !valid_weight(w) {
            return Err(invalid("assembled lifted curve weight is invalid"));
        }
        control_points.push(p);
        weights.push(w);
    }
    Ok(NurbsCurveData {
        degree,
        knots,
        control_points,
        weights,
    })
}
