use super::bezier::{
    BezierPatch, HCurve, HPoint, KNOT_TOL, SurfaceBezierGrid, assemble_bezier_chain,
    subcurve_bezier,
};
use super::{MAX_DEGREE, finite, invalid, valid_weight};
use occt_core::{Curve3d, KernelResult, NurbsCurveData, NurbsSurfaceData, Surface};
use occt_math::{Point3, Vec3};

pub(super) mod breaks;

/// Exact rational 3D lift for both single-span and multi-span clamped NURBS surfaces
/// and UV curves, reusing the face's cached [`SurfaceBezierGrid`].
pub(super) fn exact_multispan(
    grid: &SurfaceBezierGrid,
    data: &NurbsSurfaceData,
    uv_data: &NurbsCurveData,
    eps: f64,
) -> KernelResult<NurbsCurveData> {
    let uv_norm = normalize_uv(uv_data);
    let weight_scale = uv_norm.weights.iter().copied().fold(0.0_f64, f64::max);
    if !valid_weight(weight_scale) {
        return Err(invalid("trim UV curve weights must be finite and positive"));
    }
    let degree = (grid.deg_u + grid.deg_v) * uv_norm.degree;
    if grid.is_single_span() && uv_norm.control_points.len() == uv_norm.degree + 1 {
        let patch = grid.patch(0, 0);
        let sub = subcurve_bezier(&uv_norm, 0.0, 1.0, weight_scale)?;
        if let Some(border) = full_border_patch(patch, &sub) {
            return assemble_bezier_chain(&[border], eps);
        }
        if degree > MAX_DEGREE {
            return Err(invalid(
                "exact solid trim composition exceeds maximum degree 25",
            ));
        }
        let lifted = compose_patch(patch, &sub, degree)
            .ok_or_else(|| invalid("exact solid trim composition failed"))?;
        return assemble_bezier_chain(&[lifted], eps);
    }

    let cuts = breaks::parameters(data, &uv_norm)?;
    if cuts.len() < 2 {
        return Err(invalid("trim UV curve has no active parameter span"));
    }
    let mut sub_spans: Vec<(&BezierPatch, HCurve)> = Vec::with_capacity(cuts.len() - 1);
    for pair in cuts.windows(2) {
        let (a, b) = (pair[0], pair[1]);
        if b - a <= KNOT_TOL {
            continue;
        }
        let raw_sub = subcurve_bezier(&uv_norm, a, b, weight_scale)?;
        collect_contained_subspans(grid, raw_sub, 0, &mut sub_spans)?;
    }
    if sub_spans.is_empty() {
        return Err(invalid("trim UV curve produced zero lifted spans"));
    }

    // Use the exact degree-deg_u/deg_v border shortcut only when every sub-span
    // qualifies so homogeneous weights match uniformly across all junctions.
    let mut lifted = Vec::with_capacity(sub_spans.len());
    let border_attempt: Option<Vec<HCurve>> = sub_spans
        .iter()
        .map(|(patch, sub)| full_border_patch(patch, sub))
        .collect();
    if let Some(borders) = border_attempt {
        lifted = borders;
    } else {
        if degree > MAX_DEGREE {
            return Err(invalid(
                "multi-span solid trim composition exceeds maximum degree 25",
            ));
        }
        for (patch, sub) in &sub_spans {
            let curve = compose_patch(patch, sub, degree)
                .ok_or_else(|| invalid("multi-span exact trim composition failed"))?;
            lifted.push(curve);
        }
    }

    let max_degree = lifted.iter().map(|c| c.degree).max().unwrap_or(0);
    if max_degree > MAX_DEGREE {
        return Err(invalid("assembled lifted trim exceeds maximum degree 25"));
    }
    for seg in &mut lifted {
        seg.elevate_to(max_degree);
    }
    assemble_bezier_chain(&lifted, eps)
}

fn normalize_uv(data: &NurbsCurveData) -> NurbsCurveData {
    let mut out = data.clone();
    let start = out.knots[0];
    let end = out.knots[out.knots.len() - 1];
    let span = end - start;
    out.knots.iter_mut().for_each(|t| *t = (*t - start) / span);
    out
}

fn clamp_to_patch(sub: &mut HCurve, patch: &BezierPatch) -> bool {
    let mut inside = true;
    for hp in sub.as_mut_slice() {
        if !hp.is_valid() {
            return false;
        }
        let inv = 1.0 / hp.w;
        let mut x = hp.v.x * inv;
        let mut y = hp.v.y * inv;
        if x < patch.u[0] && patch.u[0] - x <= KNOT_TOL {
            x = patch.u[0];
        }
        if x > patch.u[1] && x - patch.u[1] <= KNOT_TOL {
            x = patch.u[1];
        }
        if y < patch.v[0] && patch.v[0] - y <= KNOT_TOL {
            y = patch.v[0];
        }
        if y > patch.v[1] && y - patch.v[1] <= KNOT_TOL {
            y = patch.v[1];
        }
        if x < patch.u[0] || x > patch.u[1] || y < patch.v[0] || y > patch.v[1] {
            inside = false;
        } else {
            hp.v.x = x * hp.w;
            hp.v.y = y * hp.w;
            hp.v.z = 0.0;
        }
    }
    inside
}

fn collect_contained_subspans<'a>(
    grid: &'a SurfaceBezierGrid,
    mut sub: HCurve,
    depth: u8,
    out: &mut Vec<(&'a BezierPatch, HCurve)>,
) -> KernelResult<()> {
    let mid_t = sub.start.midpoint(sub.end);
    let mid_pt = sub
        .eval_point(mid_t)
        .ok_or_else(|| invalid("cannot evaluate UV subcurve midpoint"))?;
    let (su, sv) = grid.span_for(mid_pt.x, mid_pt.y);
    let patch = grid.patch(su, sv);
    if clamp_to_patch(&mut sub, patch) {
        out.push((patch, sub));
        return Ok(());
    }
    // Near-tangent curves can have an interior control point slightly outside
    // the active patch even when the curve itself never crosses the knot line.
    if depth < 16 && sub.end - sub.start > 2.0 * KNOT_TOL {
        let (left, right) = sub.split_half();
        if left.end - left.start > KNOT_TOL && right.end - right.start > KNOT_TOL {
            collect_contained_subspans(grid, left, depth + 1, out)?;
            collect_contained_subspans(grid, right, depth + 1, out)?;
            return Ok(());
        }
    }
    // Fall back to direct algebraic composition if bisection hit depth/knot limit.
    out.push((patch, sub));
    Ok(())
}

fn full_border_patch(patch: &BezierPatch, uv: &HCurve) -> Option<HCurve> {
    if uv.degree != 1
        || (uv.poles[0].w - uv.poles[1].w).abs() > 1e-14 * uv.poles[0].w.max(uv.poles[1].w)
    {
        return None;
    }
    let p = uv.poles[0].project()?;
    let q = uv.poles[1].project()?;
    let dir = |a: f64, b: f64, [lo, hi]: [f64; 2]| {
        if (a - lo).abs() <= KNOT_TOL && (b - hi).abs() <= KNOT_TOL {
            Some(false)
        } else if (b - lo).abs() <= KNOT_TOL && (a - hi).abs() <= KNOT_TOL {
            Some(true)
        } else {
            None
        }
    };
    let side = |a: f64, b: f64, [lo, hi]: [f64; 2], last: usize| {
        if (a - b).abs() > KNOT_TOL {
            None
        } else if (a - lo).abs() <= KNOT_TOL {
            Some(0)
        } else if (a - hi).abs() <= KNOT_TOL {
            Some(last)
        } else {
            None
        }
    };
    let mut poles = [HPoint::default(); MAX_DEGREE + 1];
    let (degree, reverse) = if let (Some(rev), Some(vj)) =
        (dir(p.x, q.x, patch.u), side(p.y, q.y, patch.v, patch.deg_v))
    {
        for (i, slot) in poles.iter_mut().enumerate().take(patch.deg_u + 1) {
            *slot = patch.pole(i, vj);
        }
        (patch.deg_u, rev)
    } else {
        let rev = dir(p.y, q.y, patch.v)?;
        let ui = side(p.x, q.x, patch.u, patch.deg_u)?;
        for (j, slot) in poles.iter_mut().enumerate().take(patch.deg_v + 1) {
            *slot = patch.pole(ui, j);
        }
        (patch.deg_v, rev)
    };
    if reverse {
        poles[..=degree].reverse();
    }
    Some(HCurve {
        degree,
        start: uv.start,
        end: uv.end,
        poles,
    })
}

pub(super) fn curve(
    data: &NurbsSurfaceData,
    surface: &impl Surface,
    uv_data: &NurbsCurveData,
    uv: &impl Curve3d,
) -> KernelResult<NurbsCurveData> {
    if let Some(spatial) = exact_curve(data, surface, uv_data) {
        return Ok(spatial);
    }
    approximate(surface, uv, &breaks::parameters(data, uv_data)?)
}

/// Exact on a single-span surface and parameter curve.
pub(super) fn exact_curve(
    data: &NurbsSurfaceData,
    surface: &impl Surface,
    uv_data: &NurbsCurveData,
) -> Option<NurbsCurveData> {
    if data.control_grid.len() != data.degree_u + 1
        || data.control_grid[0].len() != data.degree_v + 1
        || uv_data.control_points.len() != uv_data.degree + 1
    {
        return None;
    }
    if let Some(border) = full_border(data, surface, uv_data) {
        return Some(border);
    }
    let degree = (data.degree_u + data.degree_v) * uv_data.degree;
    (degree <= MAX_DEGREE)
        .then(|| compose(surface, data, uv_data, degree))
        .flatten()
}

// A degree-one pcurve that traverses a complete clamped patch border is
// already a reparameterization of one row or column of the control net.
fn full_border(
    data: &NurbsSurfaceData,
    surface: &impl Surface,
    uv: &NurbsCurveData,
) -> Option<NurbsCurveData> {
    if uv.degree != 1 || uv.weights[0] != uv.weights[1] {
        return None;
    }
    let (p, q) = (uv.control_points[0], uv.control_points[1]);
    let domain = surface.domain();
    let direction = |a: f64, b: f64, range: occt_core::ParamRange| {
        if (a, b) == (range.start, range.end) {
            Some(false)
        } else if (b, a) == (range.start, range.end) {
            Some(true)
        } else {
            None
        }
    };
    let side = |a: f64, b: f64, range: occt_core::ParamRange, last: usize| {
        if a != b {
            None
        } else if a == range.start {
            Some(0)
        } else if a == range.end {
            Some(last)
        } else {
            None
        }
    };
    let (degree, reverse, mut poles, mut weights) = if let (Some(reverse), Some(v)) = (
        direction(p.x, q.x, domain.u),
        side(p.y, q.y, domain.v, data.degree_v),
    ) {
        (
            data.degree_u,
            reverse,
            data.control_grid.iter().map(|row| row[v]).collect(),
            data.weights.iter().map(|row| row[v]).collect(),
        )
    } else {
        let reverse = direction(p.y, q.y, domain.v)?;
        let u = side(p.x, q.x, domain.u, data.degree_u)?;
        (
            data.degree_v,
            reverse,
            data.control_grid[u].clone(),
            data.weights[u].clone(),
        )
    };
    if reverse {
        poles.reverse();
        weights.reverse();
    }
    let knots = [uv.knots[0], uv.knots[3]]
        .into_iter()
        .flat_map(|t| std::iter::repeat_n(t, degree + 1))
        .collect();
    Some(NurbsCurveData {
        degree,
        knots,
        control_points: poles,
        weights,
    })
}

const BINOMIAL: [[f64; MAX_DEGREE + 1]; MAX_DEGREE + 1] = {
    let mut table = [[0.0; MAX_DEGREE + 1]; MAX_DEGREE + 1];
    let mut n = 0;
    while n <= MAX_DEGREE {
        table[n][0] = 1.0;
        table[n][n] = 1.0;
        let mut k = 1;
        while k < n {
            table[n][k] = table[n - 1][k - 1] + table[n - 1][k];
            k += 1;
        }
        n += 1;
    }
    table
};

pub(super) fn binomial(degree: usize, index: usize) -> f64 {
    BINOMIAL[degree][index]
}

// The product of Bernstein coefficients of degree M and N is again in
// Bernstein form, with degree M+N. Working in this basis keeps all factors
// non-negative when the UV controls are within the surface domain.
fn multiply(left: &[f64], right: &[f64]) -> Vec<f64> {
    let m = left.len() - 1;
    let n = right.len() - 1;
    let mut result = vec![0.0; m + n + 1];
    for (i, (&a, &factor_a)) in left.iter().zip(&BINOMIAL[m]).enumerate() {
        let a = a * factor_a;
        for ((value, &b), &factor_b) in result[i..].iter_mut().zip(right).zip(&BINOMIAL[n]) {
            *value += a * b * factor_b;
        }
    }
    for (value, &factor) in result.iter_mut().zip(&BINOMIAL[m + n]) {
        *value /= factor;
    }
    result
}

fn homogeneous_basis(axis: &[[f64; 2]], degree: usize) -> Vec<Vec<f64>> {
    let [low, high] = [0, 1].map(|j| axis.iter().map(|c| c[j]).collect::<Vec<_>>());
    let mut basis = vec![vec![1.0]];
    for n in 1..=degree {
        let mut next = vec![Vec::new(); n + 1];
        for (i, previous) in basis.iter().enumerate() {
            let up = multiply(previous, &high);
            let mut down = multiply(previous, &low);
            if i > 0 {
                for (x, y) in down.iter_mut().zip(&next[i]) {
                    *x += y;
                }
            }
            next[i] = down;
            next[i + 1] = up;
        }
        basis = next;
    }
    basis
}

#[derive(Clone, Copy)]
struct Poly {
    len: usize,
    data: [f64; MAX_DEGREE + 1],
}

impl Poly {
    fn from_slice(slice: &[f64]) -> Self {
        let mut data = [0.0; MAX_DEGREE + 1];
        data[..slice.len()].copy_from_slice(slice);
        Self {
            len: slice.len(),
            data,
        }
    }

    fn multiply_unnormalized(self, other: Self) -> Self {
        let m = self.len - 1;
        let n = other.len - 1;
        let out_len = m + n + 1;
        let mut data = [0.0; MAX_DEGREE + 1];
        let bm = &BINOMIAL[m];
        let bn = &BINOMIAL[n];
        for i in 0..=m {
            let a = self.data[i] * bm[i];
            for j in 0..=n {
                data[i + j] += a * other.data[j] * bn[j];
            }
        }
        Self { len: out_len, data }
    }

    fn multiply(self, other: Self) -> Self {
        let mut prod = self.multiply_unnormalized(other);
        let bout = &BINOMIAL[prod.len - 1];
        for (value, &factor) in prod.data[..prod.len].iter_mut().zip(&bout[..prod.len]) {
            *value /= factor;
        }
        prod
    }
}

fn homogeneous_basis_stack(low: Poly, high: Poly, degree: usize) -> [Poly; MAX_DEGREE + 1] {
    let mut basis = [Poly {
        len: 1,
        data: [0.0; MAX_DEGREE + 1],
    }; MAX_DEGREE + 1];
    basis[0].data[0] = 1.0;
    for n in 1..=degree {
        let mut next = [Poly {
            len: 0,
            data: [0.0; MAX_DEGREE + 1],
        }; MAX_DEGREE + 1];
        for (i, &previous) in basis[..n].iter().enumerate() {
            let up = previous.multiply(high);
            let mut down = previous.multiply(low);
            if i > 0 {
                for (x, &y) in down.data[..down.len]
                    .iter_mut()
                    .zip(&next[i].data[..next[i].len])
                {
                    *x += y;
                }
            }
            next[i] = down;
            next[i + 1] = up;
        }
        basis[..=n].copy_from_slice(&next[..=n]);
    }
    basis
}

fn compose_patch(patch: &BezierPatch, curve: &HCurve, degree: usize) -> Option<HCurve> {
    if degree > MAX_DEGREE {
        return None;
    }
    let du_len = patch.u[1] - patch.u[0];
    let dv_len = patch.v[1] - patch.v[0];
    let c_len = curve.degree + 1;
    let mut u_lo = [0.0; MAX_DEGREE + 1];
    let mut u_hi = [0.0; MAX_DEGREE + 1];
    let mut v_lo = [0.0; MAX_DEGREE + 1];
    let mut v_hi = [0.0; MAX_DEGREE + 1];
    for i in 0..c_len {
        let hp = curve.poles[i];
        u_lo[i] = (patch.u[1] * hp.w - hp.v.x) / du_len;
        u_hi[i] = (hp.v.x - patch.u[0] * hp.w) / du_len;
        v_lo[i] = (patch.v[1] * hp.w - hp.v.y) / dv_len;
        v_hi[i] = (hp.v.y - patch.v[0] * hp.w) / dv_len;
    }
    let u_basis = homogeneous_basis_stack(
        Poly::from_slice(&u_lo[..c_len]),
        Poly::from_slice(&u_hi[..c_len]),
        patch.deg_u,
    );
    let v_basis = homogeneous_basis_stack(
        Poly::from_slice(&v_lo[..c_len]),
        Poly::from_slice(&v_hi[..c_len]),
        patch.deg_v,
    );
    // Separable tensor-product contraction: contract along V once per U row,
    // then multiply by bu[i] and divide by BINOMIAL[degree] a single time.
    let v_len = v_basis[0].len;
    let u_len = u_basis[0].len;
    let bu_binom = &BINOMIAL[u_len - 1];
    let bv_binom = &BINOMIAL[v_len - 1];
    let mut poles = [HPoint::default(); MAX_DEGREE + 1];
    let mut row = [HPoint::default(); MAX_DEGREE + 1];
    for (i, &bu) in u_basis[..=patch.deg_u].iter().enumerate() {
        row[..v_len].fill(HPoint::default());
        for (j, &bv) in v_basis[..=patch.deg_v].iter().enumerate() {
            let hp = patch.pole(i, j);
            for (r, &coeff) in row[..v_len].iter_mut().zip(&bv.data[..v_len]) {
                r.v = r.v + hp.v * coeff;
                r.w += hp.w * coeff;
            }
        }
        for (a_idx, (&bu_val, &ba)) in bu.data[..u_len].iter().zip(&bu_binom[..u_len]).enumerate() {
            let a = bu_val * ba;
            for (b_idx, (&rv, &bb)) in row[..v_len].iter().zip(&bv_binom[..v_len]).enumerate() {
                let s = a * bb;
                poles[a_idx + b_idx].v = poles[a_idx + b_idx].v + rv.v * s;
                poles[a_idx + b_idx].w += rv.w * s;
            }
        }
    }
    let bout = &BINOMIAL[degree];
    for (hp, &factor) in poles[..=degree].iter_mut().zip(&bout[..=degree]) {
        hp.v = hp.v / factor;
        hp.w /= factor;
    }
    poles[..=degree]
        .iter()
        .all(|p| p.is_valid())
        .then_some(HCurve {
            degree,
            start: curve.start,
            end: curve.end,
            poles,
        })
}

fn compose(
    surface: &impl Surface,
    data: &NurbsSurfaceData,
    curve: &NurbsCurveData,
    degree: usize,
) -> Option<NurbsCurveData> {
    let domain = surface.domain();
    let max = curve.weights.iter().copied().fold(0.0, f64::max);
    let axis = |coordinate: fn(&Point3) -> f64, lo: f64, hi: f64| {
        curve
            .control_points
            .iter()
            .zip(&curve.weights)
            .map(|(p, w)| {
                let t = (coordinate(p) - lo) / (hi - lo);
                let w = w / max;
                [(1.0 - t) * w, t * w]
            })
            .collect::<Vec<_>>()
    };
    let u = homogeneous_basis(&axis(|p| p.x, domain.u.start, domain.u.end), data.degree_u);
    let v = homogeneous_basis(&axis(|p| p.y, domain.v.start, domain.v.end), data.degree_v);
    let mut coords = vec![Vec3::ZERO; degree + 1];
    let mut weights = vec![0.0; degree + 1];
    for (i, bu) in u.iter().enumerate() {
        for (j, bv) in v.iter().enumerate() {
            let point = data.control_grid[i][j];
            let w = data.weights[i][j];
            for (k, coefficient) in multiply(bu, bv).into_iter().enumerate() {
                let value = w * coefficient;
                coords[k] = coords[k] + Vec3::new(point.x, point.y, point.z) * value;
                weights[k] += value;
            }
        }
    }
    // A global weight factor cancels in a rational curve.
    let scale = weights.iter().copied().fold(0.0, f64::max);
    let mut control_points = Vec::with_capacity(degree + 1);
    for (p, w) in coords.into_iter().zip(&mut weights) {
        let xyz = p / *w;
        let point = Point3::new(xyz.x, xyz.y, xyz.z);
        *w /= scale;
        if !finite(point) || !valid_weight(*w) {
            return None;
        }
        control_points.push(point);
    }
    let range = [curve.knots[0], curve.knots[curve.knots.len() - 1]];
    Some(NurbsCurveData {
        degree,
        knots: range
            .into_iter()
            .flat_map(|t| std::iter::repeat_n(t, degree + 1))
            .collect(),
        control_points,
        weights,
    })
}

// The UV curve remains the master representation. Fit a companion spatial
// spline on the same parameter range for STEP readers that require both.
fn approximate(
    surface: &impl Surface,
    uv: &impl Curve3d,
    breaks: &[f64],
) -> KernelResult<NurbsCurveData> {
    let point = |t| {
        let q = uv.point(t);
        surface.point(q.x, q.y)
    };
    let tangent = |t| {
        let q = uv.point(t);
        let d = uv.d1(t);
        let (u, v) = surface.d1(q.x, q.y);
        u * d.x + v * d.y
    };
    let start = uv.domain().start;
    let mut spline = NurbsCurveData {
        degree: 3,
        knots: vec![start; 4],
        control_points: vec![point(start)],
        weights: Vec::new(),
    };
    for range in breaks.windows(2) {
        let [a, b] = [range[0], range[1]];
        let width = b - a;
        // Separate all surface knot crossings first, then seed each smooth
        // interval before adaptive refinement.
        let probes = if width > 8e-11 { 8 } else { 1 };
        for i in 0..probes {
            let p = a + width * (i as f64 / probes as f64);
            let q = if i + 1 == probes {
                b
            } else {
                a + width * ((i + 1) as f64 / probes as f64)
            };
            fit_span(&point, &tangent, p, q, &mut spline, 0)?;
        }
    }
    spline.knots.push(uv.domain().end);
    spline.weights = vec![1.0; spline.control_points.len()];
    Ok(spline)
}

fn fit_span(
    point: &impl Fn(f64) -> Point3,
    tangent: &impl Fn(f64) -> Vec3,
    a: f64,
    b: f64,
    spline: &mut NurbsCurveData,
    depth: usize,
) -> KernelResult<()> {
    if spline.control_points.len() >= 12_000 || b - a <= 1e-12 {
        return Err(invalid(
            "spatial trim curve exceeded the refinement budget or has unresolved close knots",
        ));
    }
    let h = b - a;
    let p = point(a);
    let q = point(b);
    // For a C0 knot at an endpoint, use the derivative from the active span.
    let da = tangent(a + h * 1e-9) * (h / 3.0);
    let db = tangent(b - h * 1e-9) * (h / 3.0);
    let fit = [p, p + da, q - db, q];
    if fit.iter().any(|&p| !finite(p)) {
        return Err(invalid("cannot evaluate spatial trim curve"));
    }
    let good = (1..8).all(|i| {
        let t = i as f64 / 8.0;
        let s = 1.0 - t;
        let approx = p
            + (fit[1] - p) * (3.0 * s * s * t)
            + (fit[2] - p) * (3.0 * s * t * t)
            + (q - p) * (t * t * t);
        (point(a + h * t) - approx).norm_squared() <= 1e-16
    });
    if good {
        spline.control_points.extend_from_slice(&fit[1..]);
        spline.knots.extend_from_slice(&[b; 3]);
    } else if depth < 23 {
        let m = a.midpoint(b);
        fit_span(point, tangent, a, m, spline, depth + 1)?;
        fit_span(point, tangent, m, b, spline, depth + 1)?;
    } else {
        return Err(invalid(
            "spatial trim curve could not reach the STEP tolerance",
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests;
