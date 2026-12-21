use super::{MAX_DEGREE, finite, invalid, valid_weight};
use occt_core::{Curve3d, KernelResult, NurbsCurveData, NurbsSurfaceData, Surface};
use occt_math::{Point3, Vec3};

mod breaks;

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
mod tests {
    use super::*;
    use occt_core::{RawNurbsCurve3d, RawNurbsSurface};

    fn data() -> (NurbsSurfaceData, NurbsCurveData) {
        let knots = [0.; 4].into_iter().chain([1.; 4]).collect::<Vec<_>>();
        let surface = NurbsSurfaceData {
            degree_u: 3,
            degree_v: 3,
            knots_u: knots.clone(),
            knots_v: knots.clone(),
            control_grid: (0..4)
                .map(|u| {
                    (0..4)
                        .map(|v| {
                            Point3::new(f64::from(u), f64::from(v), f64::from(u * (v - 1)) / 3.0)
                        })
                        .collect()
                })
                .collect(),
            weights: (0..4)
                .map(|u| (0..4).map(|v| 0.4 + f64::from(u + v) / 3.0).collect())
                .collect(),
        };
        let uv = NurbsCurveData {
            degree: 3,
            knots,
            control_points: vec![
                Point3::new(0.9, 0.1, 0.0),
                Point3::new(0.8, 0.9, 0.0),
                Point3::new(0.2, 0.8, 0.0),
                Point3::new(0.1, 0.4, 0.0),
            ],
            weights: vec![0.2, 2.0, 0.8, 3.0],
        };
        (surface, uv)
    }

    #[test]
    fn lifts_rational_uv_curve_exactly() {
        let (data, uv_data) = data();
        let surface = RawNurbsSurface::try_new(data.clone()).expect("surface");
        let uv = RawNurbsCurve3d::try_new(uv_data.clone()).expect("curve");
        let spatial_data = curve(&data, &surface, &uv_data, &uv).expect("lift");
        assert_eq!(spatial_data.degree, 18);
        let spatial = RawNurbsCurve3d::try_new(spatial_data).expect("lifted curve");
        for n in 0..=300 {
            let t = f64::from(n) / 300.0;
            let q = uv.point(t);
            assert!((spatial.point(t) - surface.point(q.x, q.y)).norm() < 1e-13);
        }
    }

    #[test]
    fn spatial_trim_cannot_skip_a_narrow_surface_knot_span() {
        let data = NurbsSurfaceData {
            degree_u: 1,
            degree_v: 1,
            knots_u: vec![0.0, 0.0, 0.4, 0.401, 0.402, 1.0, 1.0],
            knots_v: vec![0.0, 0.0, 1.0, 1.0],
            control_grid: [0.0, 0.4, 0.401, 0.402, 1.0]
                .into_iter()
                .enumerate()
                .map(|(i, x)| {
                    [0.0, 1.0]
                        .map(|y| Point3::new(x, y, if i == 2 { 1.0 } else { 0.0 }))
                        .to_vec()
                })
                .collect(),
            weights: vec![vec![1.0; 2]; 5],
        };
        let uv_data = NurbsCurveData {
            degree: 1,
            knots: vec![0.0, 0.0, 0.65, 1.0, 1.0],
            control_points: [0.0, 0.65, 1.0].map(|u| Point3::new(u, 0.5, 0.0)).to_vec(),
            weights: vec![1.0; 3],
        };
        let surface = RawNurbsSurface::try_new(data.clone()).expect("surface");
        let uv = RawNurbsCurve3d::try_new(uv_data.clone()).expect("curve");
        let spatial_data = curve(&data, &surface, &uv_data, &uv).expect("lift");
        let spatial = RawNurbsCurve3d::try_new(spatial_data).expect("lifted curve");
        assert!((spatial.point(0.401).z - 1.0).abs() < 1e-8);
        for i in 0..=100 {
            let t = 0.399 + 0.004 * f64::from(i) / 100.0;
            let q = uv.point(t);
            assert!(
                (spatial.point(t) - surface.point(q.x, q.y)).norm() < 1e-8,
                "{t}"
            );
        }
    }

    #[test]
    #[ignore = "local release timing"]
    fn bench_exact_lift() {
        use std::hint::black_box;
        use std::time::Instant;
        let (data, uv) = data();
        let surface = RawNurbsSurface::try_new(data.clone()).expect("surface");
        let mut timings = Vec::new();
        for _ in 0..9 {
            let start = Instant::now();
            for _ in 0..10_000 {
                let _ = black_box(compose(
                    black_box(&surface),
                    black_box(&data),
                    black_box(&uv),
                    18,
                ));
            }
            timings.push(start.elapsed().as_secs_f64() * 1000.0);
        }
        timings.sort_by(f64::total_cmp);
        println!(
            "exact lift, 10,000 curves × 9 batches, median ms {:.3}, {:?}",
            timings[4], timings
        );
    }
}
