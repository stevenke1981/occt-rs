//! Curve interpolation (`GeomAPI_Interpolate`), uniform arc-length discretization
//! (`GCPnts_UniformAbscissa`), and curve-curve minimum distance (`Extrema_ExtCC`).

use occt_core::{Curve3d, KernelError, KernelResult, eval_basis_ders, find_knot_span};
use occt_math::{Point3, Tolerance};

use crate::BSplineCurve3d;

/// Interpolates a sequence of 3D points with a clamped chord-length B-spline curve
/// (`GeomAPI_Interpolate`), using degree `min(3, points.len() - 1)`.
pub fn interpolate_bspline_curve(points: &[Point3]) -> KernelResult<BSplineCurve3d> {
    let count = points.len();
    if count < 2 {
        return Err(KernelError::InvalidParameter {
            context: "interpolate_bspline_curve",
            detail: "at least 2 interpolation points are required".to_owned(),
        });
    }
    if points.iter().any(|p| !p.is_finite()) {
        return Err(KernelError::InvalidParameter {
            context: "interpolate_bspline_curve",
            detail: "interpolation points must be finite".to_owned(),
        });
    }
    let p = 3usize.min(count - 1);
    let mut params = Vec::with_capacity(count);
    params.push(0.0_f64);
    let mut total = 0.0_f64;
    for w in points.windows(2) {
        let d = w[0].distance(w[1]);
        if d <= Tolerance::STANDARD.confusion {
            return Err(KernelError::DegenerateGeometry {
                context: "interpolate_bspline_curve(duplicate consecutive points)",
            });
        }
        total += d;
        params.push(total);
    }
    for t in &mut params {
        *t /= total;
    }
    params[count - 1] = 1.0;

    // de Boor knot averaging for interior knots.
    let mut knots = Vec::with_capacity(count + p + 1);
    knots.extend(std::iter::repeat_n(0.0, p + 1));
    let n_interior = count - p - 1;
    for j in 1..=n_interior {
        let avg: f64 = params[j..j + p].iter().sum::<f64>() / p as f64;
        knots.push(avg);
    }
    knots.extend(std::iter::repeat_n(1.0, p + 1));

    // Assemble collocation matrix A[row][col] = N_{col,p}(params[row]).
    let mut mat = vec![vec![0.0_f64; count]; count];
    for (row, &t) in params.iter().enumerate() {
        let span = find_knot_span(count, p, t, &knots);
        let basis = eval_basis_ders(span, t, p, 0, &knots);
        for (j, &val) in basis[0].iter().enumerate().take(p + 1) {
            let col = span - p + j;
            mat[row][col] = val;
        }
    }

    let rhs_x: Vec<f64> = points.iter().map(|pt| pt.x).collect();
    let rhs_y: Vec<f64> = points.iter().map(|pt| pt.y).collect();
    let rhs_z: Vec<f64> = points.iter().map(|pt| pt.z).collect();
    let xs = solve_linear_system(&mat, &rhs_x)?;
    let ys = solve_linear_system(&mat, &rhs_y)?;
    let zs = solve_linear_system(&mat, &rhs_z)?;

    let cps: Vec<Point3> = (0..count)
        .map(|i| Point3::new(xs[i], ys[i], zs[i]))
        .collect();
    BSplineCurve3d::new(p, knots, cps, vec![1.0; count])
}

/// Computes `segments + 1` parameters spaced uniformly by arc length along `curve`
/// (`GCPnts_UniformAbscissa`).
pub fn uniform_abscissa(curve: &dyn Curve3d, segments: usize) -> KernelResult<Vec<f64>> {
    if segments == 0 {
        return Err(KernelError::InvalidParameter {
            context: "uniform_abscissa",
            detail: "segments must be >= 1".to_owned(),
        });
    }
    let dom = curve.domain();
    let table_n = (segments * 16).max(128);
    let mut ts = Vec::with_capacity(table_n + 1);
    let mut lens = Vec::with_capacity(table_n + 1);
    ts.push(dom.start);
    lens.push(0.0_f64);
    let mut prev_s = curve.d1(dom.start).norm();
    let dt = dom.length() / table_n as f64;
    let mut acc = 0.0_f64;
    for i in 1..=table_n {
        let t = dom.start + i as f64 * dt;
        let cur_s = curve.d1(t).norm();
        acc += 0.5 * (prev_s + cur_s) * dt;
        ts.push(t);
        lens.push(acc);
        prev_s = cur_s;
    }
    if acc <= Tolerance::STANDARD.confusion {
        return Err(KernelError::DegenerateGeometry {
            context: "uniform_abscissa(zero arc length)",
        });
    }

    let mut out = Vec::with_capacity(segments + 1);
    out.push(dom.start);
    let mut cursor = 0usize;
    for k in 1..segments {
        let target = acc * (k as f64 / segments as f64);
        while cursor + 1 < table_n && lens[cursor + 1] < target {
            cursor += 1;
        }
        let span = (lens[cursor + 1] - lens[cursor]).max(1e-15);
        let alpha = ((target - lens[cursor]) / span).clamp(0.0, 1.0);
        out.push(ts[cursor] + (ts[cursor + 1] - ts[cursor]) * alpha);
    }
    out.push(dom.end);
    Ok(out)
}

/// Finds approximate closest points between two 3D curves (`Extrema_ExtCC`),
/// returning `(t1, t2, p1, p2, distance)`.
pub fn extrema_curve_curve(
    c1: &dyn Curve3d,
    c2: &dyn Curve3d,
    samples: usize,
    tol: Tolerance,
) -> KernelResult<(f64, f64, Point3, Point3, f64)> {
    let r1 = c1.domain();
    let r2 = c2.domain();
    let n = samples.max(8);

    let mut best_u = r1.start;
    let mut best_v = r2.start;
    let mut best_p1 = c1.point(best_u);
    let mut best_p2 = c2.point(best_v);
    let mut best_d2 = best_p1.distance_squared(best_p2);

    for i in 0..=n {
        let u = r1.lerp(i as f64 / n as f64);
        let p1 = c1.point(u);
        for j in 0..=n {
            let v = r2.lerp(j as f64 / n as f64);
            let p2 = c2.point(v);
            let d2 = p1.distance_squared(p2);
            if d2 < best_d2 {
                best_u = u;
                best_v = v;
                best_p1 = p1;
                best_p2 = p2;
                best_d2 = d2;
            }
        }
    }

    // Damped 2x2 Gauss-Newton refinement minimizing |(C1(u) - C2(v))|^2.
    let (mut u, mut v) = (best_u, best_v);
    for _ in 0..32 {
        let p1 = c1.point(u);
        let p2 = c2.point(v);
        let d1 = c1.d1(u);
        let d2 = -c2.d1(v);
        let r = p1 - p2;
        let cur_d2 = r.norm_squared();
        let g0 = r.dot(d1);
        let g1 = r.dot(d2);
        let scale = d1.norm().max(d2.norm()).max(1.0);
        if g0.abs().max(g1.abs()) <= tol.confusion * scale {
            best_u = u;
            best_v = v;
            best_p1 = p1;
            best_p2 = p2;
            best_d2 = cur_d2;
            break;
        }
        let h00 = d1.dot(d1);
        let h01 = d1.dot(d2);
        let h11 = d2.dot(d2);
        let det = h00 * h11 - h01 * h01;
        if det.abs() <= 1e-18 {
            break;
        }
        let su = -(h11 * g0 - h01 * g1) / det;
        let sv = -(h00 * g1 - h01 * g0) / det;
        let mut alpha = 1.0;
        let mut accepted = false;
        for _ in 0..8 {
            let cu = r1.clamp(u + alpha * su);
            let cv = r2.clamp(v + alpha * sv);
            let cp1 = c1.point(cu);
            let cp2 = c2.point(cv);
            let cd2 = cp1.distance_squared(cp2);
            if cd2 <= cur_d2 + 1e-15 {
                let delta = (cu - u).abs().max((cv - v).abs());
                u = cu;
                v = cv;
                if cd2 < best_d2 {
                    best_u = cu;
                    best_v = cv;
                    best_p1 = cp1;
                    best_p2 = cp2;
                    best_d2 = cd2;
                }
                accepted = true;
                if delta <= tol.parametric {
                    return Ok((best_u, best_v, best_p1, best_p2, best_d2.sqrt()));
                }
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            break;
        }
    }
    Ok((best_u, best_v, best_p1, best_p2, best_d2.sqrt()))
}

pub(crate) fn solve_linear_system(a: &[Vec<f64>], b: &[f64]) -> KernelResult<Vec<f64>> {
    let n = b.len();
    let mut m: Vec<Vec<f64>> = a.to_vec();
    let mut rhs: Vec<f64> = b.to_vec();

    for k in 0..n {
        let mut piv = k;
        let mut max_val = m[k][k].abs();
        for (i, row) in m.iter().enumerate().skip(k + 1) {
            if row[k].abs() > max_val {
                max_val = row[k].abs();
                piv = i;
            }
        }
        if max_val <= 1e-14 {
            return Err(KernelError::ConvergenceFailure {
                context: "interpolate_bspline_curve(singular system)",
                iterations: k,
            });
        }
        m.swap(k, piv);
        rhs.swap(k, piv);
        let pivot = m[k][k];
        let pivot_row = m[k][k..].to_vec();
        for i in (k + 1)..n {
            let factor = m[i][k] / pivot;
            for (dst, &src) in m[i][k..].iter_mut().zip(&pivot_row) {
                *dst -= factor * src;
            }
            rhs[i] -= factor * rhs[k];
        }
    }

    let mut x = vec![0.0_f64; n];
    for i in (0..n).rev() {
        let mut sum = rhs[i];
        for j in (i + 1)..n {
            sum -= m[i][j] * x[j];
        }
        x[i] = sum / m[i][i];
    }
    Ok(x)
}
