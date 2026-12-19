//! Closest-point projection solvers (`GeomAPI_ProjectPointOnCurve`).

use occt_core::{Curve3d, KernelError, KernelResult};
use occt_math::{Point3, Tolerance};

const MAX_NEWTON_ITERS: usize = 32;

/// Projects `target` onto `curve`, returning `(t, closest_point, distance)`.
///
/// Performs coarse uniform sampling followed by clamped damped Newton-Raphson refinement.
pub fn project_point_on_curve(
    curve: &dyn Curve3d,
    target: Point3,
    samples: usize,
    tol: Tolerance,
) -> KernelResult<(f64, Point3, f64)> {
    if !target.is_finite() {
        return Err(KernelError::InvalidParameter {
            context: "project_point_on_curve",
            detail: "target point must be finite".to_owned(),
        });
    }
    let range = curve.domain();
    let n = samples.max(8);

    let mut best_t = range.start;
    let mut best_p = curve.point(best_t);
    let mut best_d2 = best_p.distance_squared(target);

    for i in 1..=n {
        let t = range.lerp(i as f64 / n as f64);
        let p = curve.point(t);
        let d2 = p.distance_squared(target);
        if d2 < best_d2 {
            best_t = t;
            best_p = p;
            best_d2 = d2;
        }
    }

    let mut t = best_t;
    for _ in 0..MAX_NEWTON_ITERS {
        let p = curve.point(t);
        let d1 = curve.d1(t);
        let d2 = curve.d2(t);
        let diff = p - target;
        let f = diff.dot(d1);
        let df = d1.dot(d1) + diff.dot(d2);

        if f.abs() <= tol.confusion * d1.norm().max(1.0) {
            best_t = t;
            best_p = p;
            best_d2 = diff.norm_squared();
            break;
        }
        if df.abs() <= 1e-15 {
            break;
        }

        let mut step = -f / df;
        let mut accepted = false;
        let cur_d2 = diff.norm_squared();
        for _ in 0..8 {
            let candidate_t = range.clamp(t + step);
            let cand_p = curve.point(candidate_t);
            let cand_d2 = cand_p.distance_squared(target);
            if cand_d2 <= cur_d2 + 1e-15 {
                let dt = (candidate_t - t).abs();
                t = candidate_t;
                if cand_d2 < best_d2 {
                    best_t = candidate_t;
                    best_p = cand_p;
                    best_d2 = cand_d2;
                }
                accepted = true;
                if dt <= tol.parametric {
                    return Ok((best_t, best_p, best_d2.sqrt()));
                }
                break;
            }
            step *= 0.5;
        }
        if !accepted {
            break;
        }
    }

    Ok((best_t, best_p, best_d2.sqrt()))
}
