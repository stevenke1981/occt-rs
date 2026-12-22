//! Closest-point projection and analytic curve-surface intersection solvers
//! (`GeomAPI_ProjectPointOnCurve`, `GeomAPI_ProjectPointOnSurf`, `IntCurvesFace`).

use occt_core::{Curve3d, KernelError, KernelResult, Surface};
use occt_math::{Point3, Tolerance};

use crate::{Cylinder, Line3d, Plane, Sphere};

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
    let mut best_d2 = curve.point(best_t).distance_squared(target);

    for i in 1..=n {
        let t = range.lerp(i as f64 / n as f64);
        let d2 = curve.point(t).distance_squared(target);
        if d2 < best_d2 {
            best_t = t;
            best_d2 = d2;
        }
    }

    let mut best = refine_on_curve(curve, target, best_t, tol);
    // On a closed curve both ends are one point, so the coarse search cannot
    // tell them apart and the clamped iteration cannot cross: try both.
    if (best_t == range.start || best_t == range.end)
        && curve.point(range.start).distance(curve.point(range.end)) <= tol.confusion
    {
        let other = if best_t == range.start {
            range.end
        } else {
            range.start
        };
        let second = refine_on_curve(curve, target, other, tol);
        if second.2 < best.2 {
            best = second;
        }
    }
    Ok(best)
}

/// Damped Newton refinement of a curve projection starting at `seed`.
fn refine_on_curve(
    curve: &dyn Curve3d,
    target: Point3,
    seed: f64,
    tol: Tolerance,
) -> (f64, Point3, f64) {
    let range = curve.domain();
    let mut best_t = seed;
    let mut best_p = curve.point(seed);
    let mut best_d2 = best_p.distance_squared(target);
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
                    return (best_t, best_p, best_d2.sqrt());
                }
                break;
            }
            step *= 0.5;
        }
        if !accepted {
            break;
        }
    }

    (best_t, best_p, best_d2.sqrt())
}

/// Projects `target` onto `surface`, returning `(u, v, closest_point, distance)`.
///
/// Performs coarse UV sampling followed by clamped damped 2x2 Gauss-Newton refinement.
pub fn project_point_on_surface(
    surface: &dyn Surface,
    target: Point3,
    samples_u: usize,
    samples_v: usize,
    tol: Tolerance,
) -> KernelResult<(f64, f64, Point3, f64)> {
    if !target.is_finite() {
        return Err(KernelError::InvalidParameter {
            context: "project_point_on_surface",
            detail: "target point must be finite".to_owned(),
        });
    }
    let dom = surface.domain();
    let nu = samples_u.max(4);
    let nv = samples_v.max(4);

    let mut best_u = dom.u.start;
    let mut best_v = dom.v.start;
    let mut best_p = surface.point(best_u, best_v);
    let mut best_d2 = best_p.distance_squared(target);

    for j in 0..=nv {
        let v = dom.v.lerp(j as f64 / nv as f64);
        for i in 0..=nu {
            let u = dom.u.lerp(i as f64 / nu as f64);
            let p = surface.point(u, v);
            let d2 = p.distance_squared(target);
            if d2 < best_d2 {
                best_u = u;
                best_v = v;
                best_p = p;
                best_d2 = d2;
            }
        }
    }

    let (mut u, mut v) = (best_u, best_v);
    for _ in 0..MAX_NEWTON_ITERS {
        let p = surface.point(u, v);
        let (du, dv) = surface.d1(u, v);
        let r = p - target;
        let cur_d2 = r.norm_squared();
        let g0 = r.dot(du);
        let g1 = r.dot(dv);
        let grad_scale = du.norm().max(dv.norm()).max(1.0);
        if g0.abs().max(g1.abs()) <= tol.confusion * grad_scale {
            best_u = u;
            best_v = v;
            best_p = p;
            best_d2 = cur_d2;
            break;
        }
        let h00 = du.dot(du);
        let h01 = du.dot(dv);
        let h11 = dv.dot(dv);
        let det = h00 * h11 - h01 * h01;
        if det.abs() <= 1e-18 {
            break;
        }
        let step_u = -(h11 * g0 - h01 * g1) / det;
        let step_v = -(h00 * g1 - h01 * g0) / det;

        let mut alpha = 1.0;
        let mut accepted = false;
        for _ in 0..8 {
            let cu = dom.u.clamp(u + alpha * step_u);
            let cv = dom.v.clamp(v + alpha * step_v);
            let cp = surface.point(cu, cv);
            let cd2 = cp.distance_squared(target);
            if cd2 <= cur_d2 + 1e-15 {
                let delta = (cu - u).abs().max((cv - v).abs());
                u = cu;
                v = cv;
                if cd2 < best_d2 {
                    best_u = cu;
                    best_v = cv;
                    best_p = cp;
                    best_d2 = cd2;
                }
                accepted = true;
                if delta <= tol.parametric {
                    return Ok((best_u, best_v, best_p, best_d2.sqrt()));
                }
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            break;
        }
    }

    Ok((best_u, best_v, best_p, best_d2.sqrt()))
}

/// Intersects an infinite line with an infinite plane, returning `(t, u, v, point)`.
#[must_use]
pub fn intersect_line_plane(
    line: &Line3d,
    plane: &Plane,
    tol: Tolerance,
) -> Option<(f64, f64, f64, Point3)> {
    let n = plane.frame().z_dir.as_vec();
    let denom = line.dir().as_vec().dot(n);
    if denom.abs() <= tol.angular {
        return None;
    }
    let t = (plane.frame().origin - line.origin()).dot(n) / denom;
    let p = line.point(t);
    let (u, v, _) = plane.frame().to_local_coords(p);
    Some((t, u, v, p))
}

/// Intersects an infinite line with a full sphere, returning sorted `(t, point)` hits.
#[must_use]
pub fn intersect_line_sphere(line: &Line3d, sphere: &Sphere, tol: Tolerance) -> Vec<(f64, Point3)> {
    let oc = line.origin() - sphere.frame().origin;
    let d = line.dir().as_vec();
    let b = oc.dot(d);
    let r = sphere.radius();
    let c = oc.norm_squared() - r * r;
    let disc = b * b - c;
    if disc < -tol.confusion {
        return Vec::new();
    }
    if disc <= tol.confusion {
        let t = -b;
        return vec![(t, line.point(t))];
    }
    let root = disc.sqrt();
    let t0 = -b - root;
    let t1 = -b + root;
    vec![(t0, line.point(t0)), (t1, line.point(t1))]
}

/// Intersects an infinite line with an infinite cylinder, returning sorted `(t, point)` hits.
#[must_use]
pub fn intersect_line_cylinder(
    line: &Line3d,
    cylinder: &Cylinder,
    tol: Tolerance,
) -> Vec<(f64, Point3)> {
    let frame = cylinder.frame();
    let (ox, oy, _) = frame.to_local_coords(line.origin());
    let d = line.dir().as_vec();
    let dx = d.dot(frame.x_dir.as_vec());
    let dy = d.dot(frame.y_dir.as_vec());
    let a = dx * dx + dy * dy;
    if a <= tol.angular {
        return Vec::new();
    }
    let b = ox * dx + oy * dy;
    let r = cylinder.radius();
    let c = ox * ox + oy * oy - r * r;
    let disc = b * b - a * c;
    if disc < -tol.confusion {
        return Vec::new();
    }
    if disc <= tol.confusion {
        let t = -b / a;
        return vec![(t, line.point(t))];
    }
    let root = disc.sqrt();
    let t0 = (-b - root) / a;
    let t1 = (-b + root) / a;
    vec![(t0, line.point(t0)), (t1, line.point(t1))]
}
