//! Damped Newton minimisation of the squared distance between two points that
//! move on a point, curve or surface within parameter bounds.

#![allow(clippy::needless_range_loop)] // small fixed-size linear algebra

use occt_math::{Point3, Vec3};

use super::cell::Geometry;

/// Position, first and second derivatives with respect to the free parameters.
struct Jet {
    p: Point3,
    d: [Vec3; 2],
    /// `uu`, `uv`, `vv`.
    dd: [Vec3; 3],
}

pub(super) fn dimension(g: &Geometry) -> usize {
    match g {
        Geometry::Point(_) => 0,
        Geometry::Curve { .. } => 1,
        Geometry::Surface { .. } => 2,
    }
}

/// Parameter limits; infinite for a free periodic direction.
pub(super) type Limits = [[f64; 2]; 2];

fn step_size(limit: [f64; 2]) -> f64 {
    let w = limit[1] - limit[0];
    if w.is_finite() {
        (1e-6 * w).max(1e-9)
    } else {
        1e-6
    }
}

fn jet(g: &Geometry, x: [f64; 2], limits: &Limits, second: bool) -> Jet {
    let zero = Vec3::ZERO;
    match g {
        Geometry::Point(p) => Jet {
            p: *p,
            d: [zero; 2],
            dd: [zero; 3],
        },
        Geometry::Curve { curve, .. } => Jet {
            p: curve.point(x[0]),
            d: [curve.d1(x[0]), zero],
            dd: [curve.d2(x[0]), zero, zero],
        },
        Geometry::Surface { surface, .. } => {
            let p = surface.point(x[0], x[1]);
            let (du, dv) = surface.d1(x[0], x[1]);
            let mut dd = [zero; 3];
            if second {
                let span = |k: usize| {
                    let h = step_size(limits[k]);
                    let lo = (x[k] - h).max(limits[k][0]);
                    let hi = (x[k] + h).min(limits[k][1]);
                    (lo, hi, (hi - lo).max(1e-300))
                };
                let (a, b, w) = span(0);
                let (p1, q1) = surface.d1(b, x[1]);
                let (p0, q0) = surface.d1(a, x[1]);
                dd[0] = (p1 - p0) / w;
                let mixed = (q1 - q0) / w;
                let (a, b, w) = span(1);
                let (p1, q1) = surface.d1(x[0], b);
                let (p0, q0) = surface.d1(x[0], a);
                dd[2] = (q1 - q0) / w;
                dd[1] = (mixed + (p1 - p0) / w) * 0.5;
            }
            Jet { p, d: [du, dv], dd }
        }
    }
}

/// Solves a system of at most four unknowns by elimination with pivoting.
fn solve4(mut a: [[f64; 4]; 4], mut b: [f64; 4], n: usize) -> Option<[f64; 4]> {
    for col in 0..n {
        let pivot = (col..n).max_by(|&i, &j| a[i][col].abs().total_cmp(&a[j][col].abs()))?;
        if a[pivot][col].abs() <= 1e-300 {
            return None;
        }
        a.swap(col, pivot);
        b.swap(col, pivot);
        for row in col + 1..n {
            let f = a[row][col] / a[col][col];
            for k in col..n {
                a[row][k] -= f * a[col][k];
            }
            b[row] -= f * b[col];
        }
    }
    let mut x = [0.0; 4];
    for row in (0..n).rev() {
        let mut s = b[row];
        for k in row + 1..n {
            s -= a[row][k] * x[k];
        }
        x[row] = s / a[row][row];
    }
    x[..n].iter().all(|v| v.is_finite()).then_some(x)
}

#[derive(Clone, Copy, Debug)]
pub(super) struct Solution {
    pub a: [f64; 2],
    pub b: [f64; 2],
    pub p: Point3,
    pub q: Point3,
    pub distance: f64,
}

/// Local minimum of `|A(a) - B(b)|` from the given start.
pub(super) fn minimise(
    a: (&Geometry, &Limits),
    b: (&Geometry, &Limits),
    start_a: [f64; 2],
    start_b: [f64; 2],
) -> Solution {
    let (na, nb) = (dimension(a.0), dimension(b.0));
    let n = na + nb;
    let mut x = [0.0; 4];
    let mut bounds = [[0.0; 2]; 4];
    x[..na].copy_from_slice(&start_a[..na]);
    x[na..n].copy_from_slice(&start_b[..nb]);
    bounds[..na].copy_from_slice(&a.1[..na]);
    bounds[na..n].copy_from_slice(&b.1[..nb]);
    for i in 0..n {
        x[i] = x[i].clamp(bounds[i][0], bounds[i][1]);
    }
    let split = |x: &[f64; 4]| {
        let mut u = [0.0; 2];
        let mut v = [0.0; 2];
        u[..na].copy_from_slice(&x[..na]);
        v[..nb].copy_from_slice(&x[na..n]);
        (u, v)
    };
    let eval = |x: &[f64; 4], second: bool| {
        let (u, v) = split(x);
        (jet(a.0, u, a.1, second), jet(b.0, v, b.1, second))
    };
    let square = |x: &[f64; 4]| {
        let (ja, jb) = eval(x, false);
        ja.p.distance_squared(jb.p)
    };
    let mut value = square(&x);
    let mut damping = 1e-9;
    for _ in 0..80 {
        if n == 0 || value <= 1e-30 {
            break;
        }
        let (ja, jb) = eval(&x, true);
        let r = ja.p - jb.p;
        let mut d = [Vec3::ZERO; 4];
        d[..na].copy_from_slice(&ja.d[..na]);
        for (slot, v) in d[na..n].iter_mut().zip(jb.d) {
            *slot = -v;
        }
        let mut h = [[0.0; 4]; 4];
        let mut g = [0.0; 4];
        for i in 0..n {
            g[i] = r.dot(d[i]);
            for j in 0..n {
                h[i][j] = d[i].dot(d[j]);
            }
        }
        for i in 0..na {
            for j in 0..na {
                h[i][j] += r.dot(ja.dd[i + j]);
            }
        }
        for i in 0..nb {
            for j in 0..nb {
                h[na + i][na + j] -= r.dot(jb.dd[i + j]);
            }
        }
        // Parameters pushed against a limit stay there.
        let mut free = [false; 4];
        for i in 0..n {
            free[i] =
                !((x[i] <= bounds[i][0] && g[i] > 0.0) || (x[i] >= bounds[i][1] && g[i] < 0.0));
        }
        let scale: f64 = (0..n).map(|i| d[i].norm_squared()).fold(1e-12, f64::max);
        let mut improved = false;
        let mut moved = 0.0;
        while damping < 1e12 {
            let mut m = h;
            let mut rhs = [0.0; 4];
            for i in 0..n {
                if free[i] {
                    m[i][i] += damping * scale;
                    rhs[i] = -g[i];
                } else {
                    for j in 0..n {
                        m[i][j] = 0.0;
                        m[j][i] = 0.0;
                    }
                    m[i][i] = 1.0;
                }
            }
            if let Some(step) = solve4(m, rhs, n) {
                let descent: f64 = (0..n).map(|i| step[i] * g[i]).sum();
                if descent < 0.0 {
                    let mut next = x;
                    moved = 0.0;
                    for i in 0..n {
                        next[i] = (x[i] + step[i]).clamp(bounds[i][0], bounds[i][1]);
                        moved += ((next[i] - x[i]) * d[i].norm()).abs();
                    }
                    let found = square(&next);
                    // Near convergence the value stops changing in rounding
                    // while the gradient still falls.
                    let flat = found <= value * (1.0 + 4.0 * f64::EPSILON) && {
                        let (ka, kb) = eval(&next, false);
                        let s = ka.p - kb.p;
                        let norm: f64 = (0..n)
                            .filter(|&i| free[i])
                            .map(|i| {
                                let t = if i < na { ka.d[i] } else { -kb.d[i - na] };
                                s.dot(t).powi(2)
                            })
                            .sum();
                        let old: f64 = (0..n).filter(|&i| free[i]).map(|i| g[i] * g[i]).sum();
                        norm < 0.25 * old
                    };
                    if found < value || flat {
                        x = next;
                        value = found;
                        improved = true;
                        damping = (damping * 0.1).max(1e-12);
                        break;
                    }
                }
            }
            damping *= 10.0;
        }
        if !improved || moved <= 1e-13 {
            break;
        }
    }
    let (u, v) = split(&x);
    let (ja, jb) = eval(&x, false);
    Solution {
        a: u,
        b: v,
        p: ja.p,
        q: jb.p,
        distance: ja.p.distance(jb.p),
    }
}
