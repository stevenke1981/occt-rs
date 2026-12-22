//! Numeric intersection of two analytic surfaces. Seeds come from a quadtree
//! over one parameter patch that uses the other's 1-Lipschitz distance, so no
//! branch larger than a leaf can be missed. Points are Newton-exact.

use std::sync::Arc;

use occt_core::{Curve3d, KernelResult};
use occt_math::{Point3, Vec3};

use super::curve::Bezier;
use super::ssi::{Branch, Patch, Section};
use super::surf::Surf;
use super::unsupported;

const EXACT: f64 = 1e-11;
const TANGENT: f64 = 2e-3;

fn residual(a: &Surf, b: &Surf, p: Point3) -> f64 {
    a.implicit(p).abs().max(b.implicit(p).abs())
}

/// Minimum-norm Newton onto both surfaces.
fn newton(a: &Surf, b: &Surf, mut p: Point3) -> Option<(Point3, usize)> {
    for i in 0..16 {
        let (f, g) = (a.implicit(p), b.implicit(p));
        if f.abs().max(g.abs()) < EXACT {
            return Some((p, i));
        }
        let (m, n) = (a.gradient(p), b.gradient(p));
        let c = m.dot(n);
        let det = 1.0 - c * c;
        if det < 1e-10 {
            return None;
        }
        let step = m * ((f - c * g) / det) + n * ((g - c * f) / det);
        p = p - step;
        if !p.is_finite() {
            return None;
        }
    }
    (residual(a, b, p) < 1e-9).then_some((p, 16))
}

/// Damped least-squares descent, robust from poor starts and near contact.
fn settle(a: &Surf, b: &Surf, mut p: Point3) -> Point3 {
    let mut lambda = 1e-3;
    let cost = |p: Point3| a.implicit(p).powi(2) + b.implicit(p).powi(2);
    let mut value = cost(p);
    for _ in 0..80 {
        if value < EXACT * EXACT {
            break;
        }
        let (f, g) = (a.implicit(p), b.implicit(p));
        let (m, n) = (a.gradient(p), b.gradient(p));
        // (J^T J + lambda I)^-1 J^T r = J^T (J J^T + lambda I)^-1 r
        let c = m.dot(n);
        let d = 1.0 + lambda;
        let det = d * d - c * c;
        let step = m * ((d * f - c * g) / det) + n * ((d * g - c * f) / det);
        let next = p - step;
        let next_value = cost(next);
        if next_value < value {
            p = next;
            value = next_value;
            lambda *= 0.2;
        } else {
            lambda *= 10.0;
            if lambda > 1e6 {
                break;
            }
        }
    }
    p
}

fn tangent(a: &Surf, b: &Surf, p: Point3) -> (Vec3, f64) {
    let t = a.gradient(p).cross(b.gradient(p));
    let n = t.norm();
    (if n > 0.0 { t / n } else { t }, n)
}

fn inside(patch: &Patch, p: Point3, pad: f64) -> bool {
    let bb = &patch.bbox;
    if p.x < bb.min.x - pad
        || p.y < bb.min.y - pad
        || p.z < bb.min.z - pad
        || p.x > bb.max.x + pad
        || p.y > bb.max.y + pad
        || p.z > bb.max.z + pad
    {
        return false;
    }
    let uv = patch.surf.invert(p);
    let periodic = [patch.surf.u_periodic(), patch.surf.v_periodic()];
    (0..2).all(|k| periodic[k] || (patch.lo[k] - pad..=patch.hi[k] + pad).contains(&uv[k]))
}

fn seeds(a: &Patch, b: &Patch, h: f64) -> KernelResult<Vec<Point3>> {
    let (mut lu, mut lv): (f64, f64) = (0.0, 0.0);
    for i in 0..=16 {
        for j in 0..=16 {
            let u = a.lo[0] + (a.hi[0] - a.lo[0]) * f64::from(i) / 16.0;
            let v = a.lo[1] + (a.hi[1] - a.lo[1]) * f64::from(j) / 16.0;
            let (du, dv) = a.surf.d1(u, v);
            lu = lu.max(du.norm());
            lv = lv.max(dv.norm());
        }
    }
    let (lu, lv) = (lu * 1.05 + 1e-9, lv * 1.05 + 1e-9);
    let mut stack = vec![[a.lo[0], a.hi[0], a.lo[1], a.hi[1]]];
    let mut out = Vec::new();
    let mut visited = 0usize;
    while let Some([u0, u1, v0, v1]) = stack.pop() {
        visited += 1;
        if visited > 2_000_000 {
            return Err(unsupported("surface intersection search did not converge"));
        }
        let p = a.surf.point(0.5 * (u0 + u1), 0.5 * (v0 + v1));
        let (su, sv) = (lu * (u1 - u0), lv * (v1 - v0));
        let radius = 0.5 * (su + sv);
        if b.surf.implicit(p).abs() > radius + 1e-9 || !inside(b, p, radius + h) {
            continue;
        }
        if su <= h && sv <= h {
            out.push(p);
        } else if su > sv {
            let m = 0.5 * (u0 + u1);
            stack.push([u0, m, v0, v1]);
            stack.push([m, u1, v0, v1]);
        } else {
            let m = 0.5 * (v0 + v1);
            stack.push([u0, u1, v0, m]);
            stack.push([u0, u1, m, v1]);
        }
    }
    Ok(out)
}

fn distance_to(branch: &[(Point3, Vec3)], p: Point3) -> f64 {
    let mut best = f64::INFINITY;
    for w in branch.windows(2) {
        let d = w[1].0 - w[0].0;
        let s = ((p - w[0].0).dot(d) / d.norm_squared().max(1e-30)).clamp(0.0, 1.0);
        best = best.min(p.distance(w[0].0 + d * s));
    }
    best
}

struct March {
    points: Vec<(Point3, Vec3)>,
    closed: bool,
}

fn march(
    a: &Patch,
    b: &Patch,
    start: Point3,
    sign: f64,
    h: f64,
    out: &mut Section,
) -> KernelResult<March> {
    let (s, t) = (&a.surf, &b.surf);
    let first = tangent(s, t, start).0 * sign;
    let mut points = vec![(start, first)];
    let (mut p, mut dir, mut step) = (start, first, h * 0.5);
    let pad = 2.0 * h;
    loop {
        if points.len() > 40_000 {
            return Err(unsupported("intersection curve does not close"));
        }
        let guess = p + dir * step;
        let next = newton(s, t, guess).and_then(|(q, iterations)| {
            let (mut d, sine) = tangent(s, t, q);
            if d.dot(dir) < 0.0 {
                d = -d;
            }
            let ok = iterations <= 6
                && q.distance(guess) <= 0.25 * step
                && d.dot(dir) > 0.995
                && q.distance(p) > 0.5 * step;
            ok.then_some((q, d, sine))
        });
        let Some((q, d, sine)) = next else {
            step *= 0.5;
            if step < h * 1e-4 {
                out.tangencies.push(p);
                break;
            }
            continue;
        };
        if sine < TANGENT {
            out.tangencies.push(q);
            break;
        }
        let closing = points.len() > 4
            && q.distance(start) < 1.2 * step
            && (start - p).dot(dir) > 0.0
            && (start - p).norm() <= 1.5 * step;
        if closing {
            if p.distance(start) < 0.3 * step {
                points.pop();
            }
            points.push((start, first));
            return Ok(March {
                points,
                closed: true,
            });
        }
        points.push((q, d));
        p = q;
        dir = d;
        if !inside(a, p, pad) || !inside(b, p, pad) {
            break;
        }
        step = (step * 1.3).min(h);
    }
    Ok(March {
        points,
        closed: false,
    })
}

/// Inserts exact samples until the Hermite spline follows both surfaces.
fn refine(
    a: &Surf,
    b: &Surf,
    from: (Point3, Vec3),
    to: (Point3, Vec3),
    depth: usize,
    out: &mut Vec<(Point3, Vec3)>,
) -> KernelResult<()> {
    let chord = from.0.distance(to.0);
    let angle = from.1.cross(to.1).norm().atan2(from.1.dot(to.1));
    let h = chord * (1.0 + angle * angle / 24.0);
    let mid = from.0.midpoint(to.0) + (from.1 - to.1) * (h / 8.0);
    let quarter = {
        let c1 = from.0 + from.1 * (h / 3.0);
        let c2 = to.0 - to.1 * (h / 3.0);
        let lerp = |x: Point3, y: Point3, s: f64| x + (y - x) * s;
        let (x, y, z) = (
            lerp(from.0, c1, 0.25),
            lerp(c1, c2, 0.25),
            lerp(c2, to.0, 0.25),
        );
        lerp(lerp(x, y, 0.25), lerp(y, z, 0.25), 0.25)
    };
    let error = residual(a, b, mid).max(residual(a, b, quarter));
    if error <= 3e-10 || chord < 1e-4 {
        out.push(to);
        return Ok(());
    }
    if depth > 14 {
        return Err(unsupported(
            "intersection curve cannot be fitted accurately",
        ));
    }
    let (p, _) =
        newton(a, b, mid).ok_or_else(|| unsupported("intersection curve cannot be refined"))?;
    let (mut d, _) = tangent(a, b, p);
    if d.dot(from.1) < 0.0 {
        d = -d;
    }
    refine(a, b, from, (p, d), depth + 1, out)?;
    refine(a, b, (p, d), to, depth + 1, out)
}

pub(super) fn intersect(a: &Patch, b: &Patch, out: &mut Section) -> KernelResult<()> {
    // Parameterize the smaller patch: fewer leaves for the same spacing.
    let diagonal = |p: &Patch| p.bbox.max.distance(p.bbox.min);
    let (a, b) = if diagonal(a) <= diagonal(b) {
        (a, b)
    } else {
        (b, a)
    };
    let radius = |s: &Surf| match s.kind {
        super::surf::Kind::Plane | super::surf::Kind::Nurbs(_) => f64::INFINITY,
        super::surf::Kind::Cylinder { r } | super::surf::Kind::Sphere { r } => r,
        super::surf::Kind::Cone { r, .. } => r.max(diagonal(a) * 0.05),
        super::surf::Kind::Torus { minor, .. } => minor,
    };
    let h = (diagonal(a) / 40.0)
        .min(radius(&a.surf) / 4.0)
        .min(radius(&b.surf) / 4.0);
    let mut branches: Vec<Vec<(Point3, Vec3)>> = Vec::new();
    let mut contacts: Vec<Point3> = Vec::new();
    for seed in seeds(a, b, h)? {
        if branches.iter().any(|x| distance_to(x, seed) < 1.5 * h)
            || contacts.iter().any(|x| x.distance(seed) < 1.5 * h)
        {
            continue;
        }
        let p = settle(&a.surf, &b.surf, seed);
        if residual(&a.surf, &b.surf, p) > 1e-6 || !inside(a, p, 2.0 * h) || !inside(b, p, 2.0 * h)
        {
            continue;
        }
        let exact = newton(&a.surf, &b.surf, p).map(|x| x.0);
        let Some(p) = exact.filter(|&p| tangent(&a.surf, &b.surf, p).1 >= TANGENT) else {
            contacts.push(p);
            out.tangencies.push(p);
            continue;
        };
        if branches.iter().any(|x| distance_to(x, p) < 0.3 * h) {
            continue;
        }
        let forward = march(a, b, p, 1.0, h, out)?;
        let mut points = forward.points;
        let closed = forward.closed;
        if !closed {
            let backward = march(a, b, p, -1.0, h, out)?;
            let mut all: Vec<_> = backward
                .points
                .into_iter()
                .skip(1)
                .rev()
                .map(|(p, d)| (p, -d))
                .collect();
            all.append(&mut points);
            points = all;
        }
        if points.len() < 2 {
            continue;
        }
        branches.push(points);
        let coarse = branches.last().map(Vec::as_slice).unwrap_or(&[]);
        let mut fine = vec![coarse[0]];
        for w in coarse.windows(2) {
            refine(&a.surf, &b.surf, w[0], w[1], 0, &mut fine)?;
        }
        let spline = Bezier::hermite(&fine)
            .ok_or_else(|| unsupported("intersection curve has too few points"))?;
        let range = spline.domain();
        out.curves.push(Branch {
            curve: Arc::new(spline),
            a: range.start,
            b: range.end,
            closed,
        });
    }
    Ok(())
}
