//! Collinear-normal points: where the two surfaces are locally parallel. They
//! locate crossing (singular) points, tangential contact, tiny loops and close
//! branches that plain seeding cannot separate.

use occt_math::{Point3, Vec3};

use super::surf::{Pair, Params, Surf, newton, uv1, uv2};

#[derive(Clone, Copy)]
pub(crate) struct Critical {
    pub x: Params,
    pub p: Point3,
    pub n: Vec3,
    /// Signed height of surface 2 above surface 1 along `n`.
    pub f: f64,
}

/// Second-order shape of the height difference at a critical point.
#[derive(Clone, Copy)]
pub(crate) struct Hessian {
    pub e1: Vec3,
    pub e2: Vec3,
    /// Eigenvalues with unit eigenvectors in the `(e1, e2)` basis.
    pub eig: [(f64, [f64; 2]); 2],
}

pub(crate) fn basis(n: Vec3) -> (Vec3, Vec3) {
    let a = if n.x.abs() < 0.6 { Vec3::X } else { Vec3::Y };
    let e1 = n.cross(a);
    let e1 = e1 / e1.norm();
    (e1, n.cross(e1))
}

fn residual(pair: &Pair<'_>, x: &Params, e: (Vec3, Vec3), scale: f64) -> [f64; 4] {
    let (Some(n1), Some(n2)) = (pair.a.normal(uv1(x)), pair.b.normal(uv2(x))) else {
        return [f64::INFINITY; 4];
    };
    let c = n1.cross(n2);
    let r = pair.b.point(uv2(x)) - pair.a.point(uv1(x));
    [
        c.dot(e.0),
        c.dot(e.1),
        r.dot(e.0) / scale,
        r.dot(e.1) / scale,
    ]
}

/// Difference quotient columns of `f`, one per unknown.
pub(crate) fn numeric_jacobian<const M: usize>(
    x: &Params,
    span: [f64; 4],
    f: impl Fn(&Params) -> [f64; M],
) -> [[f64; 4]; M] {
    let mut j = [[0.0; 4]; M];
    for p in 0..4 {
        let h = 1e-6 * span[p];
        let mut xp = *x;
        let mut xm = *x;
        xp[p] += h;
        xm[p] -= h;
        let (fp, fm) = (f(&xp), f(&xm));
        for i in 0..M {
            let d = (fp[i] - fm[i]) / (2.0 * h);
            j[i][p] = if d.is_finite() { d } else { 0.0 };
        }
    }
    j
}

/// Newton iteration for a collinear-normal point inside both domains.
pub(crate) fn find(pair: &Pair<'_>, start: Params, scale: f64, tol: f64) -> Option<Critical> {
    let mut x = start;
    for _ in 0..2 {
        let n = pair.a.normal(uv1(&x))?;
        let e = basis(n);
        newton::<4>(
            &mut x,
            [true; 4],
            pair.span(),
            |x| residual(pair, x, e, scale),
            |x| numeric_jacobian(x, pair.span(), |y| residual(pair, y, e, scale)),
            1e-13,
            30,
        );
    }
    let (a, b) = (pair.a.clamp_bounded(uv1(&x)), pair.b.clamp_bounded(uv2(&x)));
    // A solution far outside a bounded domain is not a contact of the surfaces.
    if (pair.a.point(a)).distance(pair.a.point(uv1(&x))) > tol
        || (pair.b.point(b)).distance(pair.b.point(uv2(&x))) > tol
    {
        return None;
    }
    let x = [a[0], a[1], b[0], b[1]];
    let n1 = pair.a.normal(uv1(&x))?;
    let n2 = pair.b.normal(uv2(&x))?;
    let (p1, p2) = (pair.a.point(uv1(&x)), pair.b.point(uv2(&x)));
    let r = p2 - p1;
    let f = r.dot(n1);
    let tangential = (r - n1 * f).norm();
    (n1.cross(n2).norm() <= 1e-6 && tangential <= tol.max(1e-8 * scale)).then(|| Critical {
        x,
        p: p1.midpoint(p2),
        n: n1,
        f,
    })
}

/// Parameters of `surf` whose tangent-plane coordinates about `origin` are `(a, b)`.
fn drop_to(
    surf: &Surf<'_>,
    start: [f64; 2],
    origin: Point3,
    e: (Vec3, Vec3),
    ab: [f64; 2],
) -> [f64; 2] {
    let mut x = [start[0], start[1], 0.0, 0.0];
    newton::<2>(
        &mut x,
        [true, true, false, false],
        [surf.range(0), surf.range(1), 1.0, 1.0],
        |x| {
            let d = surf.point(uv1(x)) - origin;
            [d.dot(e.0) - ab[0], d.dot(e.1) - ab[1]]
        },
        |x| {
            let (_, du, dv) = surf.eval(uv1(x));
            [
                [du.dot(e.0), dv.dot(e.0), 0.0, 0.0],
                [du.dot(e.1), dv.dot(e.1), 0.0, 0.0],
            ]
        },
        1e-15 * (ab[0].abs() + ab[1].abs()),
        20,
    );
    uv1(&x)
}

/// Height of surface 2 above surface 1 at tangent-plane offset `(a, b)` from
/// `c`, with the corresponding parameters.
pub(crate) fn height(pair: &Pair<'_>, c: &Critical, ab: [f64; 2]) -> (f64, Params) {
    let e = basis(c.n);
    let a = drop_to(&pair.a, uv1(&c.x), c.p, e, ab);
    let b = drop_to(&pair.b, uv2(&c.x), c.p, e, ab);
    let f = (pair.b.point(b) - pair.a.point(a)).dot(c.n);
    (f, [a[0], a[1], b[0], b[1]])
}

pub(crate) fn hessian(pair: &Pair<'_>, c: &Critical, scale: f64) -> Hessian {
    let d = 5e-4 * scale;
    let f = |a: f64, b: f64| height(pair, c, [a * d, b * d]).0;
    let f0 = f(0.0, 0.0);
    let haa = (f(1.0, 0.0) - 2.0 * f0 + f(-1.0, 0.0)) / (d * d);
    let hbb = (f(0.0, 1.0) - 2.0 * f0 + f(0.0, -1.0)) / (d * d);
    let hab = (f(1.0, 1.0) - f(1.0, -1.0) - f(-1.0, 1.0) + f(-1.0, -1.0)) / (4.0 * d * d);
    let theta = 0.5 * (2.0 * hab).atan2(haa - hbb);
    let (s, co) = theta.sin_cos();
    let value = |v: [f64; 2]| haa * v[0] * v[0] + 2.0 * hab * v[0] * v[1] + hbb * v[1] * v[1];
    let v1 = [co, s];
    let v2 = [-s, co];
    let (e1, e2) = basis(c.n);
    Hessian {
        e1,
        e2,
        eig: [(value(v1), v1), (value(v2), v2)],
    }
}

/// Points on the intersection around a non-touching critical point: tiny loops
/// (definite Hessian) and the two close branches of a near-saddle.
pub(crate) fn ray_seeds(
    pair: &Pair<'_>,
    c: &Critical,
    h: &Hessian,
    scale: f64,
    out: &mut Vec<Params>,
) {
    for &(lambda, v) in &h.eig {
        if lambda * c.f >= 0.0 || lambda.abs() * scale < 1e-9 {
            continue;
        }
        let r0 = (2.0 * c.f.abs() / lambda.abs()).sqrt();
        if r0 > scale {
            continue;
        }
        for sign in [1.0, -1.0] {
            let at = |r: f64| height(pair, c, [sign * r * v[0], sign * r * v[1]]);
            let mut lo = 0.0;
            for k in [0.5, 1.0, 1.5, 2.5, 4.0] {
                let mut hi = k * r0;
                let (f, x) = at(hi);
                if f * c.f > 0.0 {
                    lo = hi;
                    continue;
                }
                let mut best = x;
                for _ in 0..30 {
                    let m = 0.5 * (lo + hi);
                    let (fm, xm) = at(m);
                    if fm * c.f > 0.0 {
                        lo = m;
                    } else {
                        hi = m;
                        best = xm;
                    }
                }
                out.push(best);
                break;
            }
        }
    }
}
