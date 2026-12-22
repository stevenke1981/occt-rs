//! Parameter-space wrapper shared by the tracer (periodic wrapping, smooth
//! extrapolation outside bounded domains, robust normals) and the small
//! damped Newton solver.

use occt_core::Surface;
use occt_math::{Point3, Vec3};

/// Intersection unknowns `[u1, v1, u2, v2]`; periodic entries stay unwrapped.
pub(crate) type Params = [f64; 4];

#[derive(Clone, Copy)]
pub(crate) struct Surf<'a> {
    pub s: &'a dyn Surface,
    pub lo: [f64; 2],
    pub hi: [f64; 2],
    pub periodic: [bool; 2],
}

impl<'a> Surf<'a> {
    /// `closure_tol` is the 3D distance under which both ends of a parameter
    /// range are considered the same curve (a real period).
    pub fn new(s: &'a dyn Surface, closure_tol: f64) -> Self {
        let d = s.domain();
        let lo = [d.u.start, d.v.start];
        let hi = [d.u.end, d.v.end];
        let closed = |k: usize| {
            (0..=6).all(|i| {
                let o = lo[1 - k] + (hi[1 - k] - lo[1 - k]) * (i as f64 + 0.31) / 6.62;
                let (a, b) = if k == 0 {
                    (s.point(lo[0], o), s.point(hi[0], o))
                } else {
                    (s.point(o, lo[1]), s.point(o, hi[1]))
                };
                a.distance(b) <= closure_tol
            })
        };
        let periodic = [
            s.is_u_periodic() && closed(0),
            s.is_v_periodic() && closed(1),
        ];
        Self {
            s,
            lo,
            hi,
            periodic,
        }
    }

    pub fn range(&self, k: usize) -> f64 {
        self.hi[k] - self.lo[k]
    }

    /// Maps unwrapped parameters into the surface domain.
    pub fn canon(&self, uv: [f64; 2]) -> [f64; 2] {
        let mut out = uv;
        for k in 0..2 {
            out[k] = if self.periodic[k] {
                if uv[k] >= self.lo[k] && uv[k] <= self.hi[k] {
                    uv[k]
                } else {
                    self.lo[k] + (uv[k] - self.lo[k]).rem_euclid(self.range(k))
                }
            } else {
                uv[k].clamp(self.lo[k], self.hi[k])
            };
        }
        out
    }

    pub fn point(&self, uv: [f64; 2]) -> Point3 {
        let c = self.canon(uv);
        let e = [self.excess(uv, 0), self.excess(uv, 1)];
        let p = self.s.point(c[0], c[1]);
        if e == [0.0, 0.0] {
            return p;
        }
        let (du, dv) = self.s.d1(c[0], c[1]);
        p + du * e[0] + dv * e[1]
    }

    fn excess(&self, uv: [f64; 2], k: usize) -> f64 {
        if self.periodic[k] {
            0.0
        } else {
            uv[k] - uv[k].clamp(self.lo[k], self.hi[k])
        }
    }

    /// Point and first partials; linear extrapolation outside bounded ranges
    /// keeps Newton smooth when a curve leaves the domain.
    pub fn eval(&self, uv: [f64; 2]) -> (Point3, Vec3, Vec3) {
        let c = self.canon(uv);
        let (du, dv) = self.s.d1(c[0], c[1]);
        let p = self.s.point(c[0], c[1]) + du * self.excess(uv, 0) + dv * self.excess(uv, 1);
        (p, du, dv)
    }

    /// Unit normal, nudged inward at parametric singularities.
    pub fn normal(&self, uv: [f64; 2]) -> Option<Vec3> {
        let mut c = self.canon(uv);
        let analytic = self.s.descriptor().is_some();
        for attempt in 0..3 {
            if analytic {
                if let Some(n) = self.s.normal(c[0], c[1]) {
                    return Some(n.as_vec());
                }
            }
            let (du, dv) = self.s.d1(c[0], c[1]);
            let n = du.cross(dv);
            let len = n.norm();
            if len > 1e-9 * du.norm() * dv.norm() && len > 0.0 && len.is_finite() {
                return Some(n / len);
            }
            let f = if attempt == 0 { 1e-7 } else { 1e-4 };
            let (lo, hi) = (self.lo, self.hi);
            c = std::array::from_fn(|k| {
                let mid = 0.5 * (lo[k] + hi[k]);
                c[k] + (mid - c[k]).signum() * f * (hi[k] - lo[k])
            });
        }
        None
    }

    /// Parameter tolerance equivalent to the 3D length `len` along direction `k`.
    pub fn param_tol(&self, uv: [f64; 2], k: usize, len: f64) -> f64 {
        let (_, du, dv) = self.eval(uv);
        let speed = if k == 0 { du.norm() } else { dv.norm() };
        let cap = 1e-6 * self.range(k);
        if speed > 0.0 {
            (len / speed).min(cap)
        } else {
            cap
        }
    }

    /// Parameter distance covering the 3D length `len` along direction `k`.
    pub fn param_reach(&self, uv: [f64; 2], k: usize, len: f64) -> f64 {
        let (_, du, dv) = self.eval(uv);
        let speed = if k == 0 { du.norm() } else { dv.norm() };
        if speed > 0.0 {
            (len / speed).min(0.25 * self.range(k))
        } else {
            0.25 * self.range(k)
        }
    }

    pub fn inside(&self, uv: [f64; 2], len: f64) -> bool {
        (0..2).all(|k| {
            if self.periodic[k] {
                return true;
            }
            let t = self.param_tol(uv, k, len);
            uv[k] >= self.lo[k] - t && uv[k] <= self.hi[k] + t
        })
    }

    pub fn clamp_bounded(&self, uv: [f64; 2]) -> [f64; 2] {
        let mut out = uv;
        for k in 0..2 {
            if !self.periodic[k] {
                out[k] = uv[k].clamp(self.lo[k], self.hi[k]);
            }
        }
        out
    }

    /// Whether the domain edge `param[k] = lo/hi` collapses to one point (pole).
    pub fn degenerate_edge(&self, k: usize, upper: bool, tol: f64) -> bool {
        let b = if upper { self.hi[k] } else { self.lo[k] };
        let at = |i: usize| {
            let o = self.lo[1 - k] + self.range(1 - k) * i as f64 / 4.0;
            if k == 0 {
                self.s.point(b, o)
            } else {
                self.s.point(o, b)
            }
        };
        let p0 = at(0);
        (1..=4).all(|i| at(i).distance(p0) <= tol)
    }
}

pub(crate) fn uv1(x: &Params) -> [f64; 2] {
    [x[0], x[1]]
}

pub(crate) fn uv2(x: &Params) -> [f64; 2] {
    [x[2], x[3]]
}

/// `!(value <= limit)`: true also when `value` is NaN.
pub(crate) fn exceeds(value: f64, limit: f64) -> bool {
    value.is_nan() || value > limit
}

pub(crate) fn norm<const M: usize>(r: &[f64; M]) -> f64 {
    r.iter().map(|v| v * v).sum::<f64>().sqrt()
}

fn solve4(mut a: [[f64; 4]; 4], mut b: [f64; 4]) -> Option<[f64; 4]> {
    for k in 0..4 {
        let mut piv = k;
        for i in k + 1..4 {
            if a[i][k].abs() > a[piv][k].abs() {
                piv = i;
            }
        }
        if a[piv][k] == 0.0 || !a[piv][k].is_finite() {
            return None;
        }
        a.swap(k, piv);
        b.swap(k, piv);
        for i in k + 1..4 {
            let f = a[i][k] / a[k][k];
            let pivot = a[k];
            for (v, p) in a[i].iter_mut().zip(pivot).skip(k) {
                *v -= f * p;
            }
            b[i] -= f * b[k];
        }
    }
    let mut x = [0.0; 4];
    for i in (0..4).rev() {
        let mut s = b[i];
        for j in i + 1..4 {
            s -= a[i][j] * x[j];
        }
        x[i] = s / a[i][i];
    }
    x.iter().all(|v| v.is_finite()).then_some(x)
}

/// Levenberg-Marquardt over the free entries of `x` (handles under-, exactly-
/// and over-determined systems). Returns the final residual norm.
pub(crate) fn newton<const M: usize>(
    x: &mut Params,
    free: [bool; 4],
    span: [f64; 4],
    residual: impl Fn(&Params) -> [f64; M],
    jacobian: impl Fn(&Params) -> [[f64; 4]; M],
    target: f64,
    max_iter: usize,
) -> f64 {
    let mut r = residual(x);
    let mut err = norm(&r);
    let mut lambda = 1e-10;
    for _ in 0..max_iter {
        if !exceeds(err, target) {
            break;
        }
        let j = jacobian(x);
        let mut a = [[0.0; 4]; 4];
        let mut g = [0.0; 4];
        for (row, &res) in j.iter().zip(&r) {
            for p in 0..4 {
                if !free[p] {
                    continue;
                }
                g[p] -= row[p] * res;
                for q in 0..4 {
                    if free[q] {
                        a[p][q] += row[p] * row[q];
                    }
                }
            }
        }
        let max_diag = (0..4).map(|p| a[p][p]).fold(0.0_f64, f64::max);
        if max_diag <= 0.0 {
            break;
        }
        let mut improved = false;
        while lambda < 1e9 {
            let mut m = a;
            for p in 0..4 {
                if free[p] {
                    m[p][p] += lambda * a[p][p].max(1e-9 * max_diag);
                } else {
                    m[p][p] = 1.0;
                }
            }
            if let Some(mut d) = solve4(m, g) {
                let over = (0..4)
                    .map(|p| d[p].abs() / (0.2 * span[p]).max(f64::MIN_POSITIVE))
                    .fold(1.0_f64, f64::max);
                for v in &mut d {
                    *v /= over;
                }
                let trial = [x[0] + d[0], x[1] + d[1], x[2] + d[2], x[3] + d[3]];
                let rt = residual(&trial);
                let et = norm(&rt);
                if et < err {
                    // Stop on stagnation as well as on reaching the target.
                    improved = et < err * 0.95;
                    *x = trial;
                    r = rt;
                    err = et;
                    lambda = (lambda * 0.1).max(1e-12);
                    break;
                }
            }
            lambda *= 100.0;
        }
        if !improved {
            break;
        }
    }
    err
}

/// The intersection system `S1(x) - S2(x) = 0`, optionally with the plane
/// `n . (midpoint - origin) = 0` as a fourth equation.
#[derive(Clone, Copy)]
pub(crate) struct Pair<'a> {
    pub a: Surf<'a>,
    pub b: Surf<'a>,
}

impl Pair<'_> {
    pub fn span(&self) -> [f64; 4] {
        [
            self.a.range(0),
            self.a.range(1),
            self.b.range(0),
            self.b.range(1),
        ]
    }

    pub fn gap(&self, x: &Params) -> f64 {
        self.a.point(uv1(x)).distance(self.b.point(uv2(x)))
    }

    pub fn mid(&self, x: &Params) -> Point3 {
        self.a.point(uv1(x)).midpoint(self.b.point(uv2(x)))
    }

    /// Solves for a point on the intersection; returns the 3D gap.
    pub fn solve(
        &self,
        x: &mut Params,
        free: [bool; 4],
        plane: Option<(Point3, Vec3)>,
        target: f64,
    ) -> f64 {
        let (n, o) = match plane {
            Some((o, n)) => (n, o),
            None => (Vec3::ZERO, Point3::ORIGIN),
        };
        newton::<4>(
            x,
            free,
            self.span(),
            |x| {
                let p = self.a.point(uv1(x));
                let q = self.b.point(uv2(x));
                let d = p - q;
                [d.x, d.y, d.z, n.dot(p.midpoint(q) - o)]
            },
            |x| {
                let (_, au, av) = self.a.eval(uv1(x));
                let (_, bu, bv) = self.b.eval(uv2(x));
                [
                    [au.x, av.x, -bu.x, -bv.x],
                    [au.y, av.y, -bu.y, -bv.y],
                    [au.z, av.z, -bu.z, -bv.z],
                    [
                        0.5 * n.dot(au),
                        0.5 * n.dot(av),
                        0.5 * n.dot(bu),
                        0.5 * n.dot(bv),
                    ],
                ]
            },
            target,
            40,
        );
        self.gap(x)
    }

    /// Unit intersection direction `n1 x n2` and the sine of the crossing angle.
    pub fn direction(&self, x: &Params) -> Option<(Vec3, f64)> {
        let n1 = self.a.normal(uv1(x))?;
        let n2 = self.b.normal(uv2(x))?;
        let c = n1.cross(n2);
        let s = c.norm();
        if s > 1e-12 { Some((c / s, s)) } else { None }
    }
}
