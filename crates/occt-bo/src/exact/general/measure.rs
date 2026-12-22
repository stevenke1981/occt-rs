//! Exact volume and area of trimmed analytic faces by Green's theorem in
//! parameter space. Independent of any tessellation.

use std::f64::consts::FRAC_PI_4;

use occt_math::Point3;

use super::arrange::Half;
use super::curve;
use super::pool::PEdge;
use super::surf::{Kind, Surf};

const NODES: [f64; 4] = [
    0.183_434_642_495_649_8,
    0.525_532_409_916_329,
    0.796_666_477_413_626_7,
    0.960_289_856_497_536_2,
];
const WEIGHTS: [f64; 4] = [
    0.362_683_783_378_362,
    0.313_706_645_877_887_3,
    0.222_381_034_453_374_5,
    0.101_228_536_290_376_26,
];

/// Eight-point Gauss-Legendre over `[a, b]` for a pair of integrands.
fn gauss(a: f64, b: f64, f: &mut dyn FnMut(f64) -> [f64; 2]) -> [f64; 2] {
    let (mid, half) = (0.5 * (a + b), 0.5 * (b - a));
    let mut sum = [0.0; 2];
    for (x, w) in NODES.iter().zip(WEIGHTS) {
        for t in [mid - half * x, mid + half * x] {
            let v = f(t);
            sum[0] += w * v[0];
            sum[1] += w * v[1];
        }
    }
    [sum[0] * half, sum[1] * half]
}

/// Gauss quadrature that halves the interval until the pair of integrals
/// settles. Arc length of a free-form surface is no polynomial: a fixed rule
/// misses it by several parts in ten thousand near a slow stretch of a spline.
fn adaptive(a: f64, b: f64, f: &mut dyn FnMut(f64) -> [f64; 2]) -> [f64; 2] {
    fn refine(
        a: f64,
        b: f64,
        whole: [f64; 2],
        depth: u32,
        f: &mut dyn FnMut(f64) -> [f64; 2],
    ) -> [f64; 2] {
        let mid = 0.5 * (a + b);
        // The halves are far closer to the limit than they are to `whole`.
        let (left, right) = (gauss(a, mid, f), gauss(mid, b, f));
        let sum = [left[0] + right[0], left[1] + right[1]];
        let settled = (0..2).all(|i| (sum[i] - whole[i]).abs() <= 1e-6 * (sum[i].abs() + 1.0));
        if settled || depth == 0 {
            return sum;
        }
        let left = refine(a, mid, left, depth - 1, f);
        let right = refine(mid, b, right, depth - 1, f);
        [left[0] + right[0], left[1] + right[1]]
    }
    let whole = gauss(a, b, f);
    refine(a, b, whole, 6, f)
}

/// How many equal parts each knot span of the second direction needs for the
/// fixed rule to resolve the area of a spline surface.
struct Density {
    lo: f64,
    period: Option<f64>,
    /// `(start, end, parts)` of each span.
    spans: Vec<(f64, f64, usize)>,
}

impl Density {
    fn new(surf: &Surf, center: Point3) -> Option<Self> {
        let Kind::Nurbs(n) = &surf.kind else {
            return None;
        };
        let lines = knot_lines(surf, 1);
        let mut ends: Vec<f64> = lines
            .iter()
            .copied()
            .filter(|&t| t >= n.lo[1] && t <= n.hi[1])
            .collect();
        ends.sort_by(f64::total_cmp);
        let spans = ends
            .windows(2)
            .map(|w| {
                let mut parts = 1;
                for i in 0..7 {
                    let u = n.lo[0] + (n.hi[0] - n.lo[0]) * (f64::from(i) + 0.31) / 7.0;
                    let total = |count: usize| split(surf, center, u, w[0], w[1], count);
                    let mut coarse = total(parts);
                    while parts < 64 {
                        let fine = total(2 * parts);
                        if (0..2)
                            .all(|k| (fine[k] - coarse[k]).abs() <= 1e-7 * (fine[k].abs() + 1.0))
                        {
                            break;
                        }
                        parts *= 2;
                        coarse = fine;
                    }
                }
                (w[0], w[1], parts)
            })
            .collect();
        Some(Self {
            lo: n.lo[1],
            period: surf.period(1),
            spans,
        })
    }

    fn parts(&self, a: f64, b: f64) -> usize {
        let mut mid = 0.5 * (a + b);
        if let Some(period) = self.period {
            mid = self.lo + (mid - self.lo).rem_euclid(period);
        }
        self.spans
            .iter()
            .find(|s| mid >= s.0 && mid <= s.1)
            .map_or(1, |&(start, end, parts)| {
                let share = (b - a) / (end - start) * parts as f64;
                (share - 1e-9).ceil().max(1.0) as usize
            })
    }
}

/// The potentials of `[a, b]` at `u`, in `count` equal parts.
fn split(surf: &Surf, center: Point3, u: f64, a: f64, b: f64, count: usize) -> [f64; 2] {
    let mut sum = [0.0; 2];
    for i in 0..count {
        let from = a + (b - a) * i as f64 / count as f64;
        let to = a + (b - a) * (i + 1) as f64 / count as f64;
        let part = gauss(from, to, &mut |w| {
            let (su, sv) = surf.d1(u, w);
            let n = su.cross(sv);
            [(surf.point(u, w) - center).dot(n) / 3.0, n.norm()]
        });
        sum[0] += part[0];
        sum[1] += part[1];
    }
    sum
}

/// Distinct interior knot lines of direction `k`, repeated over periods.
fn knot_lines(surf: &Surf, k: usize) -> Vec<f64> {
    let Kind::Nurbs(n) = &surf.kind else {
        return Vec::new();
    };
    let knots = if k == 0 {
        &n.data.knots_u
    } else {
        &n.data.knots_v
    };
    let mut lines: Vec<f64> = Vec::new();
    for &t in knots {
        if t >= n.lo[k] && t <= n.hi[k] && lines.last().is_none_or(|&l| t > l) {
            lines.push(t);
        }
    }
    if let Some(period) = surf.period(k) {
        let base = lines.clone();
        for shift in [-2.0, -1.0, 1.0, 2.0] {
            lines.extend(base.iter().map(|t| t + shift * period));
        }
    }
    lines
}

/// `[volume, area]` potentials `-int_{v0}^{v} f(u, w) dw`.
fn potential(
    surf: &Surf,
    center: Point3,
    u: f64,
    v0: f64,
    v: f64,
    lines: &[f64],
    density: Option<&Density>,
) -> [f64; 2] {
    let step = match surf.kind {
        Kind::Sphere { .. } | Kind::Torus { .. } => FRAC_PI_4,
        _ => f64::INFINITY,
    };
    let (lo, hi) = (v0.min(v), v0.max(v));
    let mut stops = vec![lo, hi];
    stops.extend(lines.iter().copied().filter(|&t| t > lo && t < hi));
    stops.sort_by(f64::total_cmp);
    let flip = if v < v0 { -1.0 } else { 1.0 };
    let mut sum = [0.0; 2];
    for span in stops.windows(2) {
        let pieces = match density {
            Some(density) => density.parts(span[0], span[1]),
            None => (((span[1] - span[0]) / step).ceil() as usize).clamp(1, 16),
        };
        let part = split(surf, center, u, span[0], span[1], pieces);
        sum[0] -= flip * part[0];
        sum[1] -= flip * part[1];
    }
    sum
}

/// Signed volume contribution (natural normal) and area of one region.
pub(super) fn region(
    surf: &Surf,
    edges: &[PEdge],
    halves: &[Half],
    loops: &[Vec<usize>],
    center: Point3,
    accurate: bool,
) -> [f64; 2] {
    let v0 = loops
        .first()
        .and_then(|l| l.first())
        .map_or(0.0, |&h| halves[h].uv[0][1]);
    let mut total = [0.0; 2];
    let (u_lines, v_lines) = (knot_lines(surf, 0), knot_lines(surf, 1));
    // The volume integrand of a spline is smooth; only the area needs the
    // costly rule.
    let accurate = accurate && matches!(surf.kind, Kind::Nurbs(_));
    let rule = if accurate { adaptive } else { gauss };
    let density = if accurate {
        Density::new(surf, center)
    } else {
        None
    };
    let density = density.as_ref();
    for &h in loops.iter().flatten() {
        let half = &halves[h];
        let Some(e) = half.edge else {
            let (a, b) = (half.uv[0], half.uv[half.uv.len() - 1]);
            let mut stops: Vec<f64> = (0..=32)
                .map(|i| a[0] + (b[0] - a[0]) * f64::from(i) / 32.0)
                .collect();
            let (lo, hi) = (a[0].min(b[0]), a[0].max(b[0]));
            stops.extend(u_lines.iter().copied().filter(|&t| t > lo && t < hi));
            stops.sort_by(|x, y| (x * (b[0] - a[0])).total_cmp(&(y * (b[0] - a[0]))));
            for w in stops.windows(2) {
                let part = rule(w[0], w[1], &mut |u| {
                    potential(surf, center, u, v0, a[1], &v_lines, density)
                });
                total[0] += part[0];
                total[1] += part[1];
            }
            continue;
        };
        let edge = &edges[e];
        let sign = if half.fwd { 1.0 } else { -1.0 };
        let knots = curve::breaks(edge.curve.as_ref(), edge.a, edge.b);
        let split = if knots.len() > 2 { 1 } else { 24 };
        let n = half.uv.len() - 1;
        let param = |t: f64| {
            let s = (t - edge.a) / (edge.b - edge.a) * n as f64;
            let k = (s.floor() as usize).min(n - 1);
            let near = [
                half.uv[k][0] + (half.uv[k + 1][0] - half.uv[k][0]) * (s - k as f64),
                half.uv[k][1] + (half.uv[k + 1][1] - half.uv[k][1]) * (s - k as f64),
            ];
            let mut uv = surf.invert_near(edge.curve.point(t), near);
            surf.unwrap_near(&mut uv, near);
            uv
        };
        let mut stops = Vec::new();
        for w in knots.windows(2) {
            for i in 0..split {
                stops.push(w[0] + (w[1] - w[0]) * f64::from(i) / f64::from(split));
            }
        }
        stops.push(edge.b);
        // The integrand kinks where the edge crosses a knot line of the surface.
        if !u_lines.is_empty() || !v_lines.is_empty() {
            let mut cuts = Vec::new();
            let mut previous = param(stops[0]);
            for w in stops.windows(2) {
                let next = param(w[1]);
                for (k, lines) in [&u_lines, &v_lines].into_iter().enumerate() {
                    for &line in lines.iter() {
                        if (previous[k] - line) * (next[k] - line) >= 0.0 {
                            continue;
                        }
                        let (mut x, mut y) = (w[0], w[1]);
                        for _ in 0..50 {
                            let mid = 0.5 * (x + y);
                            if (param(mid)[k] - line) * (previous[k] - line) > 0.0 {
                                x = mid;
                            } else {
                                y = mid;
                            }
                        }
                        cuts.push(0.5 * (x + y));
                    }
                }
                previous = next;
            }
            stops.extend(cuts);
            stops.sort_by(f64::total_cmp);
        }
        // A finely knotted edge (a traced curve) already has short intervals.
        let along = if stops.len() > 48 { gauss } else { rule };
        for w in stops.windows(2) {
            let part = along(w[0], w[1], &mut |t| {
                let uv = param(t);
                let du = surf.uv_direction(uv[0], uv[1], edge.curve.d1(t))[0];
                let g = potential(surf, center, uv[0], v0, uv[1], &v_lines, density);
                [g[0] * du, g[1] * du]
            });
            total[0] += sign * part[0];
            total[1] += sign * part[1];
        }
    }
    total
}
