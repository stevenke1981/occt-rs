//! Exact volume and area of trimmed analytic faces by Green's theorem in
//! parameter space. Independent of any tessellation.

use std::f64::consts::{FRAC_PI_4, TAU};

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

/// `[volume, area]` potentials `-int_{v0}^{v} f(u, w) dw`.
fn potential(surf: &Surf, center: Point3, u: f64, v0: f64, v: f64) -> [f64; 2] {
    let step = match surf.kind {
        Kind::Sphere { .. } | Kind::Torus { .. } => FRAC_PI_4,
        _ => f64::INFINITY,
    };
    let pieces = (((v - v0).abs() / step).ceil() as usize).clamp(1, 16);
    let mut sum = [0.0; 2];
    for i in 0..pieces {
        let a = v0 + (v - v0) * i as f64 / pieces as f64;
        let b = v0 + (v - v0) * (i + 1) as f64 / pieces as f64;
        let part = gauss(a, b, &mut |w| {
            let (su, sv) = surf.d1(u, w);
            let n = su.cross(sv);
            [(surf.point(u, w) - center).dot(n) / 3.0, n.norm()]
        });
        sum[0] -= part[0];
        sum[1] -= part[1];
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
) -> [f64; 2] {
    let v0 = loops
        .first()
        .and_then(|l| l.first())
        .map_or(0.0, |&h| halves[h].uv[0][1]);
    let mut total = [0.0; 2];
    for &h in loops.iter().flatten() {
        let half = &halves[h];
        let Some(e) = half.edge else {
            let (a, b) = (half.uv[0], half.uv[half.uv.len() - 1]);
            for i in 0..32 {
                let u0 = a[0] + (b[0] - a[0]) * f64::from(i) / 32.0;
                let u1 = a[0] + (b[0] - a[0]) * f64::from(i + 1) / 32.0;
                let part = gauss(u0, u1, &mut |u| potential(surf, center, u, v0, a[1]));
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
        for w in knots.windows(2) {
            for i in 0..split {
                let t0 = w[0] + (w[1] - w[0]) * f64::from(i) / f64::from(split);
                let t1 = w[0] + (w[1] - w[0]) * f64::from(i + 1) / f64::from(split);
                let part = gauss(t0, t1, &mut |t| {
                    let p = edge.curve.point(t);
                    let mut uv = surf.invert(p);
                    let s = (t - edge.a) / (edge.b - edge.a) * n as f64;
                    let k = (s.floor() as usize).min(n - 1);
                    let near = [
                        half.uv[k][0] + (half.uv[k + 1][0] - half.uv[k][0]) * (s - k as f64),
                        half.uv[k][1] + (half.uv[k + 1][1] - half.uv[k][1]) * (s - k as f64),
                    ];
                    if surf.u_periodic() {
                        uv[0] += TAU * ((near[0] - uv[0]) / TAU).round();
                    }
                    if surf.v_periodic() {
                        uv[1] += TAU * ((near[1] - uv[1]) / TAU).round();
                    }
                    let du = surf.uv_direction(uv[0], uv[1], edge.curve.d1(t))[0];
                    let g = potential(surf, center, uv[0], v0, uv[1]);
                    [g[0] * du, g[1] * du]
                });
                total[0] += sign * part[0];
                total[1] += sign * part[1];
            }
        }
    }
    total
}
