//! Projecting 3D edge curves into surface parameters for export.

use std::f64::consts::TAU;
use std::sync::Arc;

use occt_core::{Curve3d, KernelResult, ParamRange, Surface, SurfaceDescriptor};
use occt_math::{Point3, Vec3};

use super::lex::unsupported;

/// The surface of one face as it will be written.
pub(super) enum Target {
    Analytic(SurfaceDescriptor),
    /// A free-form surface with the period of each closed direction.
    Free(Arc<dyn Surface>, [Option<f64>; 2]),
}

impl Target {
    pub fn free(surface: Arc<dyn Surface>) -> Self {
        let d = surface.domain();
        let closed = |dim: usize| {
            (0..=4).all(|i| {
                let s = f64::from(i) / 4.0;
                let (a, b) = if dim == 0 {
                    let v = d.v.lerp(s);
                    (surface.point(d.u.start, v), surface.point(d.u.end, v))
                } else {
                    let u = d.u.lerp(s);
                    (surface.point(u, d.v.start), surface.point(u, d.v.end))
                };
                a.distance(b) <= 1e-7
            })
        };
        let periods = [
            closed(0).then(|| d.u.length()),
            closed(1).then(|| d.v.length()),
        ];
        Self::Free(surface, periods)
    }

    pub fn periods(&self) -> [Option<f64>; 2] {
        match self {
            Self::Analytic(d) => [
                d.is_u_periodic().then_some(TAU),
                d.is_v_periodic().then_some(TAU),
            ],
            Self::Free(_, periods) => *periods,
        }
    }

    pub fn start(&self) -> [f64; 2] {
        match self {
            Self::Analytic(_) => [0.0, 0.0],
            Self::Free(s, _) => [s.domain().u.start, s.domain().v.start],
        }
    }

    pub fn point(&self, uv: [f64; 2]) -> Point3 {
        match self {
            Self::Analytic(d) => d.point(uv[0], uv[1]),
            Self::Free(s, periods) => {
                let w = self.wrap(uv, *periods);
                s.point(w[0], w[1])
            }
        }
    }

    pub fn d1(&self, uv: [f64; 2]) -> (Vec3, Vec3) {
        match self {
            Self::Analytic(d) => d.d1(uv[0], uv[1]),
            Self::Free(s, periods) => {
                let w = self.wrap(uv, *periods);
                s.d1(w[0], w[1])
            }
        }
    }

    /// Brings a closed free-form coordinate back into the surface domain.
    fn wrap(&self, mut uv: [f64; 2], periods: [Option<f64>; 2]) -> [f64; 2] {
        let start = self.start();
        for d in 0..2 {
            uv[d] = match periods[d] {
                Some(p) if uv[d] < start[d] || uv[d] > start[d] + p => {
                    start[d] + (uv[d] - start[d]).rem_euclid(p)
                }
                _ => uv[d],
            };
        }
        uv
    }

    /// Parameters of the surface point nearest `p`; `NaN` marks a coordinate
    /// that is undefined at a pole.
    fn invert(&self, p: Point3, hint: Option<[f64; 2]>) -> [f64; 2] {
        let Self::Analytic(descriptor) = self else {
            return self.search(p, hint);
        };
        let angle = |x: f64, y: f64, scale: f64| {
            if x.hypot(y) <= 1e-9 * scale.max(1.0) {
                f64::NAN
            } else {
                y.atan2(x)
            }
        };
        match *descriptor {
            SurfaceDescriptor::Plane { frame } => {
                let (x, y, _) = frame.to_local_coords(p);
                [x, y]
            }
            SurfaceDescriptor::Cylinder { frame, radius } => {
                let (x, y, z) = frame.to_local_coords(p);
                [angle(x, y, radius), z]
            }
            SurfaceDescriptor::Cone {
                frame,
                ref_radius,
                semi_angle,
            } => {
                let (x, y, z) = frame.to_local_coords(p);
                let v = z / semi_angle.cos();
                let r = ref_radius + v * semi_angle.sin();
                let sign = if r < 0.0 { -1.0 } else { 1.0 };
                [angle(sign * x, sign * y, ref_radius), v]
            }
            SurfaceDescriptor::Sphere { frame, radius } => {
                let (x, y, z) = frame.to_local_coords(p);
                [angle(x, y, radius), z.atan2(x.hypot(y))]
            }
            SurfaceDescriptor::Torus {
                frame,
                major_radius,
                ..
            } => {
                let (x, y, z) = frame.to_local_coords(p);
                [
                    angle(x, y, major_radius),
                    z.atan2(x.hypot(y) - major_radius),
                ]
            }
            _ => [f64::NAN; 2],
        }
    }

    /// Gauss-Newton point inversion, seeded by `hint` or by a grid scan.
    fn search(&self, p: Point3, hint: Option<[f64; 2]>) -> [f64; 2] {
        let Self::Free(surface, periods) = self else {
            return [f64::NAN; 2];
        };
        let d = surface.domain();
        let refine = |mut uv: [f64; 2]| {
            for _ in 0..40 {
                let r = p - surface.point(uv[0], uv[1]);
                let (su, sv) = surface.d1(uv[0], uv[1]);
                let Some(step) = solve(su, sv, r) else { break };
                for (k, range) in [d.u, d.v].into_iter().enumerate() {
                    let next = uv[k] + step[k];
                    uv[k] = match periods[k] {
                        Some(period) if next < range.start || next > range.end => {
                            range.start + (next - range.start).rem_euclid(period)
                        }
                        _ => range.clamp(next),
                    };
                }
                if step[0].abs() + step[1].abs() < 1e-14 {
                    break;
                }
            }
            (surface.point(uv[0], uv[1]).distance(p), uv)
        };
        if let Some(hint) = hint.filter(|h| h.iter().all(|v| v.is_finite())) {
            let (error, uv) = refine(self.wrap(hint, *periods));
            // A tolerant edge sits slightly off the surface; its nearest
            // point is still the right one.
            if error <= 1e-4 {
                return uv;
            }
        }
        const GRID: i32 = 24;
        let mut seeds: Vec<(f64, [f64; 2])> = (0..=GRID)
            .flat_map(|i| (0..=GRID).map(move |j| (i, j)))
            .map(|(i, j)| {
                let uv = [
                    d.u.lerp(f64::from(i) / f64::from(GRID)),
                    d.v.lerp(f64::from(j) / f64::from(GRID)),
                ];
                (surface.point(uv[0], uv[1]).distance(p), uv)
            })
            .collect();
        seeds.sort_by(|a, b| a.0.total_cmp(&b.0));
        seeds
            .iter()
            .take(4)
            .map(|&(_, uv)| refine(uv))
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map_or([f64::NAN; 2], |(_, uv)| uv)
    }

    /// UV samples of `curve` at `count + 1` equal parameter steps, continuous
    /// across periods. The middle sample fixes the branch.
    pub fn trace(&self, curve: &dyn Curve3d, range: ParamRange, count: usize) -> Vec<[f64; 2]> {
        let mut uv = vec![[f64::NAN; 2]; count + 1];
        let periods = self.periods();
        let mid = count / 2;
        let order = (mid..=count).chain((0..mid).rev());
        for i in order {
            let near = if i == mid {
                None
            } else if i > mid {
                Some(uv[i - 1])
            } else {
                Some(uv[i + 1])
            };
            let t = range.lerp(i as f64 / count as f64);
            let mut value = self.invert(curve.point(t), near);
            if let Some(near) = near {
                for d in 0..2 {
                    if let Some(p) = periods[d].filter(|_| value[d].is_finite()) {
                        value[d] += ((near[d] - value[d]) / p).round() * p;
                    }
                    if value[d].is_nan() {
                        value[d] = near[d];
                    }
                }
            }
            uv[i] = value;
        }
        // A pole at the middle leaves leading gaps; take the neighbour's value.
        #[allow(clippy::needless_range_loop)] // indexes two samples at once
        for d in 0..2 {
            for i in (0..count).rev() {
                if uv[i][d].is_nan() {
                    uv[i][d] = uv[i + 1][d];
                }
            }
            for i in 1..=count {
                if uv[i][d].is_nan() {
                    uv[i][d] = uv[i - 1][d];
                }
            }
        }
        uv
    }
}

/// Least-squares `su * du + sv * dv = r`.
fn solve(su: Vec3, sv: Vec3, r: Vec3) -> Option<[f64; 2]> {
    let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let det = a * c - b * b;
    if det.is_nan() || det <= 1e-12 * (a * c).max(1e-30) {
        return None;
    }
    let (x, y) = (su.dot(r), sv.dot(r));
    Some([(c * x - b * y) / det, (a * y - b * x) / det])
}

/// A p-curve in the same parameter as its 3D edge curve.
pub(super) enum PCurve {
    /// `origin + t * dir` with a unit `dir`.
    Line { origin: [f64; 2], dir: [f64; 2] },
    Spline {
        degree: usize,
        knots: Vec<f64>,
        mults: Vec<usize>,
        poles: Vec<[f64; 2]>,
    },
}

impl PCurve {
    pub fn point(&self, t: f64) -> [f64; 2] {
        match self {
            Self::Line { origin, dir } => [origin[0] + t * dir[0], origin[1] + t * dir[1]],
            Self::Spline {
                degree,
                knots,
                poles,
                ..
            } => {
                // Poles come in per-segment groups of `degree - 1` interior points.
                let last = knots.len() - 2;
                let seg = knots
                    .partition_point(|&k| k <= t)
                    .saturating_sub(1)
                    .min(last);
                let s = (t - knots[seg]) / (knots[seg + 1] - knots[seg]);
                if *degree == 1 {
                    return mix(poles[seg], poles[seg + 1], s);
                }
                let h = |i: usize| knots[i + 1] - knots[i];
                let n = knots.len() - 1;
                let (b1, b2) = (poles[2 * seg + 1], poles[2 * seg + 2]);
                let b0 = if seg == 0 {
                    poles[0]
                } else {
                    mix(poles[2 * seg], b1, h(seg - 1) / (h(seg - 1) + h(seg)))
                };
                let b3 = if seg + 1 == n {
                    poles[2 * n + 1]
                } else {
                    mix(b2, poles[2 * seg + 3], h(seg) / (h(seg) + h(seg + 1)))
                };
                let (a, b, c) = (mix(b0, b1, s), mix(b1, b2, s), mix(b2, b3, s));
                mix(mix(a, b, s), mix(b, c, s), s)
            }
        }
    }
}

fn mix(a: [f64; 2], b: [f64; 2], s: f64) -> [f64; 2] {
    [a[0] + (b[0] - a[0]) * s, a[1] + (b[1] - a[1]) * s]
}

pub(super) struct Fitted {
    pub curve: PCurve,
    /// Largest distance between the surface along the p-curve and the 3D curve.
    pub error: f64,
}

impl PCurve {
    pub fn translate(&mut self, by: [f64; 2]) {
        let add = |p: &mut [f64; 2]| {
            p[0] += by[0];
            p[1] += by[1];
        };
        match self {
            Self::Line { origin, .. } => add(origin),
            Self::Spline { poles, .. } => poles.iter_mut().for_each(add),
        }
    }
}

/// Fits the p-curve of `curve` on `target`.
pub(super) fn fit(target: &Target, curve: &dyn Curve3d, range: ParamRange) -> KernelResult<Fitted> {
    let mut count = 16;
    loop {
        let uv = target.trace(curve, range, count);
        // Give up at once on a curve that is nowhere near the surface.
        let off = uv.iter().enumerate().any(|(i, &p)| {
            let t = range.lerp(i as f64 / count as f64);
            let gap = target.point(p).distance(curve.point(t));
            gap.is_nan() || gap > 1e-3
        });
        if off {
            return Err(unsupported("edge curve does not lie on the face surface"));
        }
        let times: Vec<f64> = (0..=count)
            .map(|i| range.lerp(i as f64 / count as f64))
            .collect();
        let pcurve = straight(&times, &uv).unwrap_or_else(|| hermite(target, curve, &times, &uv));
        let mut error: f64 = 0.0;
        for i in 0..count {
            for k in 0..=4 {
                let t = times[i] + (times[i + 1] - times[i]) * f64::from(k) / 4.0;
                error = error.max(target.point(pcurve.point(t)).distance(curve.point(t)));
            }
        }
        if error <= 5e-8 || count >= 512 {
            if error.is_nan() || error > 1e-4 {
                return Err(unsupported(format!(
                    "cannot express an edge as a p-curve (deviation {error:.2e})"
                )));
            }
            return Ok(Fitted {
                curve: pcurve,
                error,
            });
        }
        count *= 2;
    }
}

fn straight(times: &[f64], uv: &[[f64; 2]]) -> Option<PCurve> {
    let (t0, t1) = (times[0], times[times.len() - 1]);
    let (a, b) = (uv[0], uv[uv.len() - 1]);
    let linear = times.iter().zip(uv).all(|(&t, p)| {
        let q = mix(a, b, (t - t0) / (t1 - t0));
        (p[0] - q[0]).abs() <= 1e-10 && (p[1] - q[1]).abs() <= 1e-10
    });
    if !linear {
        return None;
    }
    let slope = [(b[0] - a[0]) / (t1 - t0), (b[1] - a[1]) / (t1 - t0)];
    let length = slope[0].hypot(slope[1]);
    Some(if (length - 1.0).abs() <= 1e-10 {
        let dir = [slope[0] / length, slope[1] / length];
        PCurve::Line {
            origin: [a[0] - t0 * dir[0], a[1] - t0 * dir[1]],
            dir,
        }
    } else {
        PCurve::Spline {
            degree: 1,
            knots: vec![t0, t1],
            mults: vec![2, 2],
            poles: vec![a, b],
        }
    })
}

/// C1 cubic through the samples, with slopes from the surface derivatives.
fn hermite(target: &Target, curve: &dyn Curve3d, times: &[f64], uv: &[[f64; 2]]) -> PCurve {
    let n = times.len() - 1;
    let slope = |i: usize| -> [f64; 2] {
        let (su, sv) = target.d1(uv[i]);
        solve(su, sv, curve.d1(times[i])).unwrap_or_else(|| {
            // One-sided second-order difference at a pole.
            let (a, b, c) = match i {
                0 => (0, 1, 2),
                _ if i == n => (n, n - 1, n - 2),
                _ => (i - 1, i, i + 1),
            };
            let mut out = [0.0; 2];
            for d in 0..2 {
                out[d] = if i == 0 || i == n {
                    (-3.0 * uv[a][d] + 4.0 * uv[b][d] - uv[c][d]) / (times[c] - times[a])
                } else {
                    (uv[c][d] - uv[a][d]) / (times[c] - times[a])
                };
            }
            out
        })
    };
    let mut poles = vec![uv[0]];
    for i in 0..n {
        let h = (times[i + 1] - times[i]) / 3.0;
        let (m0, m1) = (slope(i), slope(i + 1));
        poles.push([uv[i][0] + h * m0[0], uv[i][1] + h * m0[1]]);
        poles.push([uv[i + 1][0] - h * m1[0], uv[i + 1][1] - h * m1[1]]);
    }
    poles.push(uv[n]);
    let mut mults = vec![2; n + 1];
    (mults[0], mults[n]) = (4, 4);
    PCurve::Spline {
        degree: 3,
        knots: times.to_vec(),
        mults,
        poles,
    }
}
