//! Parameter-space facts of a face surface: inversion, periods and poles.

use std::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use occt_core::{Surface, SurfaceDescriptor};
use occt_math::Point3;

use super::cell::{CurveForm, Geometry, SurfaceForm};
use super::solve;

/// Seeds of the numeric projection in each direction.
const SEEDS: usize = 24;

#[derive(Debug)]
pub(super) struct Carrier {
    pub surface: Arc<dyn Surface>,
    pub form: SurfaceForm,
    pub period: [Option<f64>; 2],
    /// `v` values at which a boundary line collapses to a point.
    pub poles: Vec<f64>,
    seeds: std::sync::OnceLock<Vec<([f64; 2], Point3)>>,
}

impl Carrier {
    pub fn new(surface: Arc<dyn Surface>) -> Self {
        let descriptor = surface.descriptor();
        let form = descriptor.map_or(SurfaceForm::Spline, SurfaceForm::Analytic);
        let domain = surface.domain();
        let closed = |k: usize| {
            let range = if k == 0 { domain.u } else { domain.v };
            let other = if k == 0 { domain.v } else { domain.u };
            (0..=6).all(|i| {
                let o = other.lerp((f64::from(i) + 0.31) / 6.62);
                let (a, b) = if k == 0 {
                    (surface.point(range.start, o), surface.point(range.end, o))
                } else {
                    (surface.point(o, range.start), surface.point(o, range.end))
                };
                a.distance(b) <= 1e-7
            })
        };
        let collapsed = |v: f64| {
            let a = surface.point(domain.u.start, v);
            (1..=6).all(|i| {
                surface
                    .point(domain.u.lerp(f64::from(i) / 6.0), v)
                    .distance(a)
                    <= 1e-7
            })
        };
        let (period, poles) = match descriptor {
            Some(SurfaceDescriptor::Plane { .. }) => ([None, None], Vec::new()),
            Some(SurfaceDescriptor::Cylinder { .. }) => ([Some(TAU), None], Vec::new()),
            Some(SurfaceDescriptor::Cone {
                ref_radius,
                semi_angle,
                ..
            }) => ([Some(TAU), None], vec![-ref_radius / semi_angle.sin()]),
            Some(SurfaceDescriptor::Sphere { .. }) => {
                ([Some(TAU), None], vec![-FRAC_PI_2, FRAC_PI_2])
            }
            Some(SurfaceDescriptor::Torus { .. }) => ([Some(TAU), Some(TAU)], Vec::new()),
            _ => (
                [
                    closed(0).then(|| domain.u.length()),
                    closed(1).then(|| domain.v.length()),
                ],
                [domain.v.start, domain.v.end]
                    .into_iter()
                    .filter(|&v| collapsed(v))
                    .collect(),
            ),
        };
        Self {
            surface,
            form,
            period,
            poles,
            seeds: std::sync::OnceLock::new(),
        }
    }

    pub fn geometry(&self) -> Geometry {
        Geometry::Surface {
            surface: self.surface.clone(),
            form: self.form.clone(),
        }
    }

    pub fn is_spline(&self) -> bool {
        matches!(self.form, SurfaceForm::Spline)
    }

    pub fn point(&self, uv: [f64; 2]) -> Point3 {
        self.surface.point(uv[0], uv[1])
    }

    /// Moves `uv` by whole periods to the branch nearest `near`.
    pub fn unwrap_near(&self, uv: &mut [f64; 2], near: [f64; 2]) {
        for k in 0..2 {
            if let Some(period) = self.period[k] {
                uv[k] += period * ((near[k] - uv[k]) / period).round();
            }
        }
    }

    /// True where `u` carries no information.
    pub fn singular(&self, p: Point3) -> bool {
        self.poles.iter().any(|&v| {
            self.surface
                .point(self.surface.domain().u.start, v)
                .distance(p)
                <= 1e-7
        })
    }

    /// Parameters of the surface point nearest `p`.
    pub fn invert(&self, p: Point3, hint: Option<[f64; 2]>) -> [f64; 2] {
        let mut uv = self.invert_raw(p, hint);
        if let Some(h) = hint {
            self.unwrap_near(&mut uv, h);
        }
        uv
    }

    fn invert_raw(&self, p: Point3, hint: Option<[f64; 2]>) -> [f64; 2] {
        if let SurfaceForm::Analytic(descriptor) = self.form {
            return match descriptor {
                SurfaceDescriptor::Plane { frame } => {
                    let (x, y, _) = frame.to_local_coords(p);
                    [x, y]
                }
                SurfaceDescriptor::Cylinder { frame, .. } => {
                    let (x, y, z) = frame.to_local_coords(p);
                    [y.atan2(x), z]
                }
                SurfaceDescriptor::Cone {
                    frame,
                    ref_radius,
                    semi_angle,
                } => {
                    let (x, y, z) = frame.to_local_coords(p);
                    let (s, c) = semi_angle.sin_cos();
                    // Both nappes are one surface; take the nearer generator.
                    let rho = x.hypot(y);
                    let near = (rho - ref_radius) * s + z * c;
                    let far = (-rho - ref_radius) * s + z * c;
                    let miss = |v: f64, r: f64| (ref_radius + v * s - r).hypot(v * c - z);
                    if miss(near, rho) <= miss(far, -rho) {
                        [y.atan2(x), near]
                    } else {
                        [(-y).atan2(-x), far]
                    }
                }
                SurfaceDescriptor::Sphere { frame, .. } => {
                    let (x, y, z) = frame.to_local_coords(p);
                    [y.atan2(x), z.atan2(x.hypot(y))]
                }
                SurfaceDescriptor::Torus {
                    frame,
                    major_radius,
                    ..
                } => {
                    let (x, y, z) = frame.to_local_coords(p);
                    [y.atan2(x), z.atan2(x.hypot(y) - major_radius)]
                }
                _ => [0.0, 0.0],
            };
        }
        if let Some((u, v)) = self.surface.parameters_of(p, hint.map(|h| (h[0], h[1]))) {
            return [u, v];
        }
        self.project(p, hint)
    }

    fn project(&self, p: Point3, hint: Option<[f64; 2]>) -> [f64; 2] {
        let geometry = self.geometry();
        let point = Geometry::Point(p);
        let d = self.surface.domain();
        let free = |k: usize, r: occt_core::ParamRange| {
            if self.period[k].is_some() {
                // The evaluator clamps, so wrap afterwards.
                [r.start, r.end]
            } else {
                [r.start, r.end]
            }
        };
        let limits = [free(0, d.u), free(1, d.v)];
        let run = |seed: [f64; 2]| {
            let s = solve::minimise((&point, &limits), (&geometry, &limits), [0.0; 2], seed);
            (s.distance, s.b)
        };
        if let Some(h) = hint {
            let mut h = h;
            for (k, r) in [d.u, d.v].into_iter().enumerate() {
                if let Some(period) = self.period[k] {
                    h[k] = r.start + (h[k] - r.start).rem_euclid(period);
                }
            }
            let found = run(h);
            if found.0 <= 1e-7 {
                return found.1;
            }
        }
        let seeds = self.seeds.get_or_init(|| {
            let mut seeds = Vec::with_capacity((SEEDS + 1) * (SEEDS + 1));
            for i in 0..=SEEDS {
                for j in 0..=SEEDS {
                    let uv = [
                        d.u.lerp(i as f64 / SEEDS as f64),
                        d.v.lerp(j as f64 / SEEDS as f64),
                    ];
                    seeds.push((uv, self.surface.point(uv[0], uv[1])));
                }
            }
            seeds
        });
        let mut near: Vec<(f64, [f64; 2])> = seeds
            .iter()
            .map(|&(uv, q)| (q.distance_squared(p), uv))
            .collect();
        near.sort_by(|a, b| a.0.total_cmp(&b.0));
        near.iter()
            .take(5)
            .map(|&(_, uv)| run(uv))
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map_or([d.u.start, d.v.start], |b| b.1)
    }
}

/// Lines and conics in closed form, others from their spline data.
pub(super) fn curve_form(curve: &dyn occt_core::Curve3d, range: [f64; 2]) -> CurveForm {
    use occt_core::CurveDescriptor;
    match curve.descriptor() {
        Some(CurveDescriptor::Line { .. }) => CurveForm::Line,
        Some(CurveDescriptor::Circle { frame, radius }) => CurveForm::Conic {
            centre: frame.origin,
            a: frame.x_dir * radius,
            b: frame.y_dir * radius,
        },
        Some(CurveDescriptor::Ellipse {
            frame,
            major_radius,
            minor_radius,
        }) => CurveForm::Conic {
            centre: frame.origin,
            a: frame.x_dir * major_radius,
            b: frame.y_dir * minor_radius,
        },
        _ if curve.nurbs_curve_data().is_some() => CurveForm::Spline,
        _ => recognise(curve, range).unwrap_or(CurveForm::Generic),
    }
}

/// Lines and circles hidden behind a re-parameterisation, confirmed by samples.
fn recognise(curve: &dyn occt_core::Curve3d, range: [f64; 2]) -> Option<CurveForm> {
    const N: usize = 32;
    let at = |i: usize| curve.point(range[0] + (range[1] - range[0]) * i as f64 / N as f64);
    let points: Vec<Point3> = (0..=N).map(at).collect();
    let start = points[0];
    let size = points
        .iter()
        .map(|p| p.distance(start))
        .fold(0.0_f64, f64::max);
    let tol = 1e-10 * size.max(1.0);
    let chord = points[N] - start;
    if chord.norm() > tol
        && points
            .iter()
            .all(|&p| (p - start).cross(chord).norm() <= tol * chord.norm())
    {
        return Some(CurveForm::Line);
    }
    // A circle traversed at unit angular speed, either way round.
    let t0 = range[0];
    let (d1, d2) = (curve.d1(t0), curve.d2(t0));
    let radius = d1.norm();
    if radius <= tol || (d2.norm() - radius).abs() > 1e-9 * radius.max(1.0) {
        return None;
    }
    let centre = start + d2;
    let (s, c) = t0.sin_cos();
    let out = -d2;
    let a = out * c - d1 * s;
    let b = out * s + d1 * c;
    let fits = points.iter().enumerate().all(|(i, &p)| {
        let t = range[0] + (range[1] - range[0]) * i as f64 / N as f64;
        let (s, c) = t.sin_cos();
        (centre + a * c + b * s).distance(p) <= tol
    });
    fits.then_some(CurveForm::Conic { centre, a, b })
}
