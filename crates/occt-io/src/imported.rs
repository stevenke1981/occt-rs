//! Surface wrapper for faces of foreign B-Reps: the wires bound the face, and
//! points can be mapped back to surface parameters.

use std::f64::consts::{FRAC_PI_2, TAU};
use std::sync::{Arc, OnceLock};

use occt_core::{NurbsSurfaceData, ParamRange, Surface, SurfaceDescriptor, TrimDomain, UvRange};
use occt_math::{Dir3, Point3, Vec3};

const SEEDS: usize = 32;

#[derive(Debug)]
pub(crate) struct ImportedSurface {
    inner: Arc<dyn Surface>,
    trim: TrimDomain,
    seeds: OnceLock<Vec<(f64, f64, Point3)>>,
}

impl ImportedSurface {
    pub fn new(inner: Arc<dyn Surface>, trim: TrimDomain) -> Self {
        Self {
            inner,
            trim,
            seeds: OnceLock::new(),
        }
    }

    /// Moves periodic parameters into the period evaluators accept.
    fn canonical(&self, u: f64, v: f64) -> (f64, f64) {
        let n = self.trim.natural;
        (
            self.trim
                .u_period
                .map_or(u, |p| crate::swept::wrap(u, n.u.start, p)),
            self.trim
                .v_period
                .map_or(v, |p| crate::swept::wrap(v, n.v.start, p)),
        )
    }

    fn analytic(&self, p: Point3) -> Option<(f64, f64)> {
        let (u, v) = match self.inner.descriptor()? {
            SurfaceDescriptor::Plane { frame } => {
                let (x, y, _) = frame.to_local_coords(p);
                (x, y)
            }
            SurfaceDescriptor::Cylinder { frame, .. } => {
                let (x, y, z) = frame.to_local_coords(p);
                (y.atan2(x), z)
            }
            SurfaceDescriptor::Cone {
                frame,
                ref_radius,
                semi_angle,
            } => {
                let (x, y, z) = frame.to_local_coords(p);
                let v = z / semi_angle.cos();
                let flip = if ref_radius + v * semi_angle.sin() < 0.0 {
                    -1.0
                } else {
                    1.0
                };
                ((flip * y).atan2(flip * x), v)
            }
            SurfaceDescriptor::Sphere { frame, .. } => {
                let (x, y, z) = frame.to_local_coords(p);
                (y.atan2(x), z.atan2(x.hypot(y)))
            }
            SurfaceDescriptor::Torus {
                frame,
                major_radius,
                minor_radius,
            } => {
                let (x, y, z) = frame.to_local_coords(p);
                let u = y.atan2(x);
                let rho = x.hypot(y);
                let outer = (u, z.atan2(rho - major_radius));
                // Self-intersecting tori also reach points through the far side.
                let inner = (u + TAU / 2.0, z.atan2(-rho - major_radius));
                if major_radius >= minor_radius {
                    outer
                } else {
                    let limit = (-major_radius / minor_radius).acos();
                    let miss = |(a, b): (f64, f64)| {
                        let d = self.inner.point(a, b).distance(p);
                        let excess = (b.abs() - limit).max(0.0) * minor_radius;
                        let n = self.trim.natural.v;
                        let allowed = b >= n.start - 1e-9 && b <= n.end + 1e-9;
                        d + if allowed { 0.0 } else { excess + minor_radius }
                    };
                    if miss(outer) <= miss(inner) {
                        outer
                    } else {
                        inner
                    }
                }
            }
            _ => return None,
        };
        Some(self.canonical(u, v))
    }

    /// Damped Gauss-Newton from `seed`; returns parameters and residual distance.
    fn refine(&self, p: Point3, seed: (f64, f64)) -> (f64, f64, f64) {
        let n = self.trim.natural;
        let clamp = |u: f64, v: f64| {
            (
                if self.trim.u_period.is_some() {
                    u
                } else {
                    n.u.clamp(u)
                },
                if self.trim.v_period.is_some() {
                    v
                } else {
                    n.v.clamp(v)
                },
            )
        };
        let distance = |u, v| {
            let (a, b) = self.canonical(u, v);
            self.inner.point(a, b).distance(p)
        };
        let (mut u, mut v) = clamp(seed.0, seed.1);
        let mut best = distance(u, v);
        for _ in 0..40 {
            if best <= 1e-12 {
                break;
            }
            let (a, b) = self.canonical(u, v);
            let (du, dv) = self.inner.d1(a, b);
            let r = self.inner.point(a, b) - p;
            let (e, f, g) = (du.dot(du), du.dot(dv), dv.dot(dv));
            let (x, y) = (du.dot(r), dv.dot(r));
            let det = e * g - f * f;
            let (su, sv) = if det > 1e-14 * e * g && det > 0.0 {
                ((g * x - f * y) / det, (e * y - f * x) / det)
            } else if g > e && g > 0.0 {
                (0.0, y / g)
            } else if e > 0.0 {
                (x / e, 0.0)
            } else {
                break;
            };
            let mut step = 1.0;
            let mut improved = false;
            for _ in 0..12 {
                let (nu, nv) = clamp(u - step * su, v - step * sv);
                let d = distance(nu, nv);
                if d < best {
                    (u, v, best) = (nu, nv, d);
                    improved = true;
                    break;
                }
                step *= 0.5;
            }
            if !improved {
                break;
            }
        }
        (u, v, best)
    }

    fn numeric(&self, p: Point3, hint: Option<(f64, f64)>) -> Option<(f64, f64)> {
        let n = self.trim.natural;
        let mut best = hint.map(|h| self.refine(p, h));
        let scale = 1e-7;
        if best.is_none_or(|b| b.2 > scale) {
            let seeds = self.seeds.get_or_init(|| {
                let mut seeds = Vec::with_capacity((SEEDS + 1) * (SEEDS + 1));
                for i in 0..=SEEDS {
                    let u = n.u.lerp(i as f64 / SEEDS as f64);
                    for j in 0..=SEEDS {
                        let v = n.v.lerp(j as f64 / SEEDS as f64);
                        seeds.push((u, v, self.inner.point(u, v)));
                    }
                }
                seeds
            });
            let mut nearest: Vec<(f64, f64, f64)> = seeds
                .iter()
                .map(|&(u, v, q)| (q.distance_squared(p), u, v))
                .collect();
            let count = 4.min(nearest.len());
            nearest.select_nth_unstable_by(count - 1, |a, b| a.0.total_cmp(&b.0));
            for &(_, u, v) in &nearest[..count] {
                let candidate = self.refine(p, (u, v));
                // Keep the hinted branch unless another is clearly closer.
                if best.is_none_or(|b| candidate.2 < b.2 - 1e-9) {
                    best = Some(candidate);
                }
            }
        }
        best.map(|(u, v, _)| self.canonical(u, v))
    }
}

impl Surface for ImportedSurface {
    fn domain(&self) -> UvRange {
        self.inner.domain()
    }
    fn point(&self, u: f64, v: f64) -> Point3 {
        let (u, v) = self.canonical(u, v);
        self.inner.point(u, v)
    }
    fn d1(&self, u: f64, v: f64) -> (Vec3, Vec3) {
        let (u, v) = self.canonical(u, v);
        self.inner.d1(u, v)
    }
    fn normal(&self, u: f64, v: f64) -> Option<Dir3> {
        let (u, v) = self.canonical(u, v);
        self.inner.normal(u, v)
    }
    fn is_u_periodic(&self) -> bool {
        self.inner.is_u_periodic()
    }
    fn is_v_periodic(&self) -> bool {
        self.inner.is_v_periodic()
    }
    fn descriptor(&self) -> Option<SurfaceDescriptor> {
        self.inner.descriptor()
    }
    fn nurbs_surface_data(&self) -> Option<NurbsSurfaceData> {
        self.inner.nurbs_surface_data()
    }
    fn spline_form(&self) -> Option<NurbsSurfaceData> {
        self.inner.spline_form()
    }
    fn trim_domain(&self) -> Option<TrimDomain> {
        Some(self.trim)
    }
    fn parameters_of(&self, point: Point3, hint: Option<(f64, f64)>) -> Option<(f64, f64)> {
        self.analytic(point).or_else(|| self.numeric(point, hint))
    }
}

/// The whole-surface parameter facts of an analytic descriptor.
pub(crate) fn descriptor_domain(desc: SurfaceDescriptor, extent: f64) -> TrimDomain {
    let range = |start: f64, end: f64| occt_core::ParamRange { start, end };
    let mut trim = TrimDomain {
        natural: UvRange::new(range(0.0, TAU), range(-extent, extent)),
        u_period: Some(TAU),
        v_period: None,
        lower_pole: None,
        upper_pole: None,
    };
    match desc {
        SurfaceDescriptor::Plane { .. } => {
            trim.natural.u = range(-extent, extent);
            trim.u_period = None;
        }
        SurfaceDescriptor::Cone {
            ref_radius,
            semi_angle,
            ..
        } => {
            let apex = -ref_radius / semi_angle.sin();
            if semi_angle > 0.0 {
                trim.lower_pole = Some(apex);
                trim.natural.v = range(apex, apex + 2.0 * extent);
            } else {
                trim.upper_pole = Some(apex);
                trim.natural.v = range(apex - 2.0 * extent, apex);
            }
        }
        SurfaceDescriptor::Sphere { .. } => {
            trim.natural.v = range(-FRAC_PI_2, FRAC_PI_2);
            trim.lower_pole = Some(-FRAC_PI_2);
            trim.upper_pole = Some(FRAC_PI_2);
        }
        SurfaceDescriptor::Torus { .. } => {
            trim.natural.v = range(0.0, TAU);
            trim.v_period = Some(TAU);
        }
        _ => {}
    }
    trim
}

/// Closure and collapsed boundaries of a free-form surface, found by sampling.
pub(crate) fn spline_domain(surface: &dyn Surface) -> TrimDomain {
    let natural = surface.domain();
    let (u, v) = (natural.u, natural.v);
    let samples = |r: ParamRange| (0..=8).map(move |i| r.lerp(f64::from(i) / 8.0));
    let joined = |a: Point3, b: Point3| a.distance(b) <= 1e-6;
    let u_closed = samples(v).all(|b| joined(surface.point(u.start, b), surface.point(u.end, b)));
    let v_closed = samples(u).all(|a| joined(surface.point(a, v.start), surface.point(a, v.end)));
    let pole = |at: f64| {
        let first = surface.point(u.start, at);
        samples(u)
            .all(|a| joined(surface.point(a, at), first))
            .then_some(at)
    };
    TrimDomain {
        natural,
        u_period: u_closed.then(|| u.length()),
        v_period: v_closed.then(|| v.length()),
        lower_pole: pole(v.start),
        upper_pole: pole(v.end),
    }
}
