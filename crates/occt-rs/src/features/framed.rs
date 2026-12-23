//! Spline surfaces as face carriers: the wires bound the face and points map
//! back to parameters, which the measures, meshers and writers need.

use std::sync::Arc;

use occt_core::{NurbsSurfaceData, ParamRange, Surface, TrimDomain, UvRange};
use occt_math::{Dir3, Point3, Vec3};

#[derive(Debug)]
pub(super) struct Framed {
    inner: Arc<dyn Surface>,
    trim: TrimDomain,
}

/// Whether the two boundaries of each direction coincide.
pub(super) fn closed_directions(surface: &dyn Surface) -> [bool; 2] {
    let d = surface.domain();
    let steps = |r: ParamRange| (0..=8).map(move |k| r.lerp(f64::from(k) / 8.0));
    let joined = |a: Point3, b: Point3| a.distance(b) <= 1e-7;
    [
        steps(d.v).all(|v| joined(surface.point(d.u.start, v), surface.point(d.u.end, v))),
        steps(d.u).all(|u| joined(surface.point(u, d.v.start), surface.point(u, d.v.end))),
    ]
}

impl Framed {
    /// `surface` itself unless it is a spline that cannot locate points yet.
    pub fn wrap(surface: Arc<dyn Surface>) -> Arc<dyn Surface> {
        if surface.descriptor().is_some()
            || surface.trim_domain().is_some()
            || surface.nurbs_surface_data().is_none()
        {
            return surface;
        }
        let natural = surface.domain();
        let (u, v) = (natural.u, natural.v);
        let closed = closed_directions(surface.as_ref());
        let pole = |at: f64| {
            let first = surface.point(u.start, at);
            (0..=8)
                .all(|k| {
                    surface
                        .point(u.lerp(f64::from(k) / 8.0), at)
                        .distance(first)
                        <= 1e-7
                })
                .then_some(at)
        };
        let trim = TrimDomain {
            natural,
            u_period: closed[0].then(|| u.length()),
            v_period: closed[1].then(|| v.length()),
            lower_pole: pole(v.start),
            upper_pole: pole(v.end),
        };
        Arc::new(Self {
            inner: surface,
            trim,
        })
    }

    /// Moves periodic parameters into the range the evaluators accept.
    fn canonical(&self, u: f64, v: f64) -> (f64, f64) {
        let n = self.trim.natural;
        let wrap = |x: f64, r: ParamRange, period: Option<f64>| match period {
            Some(p) if x < r.start || x > r.end => r.start + (x - r.start).rem_euclid(p),
            _ => x,
        };
        (
            wrap(u, n.u, self.trim.u_period),
            wrap(v, n.v, self.trim.v_period),
        )
    }
}

impl Surface for Framed {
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

    fn nurbs_surface_data(&self) -> Option<NurbsSurfaceData> {
        self.inner.nurbs_surface_data()
    }

    fn trim_domain(&self) -> Option<TrimDomain> {
        Some(self.trim)
    }

    fn parameters_of(&self, point: Point3, hint: Option<(f64, f64)>) -> Option<(f64, f64)> {
        let d = self.inner.domain();
        let seeded = |seed: (f64, f64)| {
            let (mut u, mut v) = seed;
            for _ in 0..50 {
                let r = self.point(u, v) - point;
                let (du, dv) = self.d1(u, v);
                let (a, b, c) = (du.dot(du), du.dot(dv), dv.dot(dv));
                let det = a * c - b * b;
                if det <= 0.0 {
                    break;
                }
                let (g, h) = (r.dot(du), r.dot(dv));
                let (su, sv) = ((c * g - b * h) / det, (a * h - b * g) / det);
                (u, v) = self.canonical(u - su, v - sv);
                (u, v) = (d.u.clamp(u), d.v.clamp(v));
                if su.abs() + sv.abs() < 1e-14 {
                    break;
                }
            }
            (self.point(u, v).distance(point) < 1e-5).then_some((u, v))
        };
        hint.and_then(seeded).or_else(|| {
            let mut best = (f64::INFINITY, (d.u.start, d.v.start));
            for i in 0..=64 {
                for j in 0..=16 {
                    let uv = (d.u.lerp(f64::from(i) / 64.0), d.v.lerp(f64::from(j) / 16.0));
                    let distance = self.point(uv.0, uv.1).distance(point);
                    if distance < best.0 {
                        best = (distance, uv);
                    }
                }
            }
            seeded(best.1)
        })
    }
}
