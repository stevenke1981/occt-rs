//! Pieces of exact geometry with bounding intervals that contain them.
//!
//! Lines, circles, ellipses, planes, cylinders, cones, spheres and tori are
//! bounded in closed form and NURBS by Bezier control hulls. Other curves
//! (re-parameterised imported edges) use a chord plus curvature estimate.

use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use occt_core::{Curve3d, SurfaceDescriptor};
use occt_math::{Point3, Vec3};

use super::bezier::{BezierCurve, BezierPatch, H, project, split};

/// How a curve is bounded.
#[derive(Clone, Debug)]
pub(super) enum CurveForm {
    Line,
    /// Ellipse `centre + a cos t + b sin t`.
    Conic {
        centre: Point3,
        a: Vec3,
        b: Vec3,
    },
    Spline,
    Generic,
}

/// How a surface is bounded.
#[derive(Clone, Debug)]
pub(super) enum SurfaceForm {
    Analytic(SurfaceDescriptor),
    Spline,
}

#[derive(Clone, Debug)]
pub(super) enum Cell {
    Point(Point3),
    Curve {
        t: [f64; 2],
        hull: Option<Arc<Vec<H>>>,
    },
    Surface {
        u: [f64; 2],
        v: [f64; 2],
        hull: Option<Arc<BezierPatch>>,
    },
}

/// Geometry of one vertex, edge or face.
#[derive(Clone, Debug)]
pub(super) enum Geometry {
    Point(Point3),
    Curve {
        curve: Arc<dyn Curve3d>,
        form: CurveForm,
    },
    Surface {
        surface: Arc<dyn occt_core::Surface>,
        form: SurfaceForm,
    },
}

fn dot(n: Vec3, p: Point3) -> f64 {
    n.x * p.x + n.y * p.y + n.z * p.z
}

/// Range of `a cos t + b sin t` over `[t0, t1]`.
pub(super) fn sinusoid(a: f64, b: f64, t0: f64, t1: f64) -> (f64, f64) {
    let at = |t: f64| {
        let (s, c) = t.sin_cos();
        a * c + b * s
    };
    let (x, y) = (at(t0), at(t1));
    let (mut lo, mut hi) = (x.min(y), x.max(y));
    let r = a.hypot(b);
    let peak = b.atan2(a);
    let reaches = |angle: f64| (angle - t0).rem_euclid(TAU) <= t1 - t0;
    if reaches(peak) {
        hi = r;
    }
    if reaches(peak + PI) {
        lo = -r;
    }
    (lo, hi)
}

fn hull_interval(points: &[H], n: Vec3) -> (f64, f64) {
    points
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |m, &p| {
            let d = dot(n, project(p));
            (m.0.min(d), m.1.max(d))
        })
}

fn product(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    let v = [a.0 * b.0, a.0 * b.1, a.1 * b.0, a.1 * b.1];
    (
        v.iter().copied().fold(f64::INFINITY, f64::min),
        v.iter().copied().fold(f64::NEG_INFINITY, f64::max),
    )
}

fn analytic_interval(
    descriptor: SurfaceDescriptor,
    u: [f64; 2],
    v: [f64; 2],
    n: Vec3,
) -> (f64, f64) {
    let corners = |frame: occt_math::Ax3| {
        (
            dot(n, frame.origin),
            n.dot(frame.x_dir.as_vec()),
            n.dot(frame.y_dir.as_vec()),
            n.dot(frame.z_dir.as_vec()),
        )
    };
    let extend = |m: (f64, f64), x: f64| (m.0.min(x), m.1.max(x));
    let empty = (f64::INFINITY, f64::NEG_INFINITY);
    match descriptor {
        SurfaceDescriptor::Plane { frame } => {
            let (c, x, y, _) = corners(frame);
            let mut m = empty;
            for a in u {
                for b in v {
                    m = extend(m, c + a * x + b * y);
                }
            }
            m
        }
        SurfaceDescriptor::Cylinder { frame, radius } => {
            let (c, x, y, z) = corners(frame);
            let arc = sinusoid(x, y, u[0], u[1]);
            (
                c + radius * arc.0 + (v[0] * z).min(v[1] * z),
                c + radius * arc.1 + (v[0] * z).max(v[1] * z),
            )
        }
        SurfaceDescriptor::Cone {
            frame,
            ref_radius,
            semi_angle,
        } => {
            // Linear in v for fixed u, so the end circles bound the piece.
            let (c, x, y, z) = corners(frame);
            let arc = sinusoid(x, y, u[0], u[1]);
            let (s, k) = semi_angle.sin_cos();
            let mut m = empty;
            for t in v {
                let r = ref_radius + t * s;
                m = extend(m, c + r * arc.0 + t * k * z);
                m = extend(m, c + r * arc.1 + t * k * z);
            }
            m
        }
        SurfaceDescriptor::Sphere { frame, radius } => {
            let (c, x, y, z) = corners(frame);
            let arc = sinusoid(x, y, u[0], u[1]);
            let (v0, v1) = (v[0].max(-FRAC_PI_2), v[1].min(FRAC_PI_2));
            // cos v is not negative, so the extremes in u carry over.
            let lo = sinusoid(arc.0, z, v0, v1).0;
            let hi = sinusoid(arc.1, z, v0, v1).1;
            (c + radius * lo, c + radius * hi)
        }
        SurfaceDescriptor::Torus {
            frame,
            major_radius,
            minor_radius,
        } => {
            let (c, x, y, z) = corners(frame);
            let arc = sinusoid(x, y, u[0], u[1]);
            if major_radius >= minor_radius {
                let lo = sinusoid(minor_radius * arc.0, minor_radius * z, v[0], v[1]).0;
                let hi = sinusoid(minor_radius * arc.1, minor_radius * z, v[0], v[1]).1;
                (c + major_radius * arc.0 + lo, c + major_radius * arc.1 + hi)
            } else {
                let cos = sinusoid(1.0, 0.0, v[0], v[1]);
                let radial = (
                    major_radius + minor_radius * cos.0,
                    major_radius + minor_radius * cos.1,
                );
                let p = product(radial, arc);
                let s = sinusoid(0.0, minor_radius * z, v[0], v[1]);
                (c + p.0 + s.0, c + p.1 + s.1)
            }
        }
        _ => (f64::NEG_INFINITY, f64::INFINITY),
    }
}

impl Geometry {
    /// An interval containing `n . p` for every point of the cell.
    pub fn interval(&self, cell: &Cell, n: Vec3) -> (f64, f64) {
        match (self, cell) {
            (_, Cell::Point(p)) => (dot(n, *p), dot(n, *p)),
            (Self::Curve { curve, form }, Cell::Curve { t, hull }) => {
                if let Some(hull) = hull {
                    return hull_interval(hull, n);
                }
                match form {
                    CurveForm::Conic { centre, a, b } => {
                        let c = dot(n, *centre);
                        let r = sinusoid(n.dot(*a), n.dot(*b), t[0], t[1]);
                        (c + r.0, c + r.1)
                    }
                    CurveForm::Line => {
                        let (a, b) = (dot(n, curve.point(t[0])), dot(n, curve.point(t[1])));
                        (a.min(b), a.max(b))
                    }
                    _ => generic_interval(curve.as_ref(), *t, n),
                }
            }
            (Self::Surface { form, .. }, Cell::Surface { u, v, hull }) => {
                if let Some(patch) = hull {
                    return hull_interval(&patch.points, n);
                }
                match form {
                    SurfaceForm::Analytic(d) => analytic_interval(*d, *u, *v, n),
                    SurfaceForm::Spline => (f64::NEG_INFINITY, f64::INFINITY),
                }
            }
            _ => (f64::NEG_INFINITY, f64::INFINITY),
        }
    }

    /// Point at the middle of the cell's parameters.
    pub fn center(&self, cell: &Cell) -> (Point3, [f64; 2]) {
        match (self, cell) {
            (Self::Curve { curve, .. }, Cell::Curve { t, .. }) => {
                let m = 0.5 * (t[0] + t[1]);
                (curve.point(m), [m, 0.0])
            }
            (Self::Surface { surface, .. }, Cell::Surface { u, v, .. }) => {
                let (a, b) = (0.5 * (u[0] + u[1]), 0.5 * (v[0] + v[1]));
                (surface.point(a, b), [a, b])
            }
            (_, Cell::Point(p)) => (*p, [0.0; 2]),
            (Self::Point(p), _) => (*p, [0.0; 2]),
            _ => (Point3::ORIGIN, [0.0; 2]),
        }
    }

    /// Unit surface normal at the middle of a surface cell.
    pub fn normal(&self, uv: [f64; 2]) -> Option<Vec3> {
        match self {
            Self::Surface { surface, .. } => surface.normal(uv[0], uv[1]).map(|d| d.as_vec()),
            _ => None,
        }
    }

    pub fn bounds(&self, cell: &Cell) -> [(f64, f64); 3] {
        [Vec3::X, Vec3::Y, Vec3::Z].map(|n| self.interval(cell, n))
    }

    /// Halves a cell, a surface one along `direction` or else its longer one.
    pub fn split(&self, cell: &Cell, direction: Option<usize>) -> Option<[Cell; 2]> {
        match cell {
            Cell::Point(_) => None,
            Cell::Curve { t, hull } => {
                let m = 0.5 * (t[0] + t[1]);
                let hulls = hull.as_ref().map(|h| split(h, 0.5));
                let (a, b) = match hulls {
                    Some((a, b)) => (Some(Arc::new(a)), Some(Arc::new(b))),
                    None => (None, None),
                };
                Some([
                    Cell::Curve {
                        t: [t[0], m],
                        hull: a,
                    },
                    Cell::Curve {
                        t: [m, t[1]],
                        hull: b,
                    },
                ])
            }
            Cell::Surface { u, v, hull } => {
                let Self::Surface { surface, .. } = self else {
                    return None;
                };
                let (mu, mv) = (0.5 * (u[0] + u[1]), 0.5 * (v[0] + v[1]));
                let along_u = surface.point(u[0], mv).distance(surface.point(mu, mv))
                    + surface.point(mu, mv).distance(surface.point(u[1], mv));
                let along_v = surface.point(mu, v[0]).distance(surface.point(mu, mv))
                    + surface.point(mu, mv).distance(surface.point(mu, v[1]));
                let axis = direction.unwrap_or(usize::from(along_v > along_u));
                if let Some(patch) = hull {
                    let [a, b] = patch.halves(axis);
                    return Some([a, b].map(|p| Cell::Surface {
                        u: p.u,
                        v: p.v,
                        hull: Some(Arc::new(p)),
                    }));
                }
                let make = |u, v| Cell::Surface { u, v, hull: None };
                Some(if axis == 0 {
                    [make([u[0], mu], *v), make([mu, u[1]], *v)]
                } else {
                    [make(*u, [v[0], mv]), make(*u, [mv, v[1]])]
                })
            }
        }
    }
}

/// Chord interval widened by the sampled curvature, for curves without a
/// closed form.
fn generic_interval(curve: &dyn Curve3d, t: [f64; 2], n: Vec3) -> (f64, f64) {
    const SAMPLES: usize = 8;
    let h = (t[1] - t[0]) / SAMPLES as f64;
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    let mut bend = 0.0_f64;
    for i in 0..=SAMPLES {
        let s = t[0] + h * i as f64;
        let d = dot(n, curve.point(s));
        lo = lo.min(d);
        hi = hi.max(d);
        bend = bend.max(curve.d2(s).norm());
    }
    // Twice the linear interpolation error bound.
    let pad = 0.25 * bend * h * h * n.norm();
    (lo - pad, hi + pad)
}

/// Bezier pieces of a curve clipped to `[a, b]` as root cells.
pub(super) fn spline_curve_cells(pieces: &[BezierCurve], a: f64, b: f64) -> Vec<Cell> {
    pieces
        .iter()
        .filter_map(|p| super::bezier::clip_curve(p, a, b))
        .map(|p| Cell::Curve {
            t: p.range,
            hull: Some(Arc::new(p.points)),
        })
        .collect()
}

/// Intervals along the three axes.
pub(super) type Box3 = [(f64, f64); 3];

/// A cell and the geometry it is a piece of.
pub(super) type Piece<'a> = (&'a Geometry, &'a Cell);

/// Lower bound of the distance between two cells from separating directions.
pub(super) fn separation(
    a: Piece<'_>,
    b: Piece<'_>,
    boxes: (&Box3, &Box3),
    directions: &[Vec3],
) -> f64 {
    let gap = |x: (f64, f64), y: (f64, f64)| (y.0 - x.1).max(x.0 - y.1).max(0.0);
    let mut bound = (0..3)
        .map(|k| gap(boxes.0[k], boxes.1[k]).powi(2))
        .sum::<f64>()
        .sqrt();
    for &d in directions {
        let length = d.norm();
        if length <= 1e-12 || !length.is_finite() {
            continue;
        }
        let n = d / length;
        bound = bound.max(gap(a.0.interval(a.1, n), b.0.interval(b.1, n)));
    }
    bound
}
