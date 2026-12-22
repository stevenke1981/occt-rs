//! IGES curve and transformation entities as exact lines, conic arcs and B-splines.

use std::cell::Cell;
use std::f64::consts::TAU;
use std::sync::Arc;

use occt_core::{
    Curve3d, CurveDescriptor, DescriptorCurve, KernelResult, NurbsCurveData, ParamRange,
    RawNurbsCurve3d,
};
use occt_math::{Ax3, Dir3, Point3, Tolerance, Trsf, Vec3};

use super::parse::{Entry, Model, bad};
use crate::swept::project_on_curve;

/// Deepest chain of entities referring to each other.
pub(super) const MAX_DEPTH: u8 = 16;
/// Entity visits of one read: bounds repeated shared references.
const BUDGET: usize = 2_000_000;
const MAX_DEGREE: usize = 25;

/// A bounded curve with exact geometry, running from `start()` to `end()`.
#[derive(Debug, Clone)]
pub(crate) enum Geo {
    Line {
        a: Point3,
        b: Point3,
    },
    /// `origin + rx cos t x + ry sin t y`, `t0 < t1`.
    Conic {
        frame: Ax3,
        rx: f64,
        ry: f64,
        t0: f64,
        t1: f64,
    },
    Spline {
        data: NurbsCurveData,
        t0: f64,
        t1: f64,
    },
}

/// Maps a right- or left-handed frame through a similarity, keeping parameters.
pub(super) fn map_frame(frame: &Ax3, m: &Trsf) -> KernelResult<Ax3> {
    let dir = |d: Dir3| {
        m.try_apply_dir(d)
            .ok_or_else(|| bad("degenerate transformation"))
    };
    let (x_dir, y_dir) = (dir(frame.x_dir)?, dir(frame.y_dir)?);
    let z_dir = Dir3::try_from_vec(x_dir.cross(y_dir)).ok_or_else(|| bad("degenerate frame"))?;
    Ok(Ax3 {
        origin: m.apply_point(frame.origin),
        x_dir,
        y_dir,
        z_dir,
    })
}

/// The uniform scale factor of a placement.
pub(super) fn scale_of(m: &Trsf) -> f64 {
    m.apply_vec(Vec3::X).norm()
}

impl Geo {
    pub fn range(&self) -> (f64, f64) {
        match *self {
            Self::Line { .. } => (0.0, 1.0),
            Self::Conic { t0, t1, .. } | Self::Spline { t0, t1, .. } => (t0, t1),
        }
    }

    /// The same curve run backwards.
    pub fn reversed(&self) -> Self {
        match self {
            &Self::Line { a, b } => Self::Line { a: b, b: a },
            &Self::Conic {
                mut frame,
                rx,
                ry,
                t0,
                t1,
            } => {
                (frame.y_dir, frame.z_dir) = (-frame.y_dir, -frame.z_dir);
                Self::Conic {
                    frame,
                    rx,
                    ry,
                    t0: -t1,
                    t1: -t0,
                }
            }
            Self::Spline { data, t0, t1 } => {
                let mut data = data.clone();
                let sum = data.knots.first().copied().unwrap_or(0.0)
                    + data.knots.last().copied().unwrap_or(0.0);
                data.knots = data.knots.iter().rev().map(|k| sum - k).collect();
                data.control_points.reverse();
                data.weights.reverse();
                Self::Spline {
                    data,
                    t0: sum - t1,
                    t1: sum - t0,
                }
            }
        }
    }

    pub fn transformed(&self, m: &Trsf) -> KernelResult<Self> {
        Ok(match self {
            Self::Line { a, b } => Self::Line {
                a: m.apply_point(*a),
                b: m.apply_point(*b),
            },
            &Self::Conic {
                frame,
                rx,
                ry,
                t0,
                t1,
            } => Self::Conic {
                frame: map_frame(&frame, m)?,
                rx: rx * scale_of(m),
                ry: ry * scale_of(m),
                t0,
                t1,
            },
            Self::Spline { data, t0, t1 } => {
                let mut data = data.clone();
                for p in &mut data.control_points {
                    *p = m.apply_point(*p);
                }
                Self::Spline {
                    data,
                    t0: *t0,
                    t1: *t1,
                }
            }
        })
    }

    /// An exact curve and the parameter range it covers.
    pub fn curve(&self) -> KernelResult<(Arc<dyn Curve3d>, ParamRange)> {
        Ok(match self {
            Self::Line { a, b } => {
                let dir =
                    Dir3::try_from_vec(*b - *a).ok_or_else(|| bad("zero length line segment"))?;
                let range = ParamRange::try_new(0.0, a.distance(*b))?;
                let desc = CurveDescriptor::Line { origin: *a, dir };
                (Arc::new(DescriptorCurve::new(desc, range)), range)
            }
            &Self::Conic {
                mut frame,
                mut rx,
                mut ry,
                mut t0,
                mut t1,
            } => {
                let desc = if (rx - ry).abs() <= 1e-9 * rx.max(ry) {
                    CurveDescriptor::Circle { frame, radius: rx }
                } else {
                    if ry > rx {
                        // The major axis must be the frame's x direction.
                        (frame.x_dir, frame.y_dir) = (frame.y_dir, -frame.x_dir);
                        (rx, ry) = (ry, rx);
                        (t0, t1) = (t0 - TAU / 4.0, t1 - TAU / 4.0);
                    }
                    CurveDescriptor::Ellipse {
                        frame,
                        major_radius: rx,
                        minor_radius: ry,
                    }
                };
                let range = ParamRange::try_new(t0, t1)?;
                (Arc::new(DescriptorCurve::new(desc, range)), range)
            }
            Self::Spline { data, t0, t1 } => (
                Arc::new(RawNurbsCurve3d::try_new(data.clone())?),
                ParamRange::try_new(*t0, *t1)?,
            ),
        })
    }

    pub fn point(&self, t: f64) -> KernelResult<Point3> {
        Ok(match self {
            Self::Line { a, b } => *a + (*b - *a) * t,
            &Self::Conic { frame, rx, ry, .. } => {
                let (s, c) = t.sin_cos();
                frame.to_world_point(rx * c, ry * s, 0.0)
            }
            Self::Spline { data, .. } => RawNurbsCurve3d::try_new(data.clone())?.point(t),
        })
    }

    pub fn start(&self) -> KernelResult<Point3> {
        self.point(self.range().0)
    }

    pub fn end(&self) -> KernelResult<Point3> {
        self.point(self.range().1)
    }

    /// Whether the whole curve stays within `tol` of its start.
    pub fn is_point(&self, tol: f64) -> KernelResult<bool> {
        let (curve, range) = match self {
            Self::Line { a, b } => return Ok(a.distance(*b) <= tol),
            _ => self.curve()?,
        };
        let first = curve.point(range.start);
        Ok((1..=8).all(|i| curve.point(range.lerp(f64::from(i) / 8.0)).distance(first) <= tol))
    }

    /// Restricts the curve to the run between two points lying on it.
    pub fn trim_to(&self, from: Point3, to: Point3, tol: f64) -> KernelResult<Self> {
        let off = || bad("edge vertex does not lie on its curve");
        let check = |p: Point3, q: Point3| (p.distance(q) <= tol).then_some(()).ok_or_else(off);
        let trimmed = match self {
            Self::Line { a, b } => {
                let d = *b - *a;
                let at = |p: Point3| *a + d * ((p - *a).dot(d) / d.dot(d));
                check(at(from), from)?;
                check(at(to), to)?;
                Self::Line { a: from, b: to }
            }
            &Self::Conic { frame, rx, ry, .. } => {
                let angle = |p: Point3| {
                    let (x, y, _) = frame.to_local_coords(p);
                    (y / ry).atan2(x / rx)
                };
                let (t0, mut t1) = (angle(from), angle(to));
                if t1 <= t0 || from.distance(to) <= tol {
                    t1 += TAU;
                }
                let out = Self::Conic {
                    frame,
                    rx,
                    ry,
                    t0,
                    t1,
                };
                check(out.start()?, from)?;
                check(out.end()?, to)?;
                out
            }
            Self::Spline { data, t0, t1 } => {
                let curve = RawNurbsCurve3d::try_new(data.clone())?;
                let domain = ParamRange::try_new(*t0, *t1)?;
                let (s0, d0) = project_on_curve(&curve, domain, from);
                let (s1, d1) = project_on_curve(&curve, domain, to);
                if d0 > tol || d1 > tol || s1 <= s0 {
                    return Err(off());
                }
                Self::Spline {
                    data: data.clone(),
                    t0: s0,
                    t1: s1,
                }
            }
        };
        Ok(trimmed)
    }
}

/// Shared state of one read.
pub(super) struct Source<'a> {
    pub model: &'a Model,
    budget: Cell<usize>,
}

impl<'a> Source<'a> {
    pub fn new(model: &'a Model) -> Self {
        Self {
            model,
            budget: Cell::new(BUDGET),
        }
    }

    pub fn entry(&self, pointer: usize) -> KernelResult<&'a Entry> {
        let left = self
            .budget
            .get()
            .checked_sub(1)
            .ok_or_else(|| bad("entity references expand beyond the supported size"))?;
        self.budget.set(left);
        self.model.entry(pointer)
    }

    pub fn typed(&self, pointer: usize, etype: u32) -> KernelResult<&'a Entry> {
        let e = self.entry(pointer)?;
        if e.etype != etype {
            return Err(e.error(format_args!("expected entity type {etype}")));
        }
        Ok(e)
    }

    /// The transformation chain that starts at a directory matrix pointer.
    pub fn matrix(&self, pointer: usize, depth: u8) -> KernelResult<Trsf> {
        if pointer == 0 {
            return Ok(Trsf::IDENTITY);
        }
        let e = self.typed(pointer, 124)?;
        if depth > MAX_DEPTH {
            return Err(e.error("cyclic or deeply nested transformation"));
        }
        let v = e.reals(1, 12)?;
        let own = Trsf {
            m: [
                [v[0], v[1], v[2], v[3]],
                [v[4], v[5], v[6], v[7]],
                [v[8], v[9], v[10], v[11]],
            ],
        };
        let loose = Tolerance {
            confusion: 1e-4,
            ..Tolerance::STANDARD
        };
        if own.similarity_scale(loose).is_none() {
            return Err(e.error("transformation is not a similarity"));
        }
        Ok(self.matrix(e.matrix, depth + 1)?.compose(&own))
    }

    /// `outer` followed by the entity's own transformation.
    pub fn placed(&self, e: &Entry, outer: &Trsf) -> KernelResult<Trsf> {
        Ok(outer.compose(&self.matrix(e.matrix, 0)?))
    }

    /// A direction given by a type 123 entity, under the placement of its owner.
    pub fn direction(&self, pointer: usize, outer: &Trsf) -> KernelResult<Dir3> {
        let e = self.typed(pointer, 123)?;
        let m = self.placed(e, outer)?;
        let v = e.point(1)?;
        Dir3::try_from_vec(m.apply_vec(Vec3::new(v.x, v.y, v.z)))
            .ok_or_else(|| e.error("zero direction"))
    }

    pub fn location(&self, pointer: usize, outer: &Trsf) -> KernelResult<Point3> {
        let e = self.typed(pointer, 116)?;
        Ok(self.placed(e, outer)?.apply_point(e.point(1)?))
    }

    /// The pieces of a curve entity, head to tail, mapped by `outer`.
    pub fn curve(&self, pointer: usize, outer: &Trsf) -> KernelResult<Vec<Geo>> {
        let mut pieces = Vec::new();
        self.collect(pointer, outer, 0, &mut pieces)?;
        Ok(pieces)
    }

    fn collect(
        &self,
        pointer: usize,
        outer: &Trsf,
        depth: u8,
        into: &mut Vec<Geo>,
    ) -> KernelResult<()> {
        let e = self.entry(pointer)?;
        if depth > MAX_DEPTH {
            return Err(e.error("cyclic or deeply nested curve"));
        }
        let m = self.placed(e, outer)?;
        let mut local = Vec::new();
        match e.etype {
            100 => local.push(arc(e)?),
            102 => {
                for i in 0..e.count(1, 1)? {
                    let child = e.pointer(2 + i)?;
                    if self.model.entry(child)?.etype != 116 {
                        self.collect(child, &m, depth + 1, into)?;
                    }
                }
                return Ok(());
            }
            104 => local.push(conic(e)?),
            106 => polyline(e, &mut local)?,
            110 if e.form == 0 => {
                let (a, b) = (e.point(1)?, e.point(4)?);
                local.push(Geo::Line { a, b });
            }
            112 => local.push(parametric_spline(e)?),
            126 => local.push(b_spline(e)?),
            // A curve on a surface is taken by its model space representation.
            142 => {
                let model = e.pointer(4)?;
                if model == 0 {
                    return Err(e.unsupported("curve on surface without a model space curve"));
                }
                return self.collect(model, &m, depth + 1, into);
            }
            _ => return Err(e.unsupported("not a supported bounded curve")),
        }
        for geo in local {
            if into.len() >= 1_000_000 {
                return Err(e.error("too many curve segments"));
            }
            into.push(geo.transformed(&m)?);
        }
        Ok(())
    }
}

/// Counterclockwise arc in the plane `z = ZT`.
fn arc(e: &Entry) -> KernelResult<Geo> {
    let zt = e.real(1)?;
    let (cx, cy) = (e.real(2)?, e.real(3)?);
    let (x0, y0) = (e.real(4)? - cx, e.real(5)? - cy);
    let (x1, y1) = (e.real(6)? - cx, e.real(7)? - cy);
    let radius = x0.hypot(y0);
    if !(radius > 0.0 && (x1.hypot(y1) - radius).abs() <= 1e-3 * radius) {
        return Err(e.error("degenerate or inconsistent circular arc"));
    }
    let t0 = y0.atan2(x0);
    let mut t1 = y1.atan2(x1);
    // Coincident end points mean a full circle.
    if (x1 - x0).hypot(y1 - y0) <= 1e-7 * radius || t1 <= t0 {
        t1 += TAU;
    }
    if t1 - t0 > TAU + 1e-12 {
        t1 -= TAU;
    }
    Ok(Geo::Conic {
        frame: plane_frame(Point3::new(cx, cy, zt), 0.0),
        rx: radius,
        ry: radius,
        t0,
        t1,
    })
}

/// A frame in a plane parallel to XY, its x axis turned by `angle`.
fn plane_frame(origin: Point3, angle: f64) -> Ax3 {
    let (s, c) = angle.sin_cos();
    let x_dir = Dir3::try_new(c, s, 0.0).unwrap_or(Dir3::X);
    let y_dir = Dir3::try_new(-s, c, 0.0).unwrap_or(Dir3::Y);
    Ax3 {
        origin,
        x_dir,
        y_dir,
        z_dir: Dir3::Z,
    }
}

/// `A x^2 + B xy + C y^2 + D x + E y + F = 0` in the plane `z = ZT`.
fn conic(e: &Entry) -> KernelResult<Geo> {
    let q = e.reals(1, 6)?;
    let zt = e.real(7)?;
    let (start, end) = ((e.real(8)?, e.real(9)?), (e.real(10)?, e.real(11)?));
    let size = q[..3].iter().fold(0.0_f64, |a, x| a.max(x.abs()));
    let degenerate = || e.error("degenerate conic");
    if size.is_nan() || size <= 0.0 {
        return Err(degenerate());
    }
    // Rotate to the principal axes.
    let angle = 0.5 * q[1].atan2(q[0] - q[2]);
    let (s, c) = angle.sin_cos();
    let l1 = q[0] * c * c + q[1] * c * s + q[2] * s * s;
    let mut l2 = q[0] * s * s - q[1] * c * s + q[2] * c * c;
    let mut d = q[3] * c + q[4] * s;
    let mut g = -q[3] * s + q[4] * c;
    let mut angle = angle;
    let flat = |l: f64| l.abs() <= 1e-10 * size;
    let local = |angle: f64, origin: (f64, f64), p: (f64, f64)| {
        let (s, c) = angle.sin_cos();
        let (x, y) = (p.0 - origin.0, p.1 - origin.1);
        (x * c + y * s, -x * s + y * c)
    };
    let world = |angle: f64, x: f64, y: f64| {
        let (s, c) = angle.sin_cos();
        (x * c - y * s, x * s + y * c)
    };
    if flat(l1) || flat(l2) {
        // Parabola: arrange `l2 y^2 + d x + g y + f = 0`.
        if flat(l2) {
            (l2, d, g) = (l1, g, -d);
            angle += TAU / 4.0;
        }
        if flat(l2) || d.abs() <= 1e-12 * size {
            return Err(degenerate());
        }
        let y0 = -g / (2.0 * l2);
        let x0 = (g * g / (4.0 * l2) - q[5]) / d;
        let mut focal = -d / (4.0 * l2);
        let origin = world(angle, x0, y0);
        if focal < 0.0 {
            focal = -focal;
            angle += TAU / 2.0;
        }
        let frame = plane_frame(Point3::new(origin.0, origin.1, zt), angle);
        let t0 = local(angle, origin, start).1 / (2.0 * focal);
        let t1 = local(angle, origin, end).1 / (2.0 * focal);
        let at = |x: f64, y: f64| frame.to_world_point(x, y, 0.0);
        let poles = [
            at(focal * t0 * t0, 2.0 * focal * t0),
            at(focal * t0 * t1, focal * (t0 + t1)),
            at(focal * t1 * t1, 2.0 * focal * t1),
        ];
        return Ok(quadratic(poles, 1.0));
    }
    let det = l1 * l2;
    if det == 0.0 {
        return Err(degenerate());
    }
    let (cx, cy) = (-d / (2.0 * l1), -g / (2.0 * l2));
    let constant = q[5] + 0.5 * (d * cx + g * cy);
    let (mut a2, mut b2) = (-constant / l1, -constant / l2);
    let origin = world(angle, cx, cy);
    if det > 0.0 {
        if !(a2 > 0.0 && b2 > 0.0) {
            return Err(degenerate());
        }
        let (a, b) = (a2.sqrt(), b2.sqrt());
        let param = |p| {
            let (x, y) = local(angle, origin, p);
            (y / b).atan2(x / a)
        };
        let (t0, mut t1) = (param(start), param(end));
        let closed = (start.0 - end.0).hypot(start.1 - end.1) <= 1e-7 * a.max(b);
        if closed || t1 <= t0 {
            t1 += TAU;
        }
        if t1 - t0 > TAU + 1e-12 {
            t1 -= TAU;
        }
        return Ok(Geo::Conic {
            frame: plane_frame(Point3::new(origin.0, origin.1, zt), angle),
            rx: a,
            ry: b,
            t0,
            t1,
        });
    }
    // Hyperbola: the transverse axis is the one with a positive square.
    if a2 < 0.0 {
        (a2, b2) = (b2, a2);
        angle += TAU / 4.0;
    }
    if !(a2 > 0.0 && b2 < 0.0) {
        return Err(degenerate());
    }
    let (a, b) = (a2.sqrt(), (-b2).sqrt());
    if local(angle, origin, start).0 < 0.0 {
        angle += TAU / 2.0;
    }
    let frame = plane_frame(Point3::new(origin.0, origin.1, zt), angle);
    let param = |p| (local(angle, origin, p).1 / b).asinh();
    let (t0, t1) = (param(start), param(end));
    let at = |t: f64, w: f64| frame.to_world_point(a * t.cosh() / w, b * t.sinh() / w, 0.0);
    let weight = (0.5 * (t1 - t0)).cosh();
    let poles = [at(t0, 1.0), at(0.5 * (t0 + t1), weight), at(t1, 1.0)];
    Ok(quadratic(poles, weight))
}

/// Exact rational quadratic for a conic arc given its poles and middle weight.
fn quadratic(poles: [Point3; 3], weight: f64) -> Geo {
    Geo::Spline {
        data: NurbsCurveData {
            degree: 2,
            knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            control_points: poles.to_vec(),
            weights: vec![1.0, weight, 1.0],
        },
        t0: 0.0,
        t1: 1.0,
    }
}

/// Copious data forms that describe a path become straight segments.
fn polyline(e: &Entry, into: &mut Vec<Geo>) -> KernelResult<()> {
    if !matches!(e.form, 11..=13 | 63) {
        return Err(e.unsupported("copious data is not a path"));
    }
    let interpretation = e.int(1)?;
    let (first, width, common) = match interpretation {
        1 => (4, 2, e.real(3)?),
        2 => (3, 3, 0.0),
        3 => (3, 6, 0.0),
        _ => return Err(e.error("unknown interpretation flag")),
    };
    let n = usize::try_from(e.int(2)?).map_err(|_| e.error("negative point count"))?;
    e.fits(n, width, first)?;
    let mut points = Vec::with_capacity(n);
    for i in 0..n {
        let at = first + i * width;
        let z = if width == 2 { common } else { e.real(at + 2)? };
        points.push(Point3::new(e.real(at)?, e.real(at + 1)?, z));
    }
    if e.form == 63 {
        points.extend(points.first().copied());
    }
    for pair in points.windows(2) {
        if pair[0].distance(pair[1]) > 0.0 {
            into.push(Geo::Line {
                a: pair[0],
                b: pair[1],
            });
        }
    }
    Ok(())
}

fn b_spline(e: &Entry) -> KernelResult<Geo> {
    let upper = e.count(1, 3)?;
    let degree = e.count(2, 0)?;
    let n = upper + 1;
    if !(1..=MAX_DEGREE).contains(&degree) || n <= degree {
        return Err(e.error("invalid B-spline degree or pole count"));
    }
    let knots = e.reals(7, n + degree + 1)?;
    let mut at = 7 + knots.len();
    let weights = e.reals(at, n)?;
    at += n;
    let poles = e.reals(at, 3 * n)?;
    at += 3 * n;
    if weights.iter().any(|&w| w.is_nan() || w <= 0.0) {
        return Err(e.error("weights must be positive"));
    }
    occt_core::validate_nurbs_knots(&knots, n, degree, "IGES 126")?;
    let (lo, hi) = (knots[degree], knots[n]);
    let (mut t0, mut t1) = (e.real(at)?.max(lo), e.real(at + 1)?.min(hi));
    if t0.is_nan() || t1.is_nan() || t0 >= t1 {
        (t0, t1) = (lo, hi);
    }
    Ok(Geo::Spline {
        data: NurbsCurveData {
            degree,
            knots,
            control_points: poles
                .chunks_exact(3)
                .map(|p| Point3::new(p[0], p[1], p[2]))
                .collect(),
            weights,
        },
        t0,
        t1,
    })
}

/// Piecewise cubic polynomials as a B-spline with triple interior knots.
fn parametric_spline(e: &Entry) -> KernelResult<Geo> {
    let segments = e.count(4, 13)?;
    if segments == 0 {
        return Err(e.error("spline without segments"));
    }
    let breaks = e.reals(5, segments + 1)?;
    let mut poles: Vec<Point3> = Vec::with_capacity(3 * segments + 1);
    let mut knots = vec![breaks[0]; 4];
    let mut at = 5 + breaks.len();
    for i in 0..segments {
        let h = breaks[i + 1] - breaks[i];
        if h.is_nan() || h <= 0.0 {
            return Err(e.error("breakpoints must increase"));
        }
        let c = e.reals(at, 12)?;
        at += 12;
        let pole = |k: usize| {
            let axis = |o: usize| {
                let (a, b, q, d) = (c[o], c[o + 1] * h, c[o + 2] * h * h, c[o + 3] * h * h * h);
                match k {
                    0 => a,
                    1 => a + b / 3.0,
                    2 => a + (2.0 * b + q) / 3.0,
                    _ => a + b + q + d,
                }
            };
            Point3::new(axis(0), axis(4), axis(8))
        };
        if i == 0 {
            poles.push(pole(0));
        }
        poles.extend((1..4).map(pole));
        knots.extend([breaks[i + 1]; 3]);
    }
    knots.push(breaks[segments]);
    let weights = vec![1.0; poles.len()];
    Ok(Geo::Spline {
        data: NurbsCurveData {
            degree: 3,
            knots,
            control_points: poles,
            weights,
        },
        t0: breaks[0],
        t1: breaks[segments],
    })
}
