//! Edge and profile curves: analytic conics, B-splines, polylines, trimmed,
//! composite and offset curves, turned into a curve plus range between two vertices.

use std::f64::consts::TAU;
use std::sync::Arc;

use occt_core::{
    Curve3d, CurveDescriptor, DescriptorCurve, KernelResult, NurbsCurveData, ParamRange,
    RawNurbsCurve3d,
};
use occt_math::{Ax3, Point3, Tolerance};

use super::args::{Args, parse_ref, split_top_level_args, unsupported};
use super::{StepEntity, StepLoader};
use crate::step_units::{component, invalid};
use crate::swept::{CompositeCurve, OffsetCurve, ShiftedCurve, project_on_curve};

/// Parameter of a point on an analytic trimming basis.
type Parameter = Box<dyn Fn(Point3) -> f64>;

/// Longest chain of curves or surfaces referring to each other.
pub(super) const MAX_NESTING: u8 = 16;

pub(super) enum Geometry {
    Analytic(CurveDescriptor),
    Parabola { frame: Ax3, focal: f64 },
    Hyperbola { frame: Ax3, a: f64, b: f64 },
    Spline(NurbsCurveData),
    Other(Arc<dyn Curve3d>),
}

/// A curve with a finite run from `from` to `to`; `from > to` runs backwards.
pub(super) struct Bounded {
    pub curve: Arc<dyn Curve3d>,
    pub from: f64,
    pub to: f64,
}

type Edge = (Arc<dyn Curve3d>, ParamRange);

fn analytic(desc: CurveDescriptor, range: ParamRange) -> Arc<dyn Curve3d> {
    Arc::new(DescriptorCurve::new(desc, range))
}

fn spline(data: NurbsCurveData) -> KernelResult<(Arc<dyn Curve3d>, ParamRange)> {
    let curve = RawNurbsCurve3d::try_new(data)?;
    let domain = curve.domain();
    Ok((Arc::new(curve), domain))
}

fn reversed(mut data: NurbsCurveData) -> NurbsCurveData {
    let sum =
        data.knots.first().copied().unwrap_or(0.0) + data.knots.last().copied().unwrap_or(0.0);
    data.knots = data.knots.iter().rev().map(|k| sum - k).collect();
    data.control_points.reverse();
    data.weights.reverse();
    data
}

/// Exact rational quadratic for a conic arc given its poles and middle weight.
fn quadratic(poles: [Point3; 3], weight: f64) -> KernelResult<Edge> {
    spline(NurbsCurveData {
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        control_points: poles.to_vec(),
        weights: vec![1.0, weight, 1.0],
    })
}

fn parabola_arc(frame: Ax3, focal: f64, t0: f64, t1: f64) -> KernelResult<Edge> {
    let at = |t: f64| frame.to_world_point(focal * t * t, 2.0 * focal * t, 0.0);
    let middle = frame.to_world_point(focal * t0 * t1, focal * (t0 + t1), 0.0);
    quadratic([at(t0), middle, at(t1)], 1.0)
}

fn hyperbola_arc(frame: Ax3, a: f64, b: f64, t0: f64, t1: f64) -> KernelResult<Edge> {
    let at = |t: f64, w: f64| frame.to_world_point(a * t.cosh() / w, b * t.sinh() / w, 0.0);
    let weight = (0.5 * (t1 - t0)).cosh();
    quadratic(
        [at(t0, 1.0), at(0.5 * (t0 + t1), weight), at(t1, 1.0)],
        weight,
    )
}

impl StepLoader<'_> {
    pub(super) fn curve_geometry(&self, id: u64, depth: u8) -> KernelResult<Geometry> {
        if depth > MAX_NESTING {
            return Err(invalid(format!("cyclic or deeply nested curve #{id}")));
        }
        let e = self.entity(id)?;
        if let Some(data) = self.spline_curve(e)? {
            return Ok(Geometry::Spline(data));
        }
        let args = Args::of(e);
        let frame = || self.load_axis2(args.id_at(1)?);
        Ok(match e.entity_type.as_str() {
            "SURFACE_CURVE"
            | "SEAM_CURVE"
            | "INTERSECTION_CURVE"
            | "BOUNDED_SURFACE_CURVE"
            | "TRIMMED_CURVE" => return self.curve_geometry(args.id_at(1)?, depth + 1),
            "LINE" => {
                let origin = self.load_point(args.id_at(1)?)?;
                let vector = self.entity(args.id_at(2)?)?;
                let dir = self.load_dir(Args::of(vector).id_at(1)?)?;
                Geometry::Analytic(CurveDescriptor::Line { origin, dir })
            }
            "CIRCLE" => Geometry::Analytic(CurveDescriptor::Circle {
                frame: frame()?,
                radius: self.radius(&args, 2)?,
            }),
            "ELLIPSE" => Geometry::Analytic(CurveDescriptor::Ellipse {
                frame: frame()?,
                major_radius: self.radius(&args, 2)?,
                minor_radius: self.radius(&args, 3)?,
            }),
            "PARABOLA" => Geometry::Parabola {
                frame: frame()?,
                focal: self.radius(&args, 2)?,
            },
            "HYPERBOLA" => Geometry::Hyperbola {
                frame: frame()?,
                a: self.radius(&args, 2)?,
                b: self.radius(&args, 3)?,
            },
            "POLYLINE" => {
                let points = args
                    .ids(1)?
                    .into_iter()
                    .map(|p| self.load_point(p))
                    .collect::<KernelResult<Vec<_>>>()?;
                if points.len() < 2 {
                    return Err(invalid(format!("POLYLINE #{id} needs two points")));
                }
                let last = points.len() - 1;
                let mut knots = vec![0.0];
                knots.extend((0..=last).map(|i| i as f64));
                knots.push(last as f64);
                Geometry::Spline(NurbsCurveData {
                    degree: 1,
                    knots,
                    weights: vec![1.0; points.len()],
                    control_points: points,
                })
            }
            "COMPOSITE_CURVE" => {
                let mut pieces = Vec::new();
                for segment in args.ids(1)? {
                    let segment = self.entity(segment)?;
                    if segment.entity_type != "COMPOSITE_CURVE_SEGMENT" {
                        return Err(unsupported("composite segment", segment));
                    }
                    let segment = Args::of(segment);
                    let part = self.bounded_curve(segment.id_at(2)?, depth + 1)?;
                    let (from, to) = if segment.flag(1) {
                        (part.from, part.to)
                    } else {
                        (part.to, part.from)
                    };
                    pieces.push((part.curve, from, to));
                    if pieces.len() > 10_000 {
                        return Err(invalid(format!("oversized COMPOSITE_CURVE #{id}")));
                    }
                }
                if pieces.is_empty() {
                    return Err(invalid(format!("empty COMPOSITE_CURVE #{id}")));
                }
                Geometry::Other(Arc::new(CompositeCurve { pieces }))
            }
            "OFFSET_CURVE_3D" => {
                let basis = self.bounded_curve(args.id_at(1)?, depth + 1)?;
                Geometry::Other(Arc::new(OffsetCurve {
                    basis: basis.curve,
                    distance: self.length(&args, 2)?,
                    direction: self.load_dir(args.id_at(4)?)?.as_vec(),
                }))
            }
            _ => return Err(unsupported("curve entity", e)),
        })
    }

    /// A curve with its own finite extent: a swept profile or composite segment.
    pub(super) fn bounded_curve(&self, id: u64, depth: u8) -> KernelResult<Bounded> {
        if depth > MAX_NESTING {
            return Err(invalid(format!("cyclic or deeply nested curve #{id}")));
        }
        let e = self.entity(id)?;
        if e.entity_type == "TRIMMED_CURVE" {
            return self.trimmed_curve(e, depth);
        }
        if matches!(
            e.entity_type.as_str(),
            "SURFACE_CURVE" | "SEAM_CURVE" | "INTERSECTION_CURVE"
        ) {
            return self.bounded_curve(Args::of(e).id_at(1)?, depth + 1);
        }
        let extent = self.extent();
        let (curve, range): Edge = match self.curve_geometry(id, depth)? {
            Geometry::Analytic(desc) => {
                let range = if matches!(desc, CurveDescriptor::Line { .. }) {
                    ParamRange::try_new(-extent, extent)?
                } else {
                    ParamRange::try_new(0.0, TAU)?
                };
                (analytic(desc, range), range)
            }
            Geometry::Parabola { frame, focal } => {
                let t = (extent / focal).sqrt();
                parabola_arc(frame, focal, -t, t)?
            }
            Geometry::Hyperbola { frame, a, b } => {
                let t = (extent / a.min(b)).max(1.0).asinh();
                hyperbola_arc(frame, a, b, -t, t)?
            }
            Geometry::Spline(data) => spline(data)?,
            Geometry::Other(curve) => {
                let range = curve.domain();
                (curve, range)
            }
        };
        Ok(Bounded {
            curve,
            from: range.start,
            to: range.end,
        })
    }

    fn trimmed_curve(&self, e: &StepEntity, depth: u8) -> KernelResult<Bounded> {
        let args = Args::of(e);
        let geometry = self.curve_geometry(args.id_at(1)?, depth + 1)?;
        let forward = args.flag(4);
        // Parameter of one trimming select: a point, a value or both.
        let trim = |i: usize| -> KernelResult<(Option<Point3>, Option<f64>)> {
            let inner = args
                .raw(i)?
                .strip_prefix('(')
                .and_then(|s| s.strip_suffix(')'))
                .ok_or_else(|| invalid(format!("invalid trim in #{}", e.id)))?;
            let (mut point, mut value) = (None, None);
            for item in split_top_level_args(inner) {
                if let Some(v) = item.strip_prefix("PARAMETER_VALUE") {
                    let v = v.trim().trim_start_matches('(').trim_end_matches(')');
                    value = Some(super::args::parse_f64(v, "PARAMETER_VALUE")?);
                } else {
                    point = Some(self.load_point(parse_ref(item)?)?);
                }
            }
            Ok((point, value))
        };
        let (start, end) = (trim(2)?, trim(3)?);
        let value = |(point, parameter): (Option<Point3>, Option<f64>),
                     of: &dyn Fn(Point3) -> f64,
                     scale: f64| {
            parameter
                .map(|v| v * scale)
                .or_else(|| point.map(of))
                .ok_or_else(|| invalid(format!("missing trim in #{}", e.id)))
        };
        let (mut from, mut to, curve, period): (f64, f64, Arc<dyn Curve3d>, Option<f64>) =
            match geometry {
                Geometry::Analytic(desc) => {
                    let (of, scale, period): (Parameter, f64, Option<f64>) = match desc {
                        CurveDescriptor::Line { origin, dir } => {
                            // Line parameters count VECTOR magnitudes.
                            let line = self.entity(args.id_at(1)?)?;
                            let magnitude = self.line_magnitude(line, 0)?;
                            (
                                Box::new(move |p| (p - origin).dot(dir.as_vec())),
                                magnitude * self.units.mm,
                                None,
                            )
                        }
                        CurveDescriptor::Circle { frame, .. } => (
                            Box::new(move |p| {
                                let (x, y, _) = frame.to_local_coords(p);
                                y.atan2(x)
                            }),
                            self.units.rad,
                            Some(TAU),
                        ),
                        CurveDescriptor::Ellipse {
                            frame,
                            major_radius,
                            minor_radius,
                        } => (
                            Box::new(move |p| {
                                let (x, y, _) = frame.to_local_coords(p);
                                (y / minor_radius).atan2(x / major_radius)
                            }),
                            self.units.rad,
                            Some(TAU),
                        ),
                        _ => return Err(unsupported("trimmed curve basis", e)),
                    };
                    let from = value(start, &of, scale)?;
                    let to = value(end, &of, scale)?;
                    let range = ParamRange::try_new(from.min(to), from.max(to).max(from.min(to)))?;
                    (from, to, analytic(desc, range), period)
                }
                Geometry::Spline(data) => {
                    let (curve, domain) = spline(data)?;
                    let of = |p| project_on_curve(curve.as_ref(), domain, p).0;
                    let from = value(start, &of, 1.0)?;
                    let to = value(end, &of, 1.0)?;
                    (from, to, curve, None)
                }
                _ => return Err(unsupported("trimmed curve basis", e)),
            };
        if let Some(period) = period {
            if forward && to <= from {
                to += period * ((from - to) / period + 1.0).floor();
            } else if !forward && from <= to {
                from += period * ((to - from) / period + 1.0).floor();
            }
        }
        if !(from.is_finite() && to.is_finite()) || from == to {
            return Err(invalid(format!("empty TRIMMED_CURVE #{}", e.id)));
        }
        Ok(Bounded { curve, from, to })
    }

    fn line_magnitude(&self, e: &StepEntity, depth: u8) -> KernelResult<f64> {
        if depth > MAX_NESTING {
            return Err(invalid("cyclic curve reference"));
        }
        if e.entity_type == "LINE" {
            let vector = self.entity(Args::of(e).id_at(2)?)?;
            return Args::of(vector).number(2);
        }
        self.line_magnitude(self.entity(Args::of(e).id_at(1)?)?, depth + 1)
    }

    /// Geometry of an `EDGE_CURVE` running from `p0` to `p1`.
    pub(super) fn edge_geometry(
        &self,
        id: u64,
        p0: Point3,
        p1: Point3,
        same_sense: bool,
        closed_edge: bool,
    ) -> KernelResult<Edge> {
        let e = self.entity(id)?;
        if e.entity_type == "PCURVE" || component(e, "PCURVE").is_some() {
            return Err(unsupported("edge geometry without a 3D curve", e));
        }
        match self.curve_geometry(id, 0)? {
            Geometry::Analytic(desc) => self.analytic_edge(desc, p0, p1, same_sense),
            Geometry::Parabola { frame, focal } => {
                let t = |p| frame.to_local_coords(p).1 / (2.0 * focal);
                parabola_arc(frame, focal, t(p0), t(p1))
            }
            Geometry::Hyperbola { frame, a, b } => {
                let t = |p| (frame.to_local_coords(p).1 / b).asinh();
                hyperbola_arc(frame, a, b, t(p0), t(p1))
            }
            Geometry::Spline(data) => {
                let (curve, domain) = spline(data.clone())?;
                let ends = self.vertex_parameters(id, curve.as_ref(), domain, p0, p1)?;
                let (from, to, period) =
                    order_parameters(curve.as_ref(), domain, ends, same_sense, closed_edge);
                if from < to && from >= domain.start && to <= domain.end {
                    Ok((curve, ParamRange::try_new(from, to)?))
                } else if from > to && to >= domain.start && from <= domain.end {
                    let (back, _) = spline(reversed(data))?;
                    let sum = domain.start + domain.end;
                    Ok((back, ParamRange::try_new(sum - from, sum - to)?))
                } else {
                    shifted(curve, from, to, period)
                }
            }
            Geometry::Other(curve) => {
                let domain = curve.domain();
                let ends = self.vertex_parameters(id, curve.as_ref(), domain, p0, p1)?;
                let (from, to, period) =
                    order_parameters(curve.as_ref(), domain, ends, same_sense, closed_edge);
                if from < to && from >= domain.start && to <= domain.end {
                    Ok((curve, ParamRange::try_new(from, to)?))
                } else {
                    shifted(curve, from, to, period)
                }
            }
        }
    }

    fn vertex_parameters(
        &self,
        id: u64,
        curve: &dyn Curve3d,
        domain: ParamRange,
        p0: Point3,
        p1: Point3,
    ) -> KernelResult<(f64, f64)> {
        let allowed = (1000.0 * self.units.tol).max(1e-3);
        let (t0, d0) = project_on_curve(curve, domain, p0);
        let (t1, d1) = project_on_curve(curve, domain, p1);
        if d0 > allowed || d1 > allowed {
            return Err(invalid(format!(
                "edge vertex lies {:.3e} mm off curve #{id}",
                d0.max(d1)
            )));
        }
        Ok((t0, t1))
    }

    fn analytic_edge(
        &self,
        desc: CurveDescriptor,
        p0: Point3,
        p1: Point3,
        same_sense: bool,
    ) -> KernelResult<Edge> {
        let flipped = |mut frame: Ax3| {
            if !same_sense {
                frame.y_dir = -frame.y_dir;
                frame.z_dir = -frame.z_dir;
            }
            frame
        };
        let (desc, range) = match desc {
            CurveDescriptor::Line { origin, mut dir } => {
                let mut t0 = (p0 - origin).dot(dir.as_vec());
                let mut t1 = (p1 - origin).dot(dir.as_vec());
                if t1 < t0 {
                    dir = -dir;
                    t0 = (p0 - origin).dot(dir.as_vec());
                    t1 = (p1 - origin).dot(dir.as_vec());
                }
                (
                    CurveDescriptor::Line { origin, dir },
                    ParamRange::try_new(t0, t1)?,
                )
            }
            CurveDescriptor::Circle { frame, radius } => {
                let frame = flipped(frame);
                let range = conic_param_range(&frame, p0, p1, radius, radius)?;
                (CurveDescriptor::Circle { frame, radius }, range)
            }
            CurveDescriptor::Ellipse {
                frame,
                major_radius,
                minor_radius,
            } => {
                let frame = flipped(frame);
                let range = conic_param_range(&frame, p0, p1, major_radius, minor_radius)?;
                (
                    CurveDescriptor::Ellipse {
                        frame,
                        major_radius,
                        minor_radius,
                    },
                    range,
                )
            }
            _ => return Err(invalid("unsupported analytic edge curve")),
        };
        Ok((analytic(desc, range), range))
    }
}

/// Turns projected vertex parameters into a directed run, crossing the seam of
/// closed curves where needed.
fn order_parameters(
    curve: &dyn Curve3d,
    domain: ParamRange,
    (mut from, mut to): (f64, f64),
    same_sense: bool,
    closed_edge: bool,
) -> (f64, f64, Option<f64>) {
    let closed = curve.point(domain.start).distance(curve.point(domain.end))
        <= Tolerance::STANDARD.confusion * 10.0;
    let period = closed.then(|| domain.length());
    let eps = 1e-9 * domain.length().max(1e-300);
    if let Some(period) = period {
        if from >= domain.end - eps {
            from = domain.start;
        }
        let sign = if same_sense { 1.0 } else { -1.0 };
        let mut run = (sign * (to - from)).rem_euclid(period);
        if closed_edge || run <= eps || run >= period - eps {
            run = period;
        }
        to = from + sign * run;
    } else {
        let snap = |t: f64| {
            if (t - domain.start).abs() <= eps {
                domain.start
            } else if (t - domain.end).abs() <= eps {
                domain.end
            } else {
                t
            }
        };
        (from, to) = (snap(from), snap(to));
    }
    (from, to, period)
}

fn shifted(inner: Arc<dyn Curve3d>, from: f64, to: f64, period: Option<f64>) -> KernelResult<Edge> {
    let length = (to - from).abs();
    let range = ParamRange::try_new(0.0, length)?;
    if length == 0.0 {
        return Err(invalid("edge of zero parameter length"));
    }
    Ok((
        Arc::new(ShiftedCurve {
            inner,
            origin: from,
            sign: if to >= from { 1.0 } else { -1.0 },
            period,
            length,
        }),
        range,
    ))
}

fn conic_param_range(
    frame: &Ax3,
    p_start: Point3,
    p_end: Point3,
    major: f64,
    minor: f64,
) -> KernelResult<ParamRange> {
    let (x0, y0, _) = frame.to_local_coords(p_start);
    let a0 = (y0 / minor).atan2(x0 / major);
    if p_start.is_equal(p_end, Tolerance::STANDARD) {
        return ParamRange::try_new(a0, a0 + TAU);
    }
    let (x1, y1, _) = frame.to_local_coords(p_end);
    let mut a1 = (y1 / minor).atan2(x1 / major);
    if a1 <= a0 {
        a1 += TAU;
    }
    ParamRange::try_new(a0, a1)
}
