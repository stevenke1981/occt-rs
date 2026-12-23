//! Fixed 80 column records and the geometry entities of the B-Rep writers.

use std::f64::consts::TAU;

use occt_core::{
    Curve3d, CurveDescriptor, KernelError, KernelResult, NurbsCurveData, NurbsSurfaceData,
    ParamRange, RawNurbsCurve3d, SurfaceDescriptor,
};
use occt_math::{Ax3, Dir3, Point3, Vec3};
use occt_topo::Edge;

/// Status of an entity that stands on its own.
pub(super) const ROOT: &str = "00000000";
/// Status of an entity that is part of its parent.
pub(super) const CHILD: &str = "00010000";
/// A dependent curve in the parameter plane of a surface.
pub(super) const PARAMETRIC: &str = "00010500";

pub(super) fn unsupported(detail: &str) -> KernelError {
    KernelError::UnsupportedOperation {
        detail: format!("IGES export: {detail}"),
    }
}

pub(super) fn real(value: f64) -> String {
    format!("{value:.16E}")
}

fn reals(values: impl IntoIterator<Item = f64>) -> impl Iterator<Item = String> {
    values.into_iter().map(real)
}

/// Packs delimited fields into lines of at most `width` columns.
fn wrap(fields: &[String], width: usize) -> Vec<String> {
    let mut lines = vec![String::new()];
    for (i, field) in fields.iter().enumerate() {
        let end = if i + 1 == fields.len() { ';' } else { ',' };
        let fits = |line: &String| line.len() + field.len() < width;
        if !lines.last().is_some_and(fits) {
            lines.push(String::new());
        }
        if let Some(line) = lines.last_mut() {
            line.push_str(field);
            line.push(end);
        }
    }
    lines.retain(|l| !l.is_empty());
    lines
}

#[derive(Default)]
pub(super) struct Records {
    directory: Vec<String>,
    data: Vec<String>,
    /// Largest written coordinate magnitude, for the global section.
    reach: f64,
}

impl Records {
    /// Appends an entity and returns its directory pointer.
    pub fn add(
        &mut self,
        etype: u32,
        form: u32,
        params: impl IntoIterator<Item = String>,
        status: &str,
        matrix: usize,
    ) -> usize {
        let de = self.directory.len() + 1;
        let start = self.data.len() + 1;
        let fields: Vec<String> = std::iter::once(etype.to_string()).chain(params).collect();
        let lines = wrap(&fields, 64);
        let count = lines.len();
        for line in lines {
            let seq = self.data.len() + 1;
            self.data.push(format!("{line:<64}{de:>8}P{seq:>7}"));
        }
        let zero = 0;
        self.directory.push(format!(
            "{etype:>8}{start:>8}{zero:>8}{zero:>8}{zero:>8}{zero:>8}{matrix:>8}{zero:>8}{status}D{de:>7}"
        ));
        self.directory.push(format!(
            "{etype:>8}{zero:>8}{zero:>8}{count:>8}{form:>8}{:>8}{:>8}{:>8}{zero:>8}D{:>7}",
            "",
            "",
            "",
            de + 1
        ));
        de
    }

    pub fn point(&mut self, p: Point3) -> usize {
        self.reach = self.reach.max(p.x.abs()).max(p.y.abs()).max(p.z.abs());
        self.add(116, 0, reals([p.x, p.y, p.z]).chain(["0".into()]), CHILD, 0)
    }

    pub fn direction(&mut self, d: Dir3) -> usize {
        let v = d.as_vec();
        self.add(123, 0, reals([v.x, v.y, v.z]), CHILD, 0)
    }

    fn matrix(&mut self, origin: Point3, x: Vec3, y: Vec3) -> usize {
        let z = x.cross(y);
        let rows = [
            x.x, y.x, z.x, origin.x, x.y, y.y, z.y, origin.y, x.z, y.z, z.z, origin.z,
        ];
        self.add(124, 0, reals(rows), ROOT, 0)
    }

    pub fn finish(self) -> String {
        let text = |s: &str| format!("{}H{s}", s.len());
        let mut global = vec!["1H,".to_owned(), "1H;".to_owned()];
        global.extend([text("occt-rs"), text("occt-rs.igs")]);
        global.extend([text("occt-rs"), text("occt-rs")]);
        global.extend(["32", "38", "6", "308", "15"].map(str::to_owned));
        global.extend([text("occt-rs"), "1.".into(), "2".into(), text("MM")]);
        global.extend(["1".into(), "0.01".into(), text("20261223.000000")]);
        global.extend([real(1e-7), real(self.reach)]);
        global.extend([text("occt-rs"), text("occt-rs"), "11".into(), "0".into()]);
        global.push(text("20261223.000000"));
        // Both delimiter fields are followed by the delimiter like any other.
        let global = wrap(&global, 72);
        let start = "occt-rs IGES 5.3 export";
        let mut out = format!("{start:<72}S{:>7}\n", 1);
        for (i, line) in global.iter().enumerate() {
            out.push_str(&format!("{line:<72}G{:>7}\n", i + 1));
        }
        for line in self.directory.iter().chain(&self.data) {
            out.push_str(line);
            out.push('\n');
        }
        let totals = format!(
            "S{:>7}G{:>7}D{:>7}P{:>7}",
            1,
            global.len(),
            self.directory.len(),
            self.data.len()
        );
        out.push_str(&format!("{totals:<72}T{:>7}\n", 1));
        out
    }
}

/// The exact geometry of one edge, from its first parameter to its last.
pub(super) enum Curve {
    Line(Point3, Point3),
    Conic {
        frame: Ax3,
        rx: f64,
        ry: f64,
        t0: f64,
        t1: f64,
    },
    Spline(NurbsCurveData, f64, f64),
}

impl Curve {
    pub fn of(edge: &Edge, start: Point3, end: Point3) -> KernelResult<Self> {
        let Some(curve) = &edge.curve else {
            return Ok(Self::Line(start, end));
        };
        let ParamRange { start: t0, end: t1 } = edge.range;
        let conic = |frame, rx, ry| Self::Conic {
            frame,
            rx,
            ry,
            t0,
            t1: t1.min(t0 + TAU),
        };
        Ok(match curve.descriptor() {
            Some(CurveDescriptor::Line { .. }) => Self::Line(curve.point(t0), curve.point(t1)),
            Some(CurveDescriptor::Circle { frame, radius }) => conic(frame, radius, radius),
            Some(CurveDescriptor::Ellipse {
                frame,
                major_radius,
                minor_radius,
            }) => conic(frame, major_radius, minor_radius),
            _ => {
                let data = curve
                    .nurbs_curve_data()
                    .ok_or_else(|| unsupported("edge curve without an analytic or NURBS form"))?;
                // The B-spline must be the same parameterisation as the edge.
                let copy = RawNurbsCurve3d::try_new(data.clone())?;
                let same = [0.0, 0.3, 0.7, 1.0].iter().all(|&f| {
                    let t = edge.range.lerp(f);
                    copy.point(t).distance(curve.point(t)) <= 1e-7
                });
                if !same {
                    return Err(unsupported("edge B-spline differs from its curve"));
                }
                Self::Spline(data, t0, t1)
            }
        })
    }

    pub fn start(&self) -> KernelResult<Point3> {
        Ok(match self {
            Self::Line(a, _) => *a,
            &Self::Conic {
                frame, rx, ry, t0, ..
            } => frame.to_world_point(rx * t0.cos(), ry * t0.sin(), 0.0),
            Self::Spline(data, t0, _) => RawNurbsCurve3d::try_new(data.clone())?.point(*t0),
        })
    }

    pub fn reversed(self) -> Self {
        match self {
            Self::Line(a, b) => Self::Line(b, a),
            Self::Conic {
                mut frame,
                rx,
                ry,
                t0,
                t1,
            } => {
                frame.y_dir = -frame.y_dir;
                Self::Conic {
                    frame,
                    rx,
                    ry,
                    t0: -t1,
                    t1: -t0,
                }
            }
            Self::Spline(mut data, t0, t1) => {
                let sum = data.knots.first().copied().unwrap_or(0.0)
                    + data.knots.last().copied().unwrap_or(0.0);
                data.knots = data.knots.iter().rev().map(|k| sum - k).collect();
                data.control_points.reverse();
                data.weights.reverse();
                Self::Spline(data, sum - t1, sum - t0)
            }
        }
    }

    /// Writes the curve as a type 110, 100, 104 or 126 entity.
    pub fn write(&self, records: &mut Records, status: &str) -> usize {
        match *self {
            Self::Line(a, b) => {
                records.add(110, 0, reals([a.x, a.y, a.z, b.x, b.y, b.z]), status, 0)
            }
            Self::Conic {
                mut frame,
                rx,
                ry,
                mut t0,
                mut t1,
            } => {
                // Open CASCADE starts a whole ellipse on the +x axis of its
                // definition space, whatever start point is given.
                if t1 - t0 >= TAU - 1e-12 && t0.cos() < 0.0 && t0.sin().abs() <= 1e-9 {
                    frame.x_dir = -frame.x_dir;
                    frame.y_dir = -frame.y_dir;
                    (t0, t1) = (t0 - TAU / 2.0, t1 - TAU / 2.0);
                }
                let matrix =
                    records.matrix(frame.origin, frame.x_dir.as_vec(), frame.y_dir.as_vec());
                let at = |t: f64| (rx * t.cos(), ry * t.sin());
                let (a, full) = (at(t0), t1 - t0 >= TAU - 1e-12);
                let b = if full { a } else { at(t1) };
                if (rx - ry).abs() <= 1e-12 * rx {
                    let values = [0.0, 0.0, 0.0, a.0, a.1, b.0, b.1];
                    records.add(100, 0, reals(values), status, matrix)
                } else {
                    let (qa, qc) = (1.0 / (rx * rx), 1.0 / (ry * ry));
                    let values = [qa, 0.0, qc, 0.0, 0.0, -1.0, 0.0, a.0, a.1, b.0, b.1];
                    records.add(104, 1, reals(values), status, matrix)
                }
            }
            Self::Spline(ref data, t0, t1) => spline_curve(records, data, t0, t1, status),
        }
    }
}

fn spline_curve(
    records: &mut Records,
    data: &NurbsCurveData,
    t0: f64,
    t1: f64,
    status: &str,
) -> usize {
    let upper = data.control_points.len() - 1;
    let closed = data.control_points.first() == data.control_points.last();
    let flags = [0, i32::from(closed), i32::from(!data.is_rational()), 0];
    let mut params = vec![upper.to_string(), data.degree.to_string()];
    params.extend(flags.map(|f| f.to_string()));
    params.extend(reals(data.knots.iter().copied()));
    params.extend(reals(data.weights.iter().copied()));
    for p in &data.control_points {
        records.reach = records.reach.max(p.x.abs()).max(p.y.abs()).max(p.z.abs());
        params.extend(reals([p.x, p.y, p.z]));
    }
    params.extend(reals([t0, t1, 0.0, 0.0, 0.0]));
    records.add(126, 0, params, status, 0)
}

fn spline_surface(records: &mut Records, data: &NurbsSurfaceData) -> usize {
    let (nu, nv) = (data.control_grid.len(), data.control_grid[0].len());
    let flags = [0, 0, i32::from(!data.is_rational()), 0, 0];
    let mut params = vec![(nu - 1).to_string(), (nv - 1).to_string()];
    params.extend([data.degree_u.to_string(), data.degree_v.to_string()]);
    params.extend(flags.map(|f| f.to_string()));
    params.extend(reals(data.knots_u.iter().chain(&data.knots_v).copied()));
    for j in 0..nv {
        params.extend(reals((0..nu).map(|i| data.weights[i][j])));
    }
    for j in 0..nv {
        for row in &data.control_grid {
            let p = row[j];
            records.reach = records.reach.max(p.x.abs()).max(p.y.abs()).max(p.z.abs());
            params.extend(reals([p.x, p.y, p.z]));
        }
    }
    params.extend(reals([
        data.knots_u[data.degree_u],
        data.knots_u[nu],
        data.knots_v[data.degree_v],
        data.knots_v[nv],
    ]));
    records.add(128, 0, params, CHILD, 0)
}

/// A surface as IGES describes it.
pub(super) enum Patch {
    Analytic(SurfaceDescriptor),
    Spline(NurbsSurfaceData),
}

/// The normal of an IGES analytic surface at a point on it: away from the axis or
/// centre, and the given normal for planes.
pub(super) fn outward(desc: SurfaceDescriptor, p: Point3) -> Vec3 {
    let radial = |frame: Ax3| {
        let d = p - frame.origin;
        d - frame.z_dir * d.dot(frame.z_dir.as_vec())
    };
    match desc {
        SurfaceDescriptor::Plane { frame } => frame.z_dir.as_vec(),
        SurfaceDescriptor::Cylinder { frame, .. } => radial(frame),
        SurfaceDescriptor::Cone {
            frame, semi_angle, ..
        } => {
            // Tilted against the axis direction in which the radius grows.
            let r = radial(frame);
            let (s, c) = semi_angle.sin_cos();
            let unit = r * (1.0 / r.norm().max(1e-300));
            unit * c - frame.z_dir * (s * nappe(desc, p))
        }
        SurfaceDescriptor::Sphere { frame, .. } => p - frame.origin,
        SurfaceDescriptor::Torus {
            frame,
            major_radius,
            ..
        } => {
            let r = radial(frame);
            p - frame.origin - r * (major_radius / r.norm().max(1e-300))
        }
        _ => Vec3::ZERO,
    }
}

/// `+1` or `-1`: the sign of the signed radius of a cone at the height of `p`.
fn nappe(desc: SurfaceDescriptor, p: Point3) -> f64 {
    match desc {
        SurfaceDescriptor::Cone {
            frame,
            ref_radius,
            semi_angle,
        } => {
            let height = (p - frame.origin).dot(frame.z_dir.as_vec());
            (ref_radius + height * semi_angle.tan()).signum()
        }
        _ => 1.0,
    }
}

impl Patch {
    /// Writes a type 128 or 190 to 198 surface. `samples` are points of the face,
    /// which place the reference circle of a cone.
    pub fn write(&self, records: &mut Records, samples: &[Point3]) -> KernelResult<usize> {
        let desc = match self {
            Self::Spline(data) => return Ok(spline_surface(records, data)),
            &Self::Analytic(desc) => desc,
        };
        let placed = |records: &mut Records, origin, z, x| {
            let origin = records.point(origin);
            (origin, records.direction(z), records.direction(x))
        };
        let de = match desc {
            SurfaceDescriptor::Plane { frame } => {
                let (o, z, x) = placed(records, frame.origin, frame.z_dir, frame.x_dir);
                records.add(190, 1, [o, z, x].map(|d| d.to_string()), CHILD, 0)
            }
            SurfaceDescriptor::Cylinder { frame, radius } => {
                let (o, z, x) = placed(records, frame.origin, frame.z_dir, frame.x_dir);
                let params = [o.to_string(), z.to_string(), real(radius), x.to_string()];
                records.add(192, 1, params, CHILD, 0)
            }
            SurfaceDescriptor::Cone {
                frame,
                ref_radius,
                semi_angle,
            } => {
                // IGES wants a positive radius growing along the axis.
                let slope = semi_angle.tan();
                let (height, radius) = samples
                    .iter()
                    .map(|&p| {
                        let h = (p - frame.origin).dot(frame.z_dir.as_vec());
                        (h, ref_radius + h * slope)
                    })
                    .max_by(|a, b| a.1.abs().total_cmp(&b.1.abs()))
                    .filter(|(_, r)| r.abs() > 1e-9)
                    .ok_or_else(|| unsupported("cone face without extent"))?;
                let axis = if radius * slope >= 0.0 {
                    frame.z_dir
                } else {
                    -frame.z_dir
                };
                let origin = frame.origin + frame.z_dir * height;
                let (o, z, x) = placed(records, origin, axis, frame.x_dir);
                let params = [
                    o.to_string(),
                    z.to_string(),
                    real(radius.abs()),
                    real(semi_angle.abs().to_degrees()),
                    x.to_string(),
                ];
                records.add(194, 1, params, CHILD, 0)
            }
            SurfaceDescriptor::Sphere { frame, radius } => {
                let (o, z, x) = placed(records, frame.origin, frame.z_dir, frame.x_dir);
                let params = [o.to_string(), real(radius), z.to_string(), x.to_string()];
                records.add(196, 1, params, CHILD, 0)
            }
            SurfaceDescriptor::Torus {
                frame,
                major_radius,
                minor_radius,
            } => {
                let (o, z, x) = placed(records, frame.origin, frame.z_dir, frame.x_dir);
                let params = [
                    o.to_string(),
                    z.to_string(),
                    real(major_radius),
                    real(minor_radius),
                    x.to_string(),
                ];
                records.add(198, 1, params, CHILD, 0)
            }
            _ => return Err(unsupported("unknown analytic surface")),
        };
        Ok(de)
    }
}
