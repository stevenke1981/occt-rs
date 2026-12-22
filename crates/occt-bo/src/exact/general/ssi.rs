//! Surface-surface intersection behind one small interface: closed forms first,
//! exact Newton tracing otherwise. Callers only see [`intersect`].

use std::f64::consts::TAU;
use std::sync::Arc;

use occt_core::{Curve3d, KernelResult};
use occt_geom::{Circle3d, Ellipse3d, Line3d};
use occt_math::{Ax3, BBox3, Dir3, Point3, Vec3};

use super::surf::{Kind, Surf};
use super::{trace, traced, unsupported};

/// A surface restricted to the region a face may occupy.
#[derive(Debug, Clone)]
pub(super) struct Patch {
    pub surf: Surf,
    pub lo: [f64; 2],
    pub hi: [f64; 2],
    pub bbox: BBox3,
}

pub(super) struct Branch {
    pub curve: Arc<dyn Curve3d>,
    pub a: f64,
    pub b: f64,
    pub closed: bool,
}

#[derive(Default)]
pub(super) struct Section {
    pub curves: Vec<Branch>,
    /// Points where the surfaces are tangent and may or may not cross.
    pub tangencies: Vec<Point3>,
    /// Points where the surfaces touch without crossing.
    pub touches: Vec<Point3>,
}

const NEAR: f64 = 2e-6;

fn dir(v: Vec3) -> KernelResult<Dir3> {
    Dir3::try_from_vec(v).ok_or_else(|| unsupported("degenerate intersection direction"))
}

impl Section {
    fn circle(&mut self, center: Point3, axis: Dir3, radius: f64) -> KernelResult<()> {
        let frame = Ax3::from_origin_and_z(center, axis);
        self.curves.push(Branch {
            curve: Arc::new(Circle3d::full(frame, radius)?),
            a: 0.0,
            b: TAU,
            closed: true,
        });
        Ok(())
    }

    /// The part of an infinite line that crosses the box.
    fn line(&mut self, origin: Point3, d: Dir3, bb: &BBox3) -> KernelResult<()> {
        let (lo, hi) = line_extent(origin, d, bb);
        let line = Line3d::from_points(origin + d * lo, origin + d * hi)?;
        let range = line.domain();
        self.curves.push(Branch {
            curve: Arc::new(line),
            a: range.start,
            b: range.end,
            closed: false,
        });
        Ok(())
    }

    fn touching_line(&mut self, origin: Point3, d: Dir3, bb: &BBox3) {
        let (lo, hi) = line_extent(origin, d, bb);
        self.touches
            .extend((0..=64).map(|i| origin + d * (lo + (hi - lo) * f64::from(i) / 64.0)));
    }

    fn touching_circle(&mut self, center: Point3, axis: Dir3, radius: f64) {
        let f = Ax3::from_origin_and_z(center, axis);
        self.touches.extend((0..64).map(|i| {
            let (s, c) = (TAU * f64::from(i) / 64.0).sin_cos();
            f.to_world_point(radius * c, radius * s, 0.0)
        }));
    }
}

fn line_extent(origin: Point3, d: Dir3, bb: &BBox3) -> (f64, f64) {
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for i in 0..8 {
        let p = Point3::new(
            if i & 1 == 0 { bb.min.x } else { bb.max.x },
            if i & 2 == 0 { bb.min.y } else { bb.max.y },
            if i & 4 == 0 { bb.min.z } else { bb.max.z },
        );
        let t = (p - origin).dot(d.as_vec());
        lo = lo.min(t);
        hi = hi.max(t);
    }
    (lo - 1.0, hi + 1.0)
}

enum AxisSpec {
    Line(Point3, Vec3),
    Through(Point3),
    Along(Vec3),
}

fn axis_spec(s: &Surf) -> AxisSpec {
    match s.kind {
        Kind::Nurbs(_) => AxisSpec::Along(Vec3::ZERO),
        Kind::Plane => AxisSpec::Along(s.frame.z_dir.as_vec()),
        Kind::Sphere { .. } => AxisSpec::Through(s.frame.origin),
        _ => AxisSpec::Line(s.frame.origin, s.frame.z_dir.as_vec()),
    }
}

/// A line about which both surfaces are surfaces of revolution.
fn common_axis(a: &Surf, b: &Surf) -> Option<(Point3, Vec3)> {
    use AxisSpec::{Along, Line, Through};
    let parallel = |x: Vec3, y: Vec3| x.cross(y).norm() < 1e-10;
    let on = |p: Point3, o: Point3, d: Vec3| (p - o).cross(d).norm() < 1e-8;
    match (axis_spec(a), axis_spec(b)) {
        (Line(p, d), Line(q, e)) => (parallel(d, e) && on(q, p, d)).then_some((p, d)),
        (Line(p, d), Through(c)) | (Through(c), Line(p, d)) => on(c, p, d).then_some((p, d)),
        (Line(p, d), Along(n)) | (Along(n), Line(p, d)) => parallel(d, n).then_some((p, d)),
        (Through(p), Through(q)) => {
            let d = q - p;
            (d.norm() > 1e-8).then(|| (p, d / d.norm()))
        }
        (Through(p), Along(n)) | (Along(n), Through(p)) => Some((p, n)),
        (Along(_), Along(_)) => None,
    }
}

/// Meridian of a surface of revolution in `(radius, height)` coordinates.
enum Meridian {
    /// `n . (rho, h) = c` with `|n| = 1`.
    Line([f64; 2], f64),
    Circle([f64; 2], f64),
}

fn meridian(s: &Surf, origin: Point3, d: Vec3) -> Meridian {
    let h = (s.frame.origin - origin).dot(d);
    let sign = s.frame.z_dir.as_vec().dot(d).signum();
    match s.kind {
        // Free-form surfaces never reach the coaxial solver.
        Kind::Nurbs(_) | Kind::Plane => Meridian::Line([0.0, 1.0], h),
        Kind::Cylinder { r } => Meridian::Line([1.0, 0.0], r),
        Kind::Cone { r, a } => {
            // rho = r + sign * (height - h) * tan(a)
            let (sa, ca) = a.sin_cos();
            Meridian::Line([ca, -sign * sa], r * ca - sign * sa * h)
        }
        Kind::Sphere { r } => Meridian::Circle([0.0, h], r),
        Kind::Torus { major, minor } => Meridian::Circle([major, h], minor),
    }
}

/// Meridian intersection points, each flagged when tangential.
fn meet(a: &Meridian, b: &Meridian) -> Vec<([f64; 2], bool)> {
    match (a, b) {
        (Meridian::Line(n, c), Meridian::Line(m, e)) => {
            let det = n[0] * m[1] - n[1] * m[0];
            if det.abs() < 1e-10 {
                return Vec::new();
            }
            vec![(
                [(c * m[1] - n[1] * e) / det, (n[0] * e - c * m[0]) / det],
                false,
            )]
        }
        (Meridian::Line(n, c), Meridian::Circle(o, r))
        | (Meridian::Circle(o, r), Meridian::Line(n, c)) => {
            let dist = c - (n[0] * o[0] + n[1] * o[1]);
            let foot = [o[0] + n[0] * dist, o[1] + n[1] * dist];
            if dist.abs() > r + NEAR {
                Vec::new()
            } else if dist.abs() > r - NEAR {
                vec![(foot, true)]
            } else {
                let half = (r * r - dist * dist).sqrt();
                [half, -half]
                    .iter()
                    .map(|&k| ([foot[0] - n[1] * k, foot[1] + n[0] * k], false))
                    .collect()
            }
        }
        (Meridian::Circle(o, r), Meridian::Circle(q, s)) => {
            let d = [q[0] - o[0], q[1] - o[1]];
            let len = d[0].hypot(d[1]);
            if len < NEAR || len > r + s + NEAR || len < (r - s).abs() - NEAR {
                return Vec::new();
            }
            let e = [d[0] / len, d[1] / len];
            let x = (len * len + r * r - s * s) / (2.0 * len);
            let foot = [o[0] + e[0] * x, o[1] + e[1] * x];
            if len > r + s - NEAR || len < (r - s).abs() + NEAR {
                return vec![(foot, true)];
            }
            let half = (r * r - x * x).max(0.0).sqrt();
            [half, -half]
                .iter()
                .map(|&k| ([foot[0] - e[1] * k, foot[1] + e[0] * k], false))
                .collect()
        }
    }
}

fn coaxial(a: &Surf, b: &Surf, origin: Point3, d: Vec3, out: &mut Section) -> KernelResult<()> {
    let axis = dir(d)?;
    // Both meridians of a circle pair live in rho >= 0; torus tubes never
    // reach the axis, so negative radii never belong to both surfaces.
    for ([rho, h], tangent) in meet(&meridian(a, origin, d), &meridian(b, origin, d)) {
        let center = origin + d * h;
        if rho < -NEAR {
            continue;
        }
        if rho < NEAR && tangent {
            out.touches.push(center);
        } else if rho < NEAR {
            out.tangencies.push(center);
        } else if tangent {
            out.touching_circle(center, axis, rho);
        } else {
            out.circle(center, axis, rho)?;
        }
    }
    Ok(())
}

fn plane_plane(a: &Surf, b: &Surf, bb: &BBox3, out: &mut Section) -> KernelResult<()> {
    let (n, m) = (a.frame.z_dir.as_vec(), b.frame.z_dir.as_vec());
    let d = n.cross(m);
    if d.norm() < 1e-9 {
        return Ok(());
    }
    let base = bb.min;
    let h = (a.frame.origin - base).dot(n);
    let k = (b.frame.origin - base).dot(m);
    let c = n.dot(m);
    let det = 1.0 - c * c;
    let p = base + n * ((h - c * k) / det) + m * ((k - c * h) / det);
    out.line(p, dir(d)?, bb)
}

fn plane_cylinder(
    plane: &Surf,
    cyl: &Surf,
    r: f64,
    bb: &BBox3,
    out: &mut Section,
) -> KernelResult<bool> {
    let n = plane.frame.z_dir.as_vec();
    let d = cyl.frame.z_dir.as_vec();
    let o = cyl.frame.origin;
    let tilt = n.dot(d);
    let height = (plane.frame.origin - o).dot(n);
    if tilt.abs() < 1e-9 {
        let dist = height;
        let axis = dir(d)?;
        let foot = o + n * dist;
        if dist.abs() > r + NEAR {
            return Ok(true);
        }
        if dist.abs() > r - NEAR {
            out.touching_line(foot, axis, bb);
            return Ok(true);
        }
        let half = (r * r - dist * dist).sqrt();
        let side = d.cross(n);
        out.line(foot + side * half, axis, bb)?;
        out.line(foot - side * half, axis, bb)?;
        return Ok(true);
    }
    let along = d - n * tilt;
    if along.norm() < 1e-9 {
        return Ok(false);
    }
    let center = o + d * (height / tilt);
    let x = dir(along)?;
    let normal = dir(n)?;
    let frame = Ax3::try_from_origin_z_x(center, normal, x)
        .ok_or_else(|| unsupported("degenerate ellipse frame"))?;
    out.curves.push(Branch {
        curve: Arc::new(Ellipse3d::full(frame, r / tilt.abs(), r)?),
        a: 0.0,
        b: TAU,
        closed: true,
    });
    Ok(true)
}

fn parallel_cylinders(
    a: &Surf,
    r: f64,
    b: &Surf,
    s: f64,
    bb: &BBox3,
    out: &mut Section,
) -> KernelResult<bool> {
    let d = a.frame.z_dir.as_vec();
    if d.cross(b.frame.z_dir.as_vec()).norm() > 1e-10 {
        return Ok(false);
    }
    let delta = b.frame.origin - a.frame.origin;
    let offset = delta - d * delta.dot(d);
    let len = offset.norm();
    if len < NEAR || len > r + s + NEAR || len < (r - s).abs() - NEAR {
        return Ok(true);
    }
    let e = offset / len;
    let x = (len * len + r * r - s * s) / (2.0 * len);
    let foot = a.frame.origin + e * x;
    let axis = dir(d)?;
    if len > r + s - NEAR || len < (r - s).abs() + NEAR {
        out.touching_line(foot, axis, bb);
        return Ok(true);
    }
    let half = (r * r - x * x).max(0.0).sqrt();
    let side = d.cross(e);
    out.line(foot + side * half, axis, bb)?;
    out.line(foot - side * half, axis, bb)?;
    Ok(true)
}

fn plane_through_torus_axis(
    plane: &Surf,
    torus: &Surf,
    major: f64,
    minor: f64,
    out: &mut Section,
) -> KernelResult<bool> {
    let n = plane.frame.z_dir.as_vec();
    let d = torus.frame.z_dir.as_vec();
    let o = torus.frame.origin;
    if n.dot(d).abs() > 1e-10 || (plane.frame.origin - o).dot(n).abs() > 1e-8 {
        return Ok(false);
    }
    let radial = d.cross(n);
    for side in [radial, -radial] {
        out.circle(o + side * major, dir(n)?, minor)?;
    }
    Ok(true)
}

/// Intersects two distinct surfaces within their patches.
pub(super) fn intersect(a: &Patch, b: &Patch) -> KernelResult<Section> {
    let mut out = Section::default();
    let mut bb = a.bbox;
    bb.expand_point(b.bbox.min);
    bb.expand_point(b.bbox.max);
    let (x, y) = (&a.surf, &b.surf);
    if matches!(x.kind, Kind::Nurbs(_)) || matches!(y.kind, Kind::Nurbs(_)) {
        traced::intersect(a, b, &mut out)?;
        return Ok(out);
    }
    if x.is_plane() && y.is_plane() {
        plane_plane(x, y, &bb, &mut out)?;
        return Ok(out);
    }
    if let Some((origin, d)) = common_axis(x, y) {
        coaxial(x, y, origin, d, &mut out)?;
        return Ok(out);
    }
    let (p, q) = if y.is_plane() { (y, x) } else { (x, y) };
    let done = match (&p.kind, &q.kind) {
        (Kind::Plane, &Kind::Cylinder { r }) => plane_cylinder(p, q, r, &bb, &mut out)?,
        (Kind::Plane, &Kind::Torus { major, minor }) => {
            plane_through_torus_axis(p, q, major, minor, &mut out)?
        }
        (&Kind::Cylinder { r }, &Kind::Cylinder { r: s }) => {
            parallel_cylinders(p, r, q, s, &bb, &mut out)?
        }
        _ => false,
    };
    if !done {
        trace::intersect(a, b, &mut out)?;
    }
    Ok(out)
}
