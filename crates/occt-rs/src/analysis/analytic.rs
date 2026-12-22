//! Exact lower bounds between whole unbounded analytic geometry. They settle
//! pairs whose minimum is attained along a continuum (parallel planes,
//! coaxial or concentric surfaces), where box subdivision converges slowly.

use occt_core::SurfaceDescriptor;
use occt_math::{Point3, Vec3};

use super::cell::{CurveForm, Geometry, SurfaceForm};

/// The unbounded carrier of an entity.
#[derive(Clone, Copy, Debug)]
pub(super) enum Full {
    Point(Point3),
    Line { o: Point3, d: Vec3 },
    Circle { c: Point3, axis: Vec3, r: f64 },
    Surface(SurfaceDescriptor),
    Unknown,
}

pub(super) fn full(g: &Geometry, range: Option<[f64; 2]>) -> Full {
    match g {
        Geometry::Point(p) => Full::Point(*p),
        Geometry::Surface {
            form: SurfaceForm::Analytic(d),
            ..
        } => Full::Surface(*d),
        Geometry::Curve { curve, form } => match form {
            CurveForm::Line => {
                let [a, b] = range.unwrap_or([0.0, 1.0]);
                let o = curve.point(a);
                match (curve.point(b) - o).try_normalize() {
                    Some(d) => Full::Line { o, d: d.as_vec() },
                    None => Full::Unknown,
                }
            }
            CurveForm::Conic { centre, a, b } => {
                let (ra, rb) = (a.norm(), b.norm());
                if (ra - rb).abs() > 1e-12 * ra.max(1.0) || a.dot(*b).abs() > 1e-12 * ra * rb {
                    return Full::Unknown;
                }
                match a.cross(*b).try_normalize() {
                    Some(n) => Full::Circle {
                        c: *centre,
                        axis: n.as_vec(),
                        r: ra,
                    },
                    None => Full::Unknown,
                }
            }
            _ => Full::Unknown,
        },
        _ => Full::Unknown,
    }
}

/// A profile primitive in the `(r, z)` half plane and its mirror.
#[derive(Clone, Copy)]
enum Profile {
    Point([f64; 2]),
    /// Point and unit direction.
    Line([f64; 2], [f64; 2]),
    Circle([f64; 2], f64),
}

fn profile_distance(a: Profile, b: Profile) -> f64 {
    let sub = |p: [f64; 2], q: [f64; 2]| [p[0] - q[0], p[1] - q[1]];
    let norm = |p: [f64; 2]| p[0].hypot(p[1]);
    let off_line = |p: [f64; 2], o: [f64; 2], d: [f64; 2]| {
        let w = sub(p, o);
        (w[0] * d[1] - w[1] * d[0]).abs()
    };
    match (a, b) {
        (Profile::Point(p), Profile::Point(q)) => norm(sub(p, q)),
        (Profile::Point(p), Profile::Line(o, d)) | (Profile::Line(o, d), Profile::Point(p)) => {
            off_line(p, o, d)
        }
        (Profile::Point(p), Profile::Circle(c, r)) | (Profile::Circle(c, r), Profile::Point(p)) => {
            (norm(sub(p, c)) - r).abs()
        }
        (Profile::Line(o, d), Profile::Line(q, e)) => {
            if (d[0] * e[1] - d[1] * e[0]).abs() <= 1e-12 {
                off_line(q, o, d)
            } else {
                0.0
            }
        }
        (Profile::Line(o, d), Profile::Circle(c, r))
        | (Profile::Circle(c, r), Profile::Line(o, d)) => (off_line(c, o, d) - r).max(0.0),
        (Profile::Circle(c, r), Profile::Circle(k, s)) => {
            let d = norm(sub(c, k));
            (d - r - s).max((r - s).abs() - d).max(0.0)
        }
    }
}

/// Profiles of `f` about the axis `(o, z)`, if it is symmetric about it.
fn profiles(f: Full, o: Point3, z: Vec3) -> Option<Vec<Profile>> {
    let height = |p: Point3| (p - o).dot(z);
    let on_axis = |p: Point3| (p - o).cross(z).norm() <= 1e-10;
    let parallel = |a: Vec3| a.cross(z).norm() <= 1e-12;
    let mirrored = |p: [f64; 2]| [-p[0], p[1]];
    Some(match f {
        Full::Point(p) => {
            let h = height(p);
            let r = (p - o - z * h).norm();
            vec![Profile::Point([r, h]), Profile::Point([-r, h])]
        }
        Full::Circle { c, axis, r } if on_axis(c) && parallel(axis) => {
            vec![
                Profile::Point([r, height(c)]),
                Profile::Point([-r, height(c)]),
            ]
        }
        Full::Line { o: p, d } if on_axis(p) && parallel(d) => {
            vec![Profile::Line([0.0, 0.0], [0.0, 1.0])]
        }
        Full::Surface(SurfaceDescriptor::Plane { frame }) if parallel(frame.z_dir.as_vec()) => {
            vec![Profile::Line([0.0, height(frame.origin)], [1.0, 0.0])]
        }
        Full::Surface(SurfaceDescriptor::Cylinder { frame, radius })
            if on_axis(frame.origin) && parallel(frame.z_dir.as_vec()) =>
        {
            vec![
                Profile::Line([radius, 0.0], [0.0, 1.0]),
                Profile::Line([-radius, 0.0], [0.0, 1.0]),
            ]
        }
        Full::Surface(SurfaceDescriptor::Cone {
            frame,
            ref_radius,
            semi_angle,
        }) if on_axis(frame.origin) && parallel(frame.z_dir.as_vec()) => {
            let sign = frame.z_dir.as_vec().dot(z).signum();
            let (s, c) = semi_angle.sin_cos();
            let p = [ref_radius, height(frame.origin)];
            let d = [s, c * sign];
            vec![Profile::Line(p, d), Profile::Line(mirrored(p), mirrored(d))]
        }
        Full::Surface(SurfaceDescriptor::Sphere { frame, radius }) if on_axis(frame.origin) => {
            vec![Profile::Circle([0.0, height(frame.origin)], radius)]
        }
        Full::Surface(SurfaceDescriptor::Torus {
            frame,
            major_radius,
            minor_radius,
        }) if on_axis(frame.origin) && parallel(frame.z_dir.as_vec()) => {
            let h = height(frame.origin);
            vec![
                Profile::Circle([major_radius, h], minor_radius),
                Profile::Circle([-major_radius, h], minor_radius),
            ]
        }
        _ => return None,
    })
}

/// Axes a geometry can be symmetric about.
fn axis(f: Full) -> Option<(Point3, Vec3)> {
    match f {
        Full::Line { o, d } => Some((o, d)),
        Full::Circle { c, axis, .. } => Some((c, axis)),
        Full::Surface(
            SurfaceDescriptor::Cylinder { frame, .. }
            | SurfaceDescriptor::Cone { frame, .. }
            | SurfaceDescriptor::Torus { frame, .. },
        ) => Some((frame.origin, frame.z_dir.as_vec())),
        _ => None,
    }
}

fn point_distance(p: Point3, f: Full) -> Option<f64> {
    let about = |o: Point3, z: Vec3| {
        let list = profiles(f, o, z)?;
        let q = profiles(Full::Point(p), o, z)?;
        list.iter()
            .map(|&b| profile_distance(q[0], b))
            .min_by(f64::total_cmp)
    };
    match f {
        Full::Point(q) => Some(p.distance(q)),
        Full::Line { o, d } => Some((p - o).cross(d).norm()),
        Full::Circle { c, axis, .. } => about(c, axis),
        Full::Surface(SurfaceDescriptor::Plane { frame }) => {
            Some((p - frame.origin).dot(frame.z_dir.as_vec()).abs())
        }
        Full::Surface(SurfaceDescriptor::Sphere { frame, radius }) => {
            Some((p.distance(frame.origin) - radius).abs())
        }
        Full::Surface(_) => {
            let (o, z) = axis(f)?;
            about(o, z)
        }
        Full::Unknown => None,
    }
}

fn line_distance(o: Point3, d: Vec3, q: Point3, e: Vec3) -> f64 {
    let n = d.cross(e);
    let length = n.norm();
    if length <= 1e-12 {
        (q - o).cross(d).norm()
    } else {
        ((q - o).dot(n) / length).abs()
    }
}

fn ordered(a: Full, b: Full) -> Option<f64> {
    use SurfaceDescriptor as S;
    let parallel = |x: Vec3, y: Vec3| x.cross(y).norm() <= 1e-12;
    let square = |x: Vec3, y: Vec3| x.dot(y).abs() <= 1e-12;
    Some(match (a, b) {
        (Full::Point(p), other) => point_distance(p, other)?,
        (Full::Surface(S::Sphere { frame, radius }), other) => {
            point_distance(frame.origin, other)? - radius
        }
        (Full::Line { o, d }, Full::Line { o: q, d: e }) => line_distance(o, d, q, e),
        (Full::Line { o, d }, Full::Surface(S::Plane { frame }))
            if square(d, frame.z_dir.as_vec()) =>
        {
            (o - frame.origin).dot(frame.z_dir.as_vec()).abs()
        }
        (Full::Line { o, d }, Full::Surface(S::Cylinder { frame, radius })) => {
            let z = frame.z_dir.as_vec();
            let gap = line_distance(o, d, frame.origin, z) - radius;
            if parallel(d, z) { gap.abs() } else { gap }
        }
        (Full::Circle { c, axis, r }, Full::Surface(S::Plane { frame })) => {
            let n = frame.z_dir.as_vec();
            (c - frame.origin).dot(n).abs() - r * axis.cross(n).norm()
        }
        (Full::Surface(S::Plane { frame }), Full::Surface(S::Plane { frame: g }))
            if parallel(frame.z_dir.as_vec(), g.z_dir.as_vec()) =>
        {
            (g.origin - frame.origin).dot(frame.z_dir.as_vec()).abs()
        }
        (
            Full::Surface(S::Cylinder { frame, radius }),
            Full::Surface(S::Cylinder {
                frame: g,
                radius: s,
            }),
        ) if parallel(frame.z_dir.as_vec(), g.z_dir.as_vec()) => {
            let d = (g.origin - frame.origin).cross(frame.z_dir.as_vec()).norm();
            (d - radius - s).max((radius - s).abs() - d)
        }
        (Full::Surface(S::Cylinder { frame, radius }), Full::Surface(S::Plane { frame: g }))
            if square(frame.z_dir.as_vec(), g.z_dir.as_vec()) =>
        {
            (frame.origin - g.origin).dot(g.z_dir.as_vec()).abs() - radius
        }
        _ => return None,
    })
}

/// Whether the two surfaces can touch but never pass through each other.
pub(super) fn only_touching(a: Full, b: Full) -> bool {
    use SurfaceDescriptor as S;
    const SLACK: f64 = 1e-6;
    let parallel = |x: Vec3, y: Vec3| x.cross(y).norm() <= 1e-12;
    // Distance between centres or axes against the two ways of being tangent.
    let apart = |d: f64, r: f64, s: f64| d >= r + s - SLACK || d <= (r - s).abs() + SLACK;
    let ordered = |x: Full, y: Full| match (x, y) {
        (Full::Surface(S::Plane { frame }), Full::Surface(S::Sphere { frame: g, radius })) => {
            (g.origin - frame.origin).dot(frame.z_dir.as_vec()).abs() >= radius - SLACK
        }
        (Full::Surface(S::Plane { frame }), Full::Surface(S::Cylinder { frame: g, radius }))
            if frame.z_dir.as_vec().dot(g.z_dir.as_vec()).abs() <= 1e-12 =>
        {
            (g.origin - frame.origin).dot(frame.z_dir.as_vec()).abs() >= radius - SLACK
        }
        (
            Full::Surface(S::Sphere { frame, radius }),
            Full::Surface(S::Sphere {
                frame: g,
                radius: s,
            }),
        ) => apart(frame.origin.distance(g.origin), radius, s),
        (
            Full::Surface(S::Cylinder { frame, radius }),
            Full::Surface(S::Sphere {
                frame: g,
                radius: s,
            }),
        ) => {
            let d = (g.origin - frame.origin).cross(frame.z_dir.as_vec()).norm();
            // A larger sphere crosses the cylinder even when nearly centred.
            d >= radius + s - SLACK || d <= radius - s + SLACK
        }
        (
            Full::Surface(S::Cylinder { frame, radius }),
            Full::Surface(S::Cylinder {
                frame: g,
                radius: s,
            }),
        ) if parallel(frame.z_dir.as_vec(), g.z_dir.as_vec()) => {
            let d = (g.origin - frame.origin).cross(frame.z_dir.as_vec()).norm();
            apart(d, radius, s)
        }
        _ => false,
    };
    ordered(a, b) || ordered(b, a)
}

/// A distance no two points of the carriers can be closer than.
pub(super) fn lower_bound(a: Full, b: Full) -> f64 {
    let mut best = 0.0_f64;
    for (x, y) in [(a, b), (b, a)] {
        if let Some(d) = ordered(x, y) {
            best = best.max(d);
        }
        if let Some((o, z)) = axis(x) {
            if let (Some(p), Some(q)) = (profiles(x, o, z), profiles(y, o, z)) {
                let d = p
                    .iter()
                    .flat_map(|&s| q.iter().map(move |&t| profile_distance(s, t)))
                    .fold(f64::INFINITY, f64::min);
                if d.is_finite() {
                    best = best.max(d);
                }
            }
        }
    }
    best
}
