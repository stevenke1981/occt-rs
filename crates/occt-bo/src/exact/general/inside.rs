//! Parameter-space trims, point-in-face and point-in-solid on exact geometry.

use std::f64::consts::TAU;
use std::sync::Arc;

use occt_core::{Curve3d, KernelResult};
use occt_geom::Line3d;
use occt_math::{BBox3, Point3, Vec3};

use super::curve::{self, Roots};
use super::load::{Face, Use};
use super::pool::Pool;
use super::surf::{Kind, Surf};
use super::unsupported;

/// Continuous parameter-space samples of `curve` on `surf` from `a` to `b`.
pub(super) fn pcurve(surf: &Surf, curve: &dyn Curve3d, a: f64, b: f64, n: usize) -> Vec<[f64; 2]> {
    let mut uv = Vec::with_capacity(n + 1);
    let mut bad = Vec::with_capacity(n + 1);
    for i in 0..=n {
        let p = curve.point(a + (b - a) * i as f64 / n as f64);
        uv.push(match uv.last() {
            Some(&previous) => surf.invert_near(p, previous),
            None => surf.invert(p),
        });
        bad.push(surf.singular(p));
    }
    for i in 0..=n {
        if !bad[i] {
            continue;
        }
        let near = (1..=n).find_map(|d| {
            if i >= d && !bad[i - d] {
                Some(uv[i - d][0])
            } else if i + d <= n && !bad[i + d] {
                Some(uv[i + d][0])
            } else {
                None
            }
        });
        if let Some(u) = near {
            uv[i][0] = u;
        }
    }
    for i in 1..=n {
        let near = uv[i - 1];
        surf.unwrap_near(&mut uv[i], near);
    }
    uv
}

pub(super) fn sample_count(curve: &dyn Curve3d) -> usize {
    if curve.descriptor().is_some() {
        128
    } else {
        384
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Place {
    In,
    On,
    Out,
}

/// One directed boundary curve with its parameter-space image.
pub(super) struct Side {
    /// `None` for a degenerate (pole) line, which only exists in parameters.
    curve: Option<Arc<dyn Curve3d>>,
    a: f64,
    b: f64,
    speed: f64,
    bbox: BBox3,
    forward: bool,
    /// Samples in traversal order.
    uv: Vec<[f64; 2]>,
}

impl Side {
    pub fn new(surf: &Surf, curve: Arc<dyn Curve3d>, a: f64, b: f64, forward: bool) -> Self {
        let n = sample_count(curve.as_ref());
        let mut uv = pcurve(surf, curve.as_ref(), a, b, n);
        if !forward {
            uv.reverse();
        }
        Self {
            speed: curve::speed(curve.as_ref(), a, b),
            bbox: curve::bbox(curve.as_ref(), a, b),
            curve: Some(curve),
            a,
            b,
            forward,
            uv,
        }
    }

    /// A degenerate parameter line, in traversal order.
    pub fn degenerate(uv: Vec<[f64; 2]>) -> Self {
        Self {
            curve: None,
            a: 0.0,
            b: 1.0,
            speed: 0.0,
            bbox: BBox3::from_point(Point3::ORIGIN),
            forward: true,
            uv,
        }
    }
}

/// A face's boundary prepared for point queries.
pub(super) struct Trim {
    pub surf: Surf,
    sides: Vec<Side>,
}

impl Trim {
    pub fn from_sides(surf: Surf, mut sides: Vec<Side>) -> Self {
        // Great-circle queries need the true boundary only: a sphere seam,
        // used once in each direction, lies inside the face.
        if matches!(surf.kind, Kind::Sphere { .. }) {
            let twin = |x: &Side, y: &Side| match (&x.curve, &y.curve) {
                (Some(a), Some(b)) => {
                    Arc::ptr_eq(a, b) && x.a == y.a && x.b == y.b && x.forward != y.forward
                }
                _ => false,
            };
            let seam: Vec<bool> = sides
                .iter()
                .map(|x| sides.iter().any(|y| twin(x, y)))
                .collect();
            let mut i = 0;
            sides.retain(|_| {
                i += 1;
                !seam[i - 1]
            });
            if sides.iter().all(|x| x.curve.is_none()) {
                sides.clear();
            }
        }
        Self { surf, sides }
    }

    pub fn new(pool: &Pool, face: &Face) -> Self {
        let mut sides: Vec<Side> = face
            .boundary()
            .map(|&(chain, forward): &Use| {
                let c = &pool.chains[chain];
                Side::new(&face.surf, c.curve.clone(), c.a, c.b, forward)
            })
            .collect();
        // Sphere queries use great circles; other carriers need the pole lines.
        if let Kind::Nurbs(n) = &face.surf.kind {
            let window = face.surf.u_window();
            for &(v, point) in &n.poles {
                if !face
                    .singular
                    .iter()
                    .any(|&i| pool.verts.points[i].distance(point) < 1e-6)
                {
                    continue;
                }
                let (a, b) = if v == n.lo[1] {
                    (window[0], window[1])
                } else {
                    (window[1], window[0])
                };
                let uv = (0..=8)
                    .map(|i| [a + (b - a) * f64::from(i) / 8.0, v])
                    .collect();
                sides.push(Side::degenerate(uv));
            }
        }
        Self::from_sides(face.surf.clone(), sides)
    }

    /// Classifies a point assumed to lie on the face's surface.
    pub fn place(&self, p: Point3) -> KernelResult<Place> {
        if self.sides.is_empty() {
            return Ok(Place::In);
        }
        let near = 1e-2 * self.surf.size().clamp(1e-3, 1.0);
        let mut best: Option<(f64, usize, f64)> = None;
        for (i, side) in self.sides.iter().enumerate() {
            let Some(curve) = &side.curve else {
                continue;
            };
            let (lo, hi) = (side.bbox.min, side.bbox.max);
            if p.x < lo.x - near
                || p.y < lo.y - near
                || p.z < lo.z - near
                || p.x > hi.x + near
                || p.y > hi.y + near
                || p.z > hi.z + near
            {
                continue;
            }
            let (t, d) = curve::project(curve.as_ref(), side.a, side.b, p);
            if best.is_none_or(|b| d < b.0) {
                best = Some((d, i, t));
            }
        }
        if let Some((d, i, t)) = best {
            if d < 1e-6 {
                return Ok(Place::On);
            }
            let side = &self.sides[i];
            let margin = 1e-7 * (side.b - side.a);
            if d < near && t > side.a + margin && t < side.b - margin {
                let Some(curve) = &side.curve else {
                    return Err(unsupported("degenerate side in a proximity test"));
                };
                let q = curve.point(t);
                let mut tangent = curve.d1(t);
                if !side.forward {
                    tangent = -tangent;
                }
                let inward = self.surf.gradient(q).cross(tangent);
                let s = (p - q).dot(inward);
                if s.abs() > 0.5 * d * inward.norm() {
                    return Ok(if s > 0.0 { Place::In } else { Place::Out });
                }
            }
        }
        if matches!(self.surf.kind, Kind::Sphere { .. }) {
            self.great_circle(p)
        } else {
            self.uv_ray(p)
        }
    }

    fn uv_ray(&self, p: Point3) -> KernelResult<Place> {
        let q = self.surf.invert(p);
        let directions: [[f64; 2]; 6] = if self.surf.v_periodic() {
            [
                [1.0, 0.4137],
                [0.377, 1.0],
                [-1.0, 0.6211],
                [0.719, -1.0],
                [-0.263, -1.0],
                [1.0, -0.1731],
            ]
        } else if self.surf.u_periodic() {
            [
                [0.0137, 1.0],
                [-0.3119, 1.0],
                [0.2213, -1.0],
                [-0.0571, -1.0],
                [0.7727, 1.0],
                [-0.9137, -1.0],
            ]
        } else {
            [
                [0.8131, 0.5821],
                [-0.5331, 0.8461],
                [-0.9271, -0.3749],
                [0.2957, -0.9553],
                [0.9999, 0.0141],
                [-0.0173, 0.9998],
            ]
        };
        let period = [self.surf.period(0), self.surf.period(1)];
        let shifts = |k: usize| if period[k].is_some() { -4..=4 } else { 0..=0 };
        let span = [period[0].unwrap_or(0.0), period[1].unwrap_or(0.0)];
        let apex = self.surf.apex_v();
        // On a doubly periodic carrier a small face can lie between the fixed
        // rays, so also aim at the boundary itself.
        let mut aimed = Vec::new();
        if self.surf.v_periodic() {
            for side in &self.sides {
                let n = side.uv.len();
                for i in [n / 3, 2 * n / 3] {
                    let [Some(a), Some(b)] = [side.uv.get(i), side.uv.get(i + 1)] else {
                        continue;
                    };
                    let mut d = [0.0; 2];
                    for k in 0..2 {
                        d[k] = 0.5 * (a[k] + b[k]) - q[k];
                        if let Some(period) = period[k] {
                            d[k] -= period * (d[k] / period).round();
                        }
                    }
                    if d[0].hypot(d[1]) > 1e-9 {
                        aimed.push(d);
                    }
                }
            }
        }
        'direction: for d in directions.into_iter().chain(aimed) {
            // A cone face is bounded only on the side away from its apex.
            if apex.is_some_and(|v| (q[1] - v) * d[1] < 0.0) {
                continue;
            }
            let mut first: Option<(f64, f64)> = None;
            for side in &self.sides {
                for w in side.uv.windows(2) {
                    for ku in shifts(0) {
                        for kv in shifts(1) {
                            let shift = [span[0] * f64::from(ku), span[1] * f64::from(kv)];
                            let a = [w[0][0] + shift[0] - q[0], w[0][1] + shift[1] - q[1]];
                            let e = [w[1][0] - w[0][0], w[1][1] - w[0][1]];
                            let det = d[0] * e[1] - d[1] * e[0];
                            if det.abs() < 1e-14 {
                                continue;
                            }
                            let s = (a[0] * e[1] - a[1] * e[0]) / det;
                            let t = (a[0] * d[1] - a[1] * d[0]) / det;
                            if s <= 0.0 || !(-1e-9..=1.0 + 1e-9).contains(&t) {
                                continue;
                            }
                            if first.is_none_or(|f| s < f.0 - 1e-12) {
                                // cross(e, d) < 0 means the ray leaves the face.
                                first = Some((s, -det));
                            } else if first.is_some_and(|f| s < f.0 + 1e-12 && f.1 * -det < 0.0) {
                                continue 'direction;
                            }
                        }
                    }
                }
            }
            match first {
                Some((_, cross)) => {
                    return Ok(if cross < 0.0 { Place::In } else { Place::Out });
                }
                None if !self.surf.v_periodic() => return Ok(Place::Out),
                None => {}
            }
        }
        Err(unsupported("cannot classify a point against a face trim"))
    }

    fn great_circle(&self, p: Point3) -> KernelResult<Place> {
        let center = self.surf.frame.origin;
        let radial = p - center;
        let r = radial.norm();
        let up = radial / r;
        let helper = if up.x.abs() < 0.6 { Vec3::X } else { Vec3::Y };
        let e1 = up.cross(helper) / up.cross(helper).norm();
        let e2 = up.cross(e1);
        // Great circles through a small patch are rare among evenly spread
        // ones, so also aim at its sides.
        let spread = (0..12).map(|k| {
            let angle = 0.2137 + 0.5431 * f64::from(k);
            e1 * angle.cos() + e2 * angle.sin()
        });
        let aimed = self.sides.iter().filter_map(|side| {
            let curve = side.curve.as_ref()?;
            let d = curve.point(side.a + 0.4137 * (side.b - side.a)) - center;
            let w = d - up * d.dot(up);
            (w.norm() > 1e-6 * r).then(|| w / w.norm())
        });
        'direction: for w in spread.chain(aimed) {
            let normal = up.cross(w);
            let mut first: Option<(f64, Vec3, Point3)> = None;
            for side in &self.sides {
                let Some(curve) = &side.curve else {
                    continue;
                };
                let f = |t: f64| normal.dot(curve.point(t) - center);
                let Roots::Isolated { cross, touch } = curve::roots(&f, side.speed, side.a, side.b)
                else {
                    continue 'direction;
                };
                if !touch.is_empty() {
                    continue 'direction;
                }
                for t in cross {
                    let h = curve.point(t);
                    let rel = h - center;
                    let theta = rel.dot(w).atan2(rel.dot(up)).rem_euclid(TAU);
                    let margin = 1e-7 * (side.b - side.a);
                    if first.is_none_or(|f| theta < f.0) {
                        let vertex = t - side.a < margin || side.b - t < margin;
                        let mut tangent = curve.d1(t);
                        if !side.forward {
                            tangent = -tangent;
                        }
                        let tangent = if vertex { Vec3::ZERO } else { tangent };
                        first = Some((theta, tangent, h));
                    }
                }
            }
            let Some((theta, tangent, h)) = first else {
                continue;
            };
            let direction = w * theta.cos() - up * theta.sin();
            let inward = self.surf.gradient(h).cross(tangent);
            let s = direction.dot(inward);
            if s.abs() < 1e-6 * inward.norm().max(1e-12) || inward.norm() < 1e-12 {
                continue;
            }
            return Ok(if s < 0.0 { Place::In } else { Place::Out });
        }
        Err(unsupported(
            "cannot classify a point against a spherical trim",
        ))
    }
}

pub(super) enum Where {
    In,
    Out,
    /// On the boundary; holds the face index.
    On(usize),
}

/// Classifies `p` against the solid made of the given faces by ray parity.
pub(super) fn point_in_solid(trims: &[&Trim], p: Point3, reach: f64) -> KernelResult<Where> {
    for (i, trim) in trims.iter().enumerate() {
        if trim.surf.implicit(p).abs() < 1e-6 && trim.place(p)? != Place::Out {
            return Ok(Where::On(i));
        }
    }
    let directions = [
        [0.5377, 0.6121, 0.5799],
        [-0.7113, 0.3217, 0.6249],
        [0.2311, -0.8837, 0.4067],
        [0.3571, 0.2713, -0.8939],
        [-0.6733, -0.5431, -0.5021],
        [0.9131, -0.1733, 0.3691],
        [-0.1137, 0.9719, -0.2061],
    ];
    'direction: for d in directions {
        let d = Vec3::new(d[0], d[1], d[2]);
        let d = d / d.norm();
        let mut count = 0usize;
        for trim in trims {
            let Ok(ray) = Line3d::from_points(p, p + d * reach) else {
                continue 'direction;
            };
            let range = ray.domain();
            // Ray parameters are distances, matching the unit speed.
            let Roots::Isolated { cross, touch } =
                trim.surf.crossings(&ray, 1.0, range.start, range.end)
            else {
                continue 'direction;
            };
            for t in touch {
                if trim.place(ray.point(t))? != Place::Out {
                    continue 'direction;
                }
            }
            for t in cross {
                let h = ray.point(t);
                match trim.place(h)? {
                    Place::Out => {}
                    Place::On => continue 'direction,
                    Place::In => {
                        if trim.surf.gradient(h).dot(d).abs() < 1e-3 {
                            continue 'direction;
                        }
                        count += 1;
                    }
                }
            }
        }
        return Ok(if count % 2 == 1 {
            Where::In
        } else {
            Where::Out
        });
    }
    Err(unsupported("every classification ray is degenerate"))
}
