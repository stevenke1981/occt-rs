//! Parameter-space view of a trimmed face built through the `Surface` trait:
//! boundary loops, enclosed area and volume flux by Green's theorem, and
//! point containment.

use occt_core::{KernelResult, Surface, SurfaceDescriptor};
use occt_math::{Point3, Vec3};

use crate::curve_match::Segment;
use crate::store::BRepStore;
use crate::types::{Face, Orientation, WireId};

const EDGE_SAMPLES: usize = 24;
const GRID: usize = 16;
const TAU: f64 = std::f64::consts::TAU;
/// Gauss-Legendre nodes and weights on `[-1, 1]`.
const GAUSS: [(f64, f64); 4] = [
    (-0.861_136_311_594_052_6, 0.347_854_845_137_453_85),
    (-0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
    (0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
    (0.861_136_311_594_052_6, 0.347_854_845_137_453_85),
];

/// Integrands evaluated together: area, flux and the three normal components.
type Values = [f64; 5];
type Density<'d> = &'d dyn Fn(f64, f64) -> Values;

fn add(sum: &mut Values, value: Values, weight: f64) {
    for (total, part) in sum.iter_mut().zip(value) {
        *total += part * weight;
    }
}

/// How one wire of a face runs, as seen against the surface normal.
#[derive(Debug, Clone, Copy)]
pub(crate) struct LoopShape {
    /// Positive counter-clockwise; meaningless for loops going round a period.
    pub(crate) area: f64,
    /// Whole `u` periods covered, positive counter-clockwise when the region
    /// lies towards larger `v`.
    pub(crate) winding: i32,
    /// Mean `v` of the loop.
    pub(crate) level: f64,
}

/// One boundary loop unwrapped in parameter space.
struct Loop {
    points: Vec<(f64, f64)>,
    /// Whole periods of `u` covered between the first and last point.
    winding: i32,
    /// Multiplier making the outer loop positive and holes negative.
    factor: f64,
}

pub(crate) struct FaceUv<'a> {
    surface: &'a dyn Surface,
    loops: Vec<Loop>,
    period_u: Option<f64>,
    period_v: Option<f64>,
    planar: bool,
}

/// Integrals over the trimmed region, taken with the surface's normal.
#[derive(Debug, Clone, Copy)]
pub(crate) struct FaceMeasure {
    pub(crate) area: f64,
    /// Integral of `(S - origin) . n dA / 3`.
    pub(crate) flux: f64,
    /// Integral of `n dA`; the sum over a closed shell vanishes.
    pub(crate) vector_area: Vec3,
}

fn periods(surface: &dyn Surface) -> (Option<f64>, Option<f64>) {
    let domain = surface.domain();
    let analytic = matches!(
        surface.descriptor(),
        Some(
            SurfaceDescriptor::Cylinder { .. }
                | SurfaceDescriptor::Cone { .. }
                | SurfaceDescriptor::Sphere { .. }
                | SurfaceDescriptor::Torus { .. }
        )
    );
    let u = surface
        .is_u_periodic()
        .then(|| if analytic { TAU } else { domain.u.length() });
    let v = surface
        .is_v_periodic()
        .then(|| if analytic { TAU } else { domain.v.length() });
    (u, v)
}

/// Damped Gauss-Newton closest point from `seed`.
fn newton(
    surface: &dyn Surface,
    p: Point3,
    seed: (f64, f64),
    periods: (Option<f64>, Option<f64>),
    planar: bool,
) -> (f64, f64, f64) {
    let domain = surface.domain();
    let limit = |x: f64, period: Option<f64>, range: occt_core::ParamRange| {
        if period.is_some() || planar {
            x
        } else {
            range.clamp(x)
        }
    };
    let (mut u, mut v) = seed;
    let mut distance = surface.point(u, v).distance(p);
    for _ in 0..30 {
        if distance <= 1e-12 {
            break;
        }
        let (du, dv) = surface.d1(u, v);
        let delta = p - surface.point(u, v);
        let (a, b, c) = (du.dot(du), du.dot(dv), dv.dot(dv));
        let (r, s) = (du.dot(delta), dv.dot(delta));
        let det = a * c - b * b;
        let (mut step_u, mut step_v) = if det > 1e-14 * a * c {
            ((c * r - b * s) / det, (a * s - b * r) / det)
        } else if a > c && a > 0.0 {
            (r / a, 0.0)
        } else if c > 0.0 {
            (0.0, s / c)
        } else {
            break;
        };
        let mut improved = false;
        for _ in 0..16 {
            let next_u = limit(u + step_u, periods.0, domain.u);
            let next_v = limit(v + step_v, periods.1, domain.v);
            let candidate = surface.point(next_u, next_v).distance(p);
            if candidate < distance {
                (u, v, distance) = (next_u, next_v, candidate);
                improved = true;
                break;
            }
            step_u *= 0.5;
            step_v *= 0.5;
        }
        if !improved {
            break;
        }
    }
    (u, v, distance)
}

/// Closest parameters of `p`, preferring the neighbourhood of `hint`.
fn invert(
    surface: &dyn Surface,
    p: Point3,
    hint: Option<(f64, f64)>,
    periods: (Option<f64>, Option<f64>),
    planar: bool,
    tol: f64,
) -> (f64, f64, f64) {
    if let Some(hint) = hint {
        let found = newton(surface, p, hint, periods, planar);
        if found.2 <= tol {
            return found;
        }
    }
    let domain = surface.domain();
    let mut seeds = Vec::with_capacity((GRID + 1) * (GRID + 1));
    for i in 0..=GRID {
        let u = domain.u.lerp(i as f64 / GRID as f64);
        for j in 0..=GRID {
            let v = domain.v.lerp(j as f64 / GRID as f64);
            seeds.push((surface.point(u, v).distance(p), u, v));
        }
    }
    seeds.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut best = (seeds[0].1, seeds[0].2, seeds[0].0);
    for &(_, u, v) in seeds.iter().take(4) {
        let found = newton(surface, p, (u, v), periods, planar);
        if found.2 < best.2 {
            best = found;
        }
    }
    best
}

/// Distance of `p` from the untrimmed surface, searched from `hint`, which is
/// moved to the foot point found.
pub(crate) fn surface_distance(
    surface: &dyn Surface,
    p: Point3,
    hint: &mut Option<(f64, f64)>,
    tol: f64,
) -> f64 {
    let planar = matches!(surface.descriptor(), Some(SurfaceDescriptor::Plane { .. }));
    let (u, v, distance) = invert(surface, p, *hint, periods(surface), planar, tol);
    *hint = Some((u, v));
    distance
}

fn nearest_turn(value: f64, reference: f64, period: f64) -> f64 {
    value + ((reference - value) / period).round() * period
}

impl<'a> FaceUv<'a> {
    /// Projects the boundary of `face` onto its surface. Returns `None` when a
    /// boundary point is farther than `tol` from the surface.
    pub(crate) fn new(store: &BRepStore, face: &'a Face, tol: f64) -> KernelResult<Option<Self>> {
        let surface = face.surface.as_ref();
        let (period_u, period_v) = periods(surface);
        let mut uv = Self {
            surface,
            loops: Vec::new(),
            period_u,
            period_v,
            planar: matches!(surface.descriptor(), Some(SurfaceDescriptor::Plane { .. })),
        };
        for wire in std::iter::once(face.outer_wire).chain(face.inner_wires.iter().copied()) {
            let Some(found) = uv.project_wire(store, wire, tol)? else {
                return Ok(None);
            };
            uv.loops.push(found);
        }
        uv.normalise_holes();
        Ok(Some(uv))
    }

    /// Holes subtract from the region whichever way their wires run.
    fn normalise_holes(&mut self) {
        if self.loops.len() < 2 || self.loops.iter().any(|l| l.winding != 0) {
            return;
        }
        for (index, boundary) in self.loops.iter_mut().enumerate() {
            let points = &boundary.points;
            let area: f64 = (0..points.len())
                .map(|i| {
                    let (a, b) = (points[i], points[(i + 1) % points.len()]);
                    (a.0 - points[0].0 + b.0 - points[0].0) * (b.1 - a.1)
                })
                .sum();
            let wanted = if index == 0 { 1.0 } else { -1.0 };
            boundary.factor = wanted * area.signum();
        }
    }

    fn project_wire(
        &self,
        store: &BRepStore,
        wire_id: WireId,
        tol: f64,
    ) -> KernelResult<Option<Loop>> {
        let mut points: Vec<(f64, f64)> = Vec::new();
        let mut through_pole = false;
        for oe in &store.wire(wire_id)?.edges {
            let edge = store.edge(oe.id)?;
            if edge.is_degenerated {
                through_pole = true;
                continue;
            }
            let ends = [
                store.vertex(edge.start)?.point,
                store.vertex(edge.end)?.point,
            ];
            let segment = Segment::new(edge.curve.clone(), edge.range, ends);
            let allowed = tol.max(edge.tolerance) * 4.0 + 1e-7;
            for i in 0..=EDGE_SAMPLES {
                let mut s = i as f64 / EDGE_SAMPLES as f64;
                if oe.orientation == Orientation::Reversed {
                    s = 1.0 - s;
                }
                let p = segment.point(s);
                let hint = points.last().copied();
                let (mut u, mut v, distance) = invert(
                    self.surface,
                    p,
                    hint,
                    (self.period_u, self.period_v),
                    self.planar,
                    allowed,
                );
                if distance > allowed {
                    return Ok(None);
                }
                // At a pole `u` is undefined: the jump happens there.
                let (du, dv) = self.surface.d1(u, v);
                if self.period_u.is_some() && du.norm() <= 1e-7 * dv.norm().max(1.0) {
                    through_pole = true;
                    continue;
                }
                if let Some(&(pu, pv)) = points.last() {
                    if let Some(period) = self.period_u {
                        u = nearest_turn(u, pu, period);
                        if through_pole {
                            // Counter-clockwise loops run towards smaller `u`
                            // along the upper pole, larger along the lower one.
                            let upper = v.midpoint(pv) > self.surface.domain().v.lerp(0.5);
                            let step = (u - pu).rem_euclid(period);
                            let step = if step < 1e-6 || step > period - 1e-6 {
                                period
                            } else {
                                step
                            };
                            u = pu + if upper { step - period } else { step };
                        }
                    }
                    if let Some(period) = self.period_v {
                        v = nearest_turn(v, pv, period);
                    }
                }
                through_pole = false;
                points.push((u, v));
            }
        }
        let winding = match (self.period_u, points.first(), points.last()) {
            (Some(period), Some(first), Some(last)) if !through_pole => {
                ((last.0 - first.0) / period).round() as i32
            }
            _ => 0,
        };
        Ok(Some(Loop {
            points,
            winding,
            factor: 1.0,
        }))
    }

    fn mean_u(&self) -> f64 {
        let (sum, count) = self
            .loops
            .iter()
            .flat_map(|l| &l.points)
            .fold((0.0, 0usize), |(s, n), p| (s + p.0, n + 1));
        sum / count.max(1) as f64
    }

    /// Quadrature panel widths: an eighth of a turn or of the domain. Plane
    /// integrands need no subdivision.
    fn panel_widths(&self) -> (f64, f64) {
        if self.planar {
            return (f64::INFINITY, f64::INFINITY);
        }
        let domain = self.surface.domain();
        let width = |period: Option<f64>, length: f64| period.unwrap_or(length).max(1e-12) / 8.0;
        (
            width(self.period_u, domain.u.length()),
            width(self.period_v, domain.v.length()),
        )
    }

    /// Integral of `density(u, v)` for `u` from `from` to `to`.
    fn along_u(&self, from: f64, to: f64, v: f64, density: Density<'_>) -> Values {
        let panels = ((to - from).abs() / self.panel_widths().0)
            .ceil()
            .clamp(1.0, 16.0) as usize;
        let width = (to - from) / panels as f64;
        let mut sum = Values::default();
        for k in 0..panels {
            let mid = from + (k as f64 + 0.5) * width;
            for (node, weight) in GAUSS {
                add(
                    &mut sum,
                    density(mid + node * width * 0.5, v),
                    weight * width * 0.5,
                );
            }
        }
        sum
    }

    /// Signed integral over the region left of the loops in the `(u, v)` plane.
    fn green(&self, reference: f64, density: Density<'_>) -> Values {
        let vertical = |total: &mut Values, (u0, v0): (f64, f64), (u1, v1): (f64, f64)| {
            let dv = v1 - v0;
            if dv.abs() <= 1e-12 {
                return;
            }
            let panels = (dv.abs() / self.panel_widths().1).ceil().clamp(1.0, 16.0) as usize;
            for k in 0..panels {
                for (node, weight) in GAUSS {
                    let t = (k as f64 + 0.5 + node * 0.5) / panels as f64;
                    let primitive =
                        self.along_u(reference, u0 + (u1 - u0) * t, v0 + dv * t, density);
                    add(total, primitive, weight * dv * 0.5 / panels as f64);
                }
            }
        };
        let mut total = Values::default();
        let mut windings = 0;
        for boundary in &self.loops {
            let mut own = Values::default();
            for pair in boundary.points.windows(2) {
                vertical(&mut own, pair[0], pair[1]);
            }
            // A contractible loop closes onto itself.
            if let (0, Some(&a), Some(&b)) = (
                boundary.winding,
                boundary.points.last(),
                boundary.points.first(),
            ) {
                if (a.0 - b.0).abs() < 1e-6 {
                    vertical(&mut own, a, b);
                }
            }
            add(&mut total, own, boundary.factor);
            windings += boundary.winding;
        }
        // Loops going round the period are closed by two seams to a common `v`:
        // the pole bounding the region, or any level when the windings cancel.
        let domain = self.surface.domain();
        let level = match windings.cmp(&0) {
            std::cmp::Ordering::Greater => domain.v.end,
            std::cmp::Ordering::Less => domain.v.start,
            std::cmp::Ordering::Equal => domain.v.lerp(0.5),
        };
        for boundary in self.loops.iter().filter(|l| l.winding != 0) {
            if let (Some(&first), Some(&last)) = (boundary.points.first(), boundary.points.last()) {
                vertical(&mut total, last, (last.0, level));
                vertical(&mut total, (first.0, level), first);
            }
        }
        total
    }

    /// Signed area enclosed in the parameter plane.
    fn uv_area(&self) -> f64 {
        let trapezoid = |a: (f64, f64), b: (f64, f64)| (a.0 + b.0) * 0.5 * (b.1 - a.1);
        let mut total = 0.0;
        let mut windings = 0;
        for boundary in &self.loops {
            let mut own = 0.0;
            for pair in boundary.points.windows(2) {
                own += trapezoid(pair[0], pair[1]);
            }
            if let (Some(&first), Some(&last)) = (boundary.points.first(), boundary.points.last()) {
                if boundary.winding == 0 && (first.0 - last.0).abs() < 1e-6 {
                    own += trapezoid(last, first);
                }
            }
            total += own * boundary.factor;
            windings += boundary.winding;
        }
        let domain = self.surface.domain();
        let level = match windings.cmp(&0) {
            std::cmp::Ordering::Greater => domain.v.end,
            std::cmp::Ordering::Less => domain.v.start,
            std::cmp::Ordering::Equal => domain.v.lerp(0.5),
        };
        for boundary in self.loops.iter().filter(|l| l.winding != 0) {
            if let (Some(&first), Some(&last)) = (boundary.points.first(), boundary.points.last()) {
                total += trapezoid(last, (last.0, level)) + trapezoid((first.0, level), first);
            }
        }
        total
    }

    /// True when the loops enclose nothing, as the seam of a whole sphere does.
    fn covers_domain(&self, uv_area: f64) -> bool {
        let domain = self.surface.domain();
        self.period_u.is_some() && uv_area.abs() <= 1e-6 * domain.u.length() * domain.v.length()
    }

    pub(crate) fn measure(&self, origin: Point3) -> FaceMeasure {
        let surface = self.surface;
        let density = |u: f64, v: f64| -> Values {
            let (du, dv) = surface.d1(u, v);
            let n = du.cross(dv);
            let flux = (surface.point(u, v) - origin).dot(n) / 3.0;
            [n.norm(), flux, n.x, n.y, n.z]
        };
        let uv_area = self.uv_area();
        let (values, sign) = if self.covers_domain(uv_area) {
            let domain = surface.domain();
            let width = domain.v.length() / 16.0;
            let mut sum = Values::default();
            for k in 0..16 {
                let mid = domain.v.start + (k as f64 + 0.5) * width;
                for (node, weight) in GAUSS {
                    let v = mid + node * width * 0.5;
                    let row = self.along_u(domain.u.start, domain.u.end, v, &density);
                    add(&mut sum, row, weight * width * 0.5);
                }
            }
            (sum, 1.0)
        } else {
            // Normalising by the parameter area keeps the natural normal even
            // if a wire runs clockwise.
            (self.green(self.mean_u(), &density), uv_area.signum())
        };
        let [area, flux, x, y, z] = values.map(|value| value * sign);
        let side = self.handedness();
        FaceMeasure {
            area,
            flux: flux * side,
            vector_area: Vec3::new(x, y, z) * side,
        }
    }

    /// The wires in order, outer first.
    pub(crate) fn loop_shapes(&self) -> Vec<LoopShape> {
        let side = self.handedness();
        self.loops
            .iter()
            .map(|boundary| {
                let points = &boundary.points;
                let area: f64 = (0..points.len())
                    .map(|i| {
                        let (a, b) = (points[i], points[(i + 1) % points.len()]);
                        (a.0 - points[0].0 + b.0 - points[0].0) * (b.1 - a.1) * 0.5
                    })
                    .sum();
                LoopShape {
                    area: area * side,
                    winding: boundary.winding * side as i32,
                    level: points.iter().map(|p| p.1).sum::<f64>() / points.len().max(1) as f64,
                }
            })
            .collect()
    }

    /// Points strictly inside the region, at most `n * n` of them.
    pub(crate) fn interior_points(&self, n: usize) -> Vec<Point3> {
        let domain = self.surface.domain();
        let whole = self.covers_domain(self.uv_area());
        let all = || self.loops.iter().flat_map(|l| &l.points);
        let (low, high) = if whole {
            (
                (domain.u.start, domain.v.start),
                (domain.u.end, domain.v.end),
            )
        } else {
            (
                all().fold((f64::INFINITY, f64::INFINITY), |m, p| {
                    (m.0.min(p.0), m.1.min(p.1))
                }),
                all().fold((f64::NEG_INFINITY, f64::NEG_INFINITY), |m, p| {
                    (m.0.max(p.0), m.1.max(p.1))
                }),
            )
        };
        let mut out = Vec::new();
        for i in 0..n {
            for j in 0..n {
                let u = low.0 + (high.0 - low.0) * (i as f64 + 0.481) / n as f64;
                let v = low.1 + (high.1 - low.1) * (j as f64 + 0.517) / n as f64;
                if whole || self.contains_uv(u, v) {
                    out.push(self.surface.point(u, v));
                }
            }
        }
        out
    }

    /// `-1` where the surface's normal opposes `du x dv`, as on a plane with a
    /// left-handed frame.
    fn handedness(&self) -> f64 {
        let domain = self.surface.domain();
        let (u, v) = (domain.u.lerp(0.37), domain.v.lerp(0.53));
        let (du, dv) = self.surface.d1(u, v);
        match self.surface.normal(u, v) {
            Some(normal) if normal.as_vec().dot(du.cross(dv)) < 0.0 => -1.0,
            _ => 1.0,
        }
    }

    /// Even-odd test in the parameter plane, modulo the `u` period.
    fn contains_uv(&self, u: f64, v: f64) -> bool {
        let inside = |u: f64| {
            let mut odd = false;
            for boundary in &self.loops {
                let n = boundary.points.len();
                for i in 0..n {
                    let (a, b) = (boundary.points[i], boundary.points[(i + 1) % n]);
                    if (a.1 > v) != (b.1 > v) && u < a.0 + (v - a.1) / (b.1 - a.1) * (b.0 - a.0) {
                        odd = !odd;
                    }
                }
            }
            odd
        };
        match self.period_u {
            Some(period) => {
                let base = nearest_turn(u, self.mean_u(), period);
                [base - period, base, base + period].into_iter().any(inside)
            }
            None => inside(u),
        }
    }

    /// A point of the surface strictly inside the trimmed region.
    pub(crate) fn interior_point(&self) -> Option<Point3> {
        let domain = self.surface.domain();
        if self.covers_domain(self.uv_area()) {
            return Some(self.surface.point(domain.u.lerp(0.37), domain.v.lerp(0.53)));
        }
        let all = || self.loops.iter().flat_map(|l| &l.points);
        let low = all().fold((f64::INFINITY, f64::INFINITY), |m, p| {
            (m.0.min(p.0), m.1.min(p.1))
        });
        let high = all().fold((f64::NEG_INFINITY, f64::NEG_INFINITY), |m, p| {
            (m.0.max(p.0), m.1.max(p.1))
        });
        for n in [3usize, 7, 17] {
            for i in 0..n {
                for j in 0..n {
                    let u = low.0 + (high.0 - low.0) * (i as f64 + 0.481) / n as f64;
                    let v = low.1 + (high.1 - low.1) * (j as f64 + 0.517) / n as f64;
                    if self.contains_uv(u, v) {
                        return Some(self.surface.point(u, v));
                    }
                }
            }
        }
        None
    }

    /// Whether `p` lies on the trimmed region within `tol`.
    pub(crate) fn contains_point(&self, p: Point3, tol: f64) -> bool {
        let (u, v, distance) = invert(
            self.surface,
            p,
            None,
            (self.period_u, self.period_v),
            self.planar,
            tol,
        );
        distance <= tol && (self.covers_domain(self.uv_area()) || self.contains_uv(u, v))
    }
}
