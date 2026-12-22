//! Section of two shape sets: intersection curves of every face pair, cut to
//! both faces and joined into wires (`BRepAlgoAPI_Section`).

mod curve;

use std::ops::Range;
use std::sync::Arc;

use occt_core::{KernelResult, ParamRange, Surface, SurfaceDescriptor, UvRange};
use occt_geom::ssi::intersect_surfaces_traced;
use occt_math::{Dir3, Point3, Tolerance, Vec3};

use super::ShapeSet;
use super::facemesh::body_faces;
use super::load::unsupported;
use super::region::{FaceRegion, Rim, Where, minimize, segment_distance};
use curve::{Chain, from_branch};

/// Exact form of one section edge.
#[derive(Debug, Clone, PartialEq)]
pub enum SectionGeometry {
    Line {
        start: Point3,
        end: Point3,
    },
    /// Circular arc from angle 0 at `x` through `sweep` radians about `axis`.
    Circle {
        center: Point3,
        axis: Dir3,
        x: Dir3,
        radius: f64,
        sweep: f64,
    },
    /// Clamped cubic B-spline whose interior knots have multiplicity three.
    Spline {
        poles: Vec<Point3>,
        knots: Vec<f64>,
    },
}

#[derive(Debug, Clone, PartialEq)]
pub struct SectionCurve {
    pub geometry: SectionGeometry,
    pub start: Point3,
    pub end: Point3,
    pub length: f64,
}

#[derive(Debug, Clone, Default)]
pub struct Section {
    pub curves: Vec<SectionCurve>,
    /// Curve indices of each connected chain.
    pub wires: Vec<Vec<usize>>,
    pub length: f64,
}

/// Parameters of a point on (or near) a surface.
pub(super) fn surface_parameters(surface: &dyn Surface, p: Point3) -> Option<(f64, f64)> {
    if let Some(found) = surface.parameters_of(p, None) {
        return Some(found);
    }
    if let Some(desc) = surface.descriptor() {
        let uv = match desc {
            SurfaceDescriptor::Plane { frame } => {
                let (x, y, _) = frame.to_local_coords(p);
                (x, y)
            }
            SurfaceDescriptor::Cylinder { frame, .. } => {
                let (x, y, z) = frame.to_local_coords(p);
                (y.atan2(x), z)
            }
            SurfaceDescriptor::Cone {
                frame, semi_angle, ..
            } => {
                let (x, y, z) = frame.to_local_coords(p);
                (y.atan2(x), z / semi_angle.cos())
            }
            SurfaceDescriptor::Sphere { frame, .. } => {
                let (x, y, z) = frame.to_local_coords(p);
                (y.atan2(x), z.atan2(x.hypot(y)))
            }
            SurfaceDescriptor::Torus {
                frame,
                major_radius,
                ..
            } => {
                let (x, y, z) = frame.to_local_coords(p);
                (y.atan2(x), z.atan2(x.hypot(y) - major_radius))
            }
            _ => return None,
        };
        return Some(uv);
    }
    let d = surface.domain();
    let mut best = (d.u.start, d.v.start);
    let mut distance = f64::INFINITY;
    for i in 0..=24 {
        for j in 0..=24 {
            let uv = (d.u.lerp(f64::from(i) / 24.0), d.v.lerp(f64::from(j) / 24.0));
            let next = surface.point(uv.0, uv.1).distance(p);
            if next < distance {
                (best, distance) = (uv, next);
            }
        }
    }
    for _ in 0..30 {
        let r = surface.point(best.0, best.1) - p;
        let (du, dv) = surface.d1(best.0, best.1);
        let (e, f, g) = (du.dot(du), du.dot(dv), dv.dot(dv));
        let det = e * g - f * f;
        if det.is_nan() || det <= 1e-20 {
            break;
        }
        let (a, b) = (du.dot(r), dv.dot(r));
        best.0 = d.u.clamp(best.0 - (g * a - f * b) / det);
        best.1 = d.v.clamp(best.1 - (e * b - f * a) / det);
    }
    Some(best)
}

/// A face's surface restricted to the parameters the face uses, which keeps the
/// intersection search local.
#[derive(Debug)]
struct Window {
    surface: Arc<dyn Surface>,
    domain: UvRange,
    periodic: [bool; 2],
}

impl Surface for Window {
    fn domain(&self) -> UvRange {
        self.domain
    }
    fn point(&self, u: f64, v: f64) -> Point3 {
        self.surface.point(u, v)
    }
    fn d1(&self, u: f64, v: f64) -> (Vec3, Vec3) {
        self.surface.d1(u, v)
    }
    fn is_u_periodic(&self) -> bool {
        self.periodic[0]
    }
    fn is_v_periodic(&self) -> bool {
        self.periodic[1]
    }
    fn descriptor(&self) -> Option<SurfaceDescriptor> {
        self.surface.descriptor()
    }
}

/// The smallest interval holding `values`, or `None` when they go all round.
fn arc(values: &mut [f64], period: f64) -> Option<(f64, f64)> {
    for v in values.iter_mut() {
        *v = v.rem_euclid(period);
    }
    values.sort_by(f64::total_cmp);
    let n = values.len();
    let mut gap = (values[0] + period - values[n - 1], values[0], values[n - 1]);
    for w in values.windows(2) {
        if w[1] - w[0] > gap.0 {
            gap = (w[1] - w[0], w[1], w[0] + period);
        }
    }
    (gap.0 > period / 8.0).then_some((gap.1, gap.2))
}

fn window(face: &FaceRegion) -> KernelResult<Arc<dyn Surface>> {
    let surface = face.surface.clone();
    let mut params = Vec::new();
    let mut points: Vec<Point3> = face.interior_points(300);
    for rim in &face.rims {
        points.extend(rim.samples.iter().step_by(4).map(|s| s.1));
    }
    for p in points {
        if let Some(uv) = surface_parameters(surface.as_ref(), p) {
            params.push(uv);
        }
    }
    if params.is_empty() {
        return Err(unsupported("a face could not be mapped to its surface"));
    }
    let natural = surface.domain();
    let periods = [surface.is_u_periodic(), surface.is_v_periodic()];
    let mut periodic = [false; 2];
    let mut ranges = [natural.u, natural.v];
    for axis in 0..2 {
        let mut values: Vec<f64> = params
            .iter()
            .map(|uv| if axis == 0 { uv.0 } else { uv.1 })
            .collect();
        let found = if periods[axis] {
            let period = ranges[axis].length();
            match arc(&mut values, period) {
                Some((lo, hi)) => Some((lo, hi)),
                None => {
                    periodic[axis] = true;
                    None
                }
            }
        } else {
            values.sort_by(f64::total_cmp);
            Some((values[0], values[values.len() - 1]))
        };
        let Some((lo, hi)) = found else {
            continue;
        };
        let pad = 0.05 * (hi - lo) + 1e-6;
        let (mut lo, mut hi) = (lo - pad, hi + pad);
        // Planes, cylinders and cones go on for ever; a spline ends at its
        // knots and a sphere at its poles.
        match surface.descriptor() {
            None if !periods[axis] => {
                lo = lo.max(ranges[axis].start);
                hi = hi.min(ranges[axis].end);
            }
            Some(SurfaceDescriptor::Sphere { .. }) if axis == 1 => {
                lo = lo.max(-std::f64::consts::FRAC_PI_2);
                hi = hi.min(std::f64::consts::FRAC_PI_2);
            }
            _ => {}
        }
        if hi > lo {
            ranges[axis] = ParamRange { start: lo, end: hi };
        }
    }
    Ok(Arc::new(Window {
        surface,
        domain: UvRange::new(ranges[0], ranges[1]),
        periodic,
    }))
}

struct Side {
    region: FaceRegion,
    window: Arc<dyn Surface>,
}

fn sides(set: &mut ShapeSet, parts: Range<usize>, size: f64) -> KernelResult<Vec<Side>> {
    let mut out = Vec::new();
    for part in parts {
        for face in body_faces(&set.store, set.parts[part].body)? {
            let region = FaceRegion::new(&mut set.store, face, size)?;
            let window = window(&region)?;
            out.push(Side { region, window });
        }
    }
    Ok(out)
}

fn overlapping(a: &FaceRegion, b: &FaceRegion) -> bool {
    let (p, q) = (&a.bbox, &b.bbox);
    p.min.x <= q.max.x
        && q.min.x <= p.max.x
        && p.min.y <= q.max.y
        && q.min.y <= p.max.y
        && p.min.z <= q.max.z
        && q.min.z <= p.max.z
}

/// Parameters of `chain` where a boundary of either face meets it.
fn cuts(chain: &Chain, faces: [&FaceRegion; 2], tol: f64) -> Vec<f64> {
    let mut out = vec![0.0, chain.end()];
    for face in faces {
        for rim in &face.rims {
            rim_cuts(chain, rim, tol, &mut out);
        }
    }
    out.sort_by(f64::total_cmp);
    out.dedup_by(|a, b| chain.point(*a).distance(chain.point(*b)) <= tol && (*a - *b).abs() < 1.0);
    out
}

fn rim_cuts(chain: &Chain, rim: &Rim, tol: f64, out: &mut Vec<f64>) {
    for p in [rim.samples[0].1, rim.samples[rim.samples.len() - 1].1] {
        let (s, d) = chain.closest(p);
        if d <= tol {
            out.push(s);
        }
    }
    // Local minima of the distance between the rim and the chain.
    let distances: Vec<f64> = rim.samples.iter().map(|s| chain.closest(s.1).1).collect();
    let n = distances.len();
    for i in 0..n {
        let low = |j: usize| distances[i] <= distances[j];
        if !(low(i.saturating_sub(1)) && low((i + 1).min(n - 1))) {
            continue;
        }
        let (lo, hi) = (i.saturating_sub(1), (i + 1).min(n - 1));
        let reach = segment_distance(rim.samples[i].1, rim.samples[lo].1, rim.samples[hi].1)
            + rim.samples[lo].1.distance(rim.samples[hi].1);
        if distances[i] > reach {
            continue;
        }
        let t = minimize(rim.samples[lo].0, rim.samples[hi].0, |t| {
            chain.closest(rim.curve.point(t)).1
        });
        let (s, d) = chain.closest(rim.curve.point(t));
        if d <= tol {
            out.push(s);
        }
    }
}

/// The parts of `chain` lying on both faces.
fn clip(chain: &Chain, faces: [&FaceRegion; 2], tol: f64, out: &mut Vec<Chain>) {
    let marks = cuts(chain, faces, tol);
    let mut run: Option<(f64, f64)> = None;
    let mut runs = Vec::new();
    for w in marks.windows(2) {
        let p = chain.point(0.5 * (w[0] + w[1]));
        let keep = faces.iter().all(|f| f.classify(p, tol) != Where::Outside);
        match (&mut run, keep) {
            (Some(r), true) => r.1 = w[1],
            (None, true) => run = Some((w[0], w[1])),
            (_, false) => runs.extend(run.take()),
        }
    }
    runs.extend(run.take());
    let closed = chain.start_point().distance(chain.end_point()) <= tol;
    let wraps =
        closed && runs.len() > 1 && runs[0].0 <= 0.0 && runs[runs.len() - 1].1 >= chain.end();
    let mut pieces: Vec<Chain> = runs.iter().map(|&(a, b)| chain.sub(a, b)).collect();
    if wraps {
        let first = pieces.remove(0);
        if let Some(last) = pieces.last_mut() {
            last.join(first);
        }
    }
    out.extend(pieces.into_iter().filter(|c| c.length() > 4.0 * tol));
}

/// The boundary of a face as a chain, for faces lying on one common surface.
fn rim_chain(rim: &Rim) -> Chain {
    const STEPS: usize = 32;
    let h = (rim.b - rim.a) / STEPS as f64;
    let segments = (0..STEPS)
        .map(|i| {
            let (a, b) = (rim.a + h * i as f64, rim.a + h * (i + 1) as f64);
            let (p, q) = (rim.curve.point(a), rim.curve.point(b));
            [
                p,
                p + rim.curve.d1(a) * (h / 3.0),
                q + rim.curve.d1(b) * (-h / 3.0),
                q,
            ]
        })
        .collect();
    Chain { segments }
}

/// Splits pieces at each other's end points and removes repeats, which arise
/// where the section runs along an edge shared by two faces.
fn unite(pieces: Vec<Chain>, tol: f64) -> Vec<Chain> {
    let mut ends: Vec<Point3> = Vec::new();
    for c in &pieces {
        for p in [c.start_point(), c.end_point()] {
            if c.start_point().distance(c.end_point()) > tol
                && ends.iter().all(|q| q.distance(p) > tol)
            {
                ends.push(p);
            }
        }
    }
    let mut out: Vec<(Chain, f64)> = Vec::new();
    for chain in pieces {
        let mut marks = vec![0.0, chain.end()];
        for &p in &ends {
            let (s, d) = chain.closest(p);
            if d <= tol
                && p.distance(chain.start_point()) > tol
                && p.distance(chain.end_point()) > tol
            {
                marks.push(s);
            }
        }
        marks.sort_by(f64::total_cmp);
        for w in marks.windows(2) {
            let piece = chain.sub(w[0], w[1]);
            let length = piece.length();
            if length <= 4.0 * tol {
                continue;
            }
            let probes = [0.25, 0.5, 0.75].map(|f| piece.point(f * piece.end()));
            let repeat = out.iter().any(|(other, l)| {
                (l - length).abs() <= 4.0 * tol + 1e-6 * length
                    && probes.iter().all(|&p| other.closest(p).1 <= 4.0 * tol)
            });
            if !repeat {
                out.push((piece, length));
            }
        }
    }
    out.into_iter().map(|(c, _)| c).collect()
}

/// Probe points along a chain, four per segment.
fn probes(chain: &Chain) -> Vec<Point3> {
    let n = 4 * chain.segments.len().max(4);
    (0..=n)
        .map(|i| chain.point(chain.end() * i as f64 / n as f64))
        .collect()
}

/// Recognises lines and circles; other curves stay cubic splines.
fn exact_form(chain: &Chain, size: f64) -> SectionCurve {
    let tol = 2e-7 * size;
    let (start, end) = (chain.start_point(), chain.end_point());
    let points = probes(chain);
    let chord = end - start;
    if chord.norm() > tol
        && points
            .iter()
            .all(|&p| segment_distance(p, start, end) <= tol)
    {
        return SectionCurve {
            geometry: SectionGeometry::Line { start, end },
            start,
            end,
            length: chord.norm(),
        };
    }
    if let Some(found) = circle(&points, tol) {
        return found;
    }
    let mut poles = vec![start];
    let mut knots = vec![0.0; 4];
    let mut at = 0.0;
    for (i, b) in chain.segments.iter().enumerate() {
        poles.extend_from_slice(&b[1..]);
        at += Chain { segments: vec![*b] }.length();
        let repeat = if i + 1 == chain.segments.len() { 4 } else { 3 };
        knots.extend(std::iter::repeat_n(at, repeat));
    }
    SectionCurve {
        geometry: SectionGeometry::Spline { poles, knots },
        start,
        end,
        length: chain.length(),
    }
}

fn circle(points: &[Point3], tol: f64) -> Option<SectionCurve> {
    let n = points.len();
    let (a, b, c) = (points[0], points[n / 3], points[2 * n / 3]);
    let (u, v) = (b - a, c - a);
    let w = u.cross(v);
    let w2 = w.dot(w);
    if w2.is_nan() || w2 <= 1e-12 * u.dot(u) * v.dot(v) {
        return None;
    }
    let center = a + (w.cross(u) * v.dot(v) + v.cross(w) * u.dot(u)) * (0.5 / w2);
    let radius = center.distance(a);
    let mut axis = w * (1.0 / w2.sqrt());
    let x = (a - center) * (1.0 / radius);
    if !points
        .iter()
        .all(|&p| (p.distance(center) - radius).abs() <= tol && (p - center).dot(axis).abs() <= tol)
    {
        return None;
    }
    // Total swept angle, following the points.
    let y = axis.cross(x);
    let angle = |p: Point3| (p - center).dot(y).atan2((p - center).dot(x));
    let mut sweep = 0.0;
    let mut last = 0.0;
    for &p in &points[1..] {
        let now = angle(p);
        let step = (now - last + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU)
            - std::f64::consts::PI;
        sweep += step;
        last = now;
    }
    if sweep < 0.0 {
        sweep = -sweep;
        axis = -axis;
    }
    let (start, end) = (points[0], points[n - 1]);
    if start.distance(end) <= tol && (sweep - std::f64::consts::TAU).abs() < 0.1 {
        sweep = std::f64::consts::TAU;
    }
    Some(SectionCurve {
        geometry: SectionGeometry::Circle {
            center,
            axis: Dir3::try_from_vec(axis)?,
            x: Dir3::try_from_vec(x)?,
            radius,
            sweep,
        },
        start,
        end,
        length: radius * sweep,
    })
}

fn wires(curves: &[SectionCurve], tol: f64) -> Vec<Vec<usize>> {
    let mut used = vec![false; curves.len()];
    let mut out = Vec::new();
    for first in 0..curves.len() {
        if used[first] {
            continue;
        }
        used[first] = true;
        let mut wire = vec![first];
        let mut open = vec![curves[first].start, curves[first].end];
        let mut grew = true;
        while grew {
            grew = false;
            for i in 0..curves.len() {
                let c = &curves[i];
                if !used[i]
                    && open
                        .iter()
                        .any(|p| p.distance(c.start) <= tol || p.distance(c.end) <= tol)
                {
                    used[i] = true;
                    wire.push(i);
                    open.extend([c.start, c.end]);
                    grew = true;
                }
            }
        }
        out.push(wire);
    }
    out
}

/// Intersection curves of the faces of parts `a` with the faces of parts `b`.
pub fn section(set: &mut ShapeSet, a: Range<usize>, b: Range<usize>) -> KernelResult<Section> {
    let mut size: f64 = 0.0;
    let bbox = super::set_bbox(set)?;
    size = size.max(bbox.size().norm());
    let tol = 1e-6 * size.max(1.0);
    let left = sides(set, a, size)?;
    let right = sides(set, b, size)?;
    if left.len().saturating_mul(right.len()) > 100_000 {
        return Err(unsupported("too many face pairs for a section"));
    }
    let mut pieces = Vec::new();
    for x in &left {
        for y in &right {
            if !overlapping(&x.region, &y.region) {
                continue;
            }
            let faces = [&x.region, &y.region];
            let found = intersect_surfaces_traced(
                x.window.as_ref(),
                y.window.as_ref(),
                Tolerance::STANDARD,
            )?;
            if !found.complete {
                return Err(unsupported(
                    "a surface intersection could not be traced completely",
                ));
            }
            if !found.overlaps.is_empty() {
                for face in faces {
                    for rim in &face.rims {
                        clip(&rim_chain(rim), faces, tol, &mut pieces);
                    }
                }
            }
            for branch in &found.branches {
                if let Some(chain) =
                    from_branch(branch, x.window.as_ref(), y.window.as_ref(), size)?
                {
                    clip(&chain, faces, tol, &mut pieces);
                }
            }
        }
    }
    let curves: Vec<SectionCurve> = unite(pieces, tol)
        .iter()
        .map(|c| exact_form(c, size))
        .collect();
    if curves.is_empty() {
        return Err(unsupported("the section is empty"));
    }
    Ok(Section {
        wires: wires(&curves, 4.0 * tol),
        length: curves.iter().map(|c| c.length).sum(),
        curves,
    })
}
