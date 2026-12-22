//! Geometric comparison of edge segments through the `Curve3d` trait only:
//! projection of points and whole-curve deviation, independent of
//! parametrisation, direction and curve type.

use std::sync::Arc;

use occt_core::{Curve3d, ParamRange};
use occt_math::{BBox3, Point3, Vec3};

/// Coarse samples stored per segment.
const SAMPLES: usize = 64;
/// Points of one segment tested against the other.
const PROBES: usize = 32;

/// A piece of an edge, addressed by the fraction `s` in `[0, 1]` of its range.
/// Without a curve the segment is the straight line between its end points.
pub(crate) struct Segment {
    curve: Option<Arc<dyn Curve3d>>,
    range: ParamRange,
    ends: [Point3; 2],
    points: Vec<Point3>,
}

impl Segment {
    pub(crate) fn new(
        curve: Option<Arc<dyn Curve3d>>,
        range: ParamRange,
        ends: [Point3; 2],
    ) -> Self {
        let mut segment = Self {
            curve,
            range,
            ends,
            points: Vec::new(),
        };
        segment.points = (0..=SAMPLES)
            .map(|i| segment.point(i as f64 / SAMPLES as f64))
            .collect();
        segment
    }

    pub(crate) fn point(&self, s: f64) -> Point3 {
        match &self.curve {
            Some(curve) => curve.point(self.range.lerp(s)),
            None => self.ends[0] + (self.ends[1] - self.ends[0]) * s,
        }
    }

    /// Derivative with respect to the fraction `s`.
    fn derivative(&self, s: f64) -> Vec3 {
        match &self.curve {
            Some(curve) => curve.d1(self.range.lerp(s)) * self.range.length(),
            None => self.ends[1] - self.ends[0],
        }
    }

    pub(crate) fn length(&self) -> f64 {
        self.points
            .windows(2)
            .map(|pair| pair[0].distance(pair[1]))
            .sum()
    }

    /// Whether every sampled point lies within `tol` of the first one.
    pub(crate) fn is_within(&self, tol: f64) -> bool {
        self.points
            .iter()
            .all(|&p| p.distance(self.points[0]) <= tol)
    }

    /// Box of the samples, inflated by the sample spacing and `tol`.
    pub(crate) fn bounds(&self, tol: f64) -> BBox3 {
        let mut bbox = BBox3::from_point(self.points[0]);
        let mut spacing: f64 = 0.0;
        for pair in self.points.windows(2) {
            bbox.expand_point(pair[1]);
            spacing = spacing.max(pair[0].distance(pair[1]));
        }
        let pad = Vec3::new(1.0, 1.0, 1.0) * (tol + spacing);
        bbox.expand_point(bbox.min - pad);
        bbox.expand_point(bbox.max + pad);
        bbox
    }

    /// Closest point as `(fraction, distance)`.
    pub(crate) fn project(&self, p: Point3) -> (f64, f64) {
        let distances: Vec<f64> = self.points.iter().map(|&q| q.distance(p)).collect();
        let nearest = distances.iter().copied().fold(f64::INFINITY, f64::min);
        let spacing = self.length() / SAMPLES as f64;
        let mut best = (0.0, f64::INFINITY);
        for (i, &d) in distances.iter().enumerate() {
            let local_minimum =
                (i == 0 || d <= distances[i - 1]) && (i == SAMPLES || d < distances[i + 1]);
            if !local_minimum || d > nearest + 2.0 * spacing {
                continue;
            }
            let found = self.refine(p, i as f64 / SAMPLES as f64);
            if found.1 < best.1 {
                best = found;
            }
        }
        best
    }

    /// Damped Gauss-Newton descent from `s`.
    fn refine(&self, p: Point3, mut s: f64) -> (f64, f64) {
        let mut distance = self.point(s).distance(p);
        for _ in 0..40 {
            let tangent = self.derivative(s);
            let norm = tangent.dot(tangent);
            if norm.is_nan() || norm <= 0.0 {
                break;
            }
            let mut step = (p - self.point(s)).dot(tangent) / norm;
            let mut improved = false;
            for _ in 0..20 {
                let next = (s + step).clamp(0.0, 1.0);
                let candidate = self.point(next).distance(p);
                if candidate < distance {
                    improved = (next - s).abs() > 1e-14;
                    s = next;
                    distance = candidate;
                    break;
                }
                step *= 0.5;
            }
            if !improved {
                break;
            }
        }
        (s, distance)
    }
}

/// Largest distance between two segments that share their end vertices, when
/// `b` follows `a` (backwards if `reversed`) everywhere within `tol`.
pub(crate) fn deviation(a: &Segment, b: &Segment, reversed: bool, tol: f64) -> Option<f64> {
    let limit = tol * (1.0 + 1e-9) + 1e-12;
    if b.project(a.point(0.5)).1 > limit {
        return None;
    }
    let slack = (2.0 * tol / b.length().max(f64::MIN_POSITIVE)).clamp(1e-6, 0.05);
    let b_start = b.point(0.0);
    let mut previous = 0.0;
    let mut largest: f64 = 0.0;
    for i in 0..=PROBES {
        let p = a.point(i as f64 / PROBES as f64);
        let (s, distance) = b.project(p);
        if distance > limit {
            return None;
        }
        largest = largest.max(distance);
        if i == 0 || i == PROBES {
            continue;
        }
        let mut along = if reversed { 1.0 - s } else { s };
        // A closed segment meets itself: near the seam either end is valid.
        if p.distance(b_start) <= limit && (along - previous).abs() > 0.5 {
            along = previous;
        }
        if along < previous - slack {
            return None;
        }
        previous = along;
    }
    for i in 0..=PROBES {
        let (_, distance) = a.project(b.point(i as f64 / PROBES as f64));
        if distance > limit {
            return None;
        }
        largest = largest.max(distance);
    }
    Some(largest)
}
