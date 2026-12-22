//! Moving frames along a spline rail: rotation minimising (which Open CASCADE's
//! corrected Frenet law approximates) or Frenet.

use occt_core::{Curve3d, KernelResult};
use occt_geom::BSplineCurve3d;
use occt_math::{Point3, Vec3};

use super::{invalid, unsupported};

/// Which way the section turns about the rail tangent.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum FrameLaw {
    /// No rotation about the tangent beyond what the bending requires.
    #[default]
    RotationMinimizing,
    /// Follow the principal normal; needs nonzero curvature everywhere.
    Frenet,
}

/// Integration steps between stored rotation-minimising normals.
const STEPS: usize = 256;

/// Origin, orthonormal axes and their parameter derivatives. Axis 2 is the
/// unit tangent.
#[derive(Debug, Clone, Copy)]
pub(super) struct Frame {
    pub origin: Point3,
    pub velocity: Vec3,
    pub axes: [Vec3; 3],
    pub rates: [Vec3; 3],
}

impl Frame {
    /// Coordinates of `p` in this frame.
    pub fn local(&self, p: Point3) -> [f64; 3] {
        let d = p - self.origin;
        self.axes.map(|a| d.dot(a))
    }

    pub fn point(&self, c: [f64; 3]) -> Point3 {
        self.origin + self.axes[0] * c[0] + self.axes[1] * c[1] + self.axes[2] * c[2]
    }

    pub fn derivative(&self, c: [f64; 3]) -> Vec3 {
        self.velocity + self.rates[0] * c[0] + self.rates[1] * c[1] + self.rates[2] * c[2]
    }
}

pub(super) struct Spine<'a> {
    curve: &'a BSplineCurve3d,
    law: FrameLaw,
    /// Distinct knots of the rail.
    pub breaks: Vec<f64>,
    /// Stored normals, `STEPS + 1` per span.
    normals: Vec<Vec<Vec3>>,
}

/// Unit tangent, its parameter derivative, and the velocity.
fn tangent(curve: &BSplineCurve3d, t: f64) -> (Vec3, Vec3, Vec3) {
    let d1 = curve.d1(t);
    let d2 = curve.d2(t);
    let speed = d1.norm();
    let unit = d1 / speed;
    (unit, (d2 - unit * d2.dot(unit)) / speed, d1)
}

/// RK4 transport of the normal `r' = -(T' . r) T` within one smooth span.
fn transport(curve: &BSplineCurve3d, mut r: Vec3, from: f64, to: f64, steps: usize) -> Vec3 {
    let h = (to - from) / steps as f64;
    let rate = |t: f64, r: Vec3| {
        let (unit, turn, _) = tangent(curve, t);
        unit * -turn.dot(r)
    };
    for i in 0..steps {
        let t = from + i as f64 * h;
        // Stay inside the span so that jumps at its ends are not sampled.
        let (a, b) = (t + h * 1e-9, t + h * (1.0 - 1e-9));
        let k1 = rate(a, r);
        let k2 = rate(t + h / 2.0, r + k1 * (h / 2.0));
        let k3 = rate(t + h / 2.0, r + k2 * (h / 2.0));
        let k4 = rate(b, r + k3 * h);
        r = r + (k1 + k2 * 2.0 + k3 * 2.0 + k4) * (h / 6.0);
        let (unit, ..) = tangent(curve, t + h);
        r = r - unit * r.dot(unit);
        r = r / r.norm();
    }
    r
}

impl<'a> Spine<'a> {
    pub fn new(curve: &'a BSplineCurve3d, law: FrameLaw) -> KernelResult<Self> {
        let domain = curve.domain();
        let mut breaks = vec![domain.start];
        breaks.extend(
            curve
                .knots()
                .iter()
                .copied()
                .filter(|&k| k > domain.start && k < domain.end),
        );
        breaks.push(domain.end);
        breaks.dedup();
        let length = curve.arc_length(64 * breaks.len());
        if curve.point(domain.start).distance(curve.point(domain.end)) <= 1e-7 {
            return Err(unsupported("a closed spline rail"));
        }
        for span in breaks.windows(2) {
            for i in 0..=64 {
                let t = span[0] + (span[1] - span[0]) * f64::from(i.clamp(0, 64)) / 64.0;
                let speed = curve.d1(t).norm();
                if speed.is_nan()
                    || speed * (span[1] - span[0]) <= 1e-6 * length / breaks.len() as f64
                {
                    return Err(invalid("the rail has a cusp or a stationary point"));
                }
            }
        }
        for &k in &breaks[1..breaks.len() - 1] {
            let h = 1e-9 * domain.length();
            let (before, ..) = tangent(curve, k - h);
            let (after, ..) = tangent(curve, k + h);
            if (before - after).norm() > 1e-5 {
                return Err(unsupported("a spline rail with corners"));
            }
        }
        let mut spine = Self {
            curve,
            law,
            breaks,
            normals: Vec::new(),
        };
        if law == FrameLaw::RotationMinimizing {
            let (unit, ..) = tangent(curve, domain.start);
            let seed = if unit.x.abs() < 0.9 {
                Vec3::new(1.0, 0.0, 0.0)
            } else {
                Vec3::new(0.0, 1.0, 0.0)
            };
            let mut r = seed - unit * seed.dot(unit);
            r = r / r.norm();
            for span in spine.breaks.windows(2) {
                let h = (span[1] - span[0]) / STEPS as f64;
                let mut nodes = vec![r];
                for i in 0..STEPS {
                    let a = span[0] + i as f64 * h;
                    r = transport(curve, r, a, a + h, 1);
                    nodes.push(r);
                }
                spine.normals.push(nodes);
            }
        } else {
            let mut previous: Option<Vec3> = None;
            for span in spine.breaks.windows(2) {
                for i in 0..=64 {
                    let t = span[0] + (span[1] - span[0]) * (f64::from(i) + 0.0) / 64.0;
                    let (_, turn, velocity) = tangent(curve, t);
                    let bend = turn.norm() / velocity.norm();
                    if bend * length <= 1e-6 {
                        return Err(invalid("a Frenet frame needs nonzero rail curvature"));
                    }
                    let normal = turn / turn.norm();
                    if previous.is_some_and(|p| p.dot(normal) < 0.5) {
                        return Err(invalid("the Frenet frame jumps along the rail"));
                    }
                    previous = Some(normal);
                }
            }
        }
        Ok(spine)
    }

    /// The frame at `t`, evaluated inside span `span`.
    pub fn frame(&self, span: usize, t: f64) -> Frame {
        let (lo, hi) = (self.breaks[span], self.breaks[span + 1]);
        let edge = (hi - lo) * 1e-10;
        let inside = t.clamp(lo + edge, hi - edge);
        let (unit, turn, velocity) = tangent(self.curve, inside);
        let origin = self.curve.point(t);
        let (r, rate) = match self.law {
            FrameLaw::RotationMinimizing => {
                let h = (hi - lo) / STEPS as f64;
                let k = (((t - lo) / h).floor().max(0.0) as usize).min(STEPS);
                let from = lo + k as f64 * h;
                let mut r = self.normals[span][k];
                if t - from > 1e-14 * (hi - lo) {
                    r = transport(self.curve, r, from, t, 2);
                }
                (r, unit * -turn.dot(r))
            }
            FrameLaw::Frenet => {
                let normal = |t: f64| {
                    let (_, turn, _) = tangent(self.curve, t);
                    turn / turn.norm()
                };
                let h = (hi - lo) * 1e-5;
                let center = inside.clamp(lo + 2.0 * h, hi - 2.0 * h);
                let rate = (normal(center + h) - normal(center - h)) / (2.0 * h);
                (normal(inside), rate)
            }
        };
        let s = unit.cross(r);
        Frame {
            origin,
            velocity,
            axes: [r, s, unit],
            rates: [rate, turn.cross(r) + unit.cross(rate), turn],
        }
    }

    /// Curvature vector with respect to arc length.
    pub fn curvature(&self, span: usize, t: f64) -> Vec3 {
        let (lo, hi) = (self.breaks[span], self.breaks[span + 1]);
        let edge = (hi - lo) * 1e-10;
        let (_, turn, velocity) = tangent(self.curve, t.clamp(lo + edge, hi - edge));
        turn / velocity.norm()
    }
}
