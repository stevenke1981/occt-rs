//! Piecewise Bezier curves in homogeneous coordinates, used to give section
//! edges a common degree and knot vector without changing their geometry.

use std::f64::consts::{FRAC_PI_2, PI};

use occt_core::{Curve3d, KernelResult};
use occt_geom::BSplineCurve3d;
use occt_math::{Ax3, Point3};

use super::interp::{self, Condition};
use super::profile::ProfileEdge;

pub(super) type Pole = [f64; 4];

pub(super) fn pole(p: Point3, w: f64) -> Pole {
    [p.x * w, p.y * w, p.z * w, w]
}

pub(super) fn point_of(p: Pole) -> Point3 {
    Point3::new(p[0] / p[3], p[1] / p[3], p[2] / p[3])
}

fn mix(a: Pole, b: Pole, t: f64) -> Pole {
    std::array::from_fn(|i| a[i] + (b[i] - a[i]) * t)
}

/// Bezier pieces of one degree over `[0, 1]`; neighbours share their end pole.
#[derive(Debug, Clone)]
pub(super) struct Piecewise {
    pub degree: usize,
    pub breaks: Vec<f64>,
    pub poles: Vec<Pole>,
}

impl Piecewise {
    pub fn line(start: Point3, end: Point3) -> Self {
        Self {
            degree: 1,
            breaks: vec![0.0, 1.0],
            poles: vec![pole(start, 1.0), pole(end, 1.0)],
        }
    }

    /// Exact rational quadratic arcs of at most a quarter turn each.
    pub fn rational_arc(frame: Ax3, radius: f64, sweep: f64) -> Self {
        let pieces = (sweep / FRAC_PI_2 - 1e-9).ceil().max(1.0) as usize;
        let step = sweep / pieces as f64;
        let w = (step / 2.0).cos();
        let at = |a: f64, r: f64| {
            let (s, c) = a.sin_cos();
            frame.to_world_point(r * c, r * s, 0.0)
        };
        let mut poles = vec![pole(at(0.0, radius), 1.0)];
        for i in 0..pieces {
            poles.push(pole(at((i as f64 + 0.5) * step, radius / w), w));
            poles.push(pole(at((i + 1) as f64 * step, radius), 1.0));
        }
        Self {
            degree: 2,
            breaks: (0..=pieces).map(|i| i as f64 / pieces as f64).collect(),
            poles,
        }
    }

    /// Polynomial arc whose parameter is proportional to the angle, as Open
    /// CASCADE uses when a circle meets other curve kinds. Degree 9 on quarter
    /// turns keeps the radial error below `1e-10` of the radius.
    pub fn angular_arc(frame: Ax3, radius: f64, sweep: f64) -> KernelResult<Self> {
        const DEGREE: usize = 9;
        let pieces = (sweep / FRAC_PI_2 - 1e-9).ceil().max(1.0) as usize;
        let step = sweep / pieces as f64;
        let nodes: Vec<f64> = (0..=DEGREE)
            .map(|i| 0.5 - 0.5 * (PI * i as f64 / DEGREE as f64).cos())
            .collect();
        let knots = interp::bezier_knots(DEGREE);
        let mut poles: Vec<Pole> = Vec::new();
        for i in 0..pieces {
            let conditions: Vec<Condition> = nodes
                .iter()
                .map(|&t| {
                    let (s, c) = ((i as f64 + t) * step).sin_cos();
                    let p = frame.to_world_point(radius * c, radius * s, 0.0);
                    Condition::value(t, pole(p, 1.0))
                })
                .collect();
            let piece = interp::solve(DEGREE, &knots, &conditions)?;
            poles.extend_from_slice(&piece[usize::from(i > 0)..]);
        }
        Ok(Self {
            degree: DEGREE,
            breaks: (0..=pieces).map(|i| i as f64 / pieces as f64).collect(),
            poles,
        })
    }

    pub fn spline(curve: &BSplineCurve3d) -> KernelResult<Self> {
        let p = curve.degree();
        let domain = curve.domain();
        let scale = 1.0 / curve.weights()[0];
        let mut interior: Vec<f64> = curve
            .knots()
            .iter()
            .copied()
            .filter(|&k| k > domain.start && k < domain.end)
            .collect();
        interior.dedup();
        let mut full = curve.clone();
        for &knot in &interior {
            while full.knots().iter().filter(|&&k| k == knot).count() < p {
                full = full.insert_knot(knot)?;
            }
        }
        let mut breaks = vec![0.0];
        breaks.extend(
            interior
                .iter()
                .map(|k| (k - domain.start) / domain.length()),
        );
        breaks.push(1.0);
        let poles = full
            .control_points()
            .iter()
            .zip(full.weights())
            .map(|(&c, &w)| pole(c, w * scale))
            .collect();
        Ok(Self {
            degree: p,
            breaks,
            poles,
        })
    }

    pub fn elevate(&mut self, degree: usize) {
        while self.degree < degree {
            let p = self.degree;
            let mut poles = vec![self.poles[0]];
            for piece in 0..self.breaks.len() - 1 {
                let old = &self.poles[piece * p..=piece * p + p];
                for i in 1..=p + 1 {
                    let t = i as f64 / (p + 1) as f64;
                    poles.push(if i == p + 1 {
                        old[p]
                    } else {
                        mix(old[i], old[i - 1], t)
                    });
                }
            }
            self.poles = poles;
            self.degree += 1;
        }
    }

    /// Splits a piece by de Casteljau unless `t` is already a break.
    pub fn split_at(&mut self, t: f64) {
        if self.breaks.iter().any(|&b| (b - t).abs() <= 1e-9) {
            return;
        }
        let Some(piece) = self.breaks.windows(2).position(|w| w[0] < t && t < w[1]) else {
            return;
        };
        let p = self.degree;
        let s = (t - self.breaks[piece]) / (self.breaks[piece + 1] - self.breaks[piece]);
        let mut row = self.poles[piece * p..=piece * p + p].to_vec();
        let (mut left, mut right) = (vec![row[0]], vec![row[p]]);
        while row.len() > 1 {
            row = row.windows(2).map(|w| mix(w[0], w[1], s)).collect();
            left.push(row[0]);
            right.push(row[row.len() - 1]);
        }
        right.reverse();
        left.extend_from_slice(&right[1..]);
        self.poles.splice(piece * p..=piece * p + p, left);
        self.breaks.insert(piece + 1, t);
    }

    /// Full multiplicity interior knots keep every piece a Bezier segment.
    pub fn knots(&self) -> Vec<f64> {
        let p = self.degree;
        let mut knots = vec![0.0; p + 1];
        for &b in &self.breaks[1..self.breaks.len() - 1] {
            knots.extend(std::iter::repeat_n(b, p));
        }
        knots.extend(std::iter::repeat_n(1.0, p + 1));
        knots
    }
}

/// Gives all curves one degree and one set of breaks.
pub(super) fn unify(curves: &mut [Piecewise]) {
    let degree = curves.iter().map(|c| c.degree).max().unwrap_or(1);
    let breaks: Vec<f64> = curves.iter().flat_map(|c| c.breaks.clone()).collect();
    for curve in curves.iter_mut() {
        curve.elevate(degree);
        for &b in &breaks {
            curve.split_at(b);
        }
    }
    // Breaks closer than the split tolerance take the first curve's values.
    if let Some(first) = curves.first().map(|c| c.breaks.clone()) {
        for curve in curves.iter_mut() {
            curve.breaks.clone_from(&first);
        }
    }
}

/// Homogeneous form of corresponding section edges. Arcs of one common sweep
/// stay exact rational arcs; arcs matched against other curves are
/// parameterised by angle.
pub(super) fn column(edges: &[&ProfileEdge]) -> KernelResult<Vec<Piecewise>> {
    let sweep_of = |e: &ProfileEdge| match e {
        ProfileEdge::Arc { sweep, .. } => Some(*sweep),
        _ => None,
    };
    let same_arcs = sweep_of(edges[0]).is_some_and(|first| {
        edges
            .iter()
            .all(|e| sweep_of(e).is_some_and(|s| (s - first).abs() <= 1e-9))
    });
    let mut curves = edges
        .iter()
        .map(|edge| {
            Ok(match edge {
                ProfileEdge::Line { start, end } => Piecewise::line(*start, *end),
                ProfileEdge::Arc {
                    frame,
                    radius,
                    sweep,
                } if same_arcs => Piecewise::rational_arc(*frame, *radius, *sweep),
                ProfileEdge::Arc {
                    frame,
                    radius,
                    sweep,
                } => Piecewise::angular_arc(*frame, *radius, *sweep)?,
                ProfileEdge::Spline(curve) => Piecewise::spline(curve)?,
            })
        })
        .collect::<KernelResult<Vec<_>>>()?;
    unify(&mut curves);
    Ok(curves)
}
