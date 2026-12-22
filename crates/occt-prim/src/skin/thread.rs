//! Helical sweep of a meridian profile, the shape `BRepOffsetAPI_MakePipeShell`
//! gives for a Frenet sweep along a helix.

use std::f64::consts::TAU;
use std::sync::Arc;

use occt_core::{KernelResult, ParamRange, Surface};
use occt_geom::{BSplineCurve3d, BSplineSurface};
use occt_math::{Ax1, Point3, Trsf, Vec3};
use occt_topo::BRepStore;

use super::bezier::{Piecewise, point_of};
use super::grid::{EdgeSpec, Grid, Patch};
use super::profile::{Profile, ProfileEdge};
use super::spline_pipe;
use super::{SweptSolid, TOL, invalid, unsupported};

/// Longest thread accepted, to bound the size of the spline faces.
const MAX_TURNS: f64 = 64.0;

/// A thread: `profile`, drawn in a plane through the axis, carried by a screw
/// motion. It is a solid on its own, ready to fuse with or cut from a shaft.
#[derive(Debug, Clone)]
pub struct MakeThread {
    profile: Profile,
    axis: Ax1,
    pitch: f64,
    turns: f64,
    left_handed: bool,
    tolerance: f64,
    face_turns: f64,
}

impl MakeThread {
    /// Right-handed about `axis`, advancing `pitch` per turn.
    #[must_use]
    pub const fn new(profile: Profile, axis: Ax1, pitch: f64, turns: f64) -> Self {
        Self {
            profile,
            axis,
            pitch,
            turns,
            left_handed: false,
            tolerance: 1e-7,
            face_turns: 1.0,
        }
    }

    #[must_use]
    pub const fn left_handed(mut self, left: bool) -> Self {
        self.left_handed = left;
        self
    }

    /// Largest distance allowed between the helicoids and their B-spline faces.
    #[must_use]
    pub const fn tolerance(mut self, tolerance: f64) -> Self {
        self.tolerance = tolerance;
        self
    }

    /// Splits each helicoid into faces of at most this many turns, one by
    /// default: booleans handle those, while a single face over many turns (as
    /// Open CASCADE builds it, `face_turns(64.0)`) can defeat them.
    #[must_use]
    pub const fn face_turns(mut self, turns: f64) -> Self {
        self.face_turns = turns;
        self
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SweptSolid> {
        let (grid, deviation) = helicoid(&self)?;
        Ok(SweptSolid {
            solid: grid.build(store)?,
            deviation,
        })
    }
}

/// Refuses profiles that reach the axis, leave its meridian plane, or overlap
/// their own copy one turn further on.
fn check_profile(thread: &MakeThread) -> KernelResult<()> {
    let axis = thread.axis.direction.as_vec();
    let points = thread.profile.sample_points();
    let across = |p: Point3| {
        let d = p - thread.axis.origin;
        d + axis * -d.dot(axis)
    };
    let radial = occt_math::Dir3::try_from_vec(across(points[0]))
        .ok_or_else(|| invalid("a thread profile must stay off the axis"))?;
    let normal = axis.cross(radial.as_vec());
    let flat: Vec<[f64; 2]> = points
        .iter()
        .map(|&p| {
            let d = p - thread.axis.origin;
            if d.dot(normal).abs() > 1e-7 * d.norm().max(1.0) {
                return Err(unsupported(
                    "a thread profile must lie in a plane through the axis",
                ));
            }
            let r = d.dot(radial.as_vec());
            if r <= TOL {
                return Err(invalid("a thread profile must stay off the axis"));
            }
            Ok([r, d.dot(axis)])
        })
        .collect::<KernelResult<_>>()?;
    if thread.turns <= 1.0 {
        return Ok(());
    }
    let (low, high) = flat
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), p| {
            (l.min(p[1]), h.max(p[1]))
        });
    let n = flat.len();
    let turn = |a: [f64; 2], b: [f64; 2], c: [f64; 2]| {
        (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    };
    let inside = |p: [f64; 2]| {
        let mut odd = false;
        for i in 0..n {
            let (a, b) = (flat[i], flat[(i + 1) % n]);
            if (a[1] > p[1]) != (b[1] > p[1])
                && p[0] < a[0] + (p[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0])
            {
                odd = !odd;
            }
        }
        odd
    };
    let mut k = 1.0;
    while k < thread.turns && k * thread.pitch <= high - low + TOL {
        let lift = k * thread.pitch;
        let crossing = (0..n).any(|i| {
            let (a, b) = (flat[i], flat[(i + 1) % n]);
            (0..n).any(|j| {
                let c = [flat[j][0], flat[j][1] + lift];
                let d = [flat[(j + 1) % n][0], flat[(j + 1) % n][1] + lift];
                turn(a, b, c) * turn(a, b, d) <= 0.0
                    && turn(c, d, a) * turn(c, d, b) <= 0.0
                    && a[1].max(b[1]) >= c[1].min(d[1])
                    && c[1].max(d[1]) >= a[1].min(b[1])
                    && a[0].max(b[0]) >= c[0].min(d[0])
                    && c[0].max(d[0]) >= a[0].min(b[0])
            })
        });
        if crossing || flat.iter().any(|&p| inside([p[0], p[1] - lift])) {
            return Err(invalid("neighbouring turns of the thread overlap"));
        }
        k += 1.0;
    }
    Ok(())
}

fn helicoid(thread: &MakeThread) -> KernelResult<(Grid, f64)> {
    if !(thread.pitch.is_finite()
        && thread.pitch > TOL
        && thread.turns.is_finite()
        && thread.turns > 1e-3
        && thread.turns <= MAX_TURNS
        && thread.tolerance.is_finite()
        && thread.tolerance > 0.0)
    {
        return Err(invalid(
            "a thread needs a positive pitch, turns in (0, 64] and a positive tolerance",
        ));
    }
    check_profile(thread)?;
    let axis = thread.axis;
    let z = axis.direction.as_vec();
    let hand = if thread.left_handed { -1.0 } else { 1.0 };
    let advance = thread.pitch / TAU;
    let angle = TAU * thread.turns;
    let screw = |theta: f64| (Trsf::rotation(axis, hand * theta), z * (advance * theta));
    let curves = thread
        .profile
        .edges()
        .iter()
        .map(|edge| {
            Ok(match edge {
                ProfileEdge::Line { start, end } => Piecewise::line(*start, *end),
                ProfileEdge::Arc {
                    frame,
                    radius,
                    sweep,
                } => Piecewise::rational_arc(*frame, *radius, *sweep),
                ProfileEdge::Spline(curve) => Piecewise::spline(curve)?,
            })
        })
        .collect::<KernelResult<Vec<_>>>()?;
    let poles: Vec<Point3> = curves
        .iter()
        .flat_map(|c| c.poles.iter().map(|&p| point_of(p)))
        .collect();
    let exact = |_: usize, theta: f64| -> Vec<(Point3, Vec3)> {
        let (turn, lift) = screw(theta);
        poles
            .iter()
            .map(|&q| {
                let p = turn.apply_point(q);
                let velocity = z.cross(p - axis.origin) * hand + z * advance;
                (p + lift, velocity)
            })
            .collect()
    };
    if !(thread.face_turns.is_finite() && thread.face_turns >= 0.125) {
        return Err(invalid("thread faces need at least an eighth of a turn"));
    }
    let segments = (thread.turns / thread.face_turns - 1e-9).ceil().max(1.0) as usize;
    let mut grid = Grid {
        corners: Vec::new(),
        sections: Vec::new(),
        rails: Vec::new(),
        patches: Vec::new(),
        periodic: false,
    };
    let station = |theta: f64, grid: &mut Grid| -> KernelResult<()> {
        // Sections are exact: the fit interpolates its span ends.
        let (turn, lift) = screw(theta);
        let section = thread
            .profile
            .transformed(&Trsf::translation(lift).compose(&turn))?;
        grid.corners
            .push(section.edges().iter().map(ProfileEdge::start).collect());
        grid.sections.push(
            section
                .edges()
                .iter()
                .map(ProfileEdge::spec)
                .collect::<KernelResult<_>>()?,
        );
        Ok(())
    };
    station(0.0, &mut grid)?;
    let mut deviation = 0.0_f64;
    for segment in 0..segments {
        let from = angle * segment as f64 / segments as f64;
        let to = angle * (segment + 1) as f64 / segments as f64;
        let turns = thread.turns / segments as f64;
        // One fitted span per two turns keeps the linear systems small.
        let spans = (turns / 2.0).ceil().max(1.0) as usize;
        let breaks: Vec<f64> = (0..=spans)
            .map(|i| {
                if i == spans {
                    to
                } else {
                    from + (to - from) * i as f64 / spans as f64
                }
            })
            .collect();
        let path = spline_pipe::fit(&breaks, poles.len(), &exact, thread.tolerance)?;
        deviation = deviation.max(path.deviation);
        let range = ParamRange::try_new(from, to)?;
        let steps = ((turns * 24.0).ceil() as usize).max(8);
        let mut rails = Vec::new();
        let mut patches = Vec::new();
        let mut offset = 0;
        for (curve, edge) in curves.iter().zip(thread.profile.edges()) {
            let count = curve.poles.len();
            let rows = &path.poles[offset..offset + count];
            offset += count;
            let surface = BSplineSurface::new(
                curve.degree,
                path.degree,
                curve.knots(),
                path.knots.clone(),
                rows.to_vec(),
                curve
                    .poles
                    .iter()
                    .zip(rows)
                    .map(|(p, row)| vec![p[3]; row.len()])
                    .collect(),
            )?;
            let trajectory = BSplineCurve3d::new(
                path.degree,
                path.knots.clone(),
                rows[0].clone(),
                vec![1.0; rows[0].len()],
            )?;
            rails.push(Some(EdgeSpec::new(Arc::new(trajectory), range)));
            let samples = edge.samples();
            let points = (0..=samples)
                .map(|i| {
                    let u = i as f64 / samples as f64;
                    (0..=steps)
                        .map(|j| surface.point(u, range.lerp(j as f64 / steps as f64)))
                        .collect()
                })
                .collect();
            patches.push(Some(Patch {
                surface: Arc::new(surface),
                same: true,
                samples: points,
            }));
        }
        grid.rails.push(rails);
        grid.patches.push(patches);
        station(to, &mut grid)?;
    }
    Ok((grid, deviation))
}
