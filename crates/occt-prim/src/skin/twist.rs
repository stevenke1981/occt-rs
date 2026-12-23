//! Forma 3D's twisted sweep: sections carried to equal arc length stations of a
//! smooth rail, turned evenly about its tangent, and lofted.

use occt_core::{Curve3d, KernelResult};
use occt_geom::BSplineCurve3d;
use occt_math::{Ax1, Ax3, Dir3, Point3, Trsf, Vec3};
use occt_topo::BRepStore;

use super::frame::{FrameLaw, Spine};
use super::grid::Grid;
use super::loft;
use super::pipe::Rail;
use super::profile::{Profile, frame_zx, occt_x_direction};
use super::{SweptSolid, invalid, minimal_rotation, unsupported};

/// Table intervals per station for inverting arc length.
const TABLE: usize = 256;
/// Most stations accepted: about 3000 degrees of twist.
const MAX_STATIONS: usize = 401;

/// Sweep of a section turning steadily about a smooth rail, built the way
/// Forma 3D's `twist_rail` builds it.
#[derive(Debug, Clone)]
pub struct MakeTwistedSweep {
    profile: Profile,
    center: Point3,
    rail: Rail,
    roll: f64,
    twist: f64,
}

struct Arc {
    curve: BSplineCurve3d,
    /// `(parameter, length up to it)`.
    table: Vec<(f64, f64)>,
}

impl Arc {
    fn new(curve: BSplineCurve3d, stations: usize) -> Self {
        let domain = curve.domain();
        let n = TABLE * stations;
        let h = domain.length() / n as f64;
        let mut table = vec![(domain.start, 0.0)];
        let mut length = 0.0;
        for i in 0..n {
            let t = domain.start + h * i as f64;
            let speed = |t: f64| curve.d1(t).norm();
            length += h / 6.0 * (speed(t) + 4.0 * speed(t + h / 2.0) + speed(t + h));
            table.push((t + h, length));
        }
        Self { curve, table }
    }

    fn length(&self) -> f64 {
        self.table.last().map_or(0.0, |e| e.1)
    }

    fn parameter(&self, s: f64) -> f64 {
        let i = self
            .table
            .partition_point(|e| e.1 < s)
            .clamp(1, self.table.len() - 1);
        let ((t0, s0), (t1, s1)) = (self.table[i - 1], self.table[i]);
        t0 + (t1 - t0) * ((s - s0) / (s1 - s0)).clamp(0.0, 1.0)
    }

    fn at(&self, s: f64) -> KernelResult<(Point3, Dir3)> {
        let t = self.parameter(s);
        let tangent = Dir3::try_from_vec(self.curve.d1(t))
            .ok_or_else(|| invalid("the rail has a stationary point"))?;
        Ok((self.curve.point(t), tangent))
    }
}

/// Carries `x` from tangent `from` to tangent `to`.
fn carry(x: Vec3, from: Dir3, to: Dir3) -> KernelResult<Vec3> {
    if from.dot(to) > 1.0 - 1e-20 {
        return Ok(x);
    }
    Ok(minimal_rotation(from, to)?.apply_vec(x))
}

fn turned(x: Vec3, z: Dir3, angle: f64) -> Vec3 {
    Trsf::rotation(
        Ax1 {
            origin: Point3::ORIGIN,
            direction: z,
        },
        angle,
    )
    .apply_vec(x)
}

fn motion(base: Ax3, point: Point3, z: Dir3, x: Vec3) -> KernelResult<Trsf> {
    let x = Dir3::try_from_vec(x).ok_or_else(|| invalid("degenerate rail frame"))?;
    Ok(Trsf::from_ax3_to_ax3(base, frame_zx(point, z, x)?))
}

impl MakeTwistedSweep {
    /// `profile` lies in a plane of constant `z` around `center`; `roll` and
    /// `twist` are in radians. The rail is a smooth spline or one line.
    #[must_use]
    pub const fn new(profile: Profile, center: Point3, rail: Rail, roll: f64, twist: f64) -> Self {
        Self {
            profile,
            center,
            rail,
            roll,
            twist,
        }
    }

    /// Stations Forma 3D uses: one per 7.5 degrees of twist, at least 33.
    fn stations(&self) -> usize {
        let steps = (self.twist.abs().to_degrees() / 7.5 - 1e-9).ceil();
        33.max(1 + steps as usize)
    }

    /// The solid; `deviation` is the largest sampled distance from the ideal
    /// rotation-minimising twisted sweep, the loft being an approximation of it.
    pub fn build(self, store: &mut BRepStore) -> KernelResult<SweptSolid> {
        if !(self.roll.is_finite() && self.twist.is_finite()) {
            return Err(invalid("roll and twist must be finite"));
        }
        let count = self.stations();
        if count > MAX_STATIONS {
            return Err(unsupported("that much twist"));
        }
        let curve = match &self.rail {
            Rail::Spline(curve) => {
                if curve.degree() < 2 {
                    return Err(unsupported("twisting needs a smooth rail"));
                }
                Spine::new(curve, FrameLaw::RotationMinimizing)?;
                curve.clone()
            }
            Rail::Path { start, segments } => match segments.as_slice() {
                [super::RailSegment::Line { end }] => BSplineCurve3d::new(
                    1,
                    vec![0.0, 0.0, 1.0, 1.0],
                    vec![*start, *end],
                    vec![1.0, 1.0],
                )?,
                _ => {
                    return Err(unsupported(
                        "twisting needs a smooth spline or a single line rail",
                    ));
                }
            },
        };
        let rail = Arc::new(curve, count - 1);
        let base = frame_zx(self.center, Dir3::Z, Dir3::X)?;
        let step = rail.length() / (count - 1) as f64;
        let angle = |s: f64| self.roll + self.twist * s / rail.length();
        let mut sections = Vec::with_capacity(count);
        let mut frames: Vec<(Dir3, Vec3)> = Vec::with_capacity(count);
        for k in 0..count {
            let (point, z) = rail.at(step * k as f64)?;
            let x = match frames.last() {
                None => occt_x_direction(z)?.as_vec(),
                Some(&(previous, x)) => {
                    if previous.dot(z) <= 0.0 {
                        return Err(invalid("the rail turns too sharply; smooth it first"));
                    }
                    carry(x, previous, z)?
                }
            };
            frames.push((z, x));
            let turn = motion(base, point, z, turned(x, z, angle(step * k as f64)))?;
            sections.push(self.profile.transformed(&turn)?);
        }
        let grid = loft::skin(&sections, false)?;
        let deviation = deviation(&grid, &self.profile, &rail, &frames, |s, x, z, point| {
            motion(base, point, z, turned(x, z, angle(s)))
        })?;
        Ok(SweptSolid {
            solid: grid.build(store)?,
            deviation,
        })
    }
}

/// Largest distance from ideal section points halfway between stations to the
/// loft, searching along its sweep parameter.
fn deviation(
    grid: &Grid,
    profile: &Profile,
    rail: &Arc,
    frames: &[(Dir3, Vec3)],
    place: impl Fn(f64, Vec3, Dir3, Point3) -> KernelResult<Trsf>,
) -> KernelResult<f64> {
    let count = frames.len();
    let step = rail.length() / (count - 1) as f64;
    let Some(patches) = grid.patches.first() else {
        return Ok(0.0);
    };
    let mut worst = 0.0_f64;
    for (k, &(mut z, mut x)) in frames.iter().take(count - 1).enumerate() {
        for i in 1..=8 {
            let (_, next) = rail.at(step * (k as f64 + f64::from(i) / 16.0))?;
            x = carry(x, z, next)?;
            z = next;
        }
        let s = step * (k as f64 + 0.5);
        let (point, _) = rail.at(s)?;
        let turn = place(s, x, z, point)?;
        for (edge, patch) in profile.edges().iter().zip(patches) {
            let Some(patch) = patch else { continue };
            let domain = patch.surface.domain();
            for u in [0.0, 0.5] {
                let target = turn.apply_point(edge.point(u));
                let distance = |t: f64| patch.surface.point(u, domain.v.lerp(t)).distance(target);
                let window = 1.0 / (count - 1) as f64;
                let (mut lo, mut hi) = (
                    (window * (k as f64 - 1.0)).max(0.0),
                    (window * (k as f64 + 2.0)).min(1.0),
                );
                for _ in 0..40 {
                    let (a, b) = (lo + (hi - lo) * 0.382, lo + (hi - lo) * 0.618);
                    if distance(a) < distance(b) {
                        hi = b;
                    } else {
                        lo = a;
                    }
                }
                worst = worst.max(distance(0.5 * (lo + hi)));
            }
        }
    }
    Ok(worst)
}
