//! Pipe shell of a profile along a rail (`BRepOffsetAPI_MakePipeShell` with a
//! solid result and right-corner transitions).

use occt_core::{Curve3d, KernelResult};
use occt_geom::BSplineCurve3d;
use occt_math::{Ax1, Dir3, Point3, Trsf, Vec3};
use occt_topo::BRepStore;

use super::frame::FrameLaw;
use super::path::{self, RailSegment};
use super::profile::{Profile, frame_zx, occt_x_direction};
use super::{SweptSolid, invalid, spline_pipe};

/// The spine of a sweep.
#[derive(Debug, Clone)]
pub enum Rail {
    /// Straight pieces and arcs from `start`; corners between lines are mitred.
    Path {
        start: Point3,
        segments: Vec<RailSegment>,
    },
    /// An open spline without corners.
    Spline(BSplineCurve3d),
}

impl Rail {
    pub fn polyline(points: &[Point3]) -> KernelResult<Self> {
        let [start, rest @ ..] = points else {
            return Err(invalid("a rail needs at least two points"));
        };
        if rest.is_empty() {
            return Err(invalid("a rail needs at least two points"));
        }
        Ok(Self::Path {
            start: *start,
            segments: rest.iter().map(|&end| RailSegment::Line { end }).collect(),
        })
    }

    /// Start point and unit tangent.
    pub fn start(&self) -> KernelResult<(Point3, Dir3)> {
        match self {
            Self::Path { start, segments } => {
                let first = segments.get(..1).unwrap_or(&[]);
                let tangents = path::tangents(*start, first)?;
                let tangent = tangents
                    .first()
                    .ok_or_else(|| invalid("the rail is empty"))?;
                Ok((*start, tangent.0))
            }
            Self::Spline(curve) => {
                let t = curve.domain().start;
                let tangent = Dir3::try_from_vec(curve.d1(t))
                    .ok_or_else(|| invalid("the rail has no start tangent"))?;
                Ok((curve.point(t), tangent))
            }
        }
    }

    /// The motion Forma 3D applies to a section drawn in a plane of constant
    /// `z`: `center` goes to the rail start, `z` to its tangent, the axes follow
    /// Open CASCADE's `gp_Ax3`, then turn by `roll` radians about the tangent.
    pub fn placement(&self, center: Point3, roll: f64) -> KernelResult<Trsf> {
        let (origin, tangent) = self.start()?;
        let from = frame_zx(center, Dir3::Z, Dir3::X)?;
        let to = frame_zx(origin, tangent, occt_x_direction(tangent)?)?;
        let turn = Trsf::rotation(
            Ax1 {
                origin,
                direction: tangent,
            },
            roll,
        );
        Ok(turn.compose(&Trsf::from_ax3_to_ax3(from, to)))
    }
}

/// Solid swept by a planar profile, already placed at the start of the rail.
#[derive(Debug, Clone)]
pub struct MakePipeShell {
    profile: Profile,
    rail: Rail,
    law: FrameLaw,
    tolerance: f64,
}

impl MakePipeShell {
    #[must_use]
    pub const fn new(profile: Profile, rail: Rail) -> Self {
        Self {
            profile,
            rail,
            law: FrameLaw::RotationMinimizing,
            tolerance: 1e-6,
        }
    }

    /// Frame followed along a spline rail. Line and arc rails are planar
    /// pieces where both laws agree.
    #[must_use]
    pub const fn frame(mut self, law: FrameLaw) -> Self {
        self.law = law;
        self
    }

    /// Largest distance allowed between a spline sweep and its B-spline faces,
    /// `1e-6` by default.
    #[must_use]
    pub const fn tolerance(mut self, tolerance: f64) -> Self {
        self.tolerance = tolerance;
        self
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SweptSolid> {
        match &self.rail {
            Rail::Path { start, segments } => {
                let grid = path::sweep(&self.profile, *start, segments)?;
                Ok(SweptSolid {
                    solid: grid.build(store)?,
                    deviation: 0.0,
                })
            }
            Rail::Spline(curve) => {
                let (grid, deviation) =
                    spline_pipe::sweep(&self.profile, curve, self.law, self.tolerance)?;
                Ok(SweptSolid {
                    solid: grid.build(store)?,
                    deviation,
                })
            }
        }
    }
}

/// Prism of a planar profile along `vector` (`BRepPrimAPI_MakePrism`). Circles
/// extruded along their normal give cylinders; other curved edges swept
/// obliquely give exact rational spline faces.
#[derive(Debug, Clone)]
pub struct MakeExtrusion {
    profile: Profile,
    vector: Vec3,
}

impl MakeExtrusion {
    #[must_use]
    pub const fn new(profile: Profile, vector: Vec3) -> Self {
        Self { profile, vector }
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SweptSolid> {
        let start = self.profile.centroid();
        let segments = [RailSegment::Line {
            end: start + self.vector,
        }];
        let grid = path::sweep(&self.profile, start, &segments)?;
        Ok(SweptSolid {
            solid: grid.build(store)?,
            deviation: 0.0,
        })
    }
}
