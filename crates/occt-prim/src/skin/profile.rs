//! Closed section profiles made of lines, circular arcs and B-splines.

use std::f64::consts::TAU;
use std::sync::Arc;

use occt_core::{Curve3d, KernelResult, ParamRange};
use occt_geom::{BSplineCurve3d, Circle3d, Line3d};
use occt_math::{Ax3, Dir3, Point3, Trsf, Vec3};

use super::grid::EdgeSpec;
use super::{TOL, invalid, unsupported};

/// One edge of a [`Profile`], parameterised over `[0, 1]`.
#[derive(Debug, Clone)]
pub enum ProfileEdge {
    Line {
        start: Point3,
        end: Point3,
    },
    /// `origin + radius (cos a x + sin a y)` for `a` in `[0, sweep]`.
    Arc {
        frame: Ax3,
        radius: f64,
        sweep: f64,
    },
    /// A clamped B-spline; rational splines need equal end weights.
    Spline(BSplineCurve3d),
}

impl ProfileEdge {
    /// The circular arc from `start` to `end` passing through `through`.
    pub fn arc_through(start: Point3, through: Point3, end: Point3) -> KernelResult<Self> {
        let (u, v) = (through - start, end - start);
        let w = u.cross(v);
        let square = w.dot(w);
        if square.is_nan() || square <= 1e-14 * u.dot(u) * v.dot(v) {
            return Err(invalid("arc points are collinear"));
        }
        let center = start + (w.cross(u) * v.dot(v) + v.cross(w) * u.dot(u)) * (0.5 / square);
        let z = Dir3::try_from_vec(w).ok_or_else(|| invalid("degenerate arc"))?;
        let x = Dir3::try_from_vec(start - center).ok_or_else(|| invalid("degenerate arc"))?;
        let frame = frame_zx(center, z, x)?;
        let (ex, ey, _) = frame.to_local_coords(end);
        let sweep = ey.atan2(ex).rem_euclid(TAU);
        Ok(Self::Arc {
            frame,
            radius: start.distance(center),
            sweep,
        })
    }

    #[must_use]
    pub fn point(&self, t: f64) -> Point3 {
        match self {
            Self::Line { start, end } => *start + (*end - *start) * t,
            Self::Arc {
                frame,
                radius,
                sweep,
            } => {
                let (s, c) = (sweep * t).sin_cos();
                frame.to_world_point(radius * c, radius * s, 0.0)
            }
            Self::Spline(curve) => curve.point(curve.domain().lerp(t)),
        }
    }

    /// Derivative with respect to the `[0, 1]` parameter.
    #[must_use]
    pub fn tangent(&self, t: f64) -> Vec3 {
        match self {
            Self::Line { start, end } => *end - *start,
            Self::Arc {
                frame,
                radius,
                sweep,
            } => {
                let (s, c) = (sweep * t).sin_cos();
                (frame.y_dir * c + frame.x_dir * -s) * (radius * sweep)
            }
            Self::Spline(curve) => {
                let d = curve.domain();
                curve.d1(d.lerp(t)) * d.length()
            }
        }
    }

    #[must_use]
    pub fn start(&self) -> Point3 {
        self.point(0.0)
    }

    #[must_use]
    pub fn end(&self) -> Point3 {
        self.point(1.0)
    }

    pub fn reversed(&self) -> KernelResult<Self> {
        Ok(match self {
            Self::Line { start, end } => Self::Line {
                start: *end,
                end: *start,
            },
            Self::Arc {
                frame,
                radius,
                sweep,
            } => {
                let x = Dir3::try_from_vec(self.end() - frame.origin)
                    .ok_or_else(|| invalid("degenerate arc"))?;
                Self::Arc {
                    frame: frame_zx(frame.origin, -frame.z_dir, x)?,
                    radius: *radius,
                    sweep: *sweep,
                }
            }
            Self::Spline(curve) => {
                let d = curve.domain();
                let knots = curve
                    .knots()
                    .iter()
                    .rev()
                    .map(|k| d.start + d.end - k)
                    .collect();
                let poles = curve.control_points().iter().rev().copied().collect();
                let weights = curve.weights().iter().rev().copied().collect();
                Self::Spline(BSplineCurve3d::new(curve.degree(), knots, poles, weights)?)
            }
        })
    }

    /// Splits at the interior parameter `t`.
    pub fn split(&self, t: f64) -> KernelResult<(Self, Self)> {
        Ok(match self {
            Self::Line { start, end } => {
                let mid = self.point(t);
                (
                    Self::Line {
                        start: *start,
                        end: mid,
                    },
                    Self::Line {
                        start: mid,
                        end: *end,
                    },
                )
            }
            Self::Arc {
                frame,
                radius,
                sweep,
            } => {
                let x = Dir3::try_from_vec(self.point(t) - frame.origin)
                    .ok_or_else(|| invalid("degenerate arc"))?;
                (
                    Self::Arc {
                        frame: *frame,
                        radius: *radius,
                        sweep: sweep * t,
                    },
                    Self::Arc {
                        frame: frame_zx(frame.origin, frame.z_dir, x)?,
                        radius: *radius,
                        sweep: sweep * (1.0 - t),
                    },
                )
            }
            Self::Spline(curve) => {
                let (a, b) = curve.split(curve.domain().lerp(t))?;
                (Self::Spline(a), Self::Spline(b))
            }
        })
    }

    /// Rigid motion of the edge.
    pub fn transformed(&self, trsf: &Trsf) -> KernelResult<Self> {
        Ok(match self {
            Self::Line { start, end } => Self::Line {
                start: trsf.apply_point(*start),
                end: trsf.apply_point(*end),
            },
            Self::Arc {
                frame,
                radius,
                sweep,
            } => {
                let x = Dir3::try_from_vec(trsf.apply_vec(frame.x_dir.as_vec()));
                let z = Dir3::try_from_vec(trsf.apply_vec(frame.z_dir.as_vec()));
                let (Some(x), Some(z)) = (x, z) else {
                    return Err(invalid("degenerate transform"));
                };
                Self::Arc {
                    frame: frame_zx(trsf.apply_point(frame.origin), z, x)?,
                    radius: *radius,
                    sweep: *sweep,
                }
            }
            Self::Spline(curve) => {
                let poles = curve
                    .control_points()
                    .iter()
                    .map(|&p| trsf.apply_point(p))
                    .collect();
                Self::Spline(BSplineCurve3d::new(
                    curve.degree(),
                    curve.knots().to_vec(),
                    poles,
                    curve.weights().to_vec(),
                )?)
            }
        })
    }

    pub(super) fn spec(&self) -> KernelResult<EdgeSpec> {
        Ok(match self {
            Self::Line { start, end } => line_spec(*start, *end)?,
            Self::Arc {
                frame,
                radius,
                sweep,
            } => {
                let range = ParamRange::try_new(0.0, *sweep)?;
                EdgeSpec::new(Arc::new(Circle3d::new(*frame, *radius, range)?), range)
            }
            Self::Spline(curve) => EdgeSpec::new(Arc::new(curve.clone()), curve.domain()),
        })
    }

    /// Sample count used by the validity checks.
    pub(super) fn samples(&self) -> usize {
        match self {
            Self::Line { .. } => 4,
            Self::Arc { sweep, .. } => ((sweep / TAU * 48.0).ceil() as usize).max(4),
            Self::Spline(c) => (c.control_points().len() * 4).clamp(16, 128),
        }
    }

    fn check(&self) -> KernelResult<()> {
        match self {
            Self::Line { start, end } => {
                if !start.is_finite() || !end.is_finite() || start.distance(*end) <= TOL {
                    return Err(invalid("profile line is degenerate"));
                }
            }
            Self::Arc {
                frame,
                radius,
                sweep,
            } => {
                if !frame.origin.is_finite()
                    || !radius.is_finite()
                    || *radius <= TOL
                    || !sweep.is_finite()
                    || *sweep <= 1e-9
                    || *sweep > TAU + 1e-9
                {
                    return Err(invalid(
                        "profile arc needs radius > 0 and sweep in (0, 2pi]",
                    ));
                }
            }
            Self::Spline(curve) => {
                let w = curve.weights();
                if (w[0] - w[w.len() - 1]).abs() > 1e-12 * w[0] {
                    return Err(unsupported(
                        "a rational spline edge with unequal end weights",
                    ));
                }
                let p = curve.degree();
                let k = curve.knots();
                let d = curve.domain();
                if k[..=p].iter().any(|&x| x != d.start)
                    || k[k.len() - p - 1..].iter().any(|&x| x != d.end)
                {
                    return Err(unsupported("an unclamped spline edge"));
                }
            }
        }
        Ok(())
    }
}

/// A closed loop of edges: one planar wire without holes.
#[derive(Debug, Clone)]
pub struct Profile {
    edges: Vec<ProfileEdge>,
}

impl Profile {
    /// Edges must be head to tail and return to the first start.
    pub fn new(edges: Vec<ProfileEdge>) -> KernelResult<Self> {
        if edges.is_empty() {
            return Err(invalid("a profile needs at least one edge"));
        }
        let size = edges
            .iter()
            .map(|e| e.point(0.5).distance(edges[0].start()))
            .fold(1.0_f64, f64::max);
        for (i, edge) in edges.iter().enumerate() {
            edge.check()?;
            let next = &edges[(i + 1) % edges.len()];
            if edge.end().distance(next.start()) > 1e-7 * size {
                return Err(invalid("profile edges do not form a closed loop"));
            }
        }
        Ok(Self { edges })
    }

    /// Closed polygon; a repeated closing point is dropped.
    pub fn polygon(points: &[Point3]) -> KernelResult<Self> {
        let mut points = points.to_vec();
        if points.len() > 1 && points[0].distance(points[points.len() - 1]) <= TOL {
            points.pop();
        }
        if points.len() < 3 {
            return Err(invalid("a polygon needs at least three points"));
        }
        let edges = (0..points.len())
            .map(|i| ProfileEdge::Line {
                start: points[i],
                end: points[(i + 1) % points.len()],
            })
            .collect();
        Self::new(edges)
    }

    /// Full circle whose seam follows Open CASCADE's `gp_Ax2(center, normal)`.
    pub fn circle(center: Point3, normal: Dir3, radius: f64) -> KernelResult<Self> {
        Self::circle_in(frame_zx(center, normal, occt_x_direction(normal)?)?, radius)
    }

    /// Full circle starting on `frame.x_dir`, turning about `frame.z_dir`.
    pub fn circle_in(frame: Ax3, radius: f64) -> KernelResult<Self> {
        Self::new(vec![ProfileEdge::Arc {
            frame,
            radius,
            sweep: TAU,
        }])
    }

    /// A single closed spline.
    pub fn spline(curve: BSplineCurve3d) -> KernelResult<Self> {
        Self::new(vec![ProfileEdge::Spline(curve)])
    }

    #[must_use]
    pub fn edges(&self) -> &[ProfileEdge] {
        &self.edges
    }

    /// The same loop traversed the other way, keeping the start point.
    pub fn reversed(&self) -> KernelResult<Self> {
        let edges = self
            .edges
            .iter()
            .rev()
            .map(ProfileEdge::reversed)
            .collect::<KernelResult<_>>()?;
        Ok(Self { edges })
    }

    pub fn transformed(&self, trsf: &Trsf) -> KernelResult<Self> {
        let edges = self
            .edges
            .iter()
            .map(|e| e.transformed(trsf))
            .collect::<KernelResult<_>>()?;
        Ok(Self { edges })
    }

    /// Cyclically moves edge `shift` to the front.
    #[must_use]
    pub(super) fn shifted(&self, shift: usize) -> Self {
        let mut edges = self.edges.clone();
        edges.rotate_left(shift % self.edges.len());
        Self { edges }
    }

    pub(super) fn from_edges(edges: Vec<ProfileEdge>) -> Self {
        Self { edges }
    }

    #[must_use]
    pub(super) fn sample_points(&self) -> Vec<Point3> {
        let mut out = Vec::new();
        for edge in &self.edges {
            let n = edge.samples();
            out.extend((0..n).map(|i| edge.point(i as f64 / n as f64)));
        }
        out
    }

    /// Length-weighted centroid of the wire.
    #[must_use]
    pub fn centroid(&self) -> Point3 {
        const NODES: [(f64, f64); 4] = [
            (0.069_431_844_202_973_7, 0.173_927_422_568_727),
            (0.330_009_478_207_572, 0.326_072_577_431_273),
            (0.669_990_521_792_428, 0.326_072_577_431_273),
            (0.930_568_155_797_026, 0.173_927_422_568_727),
        ];
        let base = self.edges[0].start();
        let (mut sum, mut length) = (Vec3::ZERO, 0.0);
        for edge in &self.edges {
            let pieces = edge.samples();
            for i in 0..pieces {
                for (x, w) in NODES {
                    let t = (i as f64 + x) / pieces as f64;
                    let ds = edge.tangent(t).norm() * w / pieces as f64;
                    sum = sum + (edge.point(t) - base) * ds;
                    length += ds;
                }
            }
        }
        base + sum * (1.0 / length)
    }

    /// Newell normal of the sampled loop; its length is twice the area.
    #[must_use]
    pub(super) fn area_vector(&self) -> Vec3 {
        newell(&self.sample_points())
    }

    /// Unit normal of the plane holding the loop, or `None` if it is not planar.
    #[must_use]
    pub fn plane_normal(&self) -> Option<Dir3> {
        let points = self.sample_points();
        let normal = Dir3::try_from_vec(newell(&points))?;
        let c = self.centroid();
        let size = points.iter().map(|p| p.distance(c)).fold(0.0_f64, f64::max);
        points
            .iter()
            .all(|&p| (p - c).dot(normal.as_vec()).abs() <= 1e-7 * size.max(1.0))
            .then_some(normal)
    }
}

pub(super) fn newell(points: &[Point3]) -> Vec3 {
    let base = points[0];
    (0..points.len()).fold(Vec3::ZERO, |sum, i| {
        sum + (points[i] - base).cross(points[(i + 1) % points.len()] - base)
    })
}

pub(super) fn line_spec(start: Point3, end: Point3) -> KernelResult<EdgeSpec> {
    let line = Line3d::from_points(start, end)?;
    let range = line.domain();
    Ok(EdgeSpec::new(Arc::new(line), range))
}

/// Right-handed frame with the given axis and reference direction.
pub(super) fn frame_zx(origin: Point3, z: Dir3, x: Dir3) -> KernelResult<Ax3> {
    Ax3::try_from_origin_z_x(origin, z, x).ok_or_else(|| invalid("degenerate frame"))
}

/// The X direction Open CASCADE gives `gp_Ax2` / `gp_Ax3` built from a main axis.
pub(crate) fn occt_x_direction(z: Dir3) -> KernelResult<Dir3> {
    let [a, b, c] = z.as_vec().to_array();
    let (aa, ab, ac) = (a.abs(), b.abs(), c.abs());
    let (x, y, z) = if ab <= aa && ab <= ac {
        if aa > ac { (-c, 0.0, a) } else { (c, 0.0, -a) }
    } else if aa <= ab && aa <= ac {
        if ab > ac { (0.0, -c, b) } else { (0.0, c, -b) }
    } else if aa > ab {
        (-b, a, 0.0)
    } else {
        (b, -a, 0.0)
    };
    Dir3::try_new(x, y, z).ok_or_else(|| invalid("degenerate direction"))
}
