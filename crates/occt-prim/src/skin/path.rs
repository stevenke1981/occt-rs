//! Sweeps along rails of straight segments and tangent circular arcs. Straight
//! corners are mitred; every section stays exact.

use std::sync::Arc;

use occt_core::{KernelResult, ParamRange, Surface, UvRange};
use occt_geom::{BSplineCurve3d, BSplineSurface, Cylinder, Ellipse3d, Plane};
use occt_math::{Ax1, Ax3, Dir3, Point3, Trsf, Vec3};

use super::bezier::{Piecewise, point_of, pole};
use super::grid::{EdgeSpec, Grid, Patch};
use super::profile::{Profile, ProfileEdge, frame_zx, line_spec, newell};
use super::revolve::revolve;
use super::{TOL, invalid, minimal_rotation, unsupported};

/// One piece of a rail, starting where the previous one ends.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum RailSegment {
    Line {
        end: Point3,
    },
    /// Turns by `angle` radians about the axis through `center`.
    Arc {
        center: Point3,
        axis: Dir3,
        angle: f64,
    },
}

/// A section edge on a plane cutting a straight segment.
#[derive(Clone)]
enum Cut {
    Line(Point3, Point3),
    /// Part of the ellipse a plane cuts from a circular cylinder.
    Round {
        center: Point3,
        start: Point3,
        radius: f64,
        /// Turning sense about the sweep direction.
        sense: f64,
        sweep: f64,
    },
    Free(Piecewise),
}

impl Cut {
    fn new(edge: &ProfileEdge, direction: Dir3) -> KernelResult<Self> {
        Ok(match edge {
            ProfileEdge::Line { start, end } => Self::Line(*start, *end),
            ProfileEdge::Arc {
                frame,
                radius,
                sweep,
            } => {
                let aligned = frame.z_dir.dot(direction);
                if aligned.abs() > 1.0 - 1e-12 {
                    Self::Round {
                        center: frame.origin,
                        start: edge.start(),
                        radius: *radius,
                        sense: aligned.signum(),
                        sweep: *sweep,
                    }
                } else {
                    Self::Free(Piecewise::rational_arc(*frame, *radius, *sweep))
                }
            }
            ProfileEdge::Spline(curve) => Self::Free(Piecewise::spline(curve)?),
        })
    }

    fn map(&self, f: &dyn Fn(Point3) -> Point3) -> Self {
        match self {
            Self::Line(a, b) => Self::Line(f(*a), f(*b)),
            Self::Round {
                center,
                start,
                radius,
                sense,
                sweep,
            } => Self::Round {
                center: f(*center),
                start: f(*start),
                radius: *radius,
                sense: *sense,
                sweep: *sweep,
            },
            Self::Free(curve) => {
                let mut curve = curve.clone();
                for p in &mut curve.poles {
                    *p = pole(f(point_of(*p)), p[3]);
                }
                Self::Free(curve)
            }
        }
    }

    /// The exact curve on the plane with `normal`, for a sweep along `d`.
    fn spec(&self, d: Dir3, normal: Dir3) -> KernelResult<EdgeSpec> {
        Ok(match self {
            Self::Line(a, b) => line_spec(*a, *b)?,
            Self::Round {
                center,
                start,
                radius,
                sense,
                sweep,
            } => {
                let cos = normal.dot(d);
                if cos.abs() > 1.0 - 1e-12 {
                    return ProfileEdge::Arc {
                        frame: frame_zx(
                            *center,
                            if *sense > 0.0 { d } else { -d },
                            Dir3::try_from_vec(*start - *center)
                                .ok_or_else(|| invalid("degenerate arc"))?,
                        )?,
                        radius: *radius,
                        sweep: *sweep,
                    }
                    .spec();
                }
                let major = Dir3::try_from_vec(d.as_vec() + normal * -cos)
                    .ok_or_else(|| invalid("degenerate mitre"))?;
                let z = if sense * cos > 0.0 { normal } else { -normal };
                let y = Dir3::try_from_vec(z.cross(major))
                    .ok_or_else(|| invalid("degenerate mitre"))?;
                let frame = Ax3 {
                    origin: *center,
                    x_dir: major,
                    y_dir: y,
                    z_dir: z,
                };
                let a = radius / cos.abs();
                let offset = *start - *center;
                let t0 = (offset.dot(y.as_vec()) / radius).atan2(offset.dot(major.as_vec()) / a);
                let range = ParamRange::try_new(t0, t0 + sweep)?;
                EdgeSpec::new(Arc::new(Ellipse3d::new(frame, a, *radius, range)?), range)
            }
            Self::Free(curve) => {
                let spline = bspline(curve)?;
                EdgeSpec::new(Arc::new(spline), ParamRange::try_new(0.0, 1.0)?)
            }
        })
    }

    /// The section as a profile edge, valid on a plane square to `d`.
    fn edge(&self, d: Dir3) -> KernelResult<ProfileEdge> {
        Ok(match self {
            Self::Line(a, b) => ProfileEdge::Line { start: *a, end: *b },
            Self::Round {
                center,
                start,
                radius,
                sense,
                sweep,
            } => ProfileEdge::Arc {
                frame: frame_zx(
                    *center,
                    if *sense > 0.0 { d } else { -d },
                    Dir3::try_from_vec(*start - *center)
                        .ok_or_else(|| invalid("degenerate arc"))?,
                )?,
                radius: *radius,
                sweep: *sweep,
            },
            Self::Free(curve) => ProfileEdge::Spline(bspline(curve)?),
        })
    }
}

fn bspline(curve: &Piecewise) -> KernelResult<BSplineCurve3d> {
    BSplineCurve3d::new(
        curve.degree,
        curve.knots(),
        curve.poles.iter().map(|&p| point_of(p)).collect(),
        curve.poles.iter().map(|p| p[3]).collect(),
    )
}

/// The exact face swept along `d` by the section edge `a` to its image `b`.
fn face(a: &Cut, b: &Cut, specs: [&EdgeSpec; 2], d: Dir3, samples: usize) -> KernelResult<Patch> {
    const STEPS: usize = 4;
    let [from, to] = specs;
    let grid: Vec<Vec<Point3>> = (0..=samples)
        .map(|i| {
            let s = i as f64 / samples as f64;
            let (p, q) = (from.point(s), to.point(s));
            (0..=STEPS)
                .map(|j| p + (q - p) * (j as f64 / STEPS as f64))
                .collect()
        })
        .collect();
    let mid = from.point(0.5);
    let tangent = from.point(0.5 + 1e-5) - from.point(0.5 - 1e-5);
    let outward = tangent.cross(d.as_vec());
    let (surface, same): (Arc<dyn Surface>, bool) = match (a, b) {
        (Cut::Line(p, q), Cut::Line(r, s)) => {
            let normal = Dir3::try_from_vec(newell(&[*p, *q, *s, *r]))
                .ok_or_else(|| invalid("a swept line is parallel to the sweep"))?;
            let x = Dir3::try_from_vec(*q - *p).ok_or_else(|| invalid("degenerate edge"))?;
            let size = grid
                .iter()
                .flatten()
                .map(|g| g.distance(*p))
                .fold(1.0_f64, f64::max);
            let range = ParamRange::try_new(-2.0 * size, 2.0 * size)?;
            (
                Arc::new(Plane::new(
                    frame_zx(*p, normal, x)?,
                    UvRange::new(range, range),
                )),
                normal.as_vec().dot(outward) > 0.0,
            )
        }
        (
            Cut::Round {
                center,
                start,
                radius,
                ..
            },
            _,
        ) => {
            let offset = *start - *center;
            let x = Dir3::try_from_vec(offset + d * -offset.dot(d.as_vec()))
                .ok_or_else(|| invalid("degenerate arc"))?;
            let heights = grid
                .iter()
                .flatten()
                .map(|&g| (g - *center).dot(d.as_vec()));
            let (low, high) = heights.fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), v| {
                (l.min(v), h.max(v))
            });
            let turn = ParamRange::try_new(0.0, std::f64::consts::TAU)?;
            let v = ParamRange::try_new(low - radius, high + radius)?;
            let radial = mid - *center + d * -(mid - *center).dot(d.as_vec());
            (
                Arc::new(Cylinder::new(
                    frame_zx(*center, d, x)?,
                    *radius,
                    UvRange::new(turn, v),
                )?),
                radial.dot(outward) > 0.0,
            )
        }
        (Cut::Free(p), Cut::Free(q)) => {
            let grid = p
                .poles
                .iter()
                .zip(&q.poles)
                .map(|(&a, &b)| vec![point_of(a), point_of(b)])
                .collect();
            let weights = p.poles.iter().map(|a| vec![a[3], a[3]]).collect();
            (
                Arc::new(BSplineSurface::new(
                    p.degree,
                    1,
                    p.knots(),
                    vec![0.0, 0.0, 1.0, 1.0],
                    grid,
                    weights,
                )?),
                true,
            )
        }
        _ => return Err(invalid("mismatched sections")),
    };
    Ok(Patch {
        surface,
        same,
        samples: grid,
    })
}

/// Moves `p` along `d` onto the plane through `origin` with `normal`.
fn project(p: Point3, d: Dir3, origin: Point3, normal: Dir3) -> Point3 {
    p + d * ((origin - p).dot(normal.as_vec()) / d.dot(normal))
}

struct Station {
    cuts: Vec<Cut>,
    specs: Vec<EdgeSpec>,
}

impl Station {
    fn push(&self, grid: &mut Grid) {
        grid.corners
            .push(self.specs.iter().map(|s| s.point(0.0)).collect());
        grid.sections.push(self.specs.clone());
    }
}

fn unit(v: Vec3) -> KernelResult<Dir3> {
    Dir3::try_from_vec(v).ok_or_else(|| invalid("a rail segment has no length"))
}

/// Unit tangents at the start and end of each segment, and the end points.
pub(super) fn tangents(
    start: Point3,
    rail: &[RailSegment],
) -> KernelResult<Vec<(Dir3, Dir3, Point3)>> {
    let mut at = start;
    rail.iter()
        .map(|segment| {
            Ok(match *segment {
                RailSegment::Line { end } => {
                    let d = unit(end - at)?;
                    at = end;
                    (d, d, end)
                }
                RailSegment::Arc {
                    center,
                    axis,
                    angle,
                } => {
                    if !angle.is_finite() || angle.abs() <= 1e-6 || angle.abs() > 6.283_185_308 {
                        return Err(invalid("a rail arc angle must lie in (0, 2pi]"));
                    }
                    let (axis, angle) = if angle < 0.0 {
                        (-axis, -angle)
                    } else {
                        (axis, angle)
                    };
                    let foot = center + axis * (at - center).dot(axis.as_vec());
                    let first = unit(axis.cross(unit(at - foot)?))?;
                    let turn = Trsf::rotation(
                        Ax1 {
                            origin: foot,
                            direction: axis,
                        },
                        angle,
                    );
                    let end = turn.apply_point(at);
                    let last = unit(turn.apply_vec(first.as_vec()))?;
                    at = end;
                    (first, last, end)
                }
            })
        })
        .collect()
}

pub(super) fn sweep(profile: &Profile, start: Point3, rail: &[RailSegment]) -> KernelResult<Grid> {
    if rail.is_empty() {
        return Err(invalid("the rail is empty"));
    }
    let ends = tangents(start, rail)?;
    let closed = ends[ends.len() - 1].2.distance(start) <= 1e-7;
    let ring = closed
        && matches!(rail, [RailSegment::Arc { angle, .. }]
            if angle.abs() > std::f64::consts::TAU - 1e-9);
    if closed && !ring {
        return Err(unsupported("a closed rail other than one full circle"));
    }
    let mut normal = profile
        .plane_normal()
        .ok_or_else(|| invalid("the swept profile is not planar"))?;
    let mut offset = profile.centroid() - start;
    let first = ends[0].0;
    if normal.dot(first).abs() <= 1e-6 {
        return Err(invalid("the rail starts inside the profile plane"));
    }
    let cuts = profile
        .edges()
        .iter()
        .map(|e| Cut::new(e, first))
        .collect::<KernelResult<Vec<_>>>()?;
    let specs = profile
        .edges()
        .iter()
        .map(ProfileEdge::spec)
        .collect::<KernelResult<Vec<_>>>()?;
    let mut station = Station { cuts, specs };
    let mut grid = Grid {
        corners: Vec::new(),
        sections: Vec::new(),
        rails: Vec::new(),
        patches: Vec::new(),
        periodic: ring,
    };
    station.push(&mut grid);
    let mut at = start;
    for (k, segment) in rail.iter().enumerate() {
        let (d, out, end) = ends[k];
        if k > 0 {
            let previous = ends[k - 1].1;
            if previous.dot(d) < 1.0 - 1e-12 {
                if !matches!(
                    (rail[k - 1], segment),
                    (RailSegment::Line { .. }, RailSegment::Line { .. })
                ) {
                    return Err(unsupported("a corner next to a rail arc"));
                }
                let turn = minimal_rotation(previous, d)?;
                offset = turn.apply_vec(offset);
                normal = unit(turn.apply_vec(normal.as_vec()))?;
            }
        }
        match *segment {
            RailSegment::Line { .. } => {
                // The next corner is mitred; otherwise the section stays put.
                let mitre = match (rail.get(k + 1), ends.get(k + 1)) {
                    (Some(RailSegment::Line { .. }), Some(next)) if d.dot(next.0) < 1.0 - 1e-12 => {
                        if d.dot(next.0) < -0.99 {
                            return Err(unsupported("the rail doubles back on itself"));
                        }
                        Some(unit(d.as_vec() + next.0.as_vec())?)
                    }
                    _ => None,
                };
                let (origin, plane) = match mitre {
                    Some(m) => (end, m),
                    None => (end + offset, normal),
                };
                let cuts: Vec<Cut> = station
                    .cuts
                    .iter()
                    .map(|c| c.map(&|p| project(p, d, origin, plane)))
                    .collect();
                let specs = cuts
                    .iter()
                    .map(|c| c.spec(d, plane))
                    .collect::<KernelResult<Vec<_>>>()?;
                let mut rails = Vec::new();
                let mut patches = Vec::new();
                for (i, edge) in profile.edges().iter().enumerate() {
                    let (from, to) = (&station.specs[i], &specs[i]);
                    let samples = edge.samples();
                    if (0..=samples).any(|s| {
                        let s = s as f64 / samples as f64;
                        (to.point(s) - from.point(s)).dot(d.as_vec()) <= TOL
                    }) {
                        return Err(invalid("a corner is too sharp for the profile"));
                    }
                    rails.push(Some(line_spec(from.point(0.0), to.point(0.0))?));
                    patches.push(Some(face(
                        &station.cuts[i],
                        &cuts[i],
                        [from, to],
                        d,
                        samples,
                    )?));
                }
                grid.rails.push(rails);
                grid.patches.push(patches);
                station = Station { cuts, specs };
            }
            RailSegment::Arc {
                center,
                axis,
                angle,
            } => {
                let (axis, angle) = if angle < 0.0 {
                    (-axis, -angle)
                } else {
                    (axis, angle)
                };
                let angle = angle.min(std::f64::consts::TAU);
                let foot = center + axis * (at - center).dot(axis.as_vec());
                let axis = Ax1 {
                    origin: foot,
                    direction: axis,
                };
                let edges = station
                    .cuts
                    .iter()
                    .map(|c| c.edge(d))
                    .collect::<KernelResult<Vec<_>>>()?;
                let turned = revolve(&edges, axis, angle)?;
                grid.rails.push(turned.rails);
                grid.patches.push(turned.patches);
                let rotation = Trsf::rotation(axis, angle);
                offset = rotation.apply_vec(offset);
                normal = unit(rotation.apply_vec(normal.as_vec()))?;
                station = Station {
                    cuts: turned
                        .end
                        .iter()
                        .map(|e| Cut::new(e, out))
                        .collect::<KernelResult<_>>()?,
                    specs: turned
                        .end
                        .iter()
                        .map(ProfileEdge::spec)
                        .collect::<KernelResult<_>>()?,
                };
            }
        }
        if !ring {
            station.push(&mut grid);
        }
        at = end;
    }
    Ok(grid)
}
