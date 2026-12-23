//! Revolution of a meridian profile (`BRepPrimAPI_MakeRevol`), also used for
//! the arc segments of a sweep rail.

use std::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use occt_core::{KernelResult, ParamRange, Surface, UvRange};
use occt_geom::{BSplineSurface, Circle3d, Cone, Cylinder, Plane, Sphere, Torus};
use occt_math::{Ax1, Ax3, Dir3, Point3, Trsf, Vec3};
use occt_topo::BRepStore;

use super::bezier::{Piecewise, point_of, pole};
use super::grid::{EdgeSpec, Grid, Patch};
use super::loft::natural_normal;
use super::profile::{Profile, ProfileEdge, frame_zx, newell};
use super::{SweptSolid, TOL, invalid, unsupported};

/// Revolution of a planar profile whose plane holds the axis or runs parallel
/// to it, on one side of the plane through the axis perpendicular to it. A
/// profile holding the axis may touch it along whole straight edges or at
/// vertices.
#[derive(Debug, Clone)]
pub struct MakeRevolved {
    profile: Profile,
    axis: Ax1,
    angle: f64,
}

impl MakeRevolved {
    /// `angle` in radians; a negative angle turns the other way.
    #[must_use]
    pub const fn new(profile: Profile, axis: Ax1, angle: f64) -> Self {
        Self {
            profile,
            axis,
            angle,
        }
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SweptSolid> {
        let (mut axis, mut angle) = (self.axis, self.angle);
        if angle < 0.0 {
            axis.direction = -axis.direction;
            angle = -angle;
        }
        if !angle.is_finite() || angle <= 1e-6 || angle > TAU + 1e-9 {
            return Err(invalid("revolution angle must lie in (0, 2pi]"));
        }
        let full = angle > TAU - 1e-9;
        let angle = if full { TAU } else { angle };
        let edges = self.profile.edges();
        let turn = revolve(edges, axis, angle)?;
        let corners: Vec<Point3> = edges.iter().map(ProfileEdge::start).collect();
        let start = edges
            .iter()
            .map(ProfileEdge::spec)
            .collect::<KernelResult<Vec<_>>>()?;
        let mut grid = Grid {
            corners: vec![corners],
            sections: vec![start],
            rails: vec![turn.rails],
            patches: vec![turn.patches],
            periodic: full,
        };
        if !full {
            grid.corners
                .push(turn.end.iter().map(ProfileEdge::start).collect());
            grid.sections.push(
                turn.end
                    .iter()
                    .map(ProfileEdge::spec)
                    .collect::<KernelResult<_>>()?,
            );
        }
        Ok(SweptSolid {
            solid: grid.build(store)?,
            deviation: 0.0,
        })
    }
}

pub(super) struct Turn {
    pub end: Vec<ProfileEdge>,
    pub rails: Vec<Option<EdgeSpec>>,
    pub patches: Vec<Option<Patch>>,
}

/// Coordinates of a profile relative to the axis.
struct Meridian {
    axis: Ax1,
    /// Direction in the profile plane, across the axis, towards the profile.
    radial: Dir3,
    /// The profile plane misses the axis.
    offset: bool,
}

impl Meridian {
    fn new(edges: &[ProfileEdge], axis: Ax1) -> KernelResult<Self> {
        let z = axis.direction.as_vec();
        let points: Vec<Point3> = edges
            .iter()
            .flat_map(|e| {
                let n = e.samples();
                (0..n).map(move |i| e.point(i as f64 / n as f64))
            })
            .collect();
        let first = *points.first().ok_or_else(|| invalid("empty profile"))?;
        let normal = Dir3::try_from_vec(newell(&points))
            .ok_or_else(|| invalid("the profile encloses no area"))?;
        let size = points
            .iter()
            .map(|p| p.distance(axis.origin))
            .fold(1.0_f64, f64::max);
        if normal.as_vec().dot(z).abs() > 1e-7
            || points
                .iter()
                .any(|&p| (p - first).dot(normal.as_vec()).abs() > 1e-7 * size)
        {
            return Err(unsupported(
                "a revolved profile must be planar and parallel to the axis",
            ));
        }
        let across = Dir3::try_from_vec(normal.cross(axis.direction))
            .ok_or_else(|| invalid("degenerate profile plane"))?;
        let side = points
            .iter()
            .map(|&p| (p - axis.origin).dot(across.as_vec()))
            .max_by(|a, b| a.abs().total_cmp(&b.abs()))
            .unwrap_or(0.0);
        let radial = if side < 0.0 { -across } else { across };
        if points
            .iter()
            .any(|&p| (p - axis.origin).dot(radial.as_vec()) < -1e-7 * size)
        {
            return Err(invalid("the profile crosses the revolution axis"));
        }
        let offset = (first - axis.origin).dot(normal.as_vec()).abs() > 1e-7 * size;
        Ok(Self {
            axis,
            radial,
            offset,
        })
    }

    /// `(radius, height)` of a point.
    fn local(&self, p: Point3) -> (f64, f64) {
        let d = p - self.axis.origin;
        let along = d.dot(self.axis.direction.as_vec());
        ((d - self.axis.direction * along).norm(), along)
    }

    /// Frame on the axis whose X axis points at `p`.
    fn frame_towards(&self, p: Point3) -> KernelResult<Ax3> {
        let (_, height) = self.local(p);
        let center = self.axis.origin + self.axis.direction * height;
        let x =
            Dir3::try_from_vec(p - center).ok_or_else(|| invalid("a point lies on the axis"))?;
        frame_zx(center, self.axis.direction, x)
    }

    fn frame(&self, height: f64) -> KernelResult<Ax3> {
        frame_zx(
            self.axis.origin + self.axis.direction * height,
            self.axis.direction,
            self.radial,
        )
    }
}

fn surface_of(
    meridian: &Meridian,
    edge: &ProfileEdge,
    angle: f64,
) -> KernelResult<Option<Arc<dyn Surface>>> {
    let turn = ParamRange::try_new(0.0, angle)?;
    Ok(match edge {
        ProfileEdge::Line { start, end } => {
            let (r0, h0) = meridian.local(*start);
            let (r1, h1) = meridian.local(*end);
            if (h1 - h0).abs() <= TOL {
                let size = r0.max(r1) * 2.0;
                let range = ParamRange::try_new(-size, size)?;
                Some(Arc::new(Plane::new(
                    meridian.frame(h0)?,
                    UvRange::new(range, range),
                )))
            } else if (r1 - r0).abs() <= TOL
                && (*end - *start).cross(axis_of(meridian)).norm() <= TOL
            {
                let v = ParamRange::try_new(0.0, (h1 - h0).abs())?;
                let low = if h0 < h1 { *start } else { *end };
                Some(Arc::new(Cylinder::new(
                    meridian.frame_towards(low)?,
                    r0,
                    UvRange::new(turn, v),
                )?))
            } else if meridian.offset {
                None
            } else {
                let (lo, hi) = if h1 > h0 {
                    ((r0.max(0.0), h0), (r1.max(0.0), h1))
                } else {
                    ((r1.max(0.0), h1), (r0.max(0.0), h0))
                };
                let (dr, dh) = (hi.0 - lo.0, hi.1 - lo.1);
                let v = ParamRange::try_new(0.0, dr.hypot(dh))?;
                Some(Arc::new(Cone::new(
                    meridian.frame(lo.1)?,
                    lo.0,
                    dr.atan2(dh),
                    UvRange::new(turn, v),
                )?))
            }
        }
        ProfileEdge::Arc { .. } if meridian.offset => None,
        ProfileEdge::Arc { frame, radius, .. } => {
            let (rc, hc) = meridian.local(frame.origin);
            if rc.abs() <= TOL {
                let v = ParamRange::try_new(-FRAC_PI_2, FRAC_PI_2)?;
                Some(Arc::new(Sphere::new(
                    meridian.frame(hc)?,
                    *radius,
                    UvRange::new(turn, v),
                )?))
            } else if rc > radius + TOL {
                let v = ParamRange::try_new(0.0, TAU)?;
                Some(Arc::new(Torus::new(
                    meridian.frame(hc)?,
                    rc,
                    *radius,
                    UvRange::new(turn, v),
                )?))
            } else {
                None
            }
        }
        ProfileEdge::Spline(_) => None,
    })
}

fn axis_of(meridian: &Meridian) -> Vec3 {
    meridian.axis.direction.as_vec()
}

/// Exact rational surface of revolution with `u` as the angle.
fn spline_surface(axis: Ax1, curve: &Piecewise, angle: f64) -> KernelResult<BSplineSurface> {
    let z = axis.direction.as_vec();
    let pieces = (angle / FRAC_PI_2 - 1e-9).ceil().max(1.0) as usize;
    let step = angle / pieces as f64;
    let w = (step / 2.0).cos();
    let mut grid = vec![Vec::new(); 2 * pieces + 1];
    let mut weights = vec![Vec::new(); 2 * pieces + 1];
    for &p in &curve.poles {
        let at = point_of(p);
        let d = at - axis.origin;
        let base = axis.origin + z * d.dot(z);
        let x = d + z * -d.dot(z);
        let y = z.cross(x);
        for (i, (row, row_weights)) in grid.iter_mut().zip(&mut weights).enumerate() {
            let (s, c) = (i as f64 * step / 2.0).sin_cos();
            let scale = if i % 2 == 1 { 1.0 / w } else { 1.0 };
            row.push(base + (x * c + y * s) * scale);
            row_weights.push(if i % 2 == 1 { p[3] * w } else { p[3] });
        }
    }
    let mut knots = vec![0.0; 3];
    for i in 1..pieces {
        let k = i as f64 / pieces as f64;
        knots.extend([k, k]);
    }
    knots.extend([1.0; 3]);
    BSplineSurface::new(2, curve.degree, knots, curve.knots(), grid, weights)
}

pub(super) fn revolve(edges: &[ProfileEdge], axis: Ax1, angle: f64) -> KernelResult<Turn> {
    let meridian = Meridian::new(edges, axis)?;
    let rotation = Trsf::rotation(axis, angle);
    let full = angle > TAU - 1e-9;
    let end = if full {
        edges.to_vec()
    } else {
        edges
            .iter()
            .map(|e| e.transformed(&rotation))
            .collect::<KernelResult<Vec<_>>>()?
    };
    let range = ParamRange::try_new(0.0, angle)?;
    let steps = ((angle / TAU * 48.0).ceil() as usize).max(2);
    let mut rails = Vec::with_capacity(edges.len());
    let mut patches = Vec::with_capacity(edges.len());
    for edge in edges {
        let start = edge.start();
        let (radius, _) = meridian.local(start);
        rails.push(if radius <= TOL {
            None
        } else {
            let circle = Circle3d::new(meridian.frame_towards(start)?, radius, range)?;
            Some(EdgeSpec::new(Arc::new(circle), range))
        });
        let samples = edge.samples();
        let radii: Vec<f64> = (0..=samples)
            .map(|i| meridian.local(edge.point(i as f64 / samples as f64)).0)
            .collect();
        if radii.iter().all(|&r| r <= TOL) {
            patches.push(None);
            continue;
        }
        if radii[1..samples].iter().any(|&r| r <= TOL) {
            return Err(invalid("the profile touches the axis inside an edge"));
        }
        let points: Vec<Vec<Point3>> = (0..=samples)
            .map(|i| {
                let p = edge.point(i as f64 / samples as f64);
                (0..=steps)
                    .map(|j| Trsf::rotation(axis, angle * j as f64 / steps as f64).apply_point(p))
                    .collect()
            })
            .collect();
        let patch = match surface_of(&meridian, edge, angle)? {
            Some(surface) => {
                let at = edge.point(0.5);
                let along = axis.direction.as_vec().cross(at - axis.origin);
                let outward: Vec3 = edge.tangent(0.5).cross(along);
                let normal = surface
                    .descriptor()
                    .and_then(|d| natural_normal(d, at))
                    .ok_or_else(|| invalid("surface without a normal"))?;
                Patch {
                    same: normal.dot(outward) > 0.0,
                    surface,
                    samples: points,
                }
            }
            None => {
                let curve = match edge {
                    ProfileEdge::Arc {
                        frame,
                        radius,
                        sweep,
                    } => Piecewise::rational_arc(*frame, *radius, *sweep),
                    ProfileEdge::Spline(c) => Piecewise::spline(c)?,
                    ProfileEdge::Line { start, end } => Piecewise {
                        degree: 1,
                        breaks: vec![0.0, 1.0],
                        poles: vec![pole(*start, 1.0), pole(*end, 1.0)],
                    },
                };
                Patch {
                    // du x dv is rail x section here.
                    same: false,
                    surface: Arc::new(spline_surface(axis, &curve, angle)?),
                    samples: points,
                }
            }
        };
        patches.push(Some(patch));
    }
    Ok(Turn {
        end,
        rails,
        patches,
    })
}
