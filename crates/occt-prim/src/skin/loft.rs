//! Loft through closed sections (`BRepOffsetAPI_ThruSections` with `solid`).

use std::sync::Arc;

use occt_core::{KernelResult, ParamRange, Surface, SurfaceDescriptor, UvRange};
use occt_geom::{BSplineCurve3d, BSplineSurface, Cone, Cylinder, Plane};
use occt_math::{Ax3, Dir3, Point3, Vec3};
use occt_topo::BRepStore;

use super::bezier::{self, Piecewise, Pole, point_of};
use super::compat::compatible;
use super::grid::{EdgeSpec, Grid, Patch};
use super::interp::{self, Condition};
use super::profile::{Profile, ProfileEdge, frame_zx, line_spec, newell};
use super::{SweptSolid, TOL, invalid, unsupported};

/// Sections beyond this many are interpolated by a cubic spline instead of one
/// polynomial, as Open CASCADE's approximation does.
const BEZIER_SECTIONS: usize = 9;

/// Solid through closed planar end sections and any intermediate ones.
#[derive(Debug, Clone)]
pub struct MakeThruSections {
    sections: Vec<Profile>,
    ruled: bool,
}

impl MakeThruSections {
    /// A smooth loft (`ThruSections(solid = true, ruled = false)`).
    #[must_use]
    pub fn new(sections: Vec<Profile>) -> Self {
        Self {
            sections,
            ruled: false,
        }
    }

    /// Separate ruled faces between each pair of consecutive sections.
    #[must_use]
    pub const fn ruled(mut self, ruled: bool) -> Self {
        self.ruled = ruled;
        self
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SweptSolid> {
        if self.sections.len() < 2 {
            return Err(invalid("a loft needs at least two sections"));
        }
        let sections = compatible(&self.sections)?;
        let grid = skin(&sections, self.ruled)?;
        Ok(SweptSolid {
            solid: grid.build(store)?,
            deviation: 0.0,
        })
    }
}

/// Control poles of the two-point Taylor approximation of an arc, the layout
/// that fixes Open CASCADE's chord-length section parameters.
fn taylor_arc(frame: &Ax3, radius: f64, sweep: f64) -> Vec<Point3> {
    let degree: usize = match sweep {
        s if s > 3.15 => 13,
        s if s > 1.58 => 9,
        s if s > 0.79 => 7,
        _ => 6,
    };
    let end = |from: f64, sign: f64, k: usize| {
        let (mut sum, mut factor, mut binomial) = ((0.0, 0.0), 1.0, 1.0);
        for j in 0..=k {
            if j > 0 {
                factor *= sign * sweep / (degree + 1 - j) as f64;
                binomial *= (k + 1 - j) as f64 / j as f64;
            }
            let angle = from + j as f64 * std::f64::consts::FRAC_PI_2;
            sum.0 += binomial * factor * angle.cos();
            sum.1 += binomial * factor * angle.sin();
        }
        frame.to_world_point(radius * sum.0, radius * sum.1, 0.0)
    };
    (0..=degree)
        .map(|i| {
            if i <= degree / 2 {
                end(0.0, 1.0, i)
            } else {
                end(sweep, -1.0, degree - i)
            }
        })
        .collect()
}

/// The pole list of each section, joined edge to edge.
fn metric(sections: &[Profile], columns: &[Vec<Piecewise>]) -> Vec<Vec<Point3>> {
    let mut out = vec![Vec::new(); sections.len()];
    for (k, column) in columns.iter().enumerate() {
        let all_arcs = sections
            .iter()
            .all(|s| matches!(s.edges()[k], ProfileEdge::Arc { .. }));
        for (i, section) in sections.iter().enumerate() {
            let poles: Vec<Point3> = match &section.edges()[k] {
                ProfileEdge::Arc {
                    frame,
                    radius,
                    sweep,
                } if all_arcs => taylor_arc(frame, *radius, *sweep),
                _ => column[i].poles.iter().map(|&p| point_of(p)).collect(),
            };
            out[i].extend_from_slice(&poles[usize::from(k > 0)..]);
        }
    }
    out
}

fn parameters(metric: &[Vec<Point3>]) -> KernelResult<Vec<f64>> {
    let mut out = vec![0.0];
    let mut total = 0.0;
    for pair in metric.windows(2) {
        let square: f64 = pair[0]
            .iter()
            .zip(&pair[1])
            .map(|(a, b)| a.distance_squared(*b))
            .sum();
        if square <= TOL * TOL {
            return Err(invalid("consecutive sections coincide"));
        }
        total += square.sqrt();
        out.push(total);
    }
    for t in &mut out {
        *t /= total;
    }
    Ok(out)
}

/// Degree, knots and solved poles through `values` at `params`.
fn interpolate(params: &[f64], values: &[Pole]) -> KernelResult<(usize, Vec<f64>, Vec<Pole>)> {
    let count = params.len();
    let mut conditions: Vec<Condition> = params
        .iter()
        .zip(values)
        .map(|(&t, &v)| Condition::value(t, v))
        .collect();
    let (degree, knots) = if count <= BEZIER_SECTIONS {
        (count - 1, interp::bezier_knots(count - 1))
    } else {
        let m = BEZIER_SECTIONS;
        let slope = |nodes: &[f64], values: &[Pole], at: usize| {
            interp::lagrange_derivative(nodes, values, at)
        };
        let first = slope(&params[..m], &values[..m], 0);
        let last = slope(&params[count - m..], &values[count - m..], m - 1);
        conditions.insert(
            1,
            Condition {
                t: 0.0,
                order: 1,
                target: first,
            },
        );
        conditions.insert(
            conditions.len() - 1,
            Condition {
                t: 1.0,
                order: 1,
                target: last,
            },
        );
        let mut knots = vec![0.0; 4];
        knots.extend_from_slice(&params[1..count - 1]);
        knots.extend([1.0; 4]);
        (3, knots)
    };
    let poles = interp::solve(degree, &knots, &conditions)?;
    if poles.iter().any(|p| p[3].is_nan() || p[3] <= 0.0) {
        return Err(unsupported("interpolated weights are not positive"));
    }
    Ok((degree, knots, poles))
}

/// Surface through `rows[i]` (section) with `u` along the sections.
fn surface(
    curve: &Piecewise,
    degree_v: usize,
    knots_v: Vec<f64>,
    grid: &[Vec<Pole>],
) -> KernelResult<BSplineSurface> {
    BSplineSurface::new(
        curve.degree,
        degree_v,
        curve.knots(),
        knots_v,
        grid.iter()
            .map(|col| col.iter().map(|&p| point_of(p)).collect())
            .collect(),
        grid.iter()
            .map(|col| col.iter().map(|p| p[3]).collect())
            .collect(),
    )
}

/// Normal along `du x dv` of the analytic surfaces a sweep emits.
pub(super) fn natural_normal(desc: SurfaceDescriptor, p: Point3) -> Option<Vec3> {
    Some(match desc {
        SurfaceDescriptor::Plane { frame } => frame.z_dir.as_vec(),
        SurfaceDescriptor::Cylinder { frame, .. } => {
            let (x, y, _) = frame.to_local_coords(p);
            frame.x_dir * x + frame.y_dir * y
        }
        SurfaceDescriptor::Cone {
            frame, semi_angle, ..
        } => {
            let (x, y, _) = frame.to_local_coords(p);
            let radial = (frame.x_dir * x + frame.y_dir * y)
                .try_normalize()?
                .as_vec();
            radial * semi_angle.cos() + frame.z_dir * -semi_angle.sin()
        }
        SurfaceDescriptor::Sphere { frame, .. } => p - frame.origin,
        SurfaceDescriptor::Torus {
            frame,
            major_radius,
            ..
        } => {
            let (x, y, _) = frame.to_local_coords(p);
            let radial = (frame.x_dir * x + frame.y_dir * y)
                .try_normalize()?
                .as_vec();
            p - (frame.origin + radial * major_radius)
        }
        _ => return None,
    })
}

/// A plane or a coaxial cylinder or cone equal to the ruled face between two
/// section edges.
fn analytic(a: &ProfileEdge, b: &ProfileEdge) -> KernelResult<Option<Arc<dyn Surface>>> {
    Ok(match (a, b) {
        (
            ProfileEdge::Line { start, end },
            ProfileEdge::Line {
                start: top,
                end: far,
            },
        ) => {
            let quad = [*start, *end, *far, *top];
            let Some(normal) = Dir3::try_from_vec(newell(&quad)) else {
                return Ok(None);
            };
            let size = quad
                .iter()
                .map(|p| p.distance(*start))
                .fold(1.0_f64, f64::max);
            if quad
                .iter()
                .any(|&p| (p - *start).dot(normal.as_vec()).abs() > 1e-9 * size)
            {
                return Ok(None);
            }
            let x = Dir3::try_from_vec(*end - *start).ok_or_else(|| invalid("degenerate edge"))?;
            let range = ParamRange::try_new(-2.0 * size, 2.0 * size)?;
            Some(Arc::new(Plane::new(
                frame_zx(*start, normal, x)?,
                UvRange::new(range, range),
            )))
        }
        (
            ProfileEdge::Arc {
                frame,
                radius,
                sweep,
            },
            ProfileEdge::Arc {
                frame: other,
                radius: top,
                sweep: turned,
            },
        ) => {
            let between = other.origin - frame.origin;
            let height = between.dot(frame.z_dir.as_vec());
            if (sweep - turned).abs() > 1e-9
                || frame.z_dir.dot(other.z_dir) < 1.0 - 1e-12
                || frame.x_dir.dot(other.x_dir) < 1.0 - 1e-12
                || height.abs() <= TOL
                || (between + frame.z_dir * -height).norm() > 1e-9
            {
                return Ok(None);
            }
            let axis = if height > 0.0 {
                frame.z_dir
            } else {
                -frame.z_dir
            };
            let frame = frame_zx(frame.origin, axis, frame.x_dir)?;
            let turn = ParamRange::try_new(0.0, std::f64::consts::TAU)?;
            if (radius - top).abs() <= 1e-12 * radius {
                let v = ParamRange::try_new(0.0, height.abs())?;
                Some(Arc::new(Cylinder::new(
                    frame,
                    *radius,
                    UvRange::new(turn, v),
                )?))
            } else {
                let slant = (top - radius).hypot(height);
                let v = ParamRange::try_new(0.0, slant)?;
                Some(Arc::new(Cone::new(
                    frame,
                    *radius,
                    (top - radius).atan2(height.abs()),
                    UvRange::new(turn, v),
                )?))
            }
        }
        _ => None,
    })
}

pub(super) fn skin(sections: &[Profile], ruled: bool) -> KernelResult<Grid> {
    let count = sections.len();
    let n = sections[0].edges().len();
    let columns = (0..n)
        .map(|k| {
            let edges: Vec<&ProfileEdge> = sections.iter().map(|s| &s.edges()[k]).collect();
            bezier::column(&edges)
        })
        .collect::<KernelResult<Vec<_>>>()?;
    let spans: Vec<(usize, usize)> = if ruled {
        (0..count - 1).map(|i| (i, i + 1)).collect()
    } else {
        vec![(0, count - 1)]
    };
    let params = if ruled || count == 2 {
        Vec::new()
    } else {
        parameters(&metric(sections, &columns))?
    };
    let samples: Vec<usize> = (0..n)
        .map(|k| {
            sections
                .iter()
                .map(|s| s.edges()[k].samples())
                .max()
                .unwrap_or(4)
        })
        .collect();
    let mut grid = Grid {
        corners: Vec::new(),
        sections: Vec::new(),
        rails: Vec::new(),
        patches: Vec::new(),
        periodic: false,
    };
    let stations = std::iter::once(0).chain(spans.iter().map(|s| s.1));
    for i in stations {
        grid.corners
            .push(sections[i].edges().iter().map(ProfileEdge::start).collect());
        grid.sections.push(
            sections[i]
                .edges()
                .iter()
                .map(ProfileEdge::spec)
                .collect::<KernelResult<_>>()?,
        );
    }
    for &(from, to) in &spans {
        let linear = to - from == 1;
        let steps = if linear { 4 } else { 8 * (to - from) };
        let mut rails = Vec::with_capacity(n);
        let mut patches = Vec::with_capacity(n);
        for (k, column) in columns.iter().enumerate() {
            let curve = &column[from];
            let poles = curve.poles.len();
            // `net[m]` is the `v` pole row of the `u` pole `m`.
            let mut net: Vec<Vec<Pole>> = Vec::with_capacity(poles);
            let (mut degree_v, mut knots_v) = (1, interp::bezier_knots(1));
            for m in 0..poles {
                if linear {
                    net.push(vec![column[from].poles[m], column[to].poles[m]]);
                } else {
                    let values: Vec<Pole> = column.iter().map(|c| c.poles[m]).collect();
                    let (degree, knots, solved) = interpolate(&params, &values)?;
                    (degree_v, knots_v) = (degree, knots);
                    net.push(solved);
                }
            }
            let (a, b) = (&sections[from].edges()[k], &sections[to].edges()[k]);
            let start = &net[0];
            let rail = if linear {
                line_spec(a.start(), b.start())?
            } else {
                let curve = BSplineCurve3d::new(
                    degree_v,
                    knots_v.clone(),
                    start.iter().map(|&p| point_of(p)).collect(),
                    start.iter().map(|p| p[3]).collect(),
                )?;
                EdgeSpec::new(Arc::new(curve), ParamRange::try_new(0.0, 1.0)?)
            };
            rails.push(Some(rail));
            let exact = if linear { analytic(a, b)? } else { None };
            let patch = if let Some(surface) = exact {
                let points: Vec<Vec<Point3>> = (0..=samples[k])
                    .map(|i| {
                        let s = i as f64 / samples[k] as f64;
                        (0..=steps)
                            .map(|j| {
                                let p = a.point(s);
                                p + (b.point(s) - p) * (j as f64 / steps as f64)
                            })
                            .collect()
                    })
                    .collect();
                let sweep = b.point(0.5) - a.point(0.5);
                let along = a.tangent(0.5) + b.tangent(0.5);
                let at = a.point(0.5).midpoint(b.point(0.5));
                let normal = surface
                    .descriptor()
                    .and_then(|d| natural_normal(d, at))
                    .ok_or_else(|| invalid("surface without a normal"))?;
                Patch {
                    same: normal.dot(along.cross(sweep)) > 0.0,
                    surface,
                    samples: points,
                }
            } else {
                let surface = surface(curve, degree_v, knots_v, &net)?;
                let points = (0..=samples[k])
                    .map(|i| {
                        let u = i as f64 / samples[k] as f64;
                        (0..=steps)
                            .map(|j| surface.point(u, j as f64 / steps as f64))
                            .collect()
                    })
                    .collect();
                Patch {
                    surface: Arc::new(surface),
                    same: true,
                    samples: points,
                }
            };
            patches.push(Some(patch));
        }
        grid.rails.push(rails);
        grid.patches.push(patches);
    }
    Ok(grid)
}
