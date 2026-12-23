//! Sweeps along spline rails. The profile's own rational basis is kept in `u`;
//! the path of each of its poles is approximated in `v` by one quintic spline, so
//! the surface error is at most the largest pole path error.

use std::sync::Arc;

use occt_core::{Curve3d, KernelResult, ParamRange, Surface};
use occt_geom::{BSplineCurve3d, BSplineSurface};
use occt_math::{Ax3, Dir3, Point3, Trsf};

use super::bezier::{Piecewise, Pole, point_of, pole};
use super::frame::{Frame, FrameLaw, Spine};
use super::grid::{EdgeSpec, Grid, Patch};
use super::interp::{self, Condition};
use super::profile::{Profile, ProfileEdge};
use super::{invalid, unsupported};

/// Knot intervals allowed in one rail span.
const MAX_INTERVALS: usize = 512;

pub(super) struct Path {
    pub degree: usize,
    pub knots: Vec<f64>,
    /// `poles[curve][station]`.
    pub poles: Vec<Vec<Point3>>,
    pub deviation: f64,
}

/// Degree of the fitted pole paths.
const DEGREE: usize = 5;

/// Fits quintic splines to `curves` smooth functions returning point and
/// derivative, over the spans between `breaks`, to within `tolerance`.
pub(super) fn fit(
    breaks: &[f64],
    curves: usize,
    exact: &dyn Fn(usize, f64) -> Vec<(Point3, occt_math::Vec3)>,
    tolerance: f64,
) -> KernelResult<Path> {
    let mut knots = vec![breaks[0]; DEGREE + 1];
    let mut poles = vec![Vec::new(); curves];
    let mut deviation = 0.0_f64;
    let mut previous: Option<Vec<occt_math::Vec3>> = None;
    for (span, ends) in breaks.windows(2).enumerate() {
        let (lo, hi) = (ends[0], ends[1]);
        let mut intervals = 2;
        // Second derivatives at the span ends, by differencing the exact first.
        let curvature = |at: f64, inward: f64| -> Vec<occt_math::Vec3> {
            let h = (hi - lo) * 1e-4 * inward;
            let [a, b, c] = [0.0, 1.0, 2.0].map(|k| exact(span, at + h * k));
            (0..curves)
                .map(|i| (a[i].1 * -3.0 + b[i].1 * 4.0 + c[i].1 * -1.0) / (2.0 * h))
                .collect()
        };
        let (bend_lo, bend_hi) = (curvature(lo, 1.0), curvature(hi, -1.0));
        loop {
            let nodes: Vec<f64> = (0..=intervals)
                .map(|i| {
                    if i == intervals {
                        hi
                    } else {
                        lo + (hi - lo) * i as f64 / intervals as f64
                    }
                })
                .collect();
            let values: Vec<_> = nodes.iter().map(|&t| exact(span, t)).collect();
            let mut local = vec![lo; DEGREE + 1];
            local.extend_from_slice(&nodes[1..intervals]);
            local.extend([hi; DEGREE + 1]);
            let mut solved = Vec::with_capacity(curves);
            for k in 0..curves {
                let mut conditions = Vec::with_capacity(intervals + DEGREE);
                for (i, &t) in nodes.iter().enumerate() {
                    let (p, d) = values[i][k];
                    let value = Condition::value(t, pole(p, 1.0));
                    let slope = Condition {
                        t,
                        order: 1,
                        target: [d.x, d.y, d.z, 0.0],
                    };
                    let bend = |v: occt_math::Vec3| Condition {
                        t,
                        order: 2,
                        target: [v.x, v.y, v.z, 0.0],
                    };
                    if i == 0 {
                        conditions.extend([value, slope, bend(bend_lo[k])]);
                    } else if i == intervals {
                        conditions.extend([bend(bend_hi[k]), slope, value]);
                    } else {
                        conditions.push(value);
                    }
                }
                let found = interp::solve(DEGREE, &local, &conditions)?;
                let points: Vec<Point3> = found
                    .iter()
                    .map(|p| Point3::new(p[0], p[1], p[2]))
                    .collect();
                solved.push(points);
            }
            let splines = solved
                .iter()
                .map(|p| BSplineCurve3d::new(DEGREE, local.clone(), p.clone(), vec![1.0; p.len()]))
                .collect::<KernelResult<Vec<_>>>()?;
            let mut error = 0.0_f64;
            for i in 0..intervals {
                for f in [0.2, 0.4, 0.6, 0.8] {
                    let t = nodes[i] + (nodes[i + 1] - nodes[i]) * f;
                    for (spline, (p, _)) in splines.iter().zip(exact(span, t)) {
                        error = error.max(spline.point(t).distance(p));
                    }
                }
            }
            if error <= tolerance {
                deviation = deviation.max(error);
                // Join the spans: a smooth junction keeps one pole fewer.
                let slopes: Vec<_> = values[0].iter().map(|v| v.1).collect();
                let smooth = previous.as_ref().is_some_and(|p| {
                    p.iter()
                        .zip(&slopes)
                        .all(|(a, b)| (*a - *b).norm() <= 1e-9 * (1.0 + a.norm()))
                });
                if span > 0 {
                    // The end knot of the previous span is in the list `p` times.
                    if smooth {
                        knots.pop();
                        for row in &mut poles {
                            row.pop();
                        }
                    }
                    for (row, found) in poles.iter_mut().zip(&solved) {
                        row.extend_from_slice(&found[1..]);
                    }
                } else {
                    for (row, found) in poles.iter_mut().zip(&solved) {
                        row.extend_from_slice(found);
                    }
                }
                knots.extend_from_slice(&nodes[1..intervals]);
                knots.extend([hi; DEGREE]);
                previous = Some(values[intervals].iter().map(|v| v.1).collect());
                break;
            }
            intervals *= 2;
            if intervals > MAX_INTERVALS {
                return Err(unsupported(
                    "the sweep cannot be approximated to the tolerance",
                ));
            }
        }
    }
    knots.push(*breaks.last().unwrap_or(&1.0));
    Ok(Path {
        degree: DEGREE,
        knots,
        poles,
        deviation,
    })
}

/// The exact representation of a profile edge whose poles are swept.
fn representation(edge: &ProfileEdge) -> KernelResult<Piecewise> {
    Ok(match edge {
        ProfileEdge::Line { start, end } => Piecewise::line(*start, *end),
        ProfileEdge::Arc {
            frame,
            radius,
            sweep,
        } => Piecewise::rational_arc(*frame, *radius, *sweep),
        ProfileEdge::Spline(curve) => Piecewise::spline(curve)?,
    })
}

fn rigid(from: &Frame, to: &Frame) -> KernelResult<Trsf> {
    let ax3 = |f: &Frame| -> KernelResult<Ax3> {
        let dirs = f.axes.map(Dir3::try_from_vec);
        let [Some(x), Some(y), Some(z)] = dirs else {
            return Err(invalid("degenerate rail frame"));
        };
        Ok(Ax3 {
            origin: f.origin,
            x_dir: x,
            y_dir: y,
            z_dir: z,
        })
    };
    Ok(Trsf::from_ax3_to_ax3(ax3(from)?, ax3(to)?))
}

pub(super) fn sweep(
    profile: &Profile,
    rail: &BSplineCurve3d,
    law: FrameLaw,
    tolerance: f64,
) -> KernelResult<(Grid, f64)> {
    if !tolerance.is_finite() || tolerance <= 0.0 {
        return Err(invalid("the approximation tolerance must be positive"));
    }
    let spine = Spine::new(rail, law)?;
    let spans = spine.breaks.len() - 1;
    let start = spine.frame(0, spine.breaks[0]);
    let curves = profile
        .edges()
        .iter()
        .map(representation)
        .collect::<KernelResult<Vec<_>>>()?;
    let locals: Vec<[f64; 3]> = curves
        .iter()
        .flat_map(|c| c.poles.iter().map(|&p| start.local(point_of(p))))
        .collect();

    // Local folding: the sweep reverses where the section reaches past the
    // centre of curvature.
    let section: Vec<[f64; 3]> = profile
        .sample_points()
        .iter()
        .map(|&p| start.local(p))
        .collect();
    for span in 0..spans {
        for i in 0..=64 {
            let t = spine.breaks[span]
                + (spine.breaks[span + 1] - spine.breaks[span]) * f64::from(i) / 64.0;
            let frame = spine.frame(span, t);
            let bend = spine.curvature(span, t);
            if section
                .iter()
                .any(|&c| (frame.point(c) - frame.origin).dot(bend) >= 1.0 - 1e-6)
            {
                return Err(invalid(
                    "the rail bends more tightly than the profile reaches",
                ));
            }
        }
    }

    let exact = |span: usize, t: f64| {
        let frame = spine.frame(span, t);
        locals
            .iter()
            .map(|&c| (frame.point(c), frame.derivative(c)))
            .collect()
    };
    let path = fit(&spine.breaks, locals.len(), &exact, tolerance)?;
    let end = spine.frame(spans - 1, spine.breaks[spans]);
    let motion = rigid(&start, &end)?;
    let moved = profile.transformed(&motion)?;
    let range = ParamRange::try_new(spine.breaks[0], spine.breaks[spans])?;
    let steps = (8 * spans).max(48);

    let mut rails = Vec::with_capacity(curves.len());
    let mut patches = Vec::with_capacity(curves.len());
    let mut offset = 0;
    for (curve, edge) in curves.iter().zip(profile.edges()) {
        let count = curve.poles.len();
        let rows = &path.poles[offset..offset + count];
        offset += count;
        let weights: Vec<Vec<f64>> = curve
            .poles
            .iter()
            .zip(rows)
            .map(|(p, row): (&Pole, _)| vec![p[3]; row.len()])
            .collect();
        let surface = BSplineSurface::new(
            curve.degree,
            path.degree,
            curve.knots(),
            path.knots.clone(),
            rows.to_vec(),
            weights,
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
    let mut grid = Grid {
        corners: Vec::new(),
        sections: Vec::new(),
        rails: vec![rails],
        patches: vec![patches],
        periodic: false,
    };
    for loop_at in [profile, &moved] {
        grid.corners
            .push(loop_at.edges().iter().map(ProfileEdge::start).collect());
        grid.sections.push(
            loop_at
                .edges()
                .iter()
                .map(ProfileEdge::spec)
                .collect::<KernelResult<_>>()?,
        );
    }
    Ok((grid, path.deviation))
}
