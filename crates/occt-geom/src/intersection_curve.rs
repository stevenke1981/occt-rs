//! Convert sampled surface-surface intersection branches into clamped B-splines
//! with arc-length resampling, closed-loop handling, and deviation diagnostics.

use occt_core::{Curve2d, KernelError, KernelResult, Surface};
use occt_math::{Point2, Point3, Tolerance};

use crate::projection::project_point_on_curve;
use crate::surface_intersect::SurfaceIntersectionBranch;
use crate::{BSplineCurve2d, BSplineCurve3d, fit_bspline_curve_least_squares};

/// Controls adaptive least-squares conversion of an intersection branch.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfaceIntersectionFitOptions {
    /// B-spline degree (default 3; clamped to `sample_count - 1` for short branches).
    pub degree: usize,
    /// Target maximum point-to-curve deviation.
    pub tolerance: f64,
    /// Upper bound on fitted control points (the fitter stops early once the
    /// tolerance is met).
    pub max_control_points: usize,
    /// Arc-length resample count including both endpoints. `0` fits the
    /// deduplicated branch vertices directly, preserving the exact intersection
    /// samples; a positive count refits uniformly resampled chord points.
    pub samples: usize,
}

impl Default for SurfaceIntersectionFitOptions {
    fn default() -> Self {
        Self {
            degree: 3,
            tolerance: 1e-4,
            max_control_points: 64,
            samples: 0,
        }
    }
}

/// Clamped B-spline fitted to a sampled surface intersection branch.
#[derive(Debug, Clone, PartialEq)]
pub struct SurfaceIntersectionFit {
    pub curve: BSplineCurve3d,
    pub closed: bool,
    pub max_deviation: f64,
    pub control_points: usize,
    pub sample_count: usize,
}

fn validate_branch(branch: &SurfaceIntersectionBranch) -> KernelResult<()> {
    if branch.points.len() < 2 {
        return Err(KernelError::InvalidParameter {
            context: "surface intersection branch",
            detail: "at least 2 sampled points are required".to_owned(),
        });
    }
    if branch.points.iter().any(|p| !p.is_finite()) {
        return Err(KernelError::InvalidParameter {
            context: "surface intersection branch",
            detail: "all sampled points must be finite".to_owned(),
        });
    }
    Ok(())
}

fn prepare_polyline(points: &[Point3], closed: bool, eps: f64) -> Vec<Point3> {
    let mut clean: Vec<Point3> = Vec::with_capacity(points.len() + 1);
    for &p in points {
        if !matches!(clean.last(), Some(q) if q.distance(p) <= eps) {
            clean.push(p);
        }
    }
    if closed && clean.len() >= 2 {
        let first = clean[0];
        let last_index = clean.len() - 1;
        if first.distance(clean[last_index]) <= eps {
            clean[last_index] = first;
        } else {
            clean.push(first);
        }
    }
    clean
}

fn resample_polyline(poly: &[Point3], count: usize, closed: bool) -> KernelResult<Vec<Point3>> {
    if count < 2 {
        return Err(KernelError::InvalidParameter {
            context: "resample intersection branch",
            detail: "sample count must be >= 2".to_owned(),
        });
    }
    if poly.len() < 2 {
        return Err(KernelError::DegenerateGeometry {
            context: "resample intersection branch(too few distinct points)",
        });
    }
    let mut cumulative = Vec::with_capacity(poly.len());
    cumulative.push(0.0_f64);
    let mut total = 0.0_f64;
    for pair in poly.windows(2) {
        total += pair[0].distance(pair[1]);
        cumulative.push(total);
    }
    if !total.is_finite() || total <= 1e-12 {
        return Err(KernelError::DegenerateGeometry {
            context: "resample intersection branch(zero arc length)",
        });
    }
    let mut out = Vec::with_capacity(count);
    let mut segment = 0usize;
    let last_segment = poly.len() - 2;
    for k in 0..count {
        let target = total * k as f64 / (count - 1) as f64;
        while segment < last_segment && cumulative[segment + 1] < target {
            segment += 1;
        }
        let span = cumulative[segment + 1] - cumulative[segment];
        let alpha = if span > 0.0 {
            ((target - cumulative[segment]) / span).clamp(0.0, 1.0)
        } else {
            0.0
        };
        out.push(poly[segment] + (poly[segment + 1] - poly[segment]) * alpha);
    }
    out[0] = poly[0];
    if closed {
        out[count - 1] = out[0];
    } else {
        out[count - 1] = poly[poly.len() - 1];
    }
    Ok(out)
}

/// Resamples a branch uniformly by arc length, preserving exact endpoints and
/// welding a closed loop's first and last points.
pub fn resample_intersection_branch(
    branch: &SurfaceIntersectionBranch,
    sample_count: usize,
) -> KernelResult<Vec<Point3>> {
    validate_branch(branch)?;
    let poly = prepare_polyline(&branch.points, branch.closed, 1e-9);
    resample_polyline(&poly, sample_count, branch.closed)
}

fn max_point_deviation(
    curve: &BSplineCurve3d,
    poly: &[Point3],
    samples: &[Point3],
) -> KernelResult<f64> {
    let mut max_dev = 0.0_f64;
    for &p in poly.iter().chain(samples.iter()) {
        let (_, _, distance) = project_point_on_curve(curve, p, 48, Tolerance::STANDARD)?;
        max_dev = max_dev.max(distance);
    }
    Ok(max_dev)
}

fn validate_fit_options(options: SurfaceIntersectionFitOptions) -> KernelResult<()> {
    if options.degree == 0 {
        return Err(KernelError::InvalidParameter {
            context: "fit_intersection_branch",
            detail: "degree must be >= 1".to_owned(),
        });
    }
    if !options.tolerance.is_finite() || options.tolerance <= 0.0 {
        return Err(KernelError::InvalidParameter {
            context: "fit_intersection_branch",
            detail: "tolerance must be finite and > 0".to_owned(),
        });
    }
    if options.max_control_points <= options.degree {
        return Err(KernelError::InvalidParameter {
            context: "fit_intersection_branch",
            detail: "max_control_points must exceed degree".to_owned(),
        });
    }
    if options.samples == 1 {
        return Err(KernelError::InvalidParameter {
            context: "fit_intersection_branch",
            detail: "samples must be 0 (automatic) or >= 2".to_owned(),
        });
    }
    Ok(())
}

/// Fits a clamped B-spline to an intersection branch, increasing the control
/// point count until `tolerance` is met or `max_control_points` is reached.
///
/// Closed branches are fitted with identical pinned endpoints. The returned
/// `max_deviation` is measured from the input polyline and resampled points to
/// the fitted curve, so callers can inspect how tightly the cap was met.
pub fn fit_intersection_branch(
    branch: &SurfaceIntersectionBranch,
    options: SurfaceIntersectionFitOptions,
) -> KernelResult<SurfaceIntersectionFit> {
    validate_fit_options(options)?;
    validate_branch(branch)?;
    let eps = 1e-9_f64.max(options.tolerance * 1e-6);
    let poly = prepare_polyline(&branch.points, branch.closed, eps);
    if poly.len() < 2 {
        return Err(KernelError::DegenerateGeometry {
            context: "fit_intersection_branch(too few distinct points)",
        });
    }
    let samples = if options.samples == 0 {
        // Default to the sampled branch vertices themselves: they already lie on
        // the exact intersection, whereas uniform arc-length resampling would
        // cut corners of the inscribed polygon and bias the fit inward.
        poly.clone()
    } else {
        resample_polyline(&poly, options.samples, branch.closed)?
    };
    let sample_count = samples.len();
    let m = sample_count;
    let degree = options.degree.min(m - 1);
    if m == 2 {
        let curve =
            BSplineCurve3d::new(1, vec![0.0, 0.0, 1.0, 1.0], samples.clone(), vec![1.0, 1.0])?;
        let max_deviation = max_point_deviation(&curve, &poly, &samples)?;
        return Ok(SurfaceIntersectionFit {
            curve,
            closed: branch.closed,
            max_deviation,
            control_points: 2,
            sample_count,
        });
    }
    let max_ctrl = options.max_control_points.min(m).max(degree + 1);
    let mut ctrl = (degree + 2).min(max_ctrl);
    let mut best: Option<(BSplineCurve3d, f64, usize)> = None;
    loop {
        match fit_bspline_curve_least_squares(&samples, degree, ctrl) {
            Ok(curve) => {
                let deviation = max_point_deviation(&curve, &poly, &samples)?;
                if deviation <= options.tolerance {
                    return Ok(SurfaceIntersectionFit {
                        curve,
                        closed: branch.closed,
                        max_deviation: deviation,
                        control_points: ctrl,
                        sample_count,
                    });
                }
                let replace = match &best {
                    Some((_, previous, _)) => deviation < *previous,
                    None => true,
                };
                if replace {
                    best = Some((curve, deviation, ctrl));
                }
            }
            Err(error) => {
                if best.is_none() {
                    return Err(error);
                }
                break;
            }
        }
        if ctrl >= max_ctrl {
            break;
        }
        let next = (ctrl * 3).div_ceil(2).max(ctrl + 1).min(max_ctrl);
        ctrl = next;
    }
    let (curve, max_deviation, control_points) = best.ok_or(KernelError::ConvergenceFailure {
        context: "fit_intersection_branch",
        iterations: 0,
    })?;
    Ok(SurfaceIntersectionFit {
        curve,
        closed: branch.closed,
        max_deviation,
        control_points,
        sample_count,
    })
}

/// Clamped 2D B-spline p-curve fitted to one surface's UV samples along an intersection branch.
#[derive(Debug, Clone, PartialEq)]
pub struct SurfacePcurveFit {
    pub curve: BSplineCurve2d,
    pub max_deviation_uv: f64,
    pub max_surface_deviation: f64,
    pub control_points: usize,
}

/// Synchronized 3D intersection curve and paired 2D surface p-curves.
#[derive(Debug, Clone, PartialEq)]
pub struct SurfaceIntersectionFullFit {
    pub curve_3d: SurfaceIntersectionFit,
    pub pcurve_s1: SurfacePcurveFit,
    pub pcurve_s2: SurfacePcurveFit,
}

fn curve3d_to_2d(c: &BSplineCurve3d) -> KernelResult<BSplineCurve2d> {
    let cps: Vec<Point2> = c
        .control_points()
        .iter()
        .map(|p| Point2::new(p.x, p.y))
        .collect();
    BSplineCurve2d::new(c.degree(), c.knots().to_vec(), cps, c.weights().to_vec())
}

fn wrap_to_domain(val: f64, start: f64, end: f64, periodic: bool) -> f64 {
    if !periodic {
        return val.clamp(start, end);
    }
    let period = end - start;
    if period <= 0.0 {
        return start;
    }
    let mut x = (val - start).rem_euclid(period) + start;
    if x > end {
        x = end;
    }
    x
}

fn uv_chord_params(uv_pts: &[[f64; 2]]) -> Vec<f64> {
    let mut acc = Vec::with_capacity(uv_pts.len());
    acc.push(0.0_f64);
    let mut total = 0.0_f64;
    for pair in uv_pts.windows(2) {
        total += (pair[1][0] - pair[0][0]).hypot(pair[1][1] - pair[0][1]);
        acc.push(total);
    }
    if total > 0.0 {
        for v in &mut acc {
            *v /= total;
        }
        if let Some(last) = acc.last_mut() {
            *last = 1.0;
        }
    }
    acc
}

fn evaluate_pcurve_errors(
    pcurve: &BSplineCurve2d,
    uv_pts: &[[f64; 2]],
    ref_3d: &[Point3],
    surface: &dyn Surface,
) -> (f64, f64) {
    let dom = surface.domain();
    let up = surface.is_u_periodic();
    let vp = surface.is_v_periodic();
    let mut max_uv = 0.0_f64;
    let mut max_3d = 0.0_f64;
    let params = uv_chord_params(uv_pts);
    for (i, (&uv, &alpha)) in uv_pts.iter().zip(&params).enumerate() {
        let t = pcurve.domain().lerp(alpha);
        let q = pcurve.point(t);
        let du = q.x - uv[0];
        let dv = q.y - uv[1];
        max_uv = max_uv.max(du.hypot(dv));
        let u_s = wrap_to_domain(q.x, dom.u.start, dom.u.end, up);
        let v_s = wrap_to_domain(q.y, dom.v.start, dom.v.end, vp);
        let ps = surface.point(u_s, v_s);
        max_3d = max_3d.max(ps.distance(ref_3d[i]));
    }
    (max_uv, max_3d)
}

/// Fits a clamped 2D B-spline p-curve in `surface`'s parameter domain using the
/// unwrapped `uv_samples` paired with `ref_3d` points.
pub fn fit_intersection_pcurve(
    uv_samples: &[[f64; 2]],
    ref_3d: &[Point3],
    surface: &dyn Surface,
    options: SurfaceIntersectionFitOptions,
) -> KernelResult<SurfacePcurveFit> {
    validate_fit_options(options)?;
    if uv_samples.len() < 2 || uv_samples.len() != ref_3d.len() {
        return Err(KernelError::InvalidParameter {
            context: "fit_intersection_pcurve",
            detail: "uv_samples and ref_3d must have equal length >= 2".to_owned(),
        });
    }
    if uv_samples
        .iter()
        .any(|uv| !uv[0].is_finite() || !uv[1].is_finite())
    {
        return Err(KernelError::InvalidParameter {
            context: "fit_intersection_pcurve",
            detail: "all UV coordinates must be finite".to_owned(),
        });
    }
    let pts3: Vec<Point3> = uv_samples
        .iter()
        .map(|uv| Point3::new(uv[0], uv[1], 0.0))
        .collect();
    let m = pts3.len();
    let degree = options.degree.min(m - 1);
    if m == 2 {
        let c = BSplineCurve2d::new(
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![
                Point2::new(uv_samples[0][0], uv_samples[0][1]),
                Point2::new(uv_samples[1][0], uv_samples[1][1]),
            ],
            vec![1.0, 1.0],
        )?;
        let (max_deviation_uv, max_surface_deviation) =
            evaluate_pcurve_errors(&c, uv_samples, ref_3d, surface);
        return Ok(SurfacePcurveFit {
            curve: c,
            max_deviation_uv,
            max_surface_deviation,
            control_points: 2,
        });
    }
    let max_ctrl = options.max_control_points.min(m).max(degree + 1);
    let mut ctrl = (degree + 2).min(max_ctrl);
    let mut best: Option<SurfacePcurveFit> = None;
    loop {
        match fit_bspline_curve_least_squares(&pts3, degree, ctrl) {
            Ok(c3) => {
                let c2 = curve3d_to_2d(&c3)?;
                let (max_deviation_uv, max_surface_deviation) =
                    evaluate_pcurve_errors(&c2, uv_samples, ref_3d, surface);
                let cand = SurfacePcurveFit {
                    curve: c2,
                    max_deviation_uv,
                    max_surface_deviation,
                    control_points: ctrl,
                };
                if max_surface_deviation <= options.tolerance {
                    return Ok(cand);
                }
                let replace = match &best {
                    Some(prev) => cand.max_surface_deviation < prev.max_surface_deviation,
                    None => true,
                };
                if replace {
                    best = Some(cand);
                }
            }
            Err(error) => {
                if best.is_none() {
                    return Err(error);
                }
                break;
            }
        }
        if ctrl >= max_ctrl {
            break;
        }
        ctrl = (ctrl * 3).div_ceil(2).max(ctrl + 1).min(max_ctrl);
    }
    best.ok_or(KernelError::ConvergenceFailure {
        context: "fit_intersection_pcurve",
        iterations: 0,
    })
}

/// Fits a 3D intersection B-spline together with paired 2D B-spline p-curves on
/// both participating surfaces.
pub fn fit_intersection_branch_with_pcurves(
    branch: &SurfaceIntersectionBranch,
    s1: &dyn Surface,
    s2: &dyn Surface,
    options: SurfaceIntersectionFitOptions,
) -> KernelResult<SurfaceIntersectionFullFit> {
    if branch.uv1.len() != branch.points.len() || branch.uv2.len() != branch.points.len() {
        return Err(KernelError::InvalidParameter {
            context: "fit_intersection_branch_with_pcurves",
            detail: "branch uv1 and uv2 must match points length".to_owned(),
        });
    }
    let curve_3d = fit_intersection_branch(branch, options)?;
    let pcurve_s1 = fit_intersection_pcurve(&branch.uv1, &branch.points, s1, options)?;
    let pcurve_s2 = fit_intersection_pcurve(&branch.uv2, &branch.points, s2, options)?;
    Ok(SurfaceIntersectionFullFit {
        curve_3d,
        pcurve_s1,
        pcurve_s2,
    })
}
