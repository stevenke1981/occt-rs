//! General multi-branch surface-surface intersection: mesh-based seed discovery,
//! bidirectional tangent marching, closed-loop detection, and residual validation.

use occt_core::{KernelError, KernelResult, Surface};
use occt_math::{Point3, Tolerance, Vec3};

use crate::project_point_on_surface;
use crate::trimmed::{intersection_tangent, refine_intersection_point};

/// One connected intersection curve component sampled on both surfaces.
#[derive(Debug, Clone, PartialEq)]
pub struct SurfaceIntersectionBranch {
    pub points: Vec<Point3>,
    /// Unwrapped surface-1 `(u, v)` coordinates aligned 1:1 with `points`.
    pub uv1: Vec<[f64; 2]>,
    /// Unwrapped surface-2 `(u, v)` coordinates aligned 1:1 with `points`.
    pub uv2: Vec<[f64; 2]>,
    pub closed: bool,
    pub max_residual: f64,
}

/// Sampling controls for [`intersect_surfaces_all_with_options`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfaceIntersectionOptions {
    pub samples_u: usize,
    pub samples_v: usize,
    pub step: f64,
    pub max_steps: usize,
}

impl Default for SurfaceIntersectionOptions {
    fn default() -> Self {
        Self {
            samples_u: 24,
            samples_v: 24,
            step: 0.25,
            max_steps: 512,
        }
    }
}

/// Finds all connected intersection branches between `s1` and `s2` using default options.
pub fn intersect_surfaces_all(
    s1: &dyn Surface,
    s2: &dyn Surface,
    tol: Tolerance,
) -> KernelResult<Vec<SurfaceIntersectionBranch>> {
    intersect_surfaces_all_with_options(s1, s2, tol, SurfaceIntersectionOptions::default())
}

/// Finds all connected intersection branches by seeding from triangulated surface meshes,
/// refining each seed on both surfaces, and marching in both tangent directions.
pub fn intersect_surfaces_all_with_options(
    s1: &dyn Surface,
    s2: &dyn Surface,
    tol: Tolerance,
    opts: SurfaceIntersectionOptions,
) -> KernelResult<Vec<SurfaceIntersectionBranch>> {
    if !opts.step.is_finite() || opts.step <= 0.0 || opts.max_steps < 8 {
        return Err(KernelError::InvalidParameter {
            context: "intersect_surfaces_all_with_options",
            detail: "step must be finite and > 0, and max_steps >= 8".to_owned(),
        });
    }
    if !tol.confusion.is_finite() || tol.confusion <= 0.0 {
        return Err(KernelError::InvalidParameter {
            context: "intersect_surfaces_all_with_options",
            detail: "confusion tolerance must be finite and > 0".to_owned(),
        });
    }
    let seeds = discover_seeds(s1, s2, &opts, tol)?;
    let mut branches: Vec<SurfaceIntersectionBranch> = Vec::new();
    let mut covered: Vec<Point3> = Vec::new();
    let skip_radius = opts.step * 0.75;
    for seed in seeds {
        if covered
            .iter()
            .any(|p| p.distance_squared(seed) <= skip_radius * skip_radius)
        {
            continue;
        }
        let Ok(Some(branch)) = trace_branch(s1, s2, seed, &opts, tol) else {
            continue;
        };
        if branch.points.len() < 2 {
            continue;
        }
        if branch.points.iter().any(|&p| {
            covered
                .iter()
                .any(|&q| p.distance_squared(q) <= skip_radius * skip_radius * 0.25)
        }) {
            continue;
        }
        covered.extend(branch.points.iter().copied());
        branches.push(branch);
    }
    Ok(branches)
}

fn trace_branch(
    s1: &dyn Surface,
    s2: &dyn Surface,
    seed: Point3,
    opts: &SurfaceIntersectionOptions,
    tol: Tolerance,
) -> KernelResult<Option<SurfaceIntersectionBranch>> {
    let (mut u1, mut v1, _, _) = project_point_on_surface(s1, seed, 8, 8, tol)?;
    let (mut u2, mut v2, _, _) = project_point_on_surface(s2, seed, 8, 8, tol)?;
    let start =
        match refine_intersection_point(s1, s2, seed, &mut u1, &mut v1, &mut u2, &mut v2, tol) {
            Ok(p) => p,
            Err(_) => return Ok(None),
        };
    if start.distance(seed) > opts.step.max(1e-3) * 4.0 {
        return Ok(None);
    }
    let Some(t0) = intersection_tangent(s1, s2, u1, v1, u2, v2, None) else {
        return Ok(None);
    };
    let forward = march_direction(s1, s2, start, u1, v1, u2, v2, t0, opts, tol)?;
    if forward.points.len() < 2 {
        return Ok(None);
    }
    let mut max_residual = forward.max_residual;
    let (mut points, mut uv1, mut uv2, mut closed) = (
        forward.points.clone(),
        forward.uv1.clone(),
        forward.uv2.clone(),
        forward.closed,
    );
    if !closed {
        let backward = march_direction(s1, s2, start, u1, v1, u2, v2, -t0, opts, tol)?;
        max_residual = max_residual.max(backward.max_residual);
        if backward.points.len() >= 2 {
            let mut combined: Vec<Point3> = backward.points.iter().skip(1).rev().copied().collect();
            combined.extend(forward.points.iter().copied());
            let mut c_uv1: Vec<[f64; 2]> = backward.uv1.iter().skip(1).rev().copied().collect();
            append_unwrapped(&mut c_uv1, &forward.uv1, s1);
            let mut c_uv2: Vec<[f64; 2]> = backward.uv2.iter().skip(1).rev().copied().collect();
            append_unwrapped(&mut c_uv2, &forward.uv2, s2);
            if combined.len() > 4 {
                let gap = combined[0].distance(combined[combined.len() - 1]);
                if gap <= opts.step * 0.75 {
                    closed = true;
                    if gap > tol.confusion {
                        combined.push(combined[0]);
                        let close1 = close_unwrapped(&c_uv1, s1);
                        c_uv1.push(close1);
                        let close2 = close_unwrapped(&c_uv2, s2);
                        c_uv2.push(close2);
                    }
                }
            }
            points = combined;
            uv1 = c_uv1;
            uv2 = c_uv2;
        }
    }
    Ok(Some(SurfaceIntersectionBranch {
        points,
        uv1,
        uv2,
        closed,
        max_residual,
    }))
}

fn unwrap_uv(s: &dyn Surface, prev: [f64; 2], mut curr: [f64; 2]) -> [f64; 2] {
    let dom = s.domain();
    if s.is_u_periodic() {
        let period = dom.u.length();
        if period > 0.0 {
            let du = curr[0] - prev[0];
            if du.abs() > 0.5 * period {
                curr[0] -= (du / period).round() * period;
            }
        }
    }
    if s.is_v_periodic() {
        let period = dom.v.length();
        if period > 0.0 {
            let dv = curr[1] - prev[1];
            if dv.abs() > 0.5 * period {
                curr[1] -= (dv / period).round() * period;
            }
        }
    }
    curr
}

fn append_unwrapped(dst: &mut Vec<[f64; 2]>, src: &[[f64; 2]], s: &dyn Surface) {
    for &uv in src {
        let next = if let Some(&prev) = dst.last() {
            unwrap_uv(s, prev, uv)
        } else {
            uv
        };
        dst.push(next);
    }
}

fn close_unwrapped(pts: &[[f64; 2]], s: &dyn Surface) -> [f64; 2] {
    match (pts.first().copied(), pts.last().copied()) {
        (Some(first), Some(last)) => unwrap_uv(s, last, first),
        _ => [0.0, 0.0],
    }
}

struct MarchResult {
    points: Vec<Point3>,
    uv1: Vec<[f64; 2]>,
    uv2: Vec<[f64; 2]>,
    closed: bool,
    max_residual: f64,
}

#[allow(clippy::too_many_arguments)]
fn march_direction(
    s1: &dyn Surface,
    s2: &dyn Surface,
    start: Point3,
    mut u1: f64,
    mut v1: f64,
    mut u2: f64,
    mut v2: f64,
    want_dir: Vec3,
    opts: &SurfaceIntersectionOptions,
    tol: Tolerance,
) -> KernelResult<MarchResult> {
    let start_uv1 = [u1, v1];
    let start_uv2 = [u2, v2];
    let mut points = vec![start];
    let mut uv1_track = vec![start_uv1];
    let mut uv2_track = vec![start_uv2];
    let mut cur = start;
    let mut prev_dir = Some(want_dir);
    let mut max_residual = 0.0_f64;
    let mut closed = false;
    let step = opts.step;
    for idx in 0..opts.max_steps {
        let Some(t) = intersection_tangent(s1, s2, u1, v1, u2, v2, prev_dir) else {
            break;
        };
        let pred = cur + t * step;
        let Ok(next) =
            refine_intersection_point(s1, s2, pred, &mut u1, &mut v1, &mut u2, &mut v2, tol)
        else {
            break;
        };
        let p1 = crate::trimmed::project_local(s1, next, &mut u1, &mut v1);
        let p2 = crate::trimmed::project_local(s2, next, &mut u2, &mut v2);
        let residual = p1.distance(next).max(p2.distance(next));
        if residual > tol.confusion * 10.0 {
            break;
        }
        max_residual = max_residual.max(residual);
        if next.distance(cur) <= step * 0.05 {
            break;
        }
        if idx >= 2 && next.distance(start) <= step * 0.75 {
            closed = true;
            points.push(start);
            let close1 = unwrap_uv(s1, *uv1_track.last().unwrap_or(&start_uv1), start_uv1);
            let close2 = unwrap_uv(s2, *uv2_track.last().unwrap_or(&start_uv2), start_uv2);
            uv1_track.push(close1);
            uv2_track.push(close2);
            break;
        }
        let Some(chord) = occt_math::Dir3::try_from_vec(next - cur) else {
            break;
        };
        let prev1 = *uv1_track.last().unwrap_or(&start_uv1);
        let prev2 = *uv2_track.last().unwrap_or(&start_uv2);
        uv1_track.push(unwrap_uv(s1, prev1, [u1, v1]));
        uv2_track.push(unwrap_uv(s2, prev2, [u2, v2]));
        prev_dir = Some(chord.as_vec());
        points.push(next);
        cur = next;
    }
    Ok(MarchResult {
        points,
        uv1: uv1_track,
        uv2: uv2_track,
        closed,
        max_residual,
    })
}

fn discover_seeds(
    s1: &dyn Surface,
    s2: &dyn Surface,
    opts: &SurfaceIntersectionOptions,
    tol: Tolerance,
) -> KernelResult<Vec<Point3>> {
    let nu = opts.samples_u.max(2);
    let nv = opts.samples_v.max(2);
    let tri1 = surface_triangles(s1, nu, nv);
    let tri2 = surface_triangles(s2, nu, nv);
    if tri1.is_empty() || tri2.is_empty() {
        return Ok(Vec::new());
    }
    let boxes1: Vec<[f64; 6]> = tri1.iter().map(|t| tri_bbox(*t)).collect();
    let boxes2: Vec<[f64; 6]> = tri2.iter().map(|t| tri_bbox(*t)).collect();
    let eps = tol.confusion.max(1e-12);
    let mut raw = Vec::new();
    let dedup_radius = opts.step * 0.5;
    for (i, ta) in tri1.iter().enumerate() {
        for (j, tb) in tri2.iter().enumerate() {
            if !bbox_overlap(&boxes1[i], &boxes2[j], eps) {
                continue;
            }
            let Some((p, q)) = tri_tri_segment(*ta, *tb, eps) else {
                continue;
            };
            let mid = p.midpoint(q);
            if mid.to_array().iter().all(|v| v.is_finite())
                && !raw
                    .iter()
                    .any(|&s: &Point3| s.distance_squared(mid) <= dedup_radius * dedup_radius)
            {
                raw.push(mid);
            }
        }
    }
    Ok(raw)
}

fn surface_triangles(s: &dyn Surface, nu: usize, nv: usize) -> Vec<[Point3; 3]> {
    let dom = s.domain();
    let mut grid = Vec::with_capacity((nu + 1) * (nv + 1));
    for j in 0..=nv {
        let v = dom.v.lerp(j as f64 / nv as f64);
        for i in 0..=nu {
            let u = dom.u.lerp(i as f64 / nu as f64);
            grid.push(s.point(u, v));
        }
    }
    let mut tris = Vec::with_capacity(nu * nv * 2);
    let width = nu + 1;
    for j in 0..nv {
        for i in 0..nu {
            let a = grid[j * width + i];
            let b = grid[j * width + i + 1];
            let c = grid[(j + 1) * width + i];
            let d = grid[(j + 1) * width + i + 1];
            for tri in [[a, b, d], [a, d, c]] {
                let n = (tri[1] - tri[0]).cross(tri[2] - tri[0]).norm_squared();
                if n > 1e-24 {
                    tris.push(tri);
                }
            }
        }
    }
    tris
}

fn tri_bbox(tri: [Point3; 3]) -> [f64; 6] {
    let mut bb = [
        f64::INFINITY,
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    ];
    for p in tri {
        let a = p.to_array();
        for k in 0..3 {
            bb[k] = bb[k].min(a[k]);
            bb[k + 3] = bb[k + 3].max(a[k]);
        }
    }
    bb
}

fn bbox_overlap(a: &[f64; 6], b: &[f64; 6], eps: f64) -> bool {
    (0..3).all(|k| a[k] <= b[k + 3] + eps && b[k] <= a[k + 3] + eps)
}

fn tri_tri_segment(a: [Point3; 3], b: [Point3; 3], eps: f64) -> Option<(Point3, Point3)> {
    let na_raw = (a[1] - a[0]).cross(a[2] - a[0]);
    let nb_raw = (b[1] - b[0]).cross(b[2] - b[0]);
    let la = na_raw.norm();
    let lb = nb_raw.norm();
    if la <= eps || lb <= eps {
        return None;
    }
    let na = na_raw / la;
    let nb = nb_raw / lb;
    let da = [
        nb.dot(a[0] - b[0]),
        nb.dot(a[1] - b[0]),
        nb.dot(a[2] - b[0]),
    ];
    let db = [
        na.dot(b[0] - a[0]),
        na.dot(b[1] - a[0]),
        na.dot(b[2] - a[0]),
    ];
    if da.iter().all(|&d| d > eps) || da.iter().all(|&d| d < -eps) {
        return None;
    }
    if db.iter().all(|&d| d > eps) || db.iter().all(|&d| d < -eps) {
        return None;
    }
    if da.iter().all(|&d| d.abs() <= eps) && db.iter().all(|&d| d.abs() <= eps) {
        return None;
    }
    let seg_a = slice_triangle(a, da, eps)?;
    let seg_b = slice_triangle(b, db, eps)?;
    let dir = na.cross(nb);
    let len = dir.norm();
    if len <= eps {
        return None;
    }
    let u = dir / len;
    let base = seg_a.0;
    let ta0 = 0.0;
    let ta1 = (seg_a.1 - base).dot(u);
    let (amin, amax) = if ta0 <= ta1 { (ta0, ta1) } else { (ta1, ta0) };
    let tb0 = (seg_b.0 - base).dot(u);
    let tb1 = (seg_b.1 - base).dot(u);
    let (bmin, bmax) = if tb0 <= tb1 { (tb0, tb1) } else { (tb1, tb0) };
    let lo = amin.max(bmin);
    let hi = amax.min(bmax);
    if hi < lo - eps || hi - lo <= eps * 0.5 {
        return None;
    }
    Some((base + u * lo, base + u * hi))
}

fn slice_triangle(tri: [Point3; 3], d: [f64; 3], eps: f64) -> Option<(Point3, Point3)> {
    let mut pts: Vec<Point3> = Vec::new();
    for i in 0..3 {
        let j = (i + 1) % 3;
        if d[i].abs() <= eps {
            push_distinct(&mut pts, tri[i], eps);
        }
        if (d[i] > eps && d[j] < -eps) || (d[i] < -eps && d[j] > eps) {
            let t = d[i] / (d[i] - d[j]);
            push_distinct(&mut pts, tri[i] + (tri[j] - tri[i]) * t, eps);
        }
    }
    if pts.len() < 2 {
        return None;
    }
    let mut best = (pts[0], pts[1]);
    let mut best_d2 = best.0.distance_squared(best.1);
    for i in 0..pts.len() {
        for j in i + 1..pts.len() {
            let d2 = pts[i].distance_squared(pts[j]);
            if d2 > best_d2 {
                best_d2 = d2;
                best = (pts[i], pts[j]);
            }
        }
    }
    if best_d2.sqrt() <= eps {
        return None;
    }
    Some(best)
}

fn push_distinct(pts: &mut Vec<Point3>, p: Point3, eps: f64) {
    if !pts.iter().any(|&q| q.distance_squared(p) <= eps * eps) {
        pts.push(p);
    }
}
