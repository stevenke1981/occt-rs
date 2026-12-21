//! A second crossing may lie entirely within the final seam cell. On a
//! parametric boundary, check whether the two inward rays exchange order
//! along the seam. Smooth continuation has opposite rays and is allowed.
use super::{FaceDomain, Point3, SurfaceBezierGrid, UvSeg, Vec3};

fn frame(grid: &SurfaceBezierGrid, seg: &UvSeg, t: f64) -> Option<(Point3, Vec3, Vec3)> {
    let [a, b] = seg.edge_params;
    let f = (t - a) / (b - a);
    let curve = &seg.hcurve;
    let uv = curve.eval_point(curve.start + f * (curve.end - curve.start))?;
    let (p, du, dv) = grid.point_and_d1(uv.x, uv.y);
    let [u0, u1] = grid.u_domain();
    let [v0, v1] = grid.v_domain();
    let delta = curve.eval_point(curve.end)? - curve.eval_point(curve.start)?;
    let (along, across) = if seg.bbox.size().x <= 1e-12 * (u1 - u0) {
        let inward = if (uv.x - u0).abs() <= 1e-12 * (u1 - u0) {
            du
        } else if (uv.x - u1).abs() <= 1e-12 * (u1 - u0) {
            -du
        } else {
            return None;
        };
        (dv * (delta.y * (b - a)).signum(), inward)
    } else if seg.bbox.size().y <= 1e-12 * (v1 - v0) {
        let inward = if (uv.y - v0).abs() <= 1e-12 * (v1 - v0) {
            dv
        } else if (uv.y - v1).abs() <= 1e-12 * (v1 - v0) {
            -dv
        } else {
            return None;
        };
        (du * (delta.x * (b - a)).signum(), inward)
    } else {
        return None;
    };
    let n = along.cross(across);
    if along.norm() == 0.0 || n.norm() == 0.0 {
        return None;
    }
    Some((p, along / along.norm(), n / n.norm()))
}

pub(super) fn inverted(
    ga: &SurfaceBezierGrid,
    a: &FaceDomain,
    gb: &SurfaceBezierGrid,
    b: &FaceDomain,
    eps: f64,
) -> bool {
    for sa in &a.segs {
        for sb in b.segs.iter().filter(|s| s.edge == sa.edge) {
            let [a0, a1] = sa.edge_params;
            let [b0, b1] = sb.edge_params;
            let lo = a0.min(a1).max(b0.min(b1));
            let hi = a0.max(a1).min(b0.max(b1));
            if hi <= lo {
                continue;
            }
            let mut previous = 0.0;
            for i in 1..32 {
                let t = lo + (hi - lo) * f64::from(i) / 32.0;
                let (Some((pa, ta, na)), Some((pb, tb, nb))) = (frame(ga, sa, t), frame(gb, sb, t))
                else {
                    break;
                };
                if (pa - pb).norm() > eps || ta.dot(tb) < 0.999999 || na.dot(nb) < 0.9 {
                    previous = 0.0;
                    continue;
                }
                let side = ta.dot(na.cross(nb));
                if side.abs() > 1e-9 {
                    if side * previous < 0.0 {
                        return true;
                    }
                    previous = side;
                }
            }
        }
    }
    false
}
