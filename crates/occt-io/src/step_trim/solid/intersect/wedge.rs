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
            let side = |t| {
                let (pa, ta, na) = frame(ga, sa, t)?;
                let (pb, tb, nb) = frame(gb, sb, t)?;
                // Sewing may accept a real gap. The opening criterion requires
                // actual coincidence, not just agreement within sewing tolerance.
                let scale = pa.x.abs().max(pa.y.abs()).max(pa.z.abs()).max(1.0);
                if (pa - pb).norm() > eps.min(128.0 * f64::EPSILON * scale)
                    || ta.dot(tb) < 0.999999
                    || na.dot(nb) < 0.9
                {
                    return None;
                }
                Some(ta.dot(na.cross(nb)))
            };
            if changes_order(lo, hi, side) {
                return true;
            }
        }
    }
    false
}

// Refine local minima of the absolute signed opening. Crossing twice
// between successive probes otherwise produces the same sign at both.
fn changes_order(lo: f64, hi: f64, sample: impl Fn(f64) -> Option<f64>) -> bool {
    const NOISE: f64 = 1e-9;
    let step = (hi - lo) / 32.0;
    let mut prev = 0.0;
    let mut last = None;
    let mut older = None;
    for i in 0..=32 {
        let t = lo + step * f64::from(i);
        let val = sample(t);
        if let Some(v) = val {
            if v.abs() > NOISE {
                if v * prev < 0.0 {
                    return true;
                }
                prev = v;
            }
            if let (Some(a), Some(b)) = (older, last) {
                let sign = if b < 0.0 { -1.0 } else { 1.0 };
                if b * sign > NOISE
                    && b * sign < 0.04
                    && (a - b) * sign >= 0.0
                    && (v - b) * sign >= 0.0
                    && (a + v - 2.0 * b) * sign > NOISE
                {
                    let mut left = t - 2.0 * step;
                    let mut right = t;
                    for _ in 0..18 {
                        let x = left + (right - left) / 3.0;
                        let y = right - (right - left) / 3.0;
                        let (Some(f), Some(g)) = (sample(x), sample(y)) else {
                            break;
                        };
                        if f * sign < -NOISE || g * sign < -NOISE {
                            return true;
                        }
                        if f * sign < g * sign {
                            right = y
                        } else {
                            left = x
                        }
                    }
                }
            }
        } else {
            prev = 0.0;
        }
        older = last;
        last = val;
    }
    false
}
