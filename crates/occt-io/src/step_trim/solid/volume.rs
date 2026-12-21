//! Piecewise Green's theorem volume flux over multi-span trimmed NURBS faces.

use super::super::MAX_DEGREE;
use super::super::bezier::{BezierPatch, HPoint, SurfaceBezierGrid, bernstein_and_d1};
use super::super::lift::breaks;
use super::{StepNurbsFace, invalid, rings};
use occt_core::{Curve3d, KernelResult, RawNurbsCurve3d};
use occt_math::{Point3, Vec3};

const GAUSS: [(f64, f64); 8] = [
    (-0.960_289_856_497_536_3, 0.101_228_536_290_376_3),
    (-0.796_666_477_413_626_7, 0.222_381_034_453_374_5),
    (-0.525_532_409_916_329, 0.313_706_645_877_887_3),
    (-0.183_434_642_495_649_8, 0.362_683_783_378_362),
    (0.183_434_642_495_649_8, 0.362_683_783_378_362),
    (0.525_532_409_916_329, 0.313_706_645_877_887_3),
    (0.796_666_477_413_626_7, 0.222_381_034_453_374_5),
    (0.960_289_856_497_536_3, 0.101_228_536_290_376_3),
];

fn samples(start: f64, end: f64, panels: u32) -> impl Iterator<Item = (f64, f64)> {
    let half = (end - start) / (2.0 * f64::from(panels));
    (0..panels).flat_map(move |i| {
        let mid = start + (2.0 * f64::from(i) + 1.0) * half;
        GAUSS.map(|(t, w)| (mid + t * half, w * half))
    })
}

pub(super) fn flux(
    grid: &SurfaceBezierGrid,
    face: &StepNurbsFace,
    origin: Point3,
) -> KernelResult<f64> {
    let [u0, u_max] = grid.u_domain();
    let [v_min, v_max] = grid.v_domain();
    let internal_u = &grid.knots_u[1..grid.knots_u.len() - 1];
    let mut flux = 0.0;
    for (index, ring) in rings(face).enumerate() {
        let mut area = 0.0;
        for uv in ring {
            let curve = RawNurbsCurve3d::try_new(uv.clone())?;
            let t_breaks = breaks::parameters(&face.surface, uv)?;
            // Split both the outer curve parameter t at surface knot crossings
            // and the inner U antiderivative at internal U knots so Gauss
            // quadrature operates strictly on smooth rational Bézier patches.
            for window in t_breaks.windows(2) {
                let (t_start, t_end) = (window[0], window[1]);
                if t_end <= t_start {
                    continue;
                }
                let integrate = |panels| -> KernelResult<(f64, f64)> {
                    let mut volume = 0.0;
                    let mut uv_area = 0.0;
                    for (t, wt) in samples(t_start, t_end, panels) {
                        let p = curve.point(t);
                        let u_target = p.x.clamp(u0, u_max);
                        let v_val = p.y.clamp(v_min, v_max);
                        let dv = curve.d1(t).y;
                        if dv == 0.0 {
                            continue;
                        }
                        uv_area += wt * (u_target - u0) * dv;
                        if u_target <= u0 {
                            continue;
                        }
                        let mut antiderivative = 0.0;
                        let mut seg_start = u0;
                        for &ku in internal_u {
                            if ku > seg_start && ku < u_target {
                                antiderivative +=
                                    integrate_u_span(grid, seg_start, ku, v_val, origin, panels)?;
                                seg_start = ku;
                            }
                        }
                        antiderivative +=
                            integrate_u_span(grid, seg_start, u_target, v_val, origin, panels)?;
                        volume += antiderivative * dv * wt / 3.0;
                    }
                    Ok((volume, uv_area))
                };
                let mut before = integrate(1)?;
                let mut settled = false;
                for n in [2, 4, 8, 16] {
                    let after = integrate(n)?;
                    let close =
                        |a: f64, b: f64| (a - b).abs() <= 1e-10 * a.abs().max(b.abs()).max(1.0);
                    if close(before.0, after.0) && close(before.1, after.1) {
                        flux += after.0;
                        area += after.1;
                        settled = true;
                        break;
                    }
                    before = after;
                }
                if !settled {
                    return Err(invalid("trimmed volume quadrature did not converge"));
                }
            }
        }
        if !area.is_finite() || (index == 0 && area <= 0.0) || (index != 0 && area >= 0.0) {
            return Err(invalid(
                "expected a counterclockwise outer wire and clockwise holes",
            ));
        }
    }
    Ok(flux)
}

fn integrate_u_span(
    grid: &SurfaceBezierGrid,
    ua: f64,
    ub: f64,
    v: f64,
    origin: Point3,
    panels: u32,
) -> KernelResult<f64> {
    let (su, sv) = grid.span_for(ua, v);
    let patch = grid.patch(su, sv);
    let section = FixedV::new(patch, v);
    let mut sum = 0.0;
    for (u, wu) in samples(ua, ub, panels) {
        // Rounding can put a quadrature node on the next span's left knot.
        let (pt, first, second) = if u < patch.u[1] {
            section.point_and_d1(u)
        } else {
            grid.point_and_d1(u, v)
        };
        let normal = first.cross(second);
        if !normal.is_finite() || normal.norm_squared() == 0.0 {
            return Err(invalid("a trimmed surface has a singular sampled normal"));
        }
        sum += (pt - origin).dot(normal) * wu;
    }
    Ok(sum)
}

/// Collapses the tensor product along V once for all U samples in a panel.
struct FixedV<'a> {
    patch: &'a BezierPatch,
    value: [HPoint; MAX_DEGREE + 1],
    derivative: [HPoint; MAX_DEGREE + 1],
}

impl<'a> FixedV<'a> {
    fn new(patch: &'a BezierPatch, v: f64) -> Self {
        let v_length = patch.v[1] - patch.v[0];
        let (basis, d1) =
            bernstein_and_d1(patch.deg_v, ((v - patch.v[0]) / v_length).clamp(0.0, 1.0));
        let mut section = Self {
            patch,
            value: [HPoint::default(); MAX_DEGREE + 1],
            derivative: [HPoint::default(); MAX_DEGREE + 1],
        };
        for (i, row) in patch.poles.chunks_exact(patch.deg_v + 1).enumerate() {
            for (j, pole) in row.iter().enumerate() {
                section.value[i].v = section.value[i].v + pole.v * basis[j];
                section.value[i].w += pole.w * basis[j];
                section.derivative[i].v = section.derivative[i].v + pole.v * d1[j];
                section.derivative[i].w += pole.w * d1[j];
            }
        }
        section
    }

    fn point_and_d1(&self, u: f64) -> (Point3, Vec3, Vec3) {
        let p = self.patch;
        let u_length = p.u[1] - p.u[0];
        let v_length = p.v[1] - p.v[0];
        let (basis, d1) = bernstein_and_d1(p.deg_u, ((u - p.u[0]) / u_length).clamp(0.0, 1.0));
        let (mut value, mut du, mut dv) = (HPoint::default(), HPoint::default(), HPoint::default());
        for i in 0..=p.deg_u {
            value.v = value.v + self.value[i].v * basis[i];
            value.w += self.value[i].w * basis[i];
            du.v = du.v + self.value[i].v * d1[i];
            du.w += self.value[i].w * d1[i];
            dv.v = dv.v + self.derivative[i].v * basis[i];
            dv.w += self.derivative[i].w * basis[i];
        }
        let inv_w = value.w.recip();
        let pt = value.v * inv_w;
        (
            Point3::new(pt.x, pt.y, pt.z),
            (du.v - pt * du.w) * (inv_w / u_length),
            (dv.v - pt * dv.w) * (inv_w / v_length),
        )
    }
}
