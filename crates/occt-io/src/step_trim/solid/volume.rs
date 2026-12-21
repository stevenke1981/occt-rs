use super::{StepNurbsFace, invalid, rings};
use occt_core::{Curve3d, KernelResult, RawNurbsCurve3d, Surface};
use occt_math::Point3;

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
    surface: &dyn Surface,
    face: &StepNurbsFace,
    origin: Point3,
) -> KernelResult<f64> {
    let u0 = surface.domain().u.start;
    let mut flux = 0.0;
    for (index, ring) in rings(face).enumerate() {
        let mut area = 0.0;
        for uv in ring {
            let curve = RawNurbsCurve3d::try_new(uv.clone())?;
            let range = curve.domain();
            // By Green's theorem the surface flux integral over the trimmed
            // domain is the line integral of its U-antiderivative times dV.
            // This integrates the actual holes, including non-polynomial trims.
            let integrate = |panels| -> KernelResult<(f64, f64)> {
                let mut volume = 0.0;
                let mut uv_area = 0.0;
                for (t, wt) in samples(range.start, range.end, panels) {
                    let uv = curve.point(t);
                    let dv = curve.d1(t).y;
                    if dv == 0.0 {
                        continue;
                    }
                    uv_area += wt * (uv.x - u0) * dv;
                    let mut antiderivative = 0.0;
                    for (u, wu) in samples(u0, uv.x, panels) {
                        let (first, second) = surface.d1(u, uv.y);
                        let normal = first.cross(second);
                        if !normal.is_finite() || normal.norm_squared() == 0.0 {
                            return Err(invalid("a trimmed surface has a singular sampled normal"));
                        }
                        antiderivative += (surface.point(u, uv.y) - origin).dot(normal) * wu;
                    }
                    volume += antiderivative * dv * wt / 3.0;
                }
                Ok((volume, uv_area))
            };
            let mut before = integrate(1)?;
            let mut settled = false;
            for n in [2, 4, 8] {
                let after = integrate(n)?;
                let close = |a: f64, b: f64| (a - b).abs() <= 1e-9 * a.abs().max(b.abs()).max(1.0);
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
        if !area.is_finite() || (index == 0 && area <= 0.0) || (index != 0 && area >= 0.0) {
            return Err(invalid(
                "expected a counterclockwise outer wire and clockwise holes",
            ));
        }
    }
    Ok(flux)
}
