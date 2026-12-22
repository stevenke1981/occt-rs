//! Rectangularly trimmed surfaces (`Geom_RectangularTrimmedSurface`) and general tangent-marching
//! surface-surface intersection (`IntPatch` / `IntSS`).

use std::sync::Arc;

use occt_core::{KernelError, KernelResult, Surface, SurfaceDescriptor, UvRange};
use occt_math::{Dir3, Point3, Tolerance, Vec3, solve_linear_nxn};

/// Sub-domain trimmed wrapper over any parametric `Surface` (`Geom_RectangularTrimmedSurface`).
#[derive(Clone)]
pub struct RectangularTrimmedSurface {
    basis: Arc<dyn Surface>,
    domain: UvRange,
}

impl std::fmt::Debug for RectangularTrimmedSurface {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("RectangularTrimmedSurface")
            .field("domain", &self.domain)
            .finish_non_exhaustive()
    }
}

impl RectangularTrimmedSurface {
    pub fn new(basis: Arc<dyn Surface>, domain: UvRange) -> KernelResult<Self> {
        let base = basis.domain();
        let tol = Tolerance::STANDARD.parametric;
        if domain.u.start < base.u.start - tol
            || domain.u.end > base.u.end + tol
            || domain.v.start < base.v.start - tol
            || domain.v.end > base.v.end + tol
        {
            return Err(KernelError::InvalidParameter {
                context: "RectangularTrimmedSurface::new",
                detail: "trimmed UV domain lies outside basis surface domain".to_owned(),
            });
        }
        Ok(Self { basis, domain })
    }
}

impl Surface for RectangularTrimmedSurface {
    fn domain(&self) -> UvRange {
        self.domain
    }

    fn point(&self, u: f64, v: f64) -> Point3 {
        self.basis.point(u, v)
    }

    fn d1(&self, u: f64, v: f64) -> (Vec3, Vec3) {
        self.basis.d1(u, v)
    }

    fn normal(&self, u: f64, v: f64) -> Option<Dir3> {
        self.basis.normal(u, v)
    }

    fn descriptor(&self) -> Option<SurfaceDescriptor> {
        self.basis.descriptor()
    }
}

/// Traces an intersection curve between two smooth parametric surfaces `s1` and `s2` starting
/// near `seed` using tangent-plane prediction and Newton correction (`IntSS` marching).
///
/// Returns ordered 3D points lying on both surfaces within `tol.confusion`.
pub fn intersect_surfaces_march(
    s1: &dyn Surface,
    s2: &dyn Surface,
    seed: Point3,
    step: f64,
    max_steps: usize,
    tol: Tolerance,
) -> KernelResult<Vec<Point3>> {
    if !step.is_finite() || step <= 0.0 || max_steps < 2 {
        return Err(KernelError::InvalidParameter {
            context: "intersect_surfaces_march",
            detail: "step must be finite and > 0, and max_steps >= 2".to_owned(),
        });
    }
    let (mut u1, mut v1, _, _) = crate::project_point_on_surface(s1, seed, 16, 16, tol)?;
    let (mut u2, mut v2, _, _) = crate::project_point_on_surface(s2, seed, 16, 16, tol)?;
    let mut cur = refine_intersection_point(s1, s2, seed, &mut u1, &mut v1, &mut u2, &mut v2, tol)?;
    let start = cur;
    let mut curve = vec![start];
    let mut prev_dir: Option<Vec3> = None;

    for idx in 1..max_steps {
        let Some(t_dir) = intersection_tangent(s1, s2, u1, v1, u2, v2, prev_dir) else {
            break;
        };
        let pred = cur + t_dir * step;
        let Ok(next) =
            refine_intersection_point(s1, s2, pred, &mut u1, &mut v1, &mut u2, &mut v2, tol)
        else {
            break;
        };
        if next.distance(cur) <= step * 0.05 {
            break;
        }
        // Detect closed intersection loop.
        if idx > 4 && next.distance(start) <= step * 0.75 {
            curve.push(start);
            break;
        }
        curve.push(next);
        prev_dir = Dir3::try_from_vec(next - cur).map(Dir3::as_vec);
        cur = next;
    }
    Ok(curve)
}

pub(crate) fn eval_surface_normal(surf: &dyn Surface, u: f64, v: f64) -> Option<Dir3> {
    if let Some(n) = surf.normal(u, v) {
        return Some(n);
    }
    let (du, dv) = surf.d1(u, v);
    Dir3::try_from_vec(du.cross(dv))
}

pub(crate) fn project_local(
    surf: &dyn Surface,
    target: Point3,
    u: &mut f64,
    v: &mut f64,
) -> Point3 {
    let dom = surf.domain();
    for _ in 0..12 {
        let p = surf.point(*u, *v);
        let r = target - p;
        let (du, dv) = surf.d1(*u, *v);
        let a = du.dot(du);
        let b = du.dot(dv);
        let c = dv.dot(dv);
        let det = a * c - b * b;
        if det.abs() <= 1e-18 {
            return p;
        }
        let g1 = du.dot(r);
        let g2 = dv.dot(r);
        let du_step = (c * g1 - b * g2) / det;
        let dv_step = (a * g2 - b * g1) / det;
        let mut nu = *u + du_step;
        let mut nv = *v + dv_step;
        if surf.is_u_periodic() {
            let len = dom.u.length();
            nu = dom.u.start + (nu - dom.u.start).rem_euclid(len);
        } else {
            nu = nu.clamp(dom.u.start, dom.u.end);
        }
        if surf.is_v_periodic() {
            let len = dom.v.length();
            nv = dom.v.start + (nv - dom.v.start).rem_euclid(len);
        } else {
            nv = nv.clamp(dom.v.start, dom.v.end);
        }
        *u = nu;
        *v = nv;
        if du_step.abs() + dv_step.abs() <= 1e-11 {
            break;
        }
    }
    surf.point(*u, *v)
}

pub(crate) fn intersection_tangent(
    s1: &dyn Surface,
    s2: &dyn Surface,
    u1: f64,
    v1: f64,
    u2: f64,
    v2: f64,
    prev_dir: Option<Vec3>,
) -> Option<Vec3> {
    let n1 = eval_surface_normal(s1, u1, v1)?;
    let n2 = eval_surface_normal(s2, u2, v2)?;
    let mut t = Dir3::try_from_vec(n1.cross(n2))?.as_vec();
    if prev_dir.is_some_and(|prev| t.dot(prev) < 0.0) {
        t = -t;
    }
    Some(t)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn refine_intersection_point(
    s1: &dyn Surface,
    s2: &dyn Surface,
    seed: Point3,
    u1: &mut f64,
    v1: &mut f64,
    u2: &mut f64,
    v2: &mut f64,
    tol: Tolerance,
) -> KernelResult<Point3> {
    let mut p = seed;
    let target_tol = tol.confusion.max(1e-8);
    let anchor = seed;

    for iter in 0..20 {
        let p1 = project_local(s1, p, u1, v1);
        let p2 = project_local(s2, p, u2, v2);
        let d1 = p.distance(p1);
        let d2 = p.distance(p2);
        if d1.max(d2) <= target_tol {
            return Ok(p1.midpoint(p2));
        }
        let n1 = eval_surface_normal(s1, *u1, *v1)
            .ok_or(KernelError::DegenerateGeometry {
                context: "intersect_surfaces_march(normal1)",
            })?
            .as_vec();
        let n2 = eval_surface_normal(s2, *u2, *v2)
            .ok_or(KernelError::DegenerateGeometry {
                context: "intersect_surfaces_march(normal2)",
            })?
            .as_vec();
        let t = Dir3::try_from_vec(n1.cross(n2))
            .ok_or(KernelError::DegenerateGeometry {
                context: "intersect_surfaces_march(tangent surfaces)",
            })?
            .as_vec();
        let mat = vec![
            vec![n1.x, n1.y, n1.z],
            vec![n2.x, n2.y, n2.z],
            vec![t.x, t.y, t.z],
        ];
        let rhs = vec![
            n1.dot(Vec3::new(p1.x, p1.y, p1.z)),
            n2.dot(Vec3::new(p2.x, p2.y, p2.z)),
            t.dot(Vec3::new(anchor.x, anchor.y, anchor.z)),
        ];
        let sol = solve_linear_nxn(&mat, &rhs).ok_or(KernelError::ConvergenceFailure {
            context: "intersect_surfaces_march",
            iterations: iter,
        })?;
        p = Point3::new(sol[0], sol[1], sol[2]);
    }
    Err(KernelError::ConvergenceFailure {
        context: "intersect_surfaces_march",
        iterations: 20,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Cylinder, Sphere};
    use occt_core::ParamRange;
    use occt_math::Ax3;
    use std::f64::consts::{FRAC_PI_2, TAU};

    #[test]
    fn trimmed_surface_and_cylinder_sphere_march() {
        let s_uv = UvRange::new(
            ParamRange::try_new(0.0, TAU).expect("u"),
            ParamRange::try_new(-FRAC_PI_2, FRAC_PI_2).expect("v"),
        );
        let sph = Arc::new(Sphere::new(Ax3::STANDARD, 5.0, s_uv).expect("sph"));
        let sub = UvRange::new(
            ParamRange::try_new(0.0, 1.0).expect("u"),
            ParamRange::try_new(0.0, 0.5).expect("v"),
        );
        let trimmed = RectangularTrimmedSurface::new(sph.clone(), sub).expect("trim");
        assert!(trimmed.point(0.3, 0.2).distance(sph.point(0.3, 0.2)) < 1e-12);

        // Intersect z-axis cylinder (r=3) with origin sphere (R=5) -> circles at z = ±4!
        let c_uv = UvRange::new(
            ParamRange::try_new(0.0, TAU).expect("u"),
            ParamRange::try_new(0.0, 6.0).expect("v"),
        );
        let cyl = Cylinder::new(Ax3::STANDARD, 3.0, c_uv).expect("cyl");
        let pts = intersect_surfaces_march(
            &cyl,
            sph.as_ref(),
            Point3::new(3.0, 0.0, 4.0),
            0.5,
            80,
            Tolerance::STANDARD,
        )
        .expect("march");
        assert!(pts.len() > 20, "pts={}", pts.len());
        for p in &pts {
            assert!((p.distance(Point3::ORIGIN) - 5.0).abs() < 1e-6);
            assert!((p.x.hypot(p.y) - 3.0).abs() < 1e-6);
            assert!((p.z - 4.0).abs() < 1e-6);
        }
    }
}
