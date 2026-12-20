//! NURBS surface splitting (`split_u`/`split_v`), inverse arc-length parameterization
//! (`GCPnts_AbscissaPoint`), and curve junction continuity diagnostics (`GeomAbs_Shape`).

use occt_core::{Curve3d, KernelError, KernelResult};
use occt_math::{Dir3, Tolerance, brent_root};

use crate::BSplineSurface;

/// Geometric/parametric continuity classification at the junction `a.end == b.start`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Continuity {
    Discontinuous,
    C0,
    G1,
    C1,
}

/// Evaluates junction continuity between `a(domain.end)` and `b(domain.start)`.
#[must_use]
pub fn check_curve_continuity(a: &dyn Curve3d, b: &dyn Curve3d, tol: Tolerance) -> Continuity {
    let ta = a.domain().end;
    let tb = b.domain().start;
    if !a.point(ta).is_equal(b.point(tb), tol) {
        return Continuity::Discontinuous;
    }
    let da = a.d1(ta);
    let db = b.d1(tb);
    if (da - db).norm() <= tol.confusion.max(1e-6) {
        return Continuity::C1;
    }
    if Dir3::try_from_vec(da)
        .zip(Dir3::try_from_vec(db))
        .is_some_and(|(ua, ub)| ua.dot(ub) >= 1.0 - tol.angular.max(1e-6))
    {
        return Continuity::G1;
    }
    Continuity::C0
}

/// Finds parameter `t` in `curve.domain()` such that arc length from `domain.start` to `t`
/// equals `target_length` (`GCPnts_AbscissaPoint`) using Simpson quadrature and Brent's root finder.
pub fn param_at_arc_length(curve: &dyn Curve3d, target_length: f64, tol: f64) -> KernelResult<f64> {
    let dom = curve.domain();
    if !target_length.is_finite() || target_length < 0.0 {
        return Err(KernelError::InvalidParameter {
            context: "param_at_arc_length",
            detail: "target_length must be finite and >= 0".to_owned(),
        });
    }
    if target_length == 0.0 {
        return Ok(dom.start);
    }
    let total = arc_length_simpson(curve, dom.start, dom.end, 64);
    if target_length > total + tol.max(1e-6) {
        return Err(KernelError::InvalidParameter {
            context: "param_at_arc_length",
            detail: format!("target_length {target_length} exceeds total arc length {total}"),
        });
    }
    if (target_length - total).abs() <= tol.max(1e-9) {
        return Ok(dom.end);
    }
    brent_root(
        |t| arc_length_simpson(curve, dom.start, t, 32) - target_length,
        dom.start,
        dom.end,
        tol.max(1e-9),
        80,
    )
    .ok_or(KernelError::ConvergenceFailure {
        context: "param_at_arc_length",
        iterations: 80,
    })
}

fn arc_length_simpson(curve: &dyn Curve3d, a: f64, b: f64, panels: usize) -> f64 {
    let n = if panels % 2 == 0 {
        panels.max(2)
    } else {
        panels + 1
    };
    let h = (b - a) / n as f64;
    let mut sum = curve.d1(a).norm() + curve.d1(b).norm();
    for k in 1..n {
        let w = if k % 2 == 1 { 4.0 } else { 2.0 };
        sum += w * curve.d1(a + k as f64 * h).norm();
    }
    sum * h / 3.0
}

impl BSplineSurface {
    /// Splits a clamped NURBS surface at interior parameter `u` into `(left, right)` patches.
    pub fn split_u(&self, u: f64) -> KernelResult<(Self, Self)> {
        let dom = occt_core::Surface::domain(self);
        if !u.is_finite() || u <= dom.u.start + 1e-12 || u >= dom.u.end - 1e-12 {
            return Err(KernelError::InvalidParameter {
                context: "BSplineSurface::split_u",
                detail: format!(
                    "u={u} must lie strictly inside ({}, {})",
                    dom.u.start, dom.u.end
                ),
            });
        }
        let pu = self.degree_u();
        let mut refined = self.clone();
        while refined
            .knots_u()
            .iter()
            .filter(|&&kv| (kv - u).abs() <= 1e-12)
            .count()
            < pu
        {
            refined = refined.insert_knot_u(u)?;
        }
        let ku = refined.knots_u();
        let last_idx = ku.iter().rposition(|&kv| (kv - u).abs() <= 1e-12).ok_or(
            KernelError::DegenerateGeometry {
                context: "BSplineSurface::split_u",
            },
        )?;
        let left_n_ctrl = last_idx - pu + 1;

        let mut left_ku = ku[..=last_idx].to_vec();
        left_ku.push(u);
        let mut right_ku = vec![u];
        right_ku.extend_from_slice(&ku[(last_idx - pu + 1)..]);

        let left_grid = refined.control_grid()[..left_n_ctrl].to_vec();
        let right_grid = refined.control_grid()[(left_n_ctrl - 1)..].to_vec();
        let left_w = refined.weights()[..left_n_ctrl].to_vec();
        let right_w = refined.weights()[(left_n_ctrl - 1)..].to_vec();

        let left = Self::new(
            pu,
            refined.degree_v(),
            left_ku,
            refined.knots_v().to_vec(),
            left_grid,
            left_w,
        )?;
        let right = Self::new(
            pu,
            refined.degree_v(),
            right_ku,
            refined.knots_v().to_vec(),
            right_grid,
            right_w,
        )?;
        Ok((left, right))
    }

    /// Splits a clamped NURBS surface at interior parameter `v` into `(bottom, top)` patches.
    pub fn split_v(&self, v: f64) -> KernelResult<(Self, Self)> {
        let dom = occt_core::Surface::domain(self);
        if !v.is_finite() || v <= dom.v.start + 1e-12 || v >= dom.v.end - 1e-12 {
            return Err(KernelError::InvalidParameter {
                context: "BSplineSurface::split_v",
                detail: format!(
                    "v={v} must lie strictly inside ({}, {})",
                    dom.v.start, dom.v.end
                ),
            });
        }
        let pv = self.degree_v();
        let mut refined = self.clone();
        while refined
            .knots_v()
            .iter()
            .filter(|&&kv| (kv - v).abs() <= 1e-12)
            .count()
            < pv
        {
            refined = refined.insert_knot_v(v)?;
        }
        let kv = refined.knots_v();
        let last_idx = kv.iter().rposition(|&x| (x - v).abs() <= 1e-12).ok_or(
            KernelError::DegenerateGeometry {
                context: "BSplineSurface::split_v",
            },
        )?;
        let bot_n_ctrl = last_idx - pv + 1;

        let mut bot_kv = kv[..=last_idx].to_vec();
        bot_kv.push(v);
        let mut top_kv = vec![v];
        top_kv.extend_from_slice(&kv[(last_idx - pv + 1)..]);

        let bot_grid: Vec<_> = refined
            .control_grid()
            .iter()
            .map(|row| row[..bot_n_ctrl].to_vec())
            .collect();
        let top_grid: Vec<_> = refined
            .control_grid()
            .iter()
            .map(|row| row[(bot_n_ctrl - 1)..].to_vec())
            .collect();
        let bot_w: Vec<_> = refined
            .weights()
            .iter()
            .map(|row| row[..bot_n_ctrl].to_vec())
            .collect();
        let top_w: Vec<_> = refined
            .weights()
            .iter()
            .map(|row| row[(bot_n_ctrl - 1)..].to_vec())
            .collect();

        let bot = Self::new(
            refined.degree_u(),
            pv,
            refined.knots_u().to_vec(),
            bot_kv,
            bot_grid,
            bot_w,
        )?;
        let top = Self::new(
            refined.degree_u(),
            pv,
            refined.knots_u().to_vec(),
            top_kv,
            top_grid,
            top_w,
        )?;
        Ok((bot, top))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Circle3d, Line3d};
    use occt_core::{ParamRange, Surface};
    use occt_math::{Ax3, Point3};
    use std::f64::consts::FRAC_PI_2;

    #[test]
    fn surface_split_continuity_and_arc_length_inverse() {
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let grid = vec![
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.3),
                Point3::new(0.0, 2.0, 0.0),
            ],
            vec![
                Point3::new(1.0, 0.0, 0.4),
                Point3::new(1.0, 1.0, 1.0),
                Point3::new(1.0, 2.0, 0.2),
            ],
            vec![
                Point3::new(2.0, 0.0, 0.0),
                Point3::new(2.0, 1.0, 0.3),
                Point3::new(2.0, 2.0, 0.0),
            ],
        ];
        let w = vec![
            vec![1.0, 1.3, 1.0],
            vec![1.0, 1.6, 1.0],
            vec![1.0, 1.1, 1.0],
        ];
        let surf = BSplineSurface::new(2, 2, knots.clone(), knots, grid, w).expect("surf");
        let (sl, sr) = surf.split_u(0.4).expect("split u");
        assert!(sl.point(0.2, 0.5).distance(surf.point(0.2, 0.5)) < 1e-12);
        assert!(sr.point(0.7, 0.5).distance(surf.point(0.7, 0.5)) < 1e-12);
        let (sb, st) = surf.split_v(0.6).expect("split v");
        assert!(sb.point(0.5, 0.3).distance(surf.point(0.5, 0.3)) < 1e-12);
        assert!(st.point(0.5, 0.8).distance(surf.point(0.5, 0.8)) < 1e-12);

        let arc = Circle3d::new(
            Ax3::STANDARD,
            2.0,
            ParamRange::try_new(0.0, FRAC_PI_2).expect("r"),
        )
        .expect("arc");
        let t_mid = param_at_arc_length(&arc, std::f64::consts::FRAC_PI_2, 1e-8).expect("t");
        assert!((t_mid - std::f64::consts::FRAC_PI_4).abs() < 1e-7);

        let l1 = Line3d::from_points(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)).expect("l1");
        let l2 = Line3d::from_points(Point3::new(1.0, 0.0, 0.0), Point3::new(3.0, 0.0, 0.0))
            .expect("l2");
        let l3 = Line3d::from_points(Point3::new(1.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0))
            .expect("l3");
        assert_eq!(
            check_curve_continuity(&l1, &l2, Tolerance::STANDARD),
            Continuity::C1
        );
        assert_eq!(
            check_curve_continuity(&l1, &l3, Tolerance::STANDARD),
            Continuity::C0
        );
    }
}
