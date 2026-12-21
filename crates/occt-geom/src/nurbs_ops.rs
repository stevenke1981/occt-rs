//! Advanced NURBS operations: rational circular arcs, curve splitting,
//! exact degree elevation via Bézier decomposition, and surface isocurves.

use std::f64::consts::FRAC_PI_2;

use occt_core::{KernelError, KernelResult};
use occt_math::{Ax3, Point3, Vec3};

use crate::nurbs::{BSplineCurve3d, BSplineSurface};

mod trim;

impl BSplineCurve3d {
    /// Constructs an exact rational quadratic NURBS circular arc over `[start_angle, end_angle]`.
    pub fn circular_arc(
        frame: Ax3,
        radius: f64,
        start_angle: f64,
        end_angle: f64,
    ) -> KernelResult<Self> {
        if !radius.is_finite()
            || radius <= 0.0
            || !start_angle.is_finite()
            || !end_angle.is_finite()
        {
            return Err(KernelError::InvalidParameter {
                context: "BSplineCurve3d::circular_arc",
                detail: "radius must be positive and angles finite".to_owned(),
            });
        }
        let sweep = end_angle - start_angle;
        if sweep <= 1e-12 || sweep > std::f64::consts::TAU + 1e-12 {
            return Err(KernelError::InvalidParameter {
                context: "BSplineCurve3d::circular_arc",
                detail: format!("sweep must lie in (0, 2*pi], got {sweep}"),
            });
        }
        let n_arcs = ((sweep / FRAC_PI_2).ceil() as usize).clamp(1, 4);
        let dtheta = sweep / n_arcs as f64;
        let w1 = (0.5 * dtheta).cos();

        let mut cps = Vec::with_capacity(2 * n_arcs + 1);
        let mut wts = Vec::with_capacity(2 * n_arcs + 1);
        let pt_at = |theta: f64| {
            let (s, c) = theta.sin_cos();
            frame.to_world_point(radius * c, radius * s, 0.0)
        };
        let mut theta = start_angle;
        cps.push(pt_at(theta));
        wts.push(1.0);
        for _ in 0..n_arcs {
            let theta_mid = theta + 0.5 * dtheta;
            let theta_end = theta + dtheta;
            let (sm, cm) = theta_mid.sin_cos();
            let rm = radius / w1;
            cps.push(frame.to_world_point(rm * cm, rm * sm, 0.0));
            wts.push(w1);
            cps.push(pt_at(theta_end));
            wts.push(1.0);
            theta = theta_end;
        }

        let mut knots = Vec::with_capacity(2 * n_arcs + 4);
        knots.extend(std::iter::repeat_n(start_angle, 3));
        for i in 1..n_arcs {
            let kv = start_angle + i as f64 * dtheta;
            knots.push(kv);
            knots.push(kv);
        }
        knots.extend(std::iter::repeat_n(end_angle, 3));
        Self::new(2, knots, cps, wts)
    }

    /// Splits a clamped NURBS curve at interior parameter `u` into `(left, right)` curves.
    pub fn split(&self, u: f64) -> KernelResult<(Self, Self)> {
        let dom = occt_core::Curve3d::domain(self);
        if !u.is_finite() || u <= dom.start + 1e-12 || u >= dom.end - 1e-12 {
            return Err(KernelError::InvalidParameter {
                context: "BSplineCurve3d::split",
                detail: format!(
                    "split parameter {u} must be strictly inside ({}, {})",
                    dom.start, dom.end
                ),
            });
        }
        let p = self.degree();
        let mut refined = self.clone();
        while refined
            .knots()
            .iter()
            .filter(|&&kv| (kv - u).abs() <= 1e-12)
            .count()
            < p
        {
            refined = refined.insert_knot(u)?;
        }

        let knots = refined.knots();
        let cps = refined.control_points();
        let wts = refined.weights();
        let first_idx = knots.iter().position(|&kv| (kv - u).abs() <= 1e-12).ok_or(
            KernelError::InvalidParameter {
                context: "BSplineCurve3d::split",
                detail: "failed to locate inserted split knot".to_owned(),
            },
        )?;
        // Split control point index coincides with knot multiplicity p.
        let split_cp = first_idx - 1;

        let mut left_knots = knots[..=first_idx + p - 1].to_vec();
        left_knots.push(u);
        let left_cps = cps[..=split_cp].to_vec();
        let left_wts = wts[..=split_cp].to_vec();

        let mut right_knots = vec![u];
        right_knots.extend_from_slice(&knots[first_idx..]);
        let right_cps = cps[split_cp..].to_vec();
        let right_wts = wts[split_cp..].to_vec();

        let left = Self::new(p, left_knots, left_cps, left_wts)?;
        let right = Self::new(p, right_knots, right_cps, right_wts)?;
        Ok((left, right))
    }

    /// Elevates the polynomial degree from `p` to `p + 1` while preserving the exact curve geometry.
    pub fn elevate_degree(&self) -> KernelResult<Self> {
        let p = self.degree();
        let dom = occt_core::Curve3d::domain(self);
        // Step 1: decompose into clamped Bézier segments by raising every interior knot to mult p.
        let mut unique_interior: Vec<f64> = Vec::new();
        for &kv in self.knots() {
            if kv > dom.start + 1e-12
                && kv < dom.end - 1e-12
                && unique_interior
                    .last()
                    .is_none_or(|&prev| (kv - prev).abs() > 1e-12)
            {
                unique_interior.push(kv);
            }
        }
        let mut bez = self.clone();
        for &kv in &unique_interior {
            while bez
                .knots()
                .iter()
                .filter(|&&k| (k - kv).abs() <= 1e-12)
                .count()
                < p
            {
                bez = bez.insert_knot(kv)?;
            }
        }

        let n_segs = unique_interior.len() + 1;
        let bez_cps = bez.control_points();
        let bez_wts = bez.weights();
        let p_new = p + 1;
        let mut out_cps = Vec::with_capacity(n_segs * p_new + 1);
        let mut out_wts = Vec::with_capacity(n_segs * p_new + 1);

        // Step 2: elevate each homogeneous Bézier segment [i*p ..= (i+1)*p] -> p+2 points.
        for seg in 0..n_segs {
            let base = seg * p;
            let start_j = usize::from(seg > 0);
            for j in start_j..=p_new {
                let (pt, w) = if j == 0 {
                    (bez_cps[base], bez_wts[base])
                } else if j == p_new {
                    (bez_cps[base + p], bez_wts[base + p])
                } else {
                    let alpha = j as f64 / p_new as f64;
                    let (w0, w1) = (bez_wts[base + j - 1], bez_wts[base + j]);
                    let (p0, p1) = (bez_cps[base + j - 1], bez_cps[base + j]);
                    let wn = alpha * w0 + (1.0 - alpha) * w1;
                    let h = Vec3::new(p0.x * w0, p0.y * w0, p0.z * w0) * alpha
                        + Vec3::new(p1.x * w1, p1.y * w1, p1.z * w1) * (1.0 - alpha);
                    (Point3::new(h.x / wn, h.y / wn, h.z / wn), wn)
                };
                out_cps.push(pt);
                out_wts.push(w);
            }
        }

        // Step 3: rebuild knot vector with end mult p+2 and interior mult p+1.
        let mut out_knots = Vec::with_capacity(out_cps.len() + p_new + 1);
        out_knots.extend(std::iter::repeat_n(dom.start, p_new + 1));
        for &kv in &unique_interior {
            out_knots.extend(std::iter::repeat_n(kv, p_new));
        }
        out_knots.extend(std::iter::repeat_n(dom.end, p_new + 1));
        Self::new(p_new, out_knots, out_cps, out_wts)
    }
}

impl BSplineSurface {
    /// Extracts the isoparametric curve `v -> S(u, v)` as an exact `BSplineCurve3d`.
    pub fn iso_u(&self, u: f64) -> KernelResult<BSplineCurve3d> {
        let dom = occt_core::Surface::domain(self);
        let uc = dom.u.clamp(u);
        let pu = self.degree_u();
        let nu = self.control_grid().len();
        let nv = self.control_grid()[0].len();
        let span = occt_core::find_knot_span(nu, pu, uc, self.knots_u());
        let bu = occt_core::eval_basis_ders(span, uc, pu, 0, self.knots_u());

        let mut cps = Vec::with_capacity(nv);
        let mut wts = Vec::with_capacity(nv);
        for j in 0..nv {
            let mut h = Vec3::ZERO;
            let mut w = 0.0;
            for (i, &basis) in bu[0].iter().enumerate().take(pu + 1) {
                let ui = span - pu + i;
                let cp = self.control_grid()[ui][j];
                let bw = basis * self.weights()[ui][j];
                h = h + Vec3::new(cp.x * bw, cp.y * bw, cp.z * bw);
                w += bw;
            }
            cps.push(Point3::new(h.x / w, h.y / w, h.z / w));
            wts.push(w);
        }
        BSplineCurve3d::new(self.degree_v(), self.knots_v().to_vec(), cps, wts)
    }

    /// Extracts the isoparametric curve `u -> S(u, v)` as an exact `BSplineCurve3d`.
    pub fn iso_v(&self, v: f64) -> KernelResult<BSplineCurve3d> {
        let dom = occt_core::Surface::domain(self);
        let vc = dom.v.clamp(v);
        let pv = self.degree_v();
        let nu = self.control_grid().len();
        let nv = self.control_grid()[0].len();
        let span = occt_core::find_knot_span(nv, pv, vc, self.knots_v());
        let bv = occt_core::eval_basis_ders(span, vc, pv, 0, self.knots_v());

        let mut cps = Vec::with_capacity(nu);
        let mut wts = Vec::with_capacity(nu);
        for i in 0..nu {
            let mut h = Vec3::ZERO;
            let mut w = 0.0;
            for (j, &basis) in bv[0].iter().enumerate().take(pv + 1) {
                let vj = span - pv + j;
                let cp = self.control_grid()[i][vj];
                let bw = basis * self.weights()[i][vj];
                h = h + Vec3::new(cp.x * bw, cp.y * bw, cp.z * bw);
                w += bw;
            }
            cps.push(Point3::new(h.x / w, h.y / w, h.z / w));
            wts.push(w);
        }
        BSplineCurve3d::new(self.degree_u(), self.knots_u().to_vec(), cps, wts)
    }
}
