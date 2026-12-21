//! Exact restriction of clamped, nonperiodic tensor-product splines.

use occt_core::{KernelError, KernelResult, ParamRange, Surface, UvRange};

use crate::BSplineSurface;

impl BSplineSurface {
    /// Restricts a clamped spline to a rectangle, preserving native UV coordinates.
    /// Interior knots may have multiplicity up to the corresponding degree.
    pub fn trim_rectangle(&self, bounds: UvRange) -> KernelResult<Self> {
        let domain = self.domain();
        if bounds == domain {
            validate_clamped(self.knots_u(), self.degree_u(), domain.u)?;
            validate_clamped(self.knots_v(), self.degree_v(), domain.v)?;
            return Ok(self.clone());
        }
        let refine = |surface: &mut Self, axis: usize, cut: ParamRange, full: ParamRange| {
            let knots = |s: &Self| {
                if axis == 0 {
                    s.knots_u().to_vec()
                } else {
                    s.knots_v().to_vec()
                }
            };
            let p = if axis == 0 {
                self.degree_u()
            } else {
                self.degree_v()
            };
            if !(full.start <= cut.start && cut.start < cut.end && cut.end <= full.end) {
                return Err(invalid(
                    "trim must be a positive rectangle in the native domain",
                ));
            }
            let original = knots(surface);
            validate_clamped(&original, p, full)?;
            for t in [cut.start, cut.end] {
                if t == full.start || t == full.end {
                    continue;
                }
                if original
                    .iter()
                    .any(|&k| 0.0 < (k - t).abs() && (k - t).abs() <= 1e-15)
                {
                    return Err(invalid("trim is indistinguishable from an existing knot"));
                }
                let mult = original.iter().filter(|&&k| k == t).count();
                for _ in mult..p {
                    *surface = if axis == 0 {
                        surface.insert_knot_u(t)?
                    } else {
                        surface.insert_knot_v(t)?
                    };
                }
            }
            let refined = knots(surface);
            let n = refined.len() - p - 1;
            let start = if cut.start == full.start {
                0
            } else {
                refined.partition_point(|&k| k < cut.start) - 1
            };
            let end = if cut.end == full.end {
                n - 1
            } else {
                refined.partition_point(|&k| k < cut.end) - 1
            };
            let mut retained = vec![cut.start; p + 1];
            retained.extend(
                refined
                    .into_iter()
                    .filter(|&k| cut.start < k && k < cut.end),
            );
            retained.extend(std::iter::repeat_n(cut.end, p + 1));
            Ok((start..=end, retained))
        };

        let mut refined = self.clone();
        let (u, ku) = refine(&mut refined, 0, bounds.u, domain.u)?;
        let (v, kv) = refine(&mut refined, 1, bounds.v, domain.v)?;
        let poles = refined.control_grid()[u.clone()]
            .iter()
            .map(|row| row[v.clone()].to_vec())
            .collect();
        let weights = refined.weights()[u]
            .iter()
            .map(|row| row[v.clone()].to_vec())
            .collect();
        Self::new(self.degree_u(), self.degree_v(), ku, kv, poles, weights)
    }
}

fn invalid(detail: &str) -> KernelError {
    KernelError::InvalidParameter {
        context: "BSplineSurface::trim_rectangle",
        detail: detail.into(),
    }
}

fn validate_clamped(knots: &[f64], degree: usize, domain: ParamRange) -> KernelResult<()> {
    let (start, end) = (domain.start, domain.end);
    let interior = &knots[degree + 1..knots.len() - degree - 1];
    if knots[0] != start
        || knots[knots.len() - 1] != end
        || interior.first().is_some_and(|&k| k == start)
        || interior.last().is_some_and(|&k| k == end)
        || interior.windows(degree + 1).any(|w| w[0] == w[degree])
    {
        return Err(invalid("expected a clamped, continuous spline"));
    }
    Ok(())
}
