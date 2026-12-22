//! Placing the p-curves of one face so that every wire closes in UV.

use std::sync::Arc;

use occt_core::{Curve3d, KernelResult, ParamRange};
use occt_topo::EdgeId;

use super::lex::unsupported;
use super::project::{PCurve, Target, fit};

/// An edge as used by a wire.
pub(super) struct WireEdge {
    pub edge: EdgeId,
    pub forward: bool,
    /// `None` for a degenerate edge.
    pub curve: Option<Arc<dyn Curve3d>>,
    pub range: ParamRange,
    pub tolerance: f64,
}

pub(super) struct Placed {
    pub edge: EdgeId,
    pub forward: bool,
    pub pcurve: PCurve,
    pub first: f64,
    pub last: f64,
    /// Distance between the p-curve on the surface and the 3D curve.
    pub error: f64,
}

struct Traced {
    placed: Placed,
    /// UV at the start and end in wire direction.
    ends: [[f64; 2]; 2],
}

fn traced(target: &Target, item: &WireEdge, curve: &dyn Curve3d) -> KernelResult<Traced> {
    let fitted = fit(target, curve, item.range)?;
    let (first, last) = (item.range.start, item.range.end);
    let mut ends = [fitted.curve.point(first), fitted.curve.point(last)];
    if !item.forward {
        ends.reverse();
    }
    Ok(Traced {
        placed: Placed {
            edge: item.edge,
            forward: item.forward,
            pcurve: fitted.curve,
            first,
            last,
            error: fitted.error,
        },
        ends,
    })
}

impl Traced {
    fn translate(&mut self, by: [f64; 2]) {
        self.placed.pcurve.translate(by);
        for end in &mut self.ends {
            end[0] += by[0];
            end[1] += by[1];
        }
    }
}

/// The straight p-curve of a degenerate edge from `from` to `to` (wire order).
fn bridge(item: &WireEdge, from: [f64; 2], to: [f64; 2]) -> KernelResult<Traced> {
    let (a, b) = if item.forward { (from, to) } else { (to, from) };
    let length = (b[0] - a[0]).hypot(b[1] - a[1]);
    if length.is_nan() || length <= 1e-9 {
        return Err(unsupported("degenerate edge of zero length in UV"));
    }
    let dir = [(b[0] - a[0]) / length, (b[1] - a[1]) / length];
    let first = item.range.start;
    Ok(Traced {
        placed: Placed {
            edge: item.edge,
            forward: item.forward,
            pcurve: PCurve::Line {
                origin: [a[0] - first * dir[0], a[1] - first * dir[1]],
                dir,
            },
            first,
            last: first + length,
            error: 0.0,
        },
        ends: [from, to],
    })
}

/// Signed UV step a degenerate edge takes along U, in `(0, period]`.
fn pole_step(item: &WireEdge, from: f64, to: f64, period: f64) -> f64 {
    let sign = if item.forward { 1.0 } else { -1.0 };
    let step = ((to - from) * sign).rem_euclid(period);
    let step = if step <= 1e-7 { period } else { step };
    sign * step
}

fn check_joint(target: &Target, from: [f64; 2], to: [f64; 2], tolerance: f64) -> KernelResult<()> {
    let (su, sv) = target.d1(from);
    let (du, dv) = ((to[0] - from[0]).abs(), (to[1] - from[1]).abs());
    let gap = su.norm() * du + sv.norm() * dv;
    if du > 0.1 || dv > 0.1 || gap > 10.0 * tolerance.max(1e-6) {
        return Err(unsupported(
            "wire does not close in the surface parameters (missing seam or pole edge)",
        ));
    }
    Ok(())
}

fn walk(target: &Target, wire: &[WireEdge]) -> KernelResult<Vec<Traced>> {
    let periods = target.periods();
    let start = wire
        .iter()
        .position(|e| e.curve.is_some())
        .ok_or_else(|| unsupported("wire made of degenerate edges only"))?;
    let mut out: Vec<Traced> = Vec::with_capacity(wire.len());
    let mut pole: Option<&WireEdge> = None;
    for offset in 0..wire.len() {
        let item = &wire[(start + offset) % wire.len()];
        let Some(curve) = item.curve.as_deref() else {
            if pole.replace(item).is_some() {
                return Err(unsupported("consecutive degenerate edges"));
            }
            continue;
        };
        let mut next = traced(target, item, curve)?;
        if let Some(previous) = out.last() {
            let from = previous.ends[1];
            let at = next.ends[0];
            let mut by = [0.0; 2];
            for d in 0..2 {
                let Some(period) = periods[d] else { continue };
                let goal = match pole {
                    Some(p) if d == 0 => from[0] + pole_step(p, from[0], at[0], period),
                    _ => from[d],
                };
                by[d] = ((goal - at[d]) / period).round() * period;
            }
            next.translate(by);
            match pole.take() {
                Some(p) => out.push(bridge(p, from, next.ends[0])?),
                None => check_joint(target, from, next.ends[0], item.tolerance)?,
            }
        }
        out.push(next);
    }
    let (Some(first), Some(last)) = (out.first(), out.last()) else {
        return Err(unsupported("empty wire"));
    };
    let (from, to) = (last.ends[1], first.ends[0]);
    match pole {
        Some(p) => {
            if let Some(period) = periods[0] {
                if (from[0] + pole_step(p, from[0], to[0], period) - to[0]).abs() > 1e-6 {
                    return Err(unsupported("wire does not close across a pole"));
                }
            }
            out.push(bridge(p, from, to)?);
        }
        None => check_joint(target, from, to, wire[start].tolerance)?,
    }
    Ok(out)
}

/// UV extent of the placed p-curves, sampled along each.
fn extent(wire: &[Traced]) -> [[f64; 2]; 2] {
    let mut out = [[f64::INFINITY; 2], [f64::NEG_INFINITY; 2]];
    for t in wire {
        let p = &t.placed;
        for i in 0..=16 {
            let uv = p
                .pcurve
                .point(p.first + (p.last - p.first) * f64::from(i) / 16.0);
            for d in 0..2 {
                out[0][d] = out[0][d].min(uv[d]);
                out[1][d] = out[1][d].max(uv[d]);
            }
        }
    }
    out
}

/// P-curves for every wire of a face; the first wire is the outer one.
pub(super) fn place(target: &Target, wires: &[Vec<WireEdge>]) -> KernelResult<Vec<Placed>> {
    let periods = target.periods();
    let origin = target.start();
    let mut out = Vec::new();
    let mut outer: Option<[[f64; 2]; 2]> = None;
    for wire in wires {
        let mut traced = walk(target, wire)?;
        let bounds = extent(&traced);
        let mut by = [0.0; 2];
        for d in 0..2 {
            let Some(period) = periods[d] else { continue };
            // The outer wire starts inside the base period; holes follow it.
            let turns = match outer {
                None => ((origin[d] - bounds[0][d]) / period - 1e-6).ceil(),
                Some(o) => {
                    ((o[0][d] + o[1][d] - bounds[0][d] - bounds[1][d]) / (2.0 * period)).round()
                }
            };
            by[d] = turns * period;
            let free = matches!(target, Target::Free(..));
            if free && bounds[1][d] + by[d] > origin[d] + period * (1.0 + 1e-6) {
                return Err(unsupported(
                    "face crosses the seam of a closed free-form surface",
                ));
            }
        }
        traced.iter_mut().for_each(|t| t.translate(by));
        outer.get_or_insert_with(|| extent(&traced));
        out.extend(traced.into_iter().map(|t| t.placed));
    }
    Ok(out)
}
