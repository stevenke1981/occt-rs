//! Placing the p-curves of one face so that every wire closes in UV.

use std::sync::Arc;

use occt_core::{Curve3d, KernelResult, ParamRange};
use occt_topo::{EdgeId, VertexId};

use super::lex::unsupported;
use super::project::{PCurve, Target, fit};

/// A stored edge, or a pole edge the kernel's topology leaves out.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(super) enum EdgeRef {
    Stored(EdgeId),
    Pole(VertexId),
}

/// An edge as used by a wire.
pub(super) struct WireEdge {
    pub edge: EdgeId,
    /// Vertex where this use ends, in wire direction.
    pub end: VertexId,
    pub forward: bool,
    /// `None` for a degenerate edge.
    pub curve: Option<Arc<dyn Curve3d>>,
    pub range: ParamRange,
    pub tolerance: f64,
}

pub(super) struct Placed {
    pub edge: EdgeRef,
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
            edge: EdgeRef::Stored(item.edge),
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
fn bridge(
    edge: EdgeRef,
    forward: bool,
    first: f64,
    from: [f64; 2],
    to: [f64; 2],
) -> KernelResult<Traced> {
    let (a, b) = if forward { (from, to) } else { (to, from) };
    let length = (b[0] - a[0]).hypot(b[1] - a[1]);
    if length.is_nan() || length <= 1e-9 {
        return Err(unsupported("degenerate edge of zero length in UV"));
    }
    let dir = [(b[0] - a[0]) / length, (b[1] - a[1]) / length];
    Ok(Traced {
        placed: Placed {
            edge,
            forward,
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
fn pole_step(sign: f64, from: f64, to: f64, period: f64) -> f64 {
    let step = ((to - from) * sign).rem_euclid(period);
    let step = if step <= 1e-7 { period } else { step };
    sign * step
}

/// Which way U runs along a degenerate edge.
fn direction(item: &WireEdge) -> f64 {
    if item.forward { 1.0 } else { -1.0 }
}

/// Whether all U meet at `uv`.
fn singular(target: &Target, uv: [f64; 2], tolerance: f64) -> bool {
    target.d1(uv).0.norm() <= 10.0 * tolerance.max(1e-6)
}

/// The pole edge the topology already has.
fn pole_edge(item: &WireEdge, from: [f64; 2], to: [f64; 2]) -> KernelResult<Traced> {
    let edge = EdgeRef::Stored(item.edge);
    bridge(edge, item.forward, item.range.start, from, to)
}

/// Checks that `from` meets `to`. A jump along U at a pole returns the edge
/// that has to be added there.
fn joint(
    target: &Target,
    previous: &WireEdge,
    from: [f64; 2],
    to: [f64; 2],
) -> KernelResult<Option<Traced>> {
    let (su, sv) = target.d1(from);
    let (du, dv) = ((to[0] - from[0]).abs(), (to[1] - from[1]).abs());
    let tolerance = previous.tolerance.max(1e-6);
    if du <= 0.1 && dv <= 0.1 && su.norm() * du + sv.norm() * dv <= 10.0 * tolerance {
        return Ok(None);
    }
    if singular(target, from, previous.tolerance) && dv <= 1e-6 {
        return bridge(EdgeRef::Pole(previous.end), true, 0.0, from, to).map(Some);
    }
    Err(unsupported(
        "wire does not close in the surface parameters (missing seam or pole edge)",
    ))
}

fn walk(target: &Target, wire: &[WireEdge]) -> KernelResult<Vec<Traced>> {
    let periods = target.periods();
    let start = wire
        .iter()
        .position(|e| e.curve.is_some())
        .ok_or_else(|| unsupported("wire made of degenerate edges only"))?;
    let mut out: Vec<Traced> = Vec::with_capacity(wire.len());
    let mut pole: Option<&WireEdge> = None;
    let mut previous = &wire[start];
    for offset in 0..wire.len() {
        let item = &wire[(start + offset) % wire.len()];
        let Some(curve) = item.curve.as_deref() else {
            if pole.replace(item).is_some() {
                return Err(unsupported("consecutive degenerate edges"));
            }
            continue;
        };
        let mut next = traced(target, item, curve)?;
        if let Some(last) = out.last() {
            let from = last.ends[1];
            let at = next.ends[0];
            let mut by = [0.0; 2];
            for d in 0..2 {
                let Some(period) = periods[d] else { continue };
                let goal = match pole {
                    Some(p) if d == 0 => from[0] + pole_step(direction(p), from[0], at[0], period),
                    // A pole without an edge: an outer wire runs counter-clockwise,
                    // so U falls at the top of the domain and rises at the bottom.
                    None if d == 0 && singular(target, from, previous.tolerance) => {
                        let rising = from[1] > last.ends[0][1];
                        let sign = if rising { -1.0 } else { 1.0 };
                        from[0] + pole_step(sign, from[0], at[0], period)
                    }
                    _ => from[d],
                };
                by[d] = ((goal - at[d]) / period).round() * period;
            }
            next.translate(by);
            match pole.take() {
                Some(p) => out.push(pole_edge(p, from, next.ends[0])?),
                None => out.extend(joint(target, previous, from, next.ends[0])?),
            }
        }
        out.push(next);
        previous = item;
    }
    let (Some(first), Some(last)) = (out.first(), out.last()) else {
        return Err(unsupported("empty wire"));
    };
    let (from, to) = (last.ends[1], first.ends[0]);
    match pole {
        Some(p) => {
            if let Some(period) = periods[0] {
                let step = pole_step(direction(p), from[0], to[0], period);
                if (from[0] + step - to[0]).abs() > 1e-6 {
                    return Err(unsupported("wire does not close across a pole"));
                }
            }
            out.push(pole_edge(p, from, to)?);
        }
        None => out.extend(joint(target, previous, from, to)?),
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

/// Twice the signed area of a closed UV polygon.
pub(super) fn signed_area(points: &[[f64; 2]]) -> f64 {
    let Some(&[x0, y0]) = points.first() else {
        return 0.0;
    };
    (0..points.len())
        .map(|i| {
            let (p, q) = (points[i], points[(i + 1) % points.len()]);
            (p[0] - x0) * (q[1] - y0) - (q[0] - x0) * (p[1] - y0)
        })
        .sum()
}

/// OCCT bounds a face by a counter-clockwise outer wire and clockwise holes.
/// The kernel does not fix hole winding, so it is normalised here.
fn wind(wire: &mut [Traced], outer: bool) {
    let points: Vec<[f64; 2]> = wire
        .iter()
        .flat_map(|t| {
            let p = &t.placed;
            (0..16).map(move |i| {
                let s = f64::from(i) / 16.0;
                let s = if p.forward { s } else { 1.0 - s };
                p.pcurve.point(p.first + (p.last - p.first) * s)
            })
        })
        .collect();
    let area = signed_area(&points);
    if (outer && area < 0.0) || (!outer && area > 0.0) {
        wire.reverse();
        for t in wire {
            t.placed.forward = !t.placed.forward;
            t.ends.reverse();
        }
    }
}

/// P-curves for every wire of a face, in wire order; the first wire is the outer one.
pub(super) fn place(target: &Target, wires: &[Vec<WireEdge>]) -> KernelResult<Vec<Vec<Placed>>> {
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
        wind(&mut traced, out.is_empty());
        outer.get_or_insert_with(|| extent(&traced));
        out.push(traced.into_iter().map(|t| t.placed).collect());
    }
    Ok(out)
}
