//! Face wires unwrapped into continuous surface parameter space.

use std::collections::HashMap;
use std::sync::Arc;

use occt_core::{KernelError, KernelResult, Surface, SurfaceDescriptor, TrimDomain};
use occt_math::{Point3, Vec3};
use occt_topo::{BRepStore, EdgeId, Face, Orientation, WireId};

use crate::imported::{ImportedSurface, descriptor_domain};

pub(crate) type Uv = [f64; 2];

/// Edge sample parameters, ascending from the edge's start to its end.
pub(crate) type Samples = HashMap<EdgeId, Vec<f64>>;

#[derive(Debug, Clone, Copy)]
pub(crate) enum Segment {
    /// Part of an edge from sample `from` to sample `to`.
    Edge {
        edge: EdgeId,
        from: usize,
        to: usize,
        uv0: Uv,
        uv1: Uv,
        /// What moves the two ends onto the pole a slightly displaced edge
        /// misses; zero elsewhere. Blended linearly along the segment.
        pulls: [Vec3; 2],
    },
    /// Passage along a collapsed boundary, where all `u` give one point.
    Pole { uv0: Uv, uv1: Uv },
}

impl Segment {
    pub fn ends(&self) -> (Uv, Uv) {
        match *self {
            Self::Edge { uv0, uv1, .. } | Self::Pole { uv0, uv1 } => (uv0, uv1),
        }
    }
}

#[derive(Debug)]
pub(crate) struct Loop {
    pub segments: Vec<Segment>,
    /// Periods travelled in `u` and `v` before returning to the start point.
    pub winding: [i32; 2],
}

pub(crate) fn unsupported(detail: impl Into<String>) -> KernelError {
    KernelError::UnsupportedOperation {
        detail: detail.into(),
    }
}

/// The face's surface with its whole-surface parameter facts, wrapping analytic and
/// spline surfaces that did not come from an import.
pub(crate) fn trimmed_view(face: &Face) -> KernelResult<(Arc<dyn Surface>, TrimDomain)> {
    if let Some(trim) = face.surface.trim_domain() {
        return Ok((face.surface.clone(), trim));
    }
    let trim = match face.surface.descriptor() {
        Some(desc @ SurfaceDescriptor::Torus { .. }) => descriptor_domain(desc, 1.0),
        Some(desc) => {
            let domain = face.surface.domain();
            let extent = [domain.u.start, domain.u.end, domain.v.start, domain.v.end]
                .iter()
                .fold(1.0_f64, |a, x| a.max(x.abs()));
            descriptor_domain(desc, 4.0 * extent)
        }
        None if face.surface.nurbs_surface_data().is_some() => {
            crate::imported::spline_domain(face.surface.as_ref())
        }
        None => {
            return Err(unsupported(
                "trimmed meshing needs an analytic or imported surface",
            ));
        }
    };
    Ok((
        Arc::new(ImportedSurface::new(face.surface.clone(), trim)),
        trim,
    ))
}

pub(crate) fn invert(surface: &dyn Surface, p: Point3, hint: Option<Uv>) -> KernelResult<Uv> {
    surface
        .parameters_of(p, hint.map(|h| (h[0], h[1])))
        .filter(|(u, v)| u.is_finite() && v.is_finite())
        .map(|(u, v)| [u, v])
        .ok_or_else(|| unsupported("point could not be mapped to surface parameters"))
}

/// Moves `value` by whole periods next to `reference`.
pub(crate) fn near(value: f64, reference: f64, period: Option<f64>) -> f64 {
    period.map_or(value, |p| value + p * ((reference - value) / p).round())
}

/// Distance within which a point is on a pole.
const POLE_REACH: f64 = 1e-6;

/// The collapsed boundary `p` lies on, as its `v` value and whether it is the upper one.
fn pole_at(surface: &dyn Surface, trim: &TrimDomain, p: Point3, reach: f64) -> Option<(f64, bool)> {
    [(trim.lower_pole, false), (trim.upper_pole, true)]
        .into_iter()
        .find_map(|(pole, upper)| {
            let v = pole?;
            (surface.point(trim.natural.u.start, v).distance(p) <= reach).then_some((v, upper))
        })
}

/// `u` travel along a pole: the face lies left of the loop, so the loop runs
/// towards smaller `u` on the upper boundary and larger `u` on the lower one.
fn pole_travel(from: f64, to: f64, upper: bool, period: Option<f64>) -> f64 {
    let Some(period) = period else {
        return to - from;
    };
    let tiny = 1e-7 * period;
    let mut turn = (to - from).rem_euclid(period);
    if turn <= tiny || turn >= period - tiny {
        turn = 0.0;
    }
    if upper {
        turn - period
    } else if turn == 0.0 {
        period
    } else {
        turn
    }
}

/// How near to a pole the end of an edge of this face means the pole itself.
/// The edges of repaired or tolerant faces lie off their surface, so they miss
/// its poles by as much, where `u` turns within that distance.
fn pole_reach(
    store: &BRepStore,
    face: &Face,
    surface: &dyn Surface,
    trim: &TrimDomain,
    samples: &Samples,
) -> KernelResult<f64> {
    let mut miss: f64 = 0.0;
    if trim.lower_pole.is_none() && trim.upper_pole.is_none() {
        return Ok(POLE_REACH);
    }
    for wire in std::iter::once(face.outer_wire).chain(face.inner_wires.iter().copied()) {
        for oriented in &store.wire(wire)?.edges {
            let edge = store.edge(oriented.id)?;
            let (Some(curve), Some(params)) = (&edge.curve, samples.get(&oriented.id)) else {
                continue;
            };
            for &t in params {
                let p = curve.point(t);
                let uv = invert(surface, p, None)?;
                miss = miss.max(surface.point(uv[0], uv[1]).distance(p));
            }
        }
    }
    Ok((4.0 * miss).clamp(POLE_REACH, 0.1))
}

struct Run {
    segments: Vec<Segment>,
    first_pole: Option<(f64, bool)>,
    last: Option<Uv>,
}

fn append_edge(
    run: &mut Run,
    store: &BRepStore,
    surface: &dyn Surface,
    trim: &TrimDomain,
    samples: &Samples,
    (edge_id, orientation): (EdgeId, Orientation),
    reach: f64,
) -> KernelResult<()> {
    let edge = store.edge(edge_id)?;
    let curve = edge
        .curve
        .as_ref()
        .ok_or_else(|| unsupported("face edge without a 3D curve"))?;
    let params = samples
        .get(&edge_id)
        .filter(|p| p.len() >= 3)
        .ok_or_else(|| unsupported("edge was not sampled"))?;
    let mut order: Vec<usize> = (0..params.len()).collect();
    if orientation == Orientation::Reversed {
        order.reverse();
    }
    let points: Vec<Point3> = order.iter().map(|&k| curve.point(params[k])).collect();
    let n = points.len();
    let poles: Vec<Option<(f64, bool)>> = (0..n)
        .map(|i| {
            let reach = if i == 0 || i == n - 1 {
                reach
            } else {
                POLE_REACH
            };
            pole_at(surface, trim, points[i], reach)
        })
        .collect();
    let pull = |i: usize| match poles[i] {
        Some((v, _)) => surface.point(trim.natural.u.start, v) - points[i],
        _ => Vec3::ZERO,
    };

    // Unwrap from the middle outwards so seam samples follow their neighbours.
    let mut uv = vec![[f64::NAN; 2]; n];
    let middle = n / 2;
    let unwrap = |raw: Uv, reference: Uv| {
        [
            near(raw[0], reference[0], trim.u_period),
            near(raw[1], reference[1], trim.v_period),
        ]
    };
    let at = |i: usize, reference: Option<Uv>| -> KernelResult<Uv> {
        let raw = invert(surface, points[i], reference)?;
        Ok(reference.map_or(raw, |r| unwrap(raw, r)))
    };
    let start = run.last;
    uv[middle] = at(middle, None)?;
    for i in middle + 1..n {
        uv[i] = at(i, Some(uv[i - 1]))?;
    }
    for i in (0..middle).rev() {
        uv[i] = at(i, Some(uv[i + 1]))?;
    }
    for i in 0..n {
        if let Some((v, _)) = poles[i] {
            let neighbour = if i == 0 { 1 } else { i - 1 };
            uv[i] = [uv[neighbour][0], v];
        }
    }
    // Continue from the previous edge, inserting the passage along a pole.
    if let Some(last) = start {
        let mut shift = [0.0, 0.0];
        shift[1] = near(uv[0][1], last[1], trim.v_period) - uv[0][1];
        if let Some((_, upper)) = poles[0] {
            let travel = pole_travel(last[0], uv[0][0], upper, trim.u_period);
            shift[0] = last[0] + travel - uv[0][0];
        } else {
            shift[0] = near(uv[0][0], last[0], trim.u_period) - uv[0][0];
        }
        for value in &mut uv {
            value[0] += shift[0];
            value[1] += shift[1];
        }
        if poles[0].is_some() && (uv[0][0] - last[0]).abs() > 1e-9 {
            run.segments.push(Segment::Pole {
                uv0: last,
                uv1: uv[0],
            });
        }
    } else {
        run.first_pole = poles[0];
    }
    for i in 0..n - 1 {
        run.segments.push(Segment::Edge {
            edge: edge_id,
            from: order[i],
            to: order[i + 1],
            uv0: uv[i],
            uv1: uv[i + 1],
            pulls: [pull(i), pull(i + 1)],
        });
    }
    run.last = Some(uv[n - 1]);
    Ok(())
}

fn wire_loop(
    store: &BRepStore,
    surface: &dyn Surface,
    trim: &TrimDomain,
    wire: WireId,
    samples: &Samples,
    reach: f64,
) -> KernelResult<Option<Loop>> {
    let mut run = Run {
        segments: Vec::new(),
        first_pole: None,
        last: None,
    };
    for oriented in &store.wire(wire)?.edges {
        if !store.edge(oriented.id)?.is_degenerated {
            let edge = (oriented.id, oriented.orientation);
            append_edge(&mut run, store, surface, trim, samples, edge, reach)?;
        }
    }
    let (Some(first), Some(mut last)) = (run.segments.first().map(|s| s.ends().0), run.last) else {
        return Ok(None);
    };
    if let Some((_, upper)) = run.first_pole {
        let travel = pole_travel(last[0], first[0], upper, trim.u_period);
        if travel.abs() > 1e-9 {
            let end = [last[0] + travel, last[1]];
            run.segments.push(Segment::Pole {
                uv0: last,
                uv1: end,
            });
            last = end;
        }
    }
    let turns = |delta: f64, period: Option<f64>| period.map_or(0, |p| (delta / p).round() as i32);
    let winding = [
        turns(last[0] - first[0], trim.u_period),
        turns(last[1] - first[1], trim.v_period),
    ];
    Ok(Some(Loop {
        segments: run.segments,
        winding,
    }))
}

/// All wires of a face that have edges, in surface parameter space.
pub(crate) fn face_loops(
    store: &BRepStore,
    face: &Face,
    surface: &dyn Surface,
    trim: &TrimDomain,
    samples: &Samples,
) -> KernelResult<Vec<Loop>> {
    let reach = pole_reach(store, face, surface, trim, samples)?;
    let mut loops = Vec::new();
    for wire in std::iter::once(face.outer_wire).chain(face.inner_wires.iter().copied()) {
        if let Some(found) = wire_loop(store, surface, trim, wire, samples, reach)? {
            loops.push(found);
        }
    }
    Ok(loops)
}
