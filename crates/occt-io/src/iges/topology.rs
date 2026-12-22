//! Loops of exact curves as wires, and faces whose wires bound their surface.

use std::collections::HashMap;
use std::sync::Arc;

use occt_core::{
    CurveDescriptor, DescriptorSurface, KernelError, KernelResult, ParamRange, Surface,
    SurfaceDescriptor, TrimDomain, UvRange,
};
use occt_math::Point3;
use occt_topo::{BRepStore, Edge, Face, FaceId, Orientation, Oriented, VertexId, Wire, WireId};

use super::curve::Geo;
use super::parse::bad;
use super::surface::{Shape, Surf};
use crate::imported::ImportedSurface;
use crate::trim_uv::{Loop, Samples, Segment, face_loops, trimmed_view};

#[derive(Debug, Clone, Copy)]
pub(super) struct Tolerances {
    /// Largest gap between consecutive curves of one loop.
    pub weld: f64,
    /// Largest gap closed between faces.
    pub sew: f64,
}

/// Where the direction of the loops and the sense of the face come from.
#[derive(Debug, Clone, Copy)]
pub(super) enum Orient {
    /// Read the loop directions off the parameter plane; the first loop is the
    /// outer one, or else the largest.
    Parameters { outer_first: bool },
    /// The loops run counterclockwise about the IGES surface normal and the
    /// face normal agrees with it, or not.
    Given { agrees: bool },
}

pub(super) fn add_edge(
    store: &mut BRepStore,
    geo: &Geo,
    start: VertexId,
    end: VertexId,
) -> KernelResult<occt_topo::EdgeId> {
    let (curve, range) = geo.curve()?;
    let gap = curve
        .point(range.start)
        .distance(store.vertex(start)?.point)
        .max(curve.point(range.end).distance(store.vertex(end)?.point));
    Ok(store.add_edge(Edge {
        start,
        end,
        curve: Some(curve),
        range,
        tolerance: gap.max(1e-7),
        is_degenerated: false,
    }))
}

/// A closed wire through curve pieces given head to tail; `None` if they are all
/// too short to matter.
pub(super) fn loop_wire(
    store: &mut BRepStore,
    pieces: &[Geo],
    tol: f64,
) -> KernelResult<Option<WireId>> {
    let mut kept = Vec::with_capacity(pieces.len());
    for geo in pieces {
        if !geo.is_point(tol)? {
            kept.push((geo, geo.start()?, geo.end()?));
        }
    }
    let Some(&(_, origin, _)) = kept.first() else {
        return Ok(None);
    };
    let gap = |a: Point3, b: Point3| {
        let d = a.distance(b);
        (d <= tol)
            .then_some(())
            .ok_or_else(|| bad(format!("boundary loop has a gap of {d:.3e} mm")))
    };
    let first = store.add_vertex(origin, 1e-7);
    let mut at = first;
    let mut edges = Vec::with_capacity(kept.len());
    for (i, &(geo, start, end)) in kept.iter().enumerate() {
        gap(store.vertex(at)?.point, start)?;
        let next = if i + 1 == kept.len() {
            gap(end, origin)?;
            first
        } else {
            store.add_vertex(end, 1e-7)
        };
        edges.push(Oriented::forward(add_edge(store, geo, at, next)?));
        at = next;
    }
    Ok(Some(store.add_wire(Wire::new(edges, true))))
}

fn reverse_wire(store: &mut BRepStore, wire: WireId) -> KernelResult<WireId> {
    let edges = store
        .wire(wire)?
        .edges
        .iter()
        .rev()
        .map(|e| e.flipped())
        .collect();
    Ok(store.add_wire(Wire::new(edges, true)))
}

/// Parameter samples of the edges of `wire`, dense enough to follow them in the
/// parameter plane.
fn sample(store: &BRepStore, wire: WireId, into: &mut Samples) -> KernelResult<()> {
    for oriented in &store.wire(wire)?.edges {
        let edge = store.edge(oriented.id)?;
        let Some(curve) = &edge.curve else { continue };
        if into.contains_key(&oriented.id) {
            continue;
        }
        let pieces = match curve.descriptor() {
            Some(CurveDescriptor::Line { .. }) => 4,
            Some(_) => 16,
            None => curve
                .nurbs_curve_data()
                .map_or(16, |d| (4 * d.control_points.len()).clamp(16, 512)),
        };
        let params = (0..=pieces)
            .map(|i| edge.range.lerp(f64::from(i as u32) / pieces as f64))
            .collect();
        into.insert(oriented.id, params);
    }
    Ok(())
}

fn loops_of(
    store: &BRepStore,
    wire: WireId,
    surface: &Arc<dyn Surface>,
    trim: &TrimDomain,
    samples: &Samples,
) -> KernelResult<Option<Loop>> {
    let face = Face {
        surface: surface.clone(),
        outer_wire: wire,
        inner_wires: Vec::new(),
        orientation: Orientation::Forward,
        tolerance: 1e-7,
    };
    Ok(face_loops(store, &face, surface.as_ref(), trim, samples)?.pop())
}

fn area(found: &Loop) -> f64 {
    let (Some(first), Some(last)) = (found.segments.first(), found.segments.last()) else {
        return 0.0;
    };
    let cross = |a: [f64; 2], b: [f64; 2]| 0.5 * (a[0] * b[1] - a[1] * b[0]);
    let closing = cross(last.ends().1, first.ends().0);
    found
        .segments
        .iter()
        .map(|s| {
            let (a, b) = s.ends();
            cross(a, b)
        })
        .sum::<f64>()
        + closing
}

fn mean(found: &Loop, axis: usize) -> f64 {
    let sum: f64 = found.segments.iter().map(|s| s.ends().0[axis]).sum();
    sum / found.segments.len().max(1) as f64
}

/// Turns every loop so that the material lies on its left about the surface normal.
fn orient_loops(
    store: &mut BRepStore,
    wires: &mut [WireId],
    surface: &Arc<dyn Surface>,
    trim: &TrimDomain,
    samples: &Samples,
    outer_first: bool,
) -> KernelResult<()> {
    let mut measured = Vec::with_capacity(wires.len());
    for &wire in wires.iter() {
        measured.push(loops_of(store, wire, surface, trim, samples)?);
    }
    let flat = |l: &Loop| l.winding == [0, 0];
    let winding = measured.iter().flatten().any(|l| !flat(l));
    let outer = if winding {
        None
    } else if outer_first {
        Some(0)
    } else {
        let size = |i: &usize| measured[*i].as_ref().map_or(0.0, |l| area(l).abs());
        (0..wires.len()).max_by(|a, b| size(a).total_cmp(&size(b)))
    };
    let mut around = Vec::new();
    for (i, found) in measured.iter().enumerate() {
        let Some(found) = found else { continue };
        let wanted = if outer == Some(i) { 1.0 } else { -1.0 };
        if flat(found) && area(found) * wanted > 0.0 {
            continue;
        }
        // Passing a pole the wrong way round can look like a winding loop.
        let back = reverse_wire(store, wires[i])?;
        match loops_of(store, back, surface, trim, samples)? {
            Some(other) if flat(&other) && (area(&other) * wanted > 0.0 || !flat(found)) => {
                wires[i] = back;
            }
            _ if flat(found) => {}
            _ => around.push(i),
        }
    }
    // Two loops around a period bound a band: the lower one runs towards larger
    // parameters in u, towards smaller ones in v.
    if let [a, b] = around[..] {
        if let (Some(la), Some(lb)) = (&measured[a], &measured[b]) {
            let axis = usize::from(la.winding[0] == 0);
            let lower_sign = if axis == 0 { 1 } else { -1 };
            let across = 1 - axis;
            let a_lower = mean(la, across) < mean(lb, across);
            for (i, found, lower) in [(a, la, a_lower), (b, lb, !a_lower)] {
                let wanted = if lower { lower_sign } else { -lower_sign };
                if found.winding[axis].signum() != wanted {
                    wires[i] = reverse_wire(store, wires[i])?;
                }
            }
        }
    }
    Ok(())
}

/// Which wires of an existing face (outer first) run clockwise about its surface
/// normal. Faces that cannot be measured report none.
pub(super) fn clockwise_loops(store: &BRepStore, face: &Face) -> Vec<bool> {
    measure_clockwise(store, face).unwrap_or_default()
}

/// Copies wires given as `(edge, orientation)` lists into a new store, with their
/// samples.
fn copy_wires(
    store: &BRepStore,
    source: &[Vec<Oriented<Edge>>],
) -> KernelResult<(BRepStore, Vec<WireId>, Samples)> {
    let mut scratch = BRepStore::new();
    let mut vertices: HashMap<VertexId, VertexId> = HashMap::new();
    let mut edges = HashMap::new();
    let mut wires = Vec::new();
    for wire in source {
        let mut oriented = Vec::new();
        for old in wire {
            let id = match edges.get(&old.id) {
                Some(&id) => id,
                None => {
                    let mut edge = store.edge(old.id)?.clone();
                    for end in [&mut edge.start, &mut edge.end] {
                        *end = match vertices.get(end) {
                            Some(&v) => v,
                            None => {
                                let vertex = store.vertex(*end)?;
                                let v = scratch.add_vertex(vertex.point, vertex.tolerance);
                                vertices.insert(*end, v);
                                v
                            }
                        };
                    }
                    let id = scratch.add_edge(edge);
                    edges.insert(old.id, id);
                    id
                }
            };
            oriented.push(Oriented::new(id, old.orientation));
        }
        wires.push(scratch.add_wire(Wire::new(oriented, true)));
    }
    let mut samples = HashMap::new();
    for &wire in &wires {
        sample(&scratch, wire, &mut samples)?;
    }
    Ok((scratch, wires, samples))
}

/// The trimmed view of a face that already exists.
fn view_of(face: &Face) -> KernelResult<(Arc<dyn Surface>, TrimDomain)> {
    Ok(match trimmed_view(face) {
        Ok(found) => found,
        Err(_) => {
            let data = face
                .surface
                .nurbs_surface_data()
                .ok_or_else(|| bad("face cannot be measured"))?;
            let (_, trim) = Shape::Spline(data).build(1.0)?;
            let surface: Arc<dyn Surface> =
                Arc::new(ImportedSurface::new(face.surface.clone(), trim));
            (surface, trim)
        }
    })
}

fn measure_clockwise(store: &BRepStore, face: &Face) -> KernelResult<Vec<bool>> {
    // The orientation pass rewrites wires, so it works on a copy.
    let source = std::iter::once(face.outer_wire)
        .chain(face.inner_wires.iter().copied())
        .map(|w| Ok(store.wire(w)?.edges.clone()))
        .collect::<KernelResult<Vec<_>>>()?;
    let (mut scratch, mut wires, samples) = copy_wires(store, &source)?;
    let (surface, trim) = view_of(face)?;
    let before = wires.clone();
    orient_loops(&mut scratch, &mut wires, &surface, &trim, &samples, true)?;
    Ok(before.iter().zip(&wires).map(|(a, b)| a != b).collect())
}

/// One straight piece of a loop in the parameter plane: the edge it follows, or
/// none along a pole.
#[derive(Debug, Clone, Copy)]
pub(super) struct PCurve {
    /// Position in the loop's edge list; for a pole, of the edge leaving it.
    pub edge: usize,
    pub pole: bool,
    pub from: [f64; 2],
    pub to: [f64; 2],
}

/// Parameter curves of loops whose edges are all isoparametric lines, else `None`.
pub(super) fn parameter_lines(
    store: &BRepStore,
    face: &Face,
    loops: &[Vec<Oriented<Edge>>],
) -> Option<Vec<Vec<PCurve>>> {
    let (scratch, wires, samples) = copy_wires(store, loops).ok()?;
    let (surface, trim) = view_of(face).ok()?;
    let mut out = Vec::with_capacity(loops.len());
    for (wire, source) in wires.into_iter().zip(loops) {
        let found = loops_of(&scratch, wire, &surface, &trim, &samples).ok()??;
        let used: Vec<usize> = (0..source.len())
            .filter(|&i| {
                store
                    .edge(source[i].id)
                    .is_ok_and(|e| !e.is_degenerated && e.curve.is_some())
            })
            .collect();
        let mut pieces: Vec<PCurve> = Vec::new();
        let (mut next, mut current) = (0, None);
        for segment in &found.segments {
            let (a, b) = segment.ends();
            match *segment {
                Segment::Pole { .. } => {
                    let edge = *used.get(next).or_else(|| used.first())?;
                    pieces.push(PCurve {
                        edge,
                        pole: true,
                        from: a,
                        to: b,
                    });
                    current = None;
                }
                Segment::Edge { edge, .. } => {
                    if current == Some(edge) {
                        let last = pieces.last_mut()?;
                        last.to = b;
                        // Every sample must stay on the line through the ends.
                        let same = |axis: usize| (b[axis] - last.from[axis]).abs() <= 1e-7;
                        if !(same(0) || same(1)) {
                            return None;
                        }
                    } else {
                        if (a[0] - b[0]).abs() > 1e-7 && (a[1] - b[1]).abs() > 1e-7 {
                            return None;
                        }
                        pieces.push(PCurve {
                            edge: *used.get(next)?,
                            pole: false,
                            from: a,
                            to: b,
                        });
                        next += 1;
                        current = Some(edge);
                    }
                }
            }
        }
        if next != used.len() {
            return None;
        }
        out.push(pieces);
    }
    Some(out)
}

/// The parameter rectangle the loops cover, for analytic faces.
fn covered(loops: &[Loop], trim: &TrimDomain) -> UvRange {
    let mut lo = [f64::INFINITY; 2];
    let mut hi = [f64::NEG_INFINITY; 2];
    let mut winds = [0i32; 2];
    let mut around = [false; 2];
    for found in loops {
        for axis in 0..2 {
            winds[axis] += found.winding[axis];
            around[axis] |= found.winding[axis] != 0;
        }
        for segment in &found.segments {
            let (a, b) = segment.ends();
            for p in [a, b] {
                for axis in 0..2 {
                    lo[axis] = lo[axis].min(p[axis]);
                    hi[axis] = hi[axis].max(p[axis]);
                }
            }
        }
    }
    let natural = [trim.natural.u, trim.natural.v];
    let period = [trim.u_period, trim.v_period];
    let range = |axis: usize| {
        let (mut a, mut b) = (lo[axis], hi[axis]);
        if a.is_nan() || b.is_nan() || a > b {
            return natural[axis];
        }
        if let Some(p) = period[axis] {
            if around[axis] || b - a >= p - 1e-9 {
                b = a + p;
                if around[axis] {
                    (a, b) = (natural[axis].start, natural[axis].start + p);
                }
            }
        }
        if axis == 1 {
            // A single winding loop closes over the pole it faces.
            match winds[0].signum() {
                1 => b = b.max(trim.upper_pole.unwrap_or(b)),
                -1 => a = a.min(trim.lower_pole.unwrap_or(a)),
                _ => {}
            }
        }
        ParamRange {
            start: a,
            end: b.max(a + 1e-9),
        }
    };
    UvRange::new(range(0), range(1))
}

/// A bound on the parameters of the unbounded directions of an analytic surface.
fn extent(store: &BRepStore, shape: &Shape, wires: &[WireId]) -> KernelResult<f64> {
    let Shape::Analytic(desc) = shape else {
        return Ok(1.0);
    };
    let (origin, slant) = match *desc {
        SurfaceDescriptor::Plane { frame }
        | SurfaceDescriptor::Cylinder { frame, .. }
        | SurfaceDescriptor::Sphere { frame, .. }
        | SurfaceDescriptor::Torus { frame, .. } => (frame.origin, 1.0),
        SurfaceDescriptor::Cone {
            frame, semi_angle, ..
        } => (frame.origin, semi_angle.cos().abs().max(1e-6)),
        _ => (Point3::ORIGIN, 1.0),
    };
    let mut reach: f64 = 1.0;
    for &wire in wires {
        for oriented in &store.wire(wire)?.edges {
            let edge = store.edge(oriented.id)?;
            let Some(curve) = &edge.curve else { continue };
            for i in 0..=4 {
                let p = curve.point(edge.range.lerp(f64::from(i) / 4.0));
                reach = reach.max(p.distance(origin));
            }
        }
    }
    Ok((4.0 * reach / slant).min(1e12))
}

/// Builds the face of `surf` bounded by `wires`.
pub(super) fn add_face(
    store: &mut BRepStore,
    surf: &Surf,
    mut wires: Vec<WireId>,
    orient: Orient,
    tol: Tolerances,
) -> KernelResult<FaceId> {
    let extent = extent(store, &surf.shape, &wires)?;
    let (inner, trim) = surf.shape.build(extent)?;
    let surface: Arc<dyn Surface> = Arc::new(ImportedSurface::new(inner.clone(), trim));
    let mut samples = HashMap::new();
    for &wire in &wires {
        sample(store, wire, &mut samples)?;
    }
    let sense = match orient {
        Orient::Parameters { outer_first } => {
            orient_loops(store, &mut wires, &surface, &trim, &samples, outer_first)?;
            !surf.reversed
        }
        Orient::Given { agrees } => {
            if surf.reversed {
                for wire in &mut wires {
                    *wire = reverse_wire(store, *wire)?;
                }
            }
            agrees != surf.reversed
        }
    };
    let surface = match surf.shape {
        // Tight domains let the structured tessellator treat analytic faces.
        Shape::Analytic(desc) => {
            let mut loops = Vec::new();
            for &wire in &wires {
                loops.extend(loops_of(store, wire, &surface, &trim, &samples)?);
            }
            let domain = covered(&loops, &trim);
            let tight: Arc<dyn Surface> = Arc::new(DescriptorSurface::new(desc, domain));
            Arc::new(ImportedSurface::new(tight, trim)) as Arc<dyn Surface>
        }
        _ => surface,
    };
    let outer_wire = match wires.first() {
        Some(&wire) => wire,
        None if trim.u_period.is_some() => store.add_wire(Wire::new(Vec::new(), true)),
        None => {
            return Err(KernelError::InvalidTopology {
                detail: "IGES face on an open surface has no boundary".into(),
            });
        }
    };
    Ok(store.add_face(Face {
        surface,
        outer_wire,
        inner_wires: wires.into_iter().skip(1).collect(),
        orientation: if sense {
            Orientation::Forward
        } else {
            Orientation::Reversed
        },
        tolerance: tol.sew,
    }))
}
