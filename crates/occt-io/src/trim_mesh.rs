//! Watertight meshing of faces bounded by arbitrary loops. Every edge is sampled once
//! and shared by its faces; each face is triangulated in its own parameter space.

use std::collections::HashMap;

use occt_core::{
    CurveDescriptor, KernelResult, Surface, SurfaceDescriptor, TessellationParams, TriangleMesh,
    TrimDomain,
};
use occt_math::{Point3, Vec3};
use occt_topo::{BRepStore, EdgeId, Face, Orientation, Oriented, ShellId, SolidId};

use crate::trim_layout::{Ring, layout};
use crate::trim_uv::{Loop, Samples, Segment, Uv, face_loops, trimmed_view, unsupported};

const MAX_STEPS: usize = 256;
const MAX_INTERIOR: usize = 20_000;

/// Sample parameters and shared positions of every edge.
#[derive(Default)]
struct Edges {
    params: Samples,
    points: HashMap<EdgeId, Vec<Point3>>,
}

fn midpoint(a: Point3, b: Point3) -> Point3 {
    a + (b - a) * 0.5
}

fn angle(a: Vec3, b: Vec3) -> f64 {
    let scale = a.norm() * b.norm();
    if scale > 1e-20 {
        (a.dot(b) / scale).clamp(-1.0, 1.0).acos()
    } else {
        0.0
    }
}

fn sample_edge(
    store: &BRepStore,
    id: EdgeId,
    params: TessellationParams,
    into: &mut Edges,
) -> KernelResult<()> {
    let edge = store.edge(id)?;
    let Some(curve) = edge.curve.as_ref().filter(|_| !edge.is_degenerated) else {
        return Ok(());
    };
    if into.params.contains_key(&id) {
        return Ok(());
    }
    let straight = matches!(curve.descriptor(), Some(CurveDescriptor::Line { .. }));
    let spans = curve.nurbs_curve_data().map_or(1, |d| {
        d.control_points.len().saturating_sub(d.degree).clamp(1, 64)
    });
    let base = if straight {
        4
    } else {
        (4 * spans)
            .max(16)
            .max(params.min_subdivisions.min(MAX_STEPS))
    };
    let depth_limit = (params.max_subdivisions / base).max(1).ilog2().min(8);
    let range = edge.range;
    let mut out = vec![range.start];
    for i in 0..base {
        let a = range.lerp(i as f64 / base as f64);
        let b = range.lerp((i + 1) as f64 / base as f64);
        let mut stack = vec![(a, b, 0u32)];
        while let Some((a, b, depth)) = stack.pop() {
            let mid = 0.5 * (a + b);
            let (p, q, m) = (curve.point(a), curve.point(b), curve.point(mid));
            let coarse = !straight
                && depth < depth_limit
                && out.len() < 4096
                && (m.distance(midpoint(p, q)) > params.linear_deflection
                    || angle(curve.d1(a), curve.d1(b)) > params.angular_deflection);
            if coarse {
                stack.push((mid, b, depth + 1));
                stack.push((a, mid, depth + 1));
            } else {
                out.push(b);
            }
        }
    }
    let mut points: Vec<Point3> = out.iter().map(|&t| curve.point(t)).collect();
    points[0] = store.vertex(edge.start)?.point;
    let last = points.len() - 1;
    points[last] = store.vertex(edge.end)?.point;
    into.points.insert(id, points);
    into.params.insert(id, out);
    Ok(())
}

/// Parameter step along `axis` that keeps isoparametric chords within tolerance.
pub(crate) fn surface_step(
    surface: &dyn Surface,
    axis: usize,
    (lo, hi): (Uv, Uv),
    params: TessellationParams,
) -> f64 {
    let span = hi[axis] - lo[axis];
    let other = 1 - axis;
    let at = |s: f64, t: f64| {
        let mut uv = [0.0; 2];
        uv[axis] = s;
        uv[other] = t;
        (surface.point(uv[0], uv[1]), surface.d1(uv[0], uv[1]))
    };
    let mut steps = 1;
    while steps < MAX_STEPS.min(params.max_subdivisions.max(4)) {
        let h = span / steps as f64;
        let fine = [0.17, 0.5, 0.83].iter().all(|&f| {
            let t = lo[other] + (hi[other] - lo[other]) * f;
            (0..steps).all(|i| {
                let s = lo[axis] + h * i as f64;
                let (p, dp) = at(s, t);
                let (q, dq) = at(s + h, t);
                let (m, _) = at(s + 0.5 * h, t);
                let normal = |d: (Vec3, Vec3)| d.0.cross(d.1);
                m.distance(midpoint(p, q)) <= params.linear_deflection
                    && angle(normal(dp), normal(dq)) <= params.angular_deflection
            })
        });
        if fine {
            break;
        }
        steps *= 2;
    }
    span / steps as f64
}

/// Converts wire loops into point rings carrying shared 3D positions.
fn rings(
    loops: &[Loop],
    edges: &Edges,
    surface: &dyn Surface,
    pole_step: f64,
) -> Vec<(Ring, [i32; 2])> {
    loops
        .iter()
        .map(|found| {
            let mut ring = Vec::with_capacity(found.segments.len());
            for (index, segment) in found.segments.iter().enumerate() {
                match *segment {
                    Segment::Edge {
                        edge, from, uv0, ..
                    } => ring.push((uv0, edges.points[&edge][from])),
                    Segment::Pole { uv0, uv1 } => {
                        // The shared vertex position, not a rounded re-evaluation.
                        let after = found.segments.iter().cycle().skip(index + 1);
                        let point = after
                            .take(found.segments.len())
                            .find_map(|s| match *s {
                                Segment::Edge { edge, from, .. } => Some(edges.points[&edge][from]),
                                Segment::Pole { .. } => None,
                            })
                            .unwrap_or_else(|| surface.point(uv0[0], uv0[1]));
                        let pieces = ((uv1[0] - uv0[0]).abs() / pole_step)
                            .ceil()
                            .clamp(1.0, MAX_STEPS as f64)
                            as usize;
                        for i in 0..pieces {
                            let u = uv0[0] + (uv1[0] - uv0[0]) * i as f64 / pieces as f64;
                            ring.push(([u, uv0[1]], point));
                        }
                    }
                }
            }
            (ring, found.winding)
        })
        .collect()
}

fn bounds<'a>(points: impl Iterator<Item = &'a (Uv, Point3)>) -> (Uv, Uv) {
    let mut lo = [f64::INFINITY; 2];
    let mut hi = [f64::NEG_INFINITY; 2];
    for (uv, _) in points {
        for i in 0..2 {
            lo[i] = lo[i].min(uv[i]);
            hi[i] = hi[i].max(uv[i]);
        }
    }
    (lo, hi)
}

fn inside(rings: &[Ring], p: Uv) -> bool {
    let mut odd = false;
    for ring in rings {
        for i in 0..ring.len() {
            let (a, b) = (ring[i].0, ring[(i + 1) % ring.len()].0);
            if (a[1] > p[1]) != (b[1] > p[1])
                && p[0] < a[0] + (p[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0])
            {
                odd = !odd;
            }
        }
    }
    odd
}

fn distance_to_segment(p: Uv, a: Uv, b: Uv) -> f64 {
    let d = [b[0] - a[0], b[1] - a[1]];
    let length = d[0] * d[0] + d[1] * d[1];
    let t = if length > 0.0 {
        (((p[0] - a[0]) * d[0] + (p[1] - a[1]) * d[1]) / length).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (p[0] - a[0] - t * d[0]).hypot(p[1] - a[1] - t * d[1])
}

/// Interior points on a curvature-driven grid, kept away from the boundary.
fn interior(
    surface: &dyn Surface,
    polygon: &[Ring],
    scale: Uv,
    params: TessellationParams,
) -> Vec<Uv> {
    let (lo, hi) = bounds(polygon.iter().flatten());
    let mut step = [
        surface_step(surface, 0, (lo, hi), params),
        surface_step(surface, 1, (lo, hi), params),
    ];
    // Bounded cell aspect keeps triangles from reaching across curved regions.
    let size = [step[0] * scale[0], step[1] * scale[1]];
    for i in 0..2 {
        if size[i] > 8.0 * size[1 - i] {
            step[i] = 8.0 * size[1 - i] / scale[i];
        }
    }
    let count = |i: usize, step: Uv| (((hi[i] - lo[i]) / step[i]).ceil() as usize).clamp(1, 1024);
    while count(0, step) * count(1, step) > MAX_INTERIOR {
        step = [step[0] * 1.25, step[1] * 1.25];
    }
    let (nu, nv) = (count(0, step), count(1, step));
    let gap = 0.3 * (step[0] * scale[0]).min(step[1] * scale[1]);
    let scaled = |p: Uv| [p[0] * scale[0], p[1] * scale[1]];
    let mut out = Vec::new();
    for i in 1..nu {
        let u = lo[0] + (hi[0] - lo[0]) * i as f64 / nu as f64;
        for j in 1..nv {
            let v = lo[1] + (hi[1] - lo[1]) * j as f64 / nv as f64;
            let p = [u, v];
            if inside(polygon, p)
                && polygon.iter().all(|ring| {
                    (0..ring.len()).all(|k| {
                        let (a, b) = (ring[k].0, ring[(k + 1) % ring.len()].0);
                        distance_to_segment(scaled(p), scaled(a), scaled(b)) > gap
                    })
                })
            {
                out.push(p);
            }
        }
    }
    out
}

/// Mean metric lengths of the parameter directions over a region.
fn metric(surface: &dyn Surface, (lo, hi): (Uv, Uv)) -> Uv {
    let mut sum = [0.0; 2];
    for i in 0..3 {
        let u = lo[0] + (hi[0] - lo[0]) * (0.2 + 0.3 * f64::from(i));
        for j in 0..3 {
            let v = lo[1] + (hi[1] - lo[1]) * (0.2 + 0.3 * f64::from(j));
            let (du, dv) = surface.d1(u, v);
            sum[0] += du.norm() / 9.0;
            sum[1] += dv.norm() / 9.0;
        }
    }
    sum.map(|s| if s.is_finite() && s > 1e-9 { s } else { 1.0 })
}

fn face_mesh(
    store: &BRepStore,
    face: &Face,
    reversed: bool,
    edges: &Edges,
    params: TessellationParams,
    out: &mut TriangleMesh,
) -> KernelResult<()> {
    let (surface, trim) = trimmed_view(face)?;
    let surface = surface.as_ref();
    let loops = face_loops(store, face, surface, &trim, &edges.params)?;
    let pole_step = pole_step(surface, &trim, params);
    let found = rings(&loops, edges, surface, pole_step);
    let region = layout(surface, &trim, found, params)?;
    let polygon = region.rings;
    let domain = bounds(polygon.iter().flatten());
    // `region.transposed` swaps the roles of u and v inside the layout.
    let original = |p: Uv| {
        if region.transposed { [p[1], p[0]] } else { p }
    };
    let mapped = Transposed {
        surface,
        swap: region.transposed,
    };
    let scale = metric(&mapped, domain);

    let mut points: Vec<[f64; 2]> = Vec::new();
    let mut vertices: Vec<(Uv, Point3)> = Vec::new();
    let mut seen: HashMap<[u64; 2], usize> = HashMap::new();
    let mut add = |uv: Uv, position: Point3| {
        let scaled = [uv[0] * scale[0], uv[1] * scale[1]];
        let key = scaled.map(|x| ((x * 1e8).round() as i64) as u64);
        *seen.entry(key).or_insert_with(|| {
            points.push(scaled);
            vertices.push((uv, position));
            points.len() - 1
        })
    };
    let mut walls = Vec::new();
    for ring in &polygon {
        let ids: Vec<usize> = ring.iter().map(|&(uv, p)| add(uv, p)).collect();
        for i in 0..ids.len() {
            let (a, b) = (ids[i], ids[(i + 1) % ids.len()]);
            if a != b {
                walls.push((a, b));
            }
        }
    }
    for uv in interior(&mapped, &polygon, scale, params) {
        add(uv, mapped.point(uv[0], uv[1]));
    }
    let triangles = crate::cdt::triangulate(&points, &walls)?;

    let base = u32::try_from(out.positions.len())
        .map_err(|_| unsupported("mesh exceeds u32 vertex indices"))?;
    let flip = reversed != region.transposed;
    let normals: Vec<Option<Vec3>> = vertices
        .iter()
        .map(|&(uv, _)| {
            let [u, v] = original(uv);
            surface
                .normal(u, v)
                .map(|n| if reversed { -n.as_vec() } else { n.as_vec() })
        })
        .collect();
    let mut fallback = vec![Vec3::ZERO; vertices.len()];
    for [a, b, c] in triangles {
        let (b, c) = if flip { (c, b) } else { (b, c) };
        let (p, q, r) = (vertices[a].1, vertices[b].1, vertices[c].1);
        if p == q || q == r || r == p {
            continue;
        }
        let n = (q - p).cross(r - p);
        for k in [a, b, c] {
            fallback[k] = fallback[k] + n;
        }
        out.indices
            .push([a, b, c].map(|k| base + u32::try_from(k).unwrap_or(0)));
    }
    for (i, &(_, position)) in vertices.iter().enumerate() {
        out.positions.push(position);
        out.normals.push(normals[i].unwrap_or_else(|| {
            let n = fallback[i];
            let length = n.norm();
            if length > 0.0 {
                n * (1.0 / length)
            } else {
                Vec3::Z
            }
        }));
    }
    Ok(())
}

fn pole_step(surface: &dyn Surface, trim: &TrimDomain, params: TessellationParams) -> f64 {
    let n = trim.natural;
    let lo = [n.u.start, n.v.lerp(0.25)];
    let hi = [n.u.end, n.v.lerp(0.75)];
    surface_step(surface, 0, (lo, hi), params).max(1e-12)
}

/// A surface with its parameters exchanged, when loops wind in `v`.
#[derive(Debug)]
struct Transposed<'a> {
    surface: &'a dyn Surface,
    swap: bool,
}

impl Surface for Transposed<'_> {
    fn domain(&self) -> occt_core::UvRange {
        let d = self.surface.domain();
        if self.swap {
            occt_core::UvRange::new(d.v, d.u)
        } else {
            d
        }
    }
    fn point(&self, u: f64, v: f64) -> Point3 {
        if self.swap {
            self.surface.point(v, u)
        } else {
            self.surface.point(u, v)
        }
    }
    fn d1(&self, u: f64, v: f64) -> (Vec3, Vec3) {
        if self.swap {
            let (a, b) = self.surface.d1(v, u);
            (b, a)
        } else {
            self.surface.d1(u, v)
        }
    }
}

fn mesh_faces(
    store: &BRepStore,
    faces: &[Oriented<Face>],
    params: TessellationParams,
) -> KernelResult<TriangleMesh> {
    let mut edges = Edges::default();
    for oriented in faces {
        let face = store.face(oriented.id)?;
        for wire in std::iter::once(face.outer_wire).chain(face.inner_wires.iter().copied()) {
            for edge in &store.wire(wire)?.edges {
                sample_edge(store, edge.id, params, &mut edges)?;
            }
        }
    }
    let mut out = TriangleMesh::new();
    for oriented in faces {
        let face = store.face(oriented.id)?;
        let reversed = oriented.orientation.compose(face.orientation) == Orientation::Reversed;
        face_mesh(store, face, reversed, &edges, params, &mut out)?;
    }
    Ok(out)
}

/// True if a face is bounded by its wires rather than a parameter rectangle.
pub fn has_imported_faces(store: &BRepStore, solid: SolidId) -> KernelResult<bool> {
    is_trimmed(store, &store.solid_faces(solid)?)
}

/// Imported planes and seamed cylinders closed by circular or elliptical rims: the
/// structured tessellator may handle these, honouring exact rim segment counts.
pub fn is_imported_rim_solid(store: &BRepStore, solid: SolidId) -> KernelResult<bool> {
    let faces = store.solid_faces(solid)?;
    Ok(is_trimmed(store, &faces)? && is_rim_solid(store, &faces)?)
}

fn is_rim_solid(store: &BRepStore, faces: &[Oriented<Face>]) -> KernelResult<bool> {
    for oriented in faces {
        let face = store.face(oriented.id)?;
        if !face.inner_wires.is_empty() {
            return Ok(false);
        }
        let edges = &store.wire(face.outer_wire)?.edges;
        let (mut lines, mut conics, mut seams) = (0, 0, 0);
        for edge in edges {
            let uses = edges.iter().filter(|e| e.id == edge.id).count();
            match store
                .edge(edge.id)?
                .curve
                .as_ref()
                .and_then(|c| c.descriptor())
            {
                Some(CurveDescriptor::Line { .. }) if uses == 2 => seams += 1,
                Some(CurveDescriptor::Line { .. }) => lines += 1,
                Some(CurveDescriptor::Circle { .. } | CurveDescriptor::Ellipse { .. }) => {
                    conics += 1;
                }
                _ => return Ok(false),
            }
        }
        let fits = match face.surface.descriptor() {
            Some(SurfaceDescriptor::Plane { .. }) => seams == 0 && (lines == 0 || conics == 0),
            Some(SurfaceDescriptor::Cylinder { .. }) => seams == 2 && lines == 0,
            _ => false,
        };
        if !fits {
            return Ok(false);
        }
    }
    Ok(true)
}

fn is_trimmed(store: &BRepStore, faces: &[Oriented<Face>]) -> KernelResult<bool> {
    for face in faces {
        if store.face(face.id)?.surface.trim_domain().is_some() {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Meshes a solid with imported faces; `None` when it has no such face.
pub fn tessellate_trimmed_solid(
    store: &BRepStore,
    solid: SolidId,
    params: TessellationParams,
) -> KernelResult<Option<TriangleMesh>> {
    let faces = store.solid_faces(solid)?;
    if !is_trimmed(store, &faces)? {
        return Ok(None);
    }
    mesh_faces(store, &faces, params).map(Some)
}

/// Meshes an imported shell, open or closed.
pub fn tessellate_trimmed_shell(
    store: &BRepStore,
    shell: ShellId,
    params: TessellationParams,
) -> KernelResult<TriangleMesh> {
    mesh_faces(store, &store.shell(shell)?.faces, params)
}
