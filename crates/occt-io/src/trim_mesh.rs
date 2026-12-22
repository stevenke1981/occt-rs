//! Watertight meshing of faces bounded by arbitrary loops. Every edge is sampled once
//! and shared by its faces; each face is triangulated in its own parameter space.

use std::collections::{HashMap, HashSet};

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
const REFINE_PASSES: usize = 6;
/// Turn of the normal along one triangle side that is wrong at any resolution.
const GROSS_TURN: f64 = 0.5;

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
) -> (Vec<Uv>, Uv) {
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
    (out, step)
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

/// Triangulation nodes: scaled parameters for the plane, parameters and position.
struct Nodes {
    scale: Uv,
    points: Vec<[f64; 2]>,
    vertices: Vec<(Uv, Point3)>,
    seen: HashMap<[u64; 2], usize>,
}

impl Nodes {
    fn new(scale: Uv) -> Self {
        Self {
            scale,
            points: Vec::new(),
            vertices: Vec::new(),
            seen: HashMap::new(),
        }
    }

    fn add(&mut self, uv: Uv, position: Point3) -> usize {
        let scaled = [uv[0] * self.scale[0], uv[1] * self.scale[1]];
        let key = scaled.map(|x| ((x * 1e8).round() as i64) as u64);
        *self.seen.entry(key).or_insert_with(|| {
            self.points.push(scaled);
            self.vertices.push((uv, position));
            self.points.len() - 1
        })
    }
}

/// What makes a triangle side worth splitting.
struct Limits {
    /// Boundary node count, when curved chords between them are lifted too.
    chords: Option<usize>,
    /// Linear deflection asked for.
    tolerance: f64,
    /// Grid step used for the interior points.
    step: Uv,
}

/// Midpoints of the sides that cut through the body: longer than the grid
/// would make them, with the surface under them turning far and missing them by
/// more than the tolerance. A crease never stops turning, so the distance is
/// what ends its refinement.
fn straying(
    surface: &dyn Surface,
    triangles: &[[usize; 3]],
    nodes: &Nodes,
    walls: &[(usize, usize)],
    polygon: &[Ring],
    limits: &Limits,
) -> Vec<Uv> {
    // No normal at a collapsed pole: what is left of `du x dv` there is noise.
    let floor = 1e-6 * nodes.scale[0] * nodes.scale[1];
    let normal = |uv: Uv| {
        let (du, dv) = surface.d1(uv[0], uv[1]);
        Some(du.cross(dv)).filter(|n| n.norm() > floor)
    };
    let mut done: HashSet<(usize, usize)> =
        walls.iter().map(|&(a, b)| (a.min(b), a.max(b))).collect();
    let mut out = Vec::new();
    for t in triangles {
        for k in 0..3 {
            let (a, b) = (t[k].min(t[(k + 1) % 3]), t[k].max(t[(k + 1) % 3]));
            if !done.insert((a, b)) {
                continue;
            }
            let ((ua, pa), (ub, pb)) = (nodes.vertices[a], nodes.vertices[b]);
            let chord = limits.chords.is_some_and(|boundary| b < boundary);
            let long = (0..2).any(|i| (ub[i] - ua[i]).abs() > 1.5 * limits.step[i]);
            // Ends at one point: a step along a pole, which has no midpoint.
            if !(chord || long) || pa.distance(pb) <= 1e-9 {
                continue;
            }
            let uv = [0.5 * (ua[0] + ub[0]), 0.5 * (ua[1] + ub[1])];
            let off = surface.point(uv[0], uv[1]) - midpoint(pa, pb);
            let chord = chord && off.norm() > 1e-7;
            let gross = long && {
                let middle = normal(uv);
                middle.is_some_and(|middle| {
                    // A side that ends on a pole is judged by its other half alone.
                    let turn = match (normal(ua), normal(ub)) {
                        (Some(start), Some(end)) => angle(start, middle) + angle(middle, end),
                        (Some(end), None) | (None, Some(end)) => 2.0 * angle(end, middle),
                        (None, None) => 0.0,
                    };
                    // Distance along the normal ignores uneven parameter speed.
                    turn > GROSS_TURN && off.dot(middle).abs() > limits.tolerance * middle.norm()
                })
            };
            if !chord && !gross {
                continue;
            }
            // A point hugging the boundary would only make slivers.
            let scaled = |p: Uv| [p[0] * nodes.scale[0], p[1] * nodes.scale[1]];
            let half = 0.5 * distance_to_segment(scaled(ua), scaled(ub), scaled(ub));
            let margin = if chord { 1e-3 } else { 0.1 };
            let clear = polygon.iter().all(|ring| {
                (0..ring.len()).all(|i| {
                    let (c, d) = (ring[i].0, ring[(i + 1) % ring.len()].0);
                    distance_to_segment(scaled(uv), scaled(c), scaled(d)) > margin * half
                })
            });
            if clear {
                out.push(uv);
            }
        }
    }
    out
}

fn face_mesh(
    store: &BRepStore,
    face: &Face,
    reversed: bool,
    edges: &Edges,
    params: TessellationParams,
    lift_chords: bool,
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

    let mut nodes = Nodes::new(scale);
    let mut walls = Vec::new();
    for ring in &polygon {
        let ids: Vec<usize> = ring.iter().map(|&(uv, p)| nodes.add(uv, p)).collect();
        for i in 0..ids.len() {
            let (a, b) = (ids[i], ids[(i + 1) % ids.len()]);
            if a != b {
                walls.push((a, b));
            }
        }
    }
    let boundary = nodes.points.len();
    let (grid, step) = interior(&mapped, &polygon, scale, params);
    for uv in grid {
        nodes.add(uv, mapped.point(uv[0], uv[1]));
    }
    let mut triangles = crate::cdt::triangulate(&nodes.points, &walls)?;
    // The grid can leave nothing between boundaries far apart along a curved
    // direction; add points until no side strays from the surface.
    for _ in 0..REFINE_PASSES {
        let limits = Limits {
            chords: lift_chords.then_some(boundary),
            tolerance: params.linear_deflection,
            step,
        };
        let extra = straying(&mapped, &triangles, &nodes, &walls, &polygon, &limits);
        if extra.is_empty() || nodes.points.len() + extra.len() > 2 * MAX_INTERIOR {
            break;
        }
        for uv in extra {
            nodes.add(uv, mapped.point(uv[0], uv[1]));
        }
        triangles = crate::cdt::triangulate(&nodes.points, &walls)?;
    }
    let vertices = nodes.vertices;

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
    let mut kept: Vec<[usize; 3]> = triangles
        .into_iter()
        .filter(|&[a, b, c]| {
            let (p, q, r) = (vertices[a].1, vertices[b].1, vertices[c].1);
            p != q && q != r && r != p
        })
        .collect();
    split_flat_triangles(&mut kept, &|k| vertices[k].1);
    for [a, b, c] in kept {
        let (b, c) = if flip { (c, b) } else { (b, c) };
        let (p, q, r) = (vertices[a].1, vertices[b].1, vertices[c].1);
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

/// A cone's generatrix is straight, so two samples on it and the apex give a
/// triangle without area. Dropping it would leave a T-junction, so the neighbour
/// across its longest side is split at the middle point instead.
fn split_flat_triangles(triangles: &mut [[usize; 3]], at: &dyn Fn(usize) -> Point3) {
    let key = |k: usize| {
        let p = at(k);
        [p.x, p.y, p.z].map(f64::to_bits)
    };
    let side = |t: [usize; 3], i: usize| at(t[i]).distance_squared(at(t[(i + 1) % 3]));
    let flat = |t: [usize; 3]| {
        let (p, q, r) = (at(t[0]), at(t[1]), at(t[2]));
        let longest = side(t, 0).max(side(t, 1)).max(side(t, 2));
        (q - p).cross(r - p).norm() <= 1e-10 * longest
    };
    // Each pass can expose the next triangle of a fan along one generatrix.
    for _ in 0..8 {
        let flats: Vec<usize> = (0..triangles.len())
            .filter(|&i| flat(triangles[i]))
            .collect();
        if flats.is_empty() {
            return;
        }
        let mut owner = HashMap::new();
        for (j, t) in triangles.iter().enumerate() {
            for k in 0..3 {
                owner.insert((key(t[k]), key(t[(k + 1) % 3])), (j, k));
            }
        }
        let mut changed = vec![false; triangles.len()];
        for i in flats {
            let t = triangles[i];
            let longest = (0..3).fold(0, |a, b| if side(t, b) > side(t, a) { b } else { a });
            let [a, b, middle] = [0, 1, 2].map(|k| t[(longest + k) % 3]);
            let Some(&(j, k)) = owner.get(&(key(b), key(a))) else {
                continue;
            };
            if changed[i] || changed[j] || flat(triangles[j]) {
                continue;
            }
            let n = triangles[j];
            let (far_b, far_a, apex) = (n[k], n[(k + 1) % 3], n[(k + 2) % 3]);
            triangles[i] = [far_a, apex, middle];
            triangles[j] = [middle, apex, far_b];
            (changed[i], changed[j]) = (true, true);
        }
        if !changed.contains(&true) {
            return;
        }
    }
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

/// True if some edge of the mesh has more than two triangles.
fn folded(mesh: &TriangleMesh) -> bool {
    let key = |i: u32| {
        let p = mesh.positions[i as usize];
        [p.x, p.y, p.z].map(f64::to_bits)
    };
    let mut uses: HashMap<_, u8> = HashMap::new();
    mesh.indices.iter().any(|t| {
        (0..3).any(|k| {
            let (a, b) = (key(t[k]), key(t[(k + 1) % 3]));
            let count = uses.entry((a.min(b), a.max(b))).or_default();
            *count += 1;
            *count > 2
        })
    })
}

/// A thin curved sliver meshed from its boundary alone can coincide with the face
/// beside it; only then are its chords lifted onto the surface.
fn mesh_faces(
    store: &BRepStore,
    faces: &[Oriented<Face>],
    params: TessellationParams,
) -> KernelResult<TriangleMesh> {
    let mesh = mesh_each(store, faces, params, false)?;
    if folded(&mesh) {
        mesh_each(store, faces, params, true)
    } else {
        Ok(mesh)
    }
}

fn mesh_each(
    store: &BRepStore,
    faces: &[Oriented<Face>],
    params: TessellationParams,
    lift_chords: bool,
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
        face_mesh(store, face, reversed, &edges, params, lift_chords, &mut out)?;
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
