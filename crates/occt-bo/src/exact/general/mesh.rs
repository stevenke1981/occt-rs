//! Watertight tessellation of solids whose curved faces are arbitrary trims.
//! Every edge is sampled once and shared by its faces.

use std::collections::{HashMap, HashSet};
use std::f64::consts::PI;

use occt_core::{Curve3d, KernelResult, TessellationParams, TriangleMesh};
use occt_math::Point3;
use occt_topo::{BRepStore, EdgeId, Face, Orientation, SolidId, WireId};

use super::cdt;
use super::surf::{Kind, Surf};

/// Sample points of an edge from its start to its end.
fn sample_edge(
    store: &BRepStore,
    id: EdgeId,
    params: TessellationParams,
) -> KernelResult<Vec<Point3>> {
    let edge = store.edge(id)?;
    let start = store.vertex(edge.start)?.point;
    let end = store.vertex(edge.end)?.point;
    let Some(curve) = &edge.curve else {
        return Ok(vec![start, end]);
    };
    let (a, b) = (edge.range.start, edge.range.end);
    let initial: usize = if matches!(
        curve.descriptor(),
        Some(occt_core::CurveDescriptor::Line { .. })
    ) {
        1
    } else {
        params.min_subdivisions.clamp(8, 64)
    };
    let mut out = vec![start];
    for i in 0..initial {
        let t0 = a + (b - a) * i as f64 / initial as f64;
        let t1 = a + (b - a) * (i + 1) as f64 / initial as f64;
        divide(curve.as_ref(), t0, t1, params, 8, &mut out);
    }
    if let Some(last) = out.last_mut() {
        *last = end;
    }
    Ok(out)
}

fn divide(
    curve: &dyn Curve3d,
    a: f64,
    b: f64,
    params: TessellationParams,
    depth: usize,
    out: &mut Vec<Point3>,
) {
    let mid = 0.5 * (a + b);
    let (p, q, m) = (curve.point(a), curve.point(b), curve.point(mid));
    let (s, t) = (curve.d1(a), curve.d1(b));
    let bend = s.cross(t).norm().atan2(s.dot(t));
    let sag = m.distance(p.midpoint(q));
    if depth > 0 && (sag > params.linear_deflection || bend > params.angular_deflection.max(0.02)) {
        divide(curve, a, mid, params, depth - 1, out);
        divide(curve, mid, b, params, depth - 1, out);
    } else {
        out.push(q);
    }
}

/// A boundary sample: parameters on the face and the shared 3D point.
type Node = ([f64; 2], Point3);

/// The mesh under construction with the parameters behind it.
#[derive(Default)]
struct Draft {
    mesh: TriangleMesh,
    /// Face surface and whether its normal points out, per face.
    faces: Vec<(Surf, bool)>,
    /// Parameters of each mesh position on its face.
    uv: Vec<[f64; 2]>,
    /// Face of each triangle.
    owner: Vec<usize>,
}

fn wire_loop(
    store: &BRepStore,
    surf: &Surf,
    wire: WireId,
    samples: &HashMap<EdgeId, Vec<Point3>>,
) -> KernelResult<Option<Vec<Node>>> {
    let edges = &store.wire(wire)?.edges;
    let mut chains: Vec<Option<Vec<Node>>> = Vec::with_capacity(edges.len());
    for oe in edges {
        if store.edge(oe.id)?.is_degenerated {
            chains.push(None);
            continue;
        }
        let Some(points) = samples.get(&oe.id) else {
            return Ok(None);
        };
        let mut points = points.clone();
        if oe.orientation == Orientation::Reversed {
            points.reverse();
        }
        // Each sample continues from the one before it.
        let mut uv: Vec<[f64; 2]> = Vec::with_capacity(points.len());
        for &p in &points {
            let q = match uv.last() {
                Some(&near) => surf.invert_near(p, near),
                None => surf.invert(p),
            };
            uv.push(q);
        }
        let n = uv.len();
        for i in 0..n {
            if surf.singular(points[i]) {
                let near = if i == 0 { 1.min(n - 1) } else { i - 1 };
                uv[i][0] = uv[near][0];
            }
        }
        for i in 1..n {
            let near = uv[i - 1];
            surf.unwrap_near(&mut uv[i], near);
        }
        chains.push(Some(uv.into_iter().zip(points).collect()));
    }
    let Some(first) = chains.iter().position(Option::is_some) else {
        return Ok(None);
    };
    chains.rotate_left(first);
    let mut out: Vec<Node> = Vec::new();
    let mut pole: Option<Node> = None;
    let count = chains.len();
    for i in 0..=count {
        let Some(chain) = &chains[i % count] else {
            if i < count {
                pole = out.last().copied();
            }
            continue;
        };
        let mut chain = chain.clone();
        if let Some(&(prev, _)) = out.last() {
            let start = chain[0].0;
            let mut shift = [0.0; 2];
            if let Some((at, point)) = pole.take() {
                // Run along the pole or apex edge in the boundary direction.
                let [u_lo, u_hi] = surf.u_window();
                let period = u_hi - u_lo;
                let low = match surf.kind {
                    Kind::Nurbs(ref n) => at[1] < 0.5 * (n.lo[1] + n.hi[1]),
                    Kind::Sphere { .. } => at[1] < 0.0,
                    _ => at[1] < chain[chain.len() / 2].0[1],
                };
                let mut span = (start[0] - at[0]).rem_euclid(period);
                if span < 1e-9 {
                    span = period;
                }
                if !low {
                    span -= period;
                    if span > -1e-9 {
                        span = -period;
                    }
                }
                shift[0] = at[0] + span - start[0];
                for k in 1..32 {
                    let u = at[0] + span * f64::from(k) / 32.0;
                    out.push(([u, at[1]], point));
                }
            } else {
                for k in 0..2 {
                    if let Some(period) = surf.period(k) {
                        shift[k] = period * ((prev[k] - start[k]) / period).round();
                    }
                }
            }
            for node in &mut chain {
                node.0 = [node.0[0] + shift[0], node.0[1] + shift[1]];
            }
        }
        if i == count {
            break;
        }
        // Drop the previous end; this chain's start replaces it.
        if let Some(&(prev, _)) = out.last() {
            if (prev[0] - chain[0].0[0]).abs() < 1e-6 && (prev[1] - chain[0].0[1]).abs() < 1e-6 {
                out.pop();
            }
        }
        out.extend(chain);
    }
    let (Some(&a), Some(&b)) = (out.first(), out.last()) else {
        return Ok(None);
    };
    if (a.0[0] - b.0[0]).abs() < 1e-6 && (a.0[1] - b.0[1]).abs() < 1e-6 {
        out.pop();
    } else if a.1.distance(b.1) > 1e-6 && !surf.singular(a.1) {
        return Ok(None);
    }
    Ok((out.len() >= 3).then_some(out))
}

/// Metric scales and grid spacing for the interior of a face.
fn spacing(surf: &Surf, loops: &[Vec<Node>], params: TessellationParams) -> ([f64; 2], [f64; 2]) {
    let angle = |r: f64| {
        let sag = (1.0 - params.linear_deflection / r.max(1e-9)).clamp(-1.0, 1.0);
        (2.0 * sag.acos())
            .min(params.angular_deflection)
            .clamp(PI / 256.0, PI / 4.0)
    };
    match surf.kind {
        Kind::Plane => ([1.0, 1.0], [0.0, 0.0]),
        Kind::Nurbs(ref n) => {
            // Cells follow the turning of the normal along isolines. One is
            // not enough: along the crest of a revolved profile the normal
            // does not turn at all.
            let step = |k: usize| {
                let span = n.hi[k] - n.lo[k];
                let (mut turn, mut length) = (0.0_f64, 0.0_f64);
                for across in [0.07, 0.29, 0.5, 0.71, 0.93] {
                    let other = n.lo[1 - k] + (n.hi[1 - k] - n.lo[1 - k]) * across;
                    let at = |i: usize| {
                        let mut q = [other; 2];
                        q[k] = n.lo[k] + span * (i as f64 + 0.01) / 32.02;
                        q
                    };
                    let (mut along, mut way) = (0.0, 0.0);
                    for i in 0..32 {
                        let (a, b) = (at(i), at(i + 1));
                        along += n
                            .normal(a[0], a[1])
                            .dot(n.normal(b[0], b[1]))
                            .clamp(-1.0, 1.0)
                            .acos();
                        way += n.point(a[0], a[1]).distance(n.point(b[0], b[1]));
                    }
                    turn = turn.max(along);
                    length = length.max(way);
                }
                let cells = (turn / angle(0.25 * n.size)).ceil().clamp(8.0, 256.0);
                (span / cells, length.max(1e-6) / span)
            };
            let (u, v) = (step(0), step(1));
            ([u.1, v.1], [u.0, v.0 * v.1])
        }
        Kind::Cylinder { r } => ([r, 1.0], [angle(r), 6.0 * r * angle(r)]),
        Kind::Cone { r, a } => {
            let widest = loops
                .iter()
                .flatten()
                .fold(0.0_f64, |m, n| m.max((r + n.0[1] * a.sin()).abs()));
            let t = angle(widest);
            ([widest.max(1e-6), 1.0], [t, 4.0 * widest * t])
        }
        Kind::Sphere { r } => ([r, r], [angle(r), angle(r)]),
        Kind::Torus { major, minor } => {
            ([major + minor, minor], [angle(major + minor), angle(minor)])
        }
    }
}

fn parity(loops: &[Vec<[f64; 2]>], p: [f64; 2]) -> bool {
    loops
        .iter()
        .filter(|l| super::arrange::contains(l, p))
        .count()
        % 2
        == 1
}

fn face_mesh(
    store: &BRepStore,
    face: &Face,
    surf: &Surf,
    sense: bool,
    samples: &HashMap<EdgeId, Vec<Point3>>,
    params: TessellationParams,
    draft: &mut Draft,
) -> KernelResult<bool> {
    let mut loops = Vec::new();
    for &w in std::iter::once(&face.outer_wire).chain(&face.inner_wires) {
        let Some(nodes) = wire_loop(store, surf, w, samples)? else {
            return Ok(false);
        };
        loops.push(nodes);
    }
    // Bring hole loops into the outer loop's period.
    let center = |l: &[Node], k: usize| l.iter().map(|n| n.0[k]).sum::<f64>() / l.len() as f64;
    for i in 1..loops.len() {
        for k in 0..2 {
            let Some(period) = surf.period(k) else {
                continue;
            };
            let min = loops[0].iter().fold(f64::INFINITY, |m, n| m.min(n.0[k]));
            let shift = period * ((center(&loops[i], k) - min) / period).floor();
            for n in &mut loops[i] {
                n.0[k] -= shift;
            }
        }
    }
    let (scale, step) = spacing(surf, &loops, params);
    let scaled = |q: [f64; 2]| [q[0] * scale[0], q[1] * scale[1]];
    let mut points = Vec::new();
    let mut positions = Vec::new();
    let mut params_of = Vec::new();
    let mut segments = Vec::new();
    let polys: Vec<Vec<[f64; 2]>> = loops
        .iter()
        .map(|l| l.iter().map(|n| scaled(n.0)).collect())
        .collect();
    for (nodes, poly) in loops.iter().zip(&polys) {
        let first = points.len();
        for (node, &q) in nodes.iter().zip(poly) {
            points.push(q);
            positions.push(node.1);
            params_of.push(node.0);
        }
        for i in 0..nodes.len() {
            segments.push((first + i, first + (i + 1) % nodes.len()));
        }
    }
    if step[0] > 0.0 {
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for n in loops.iter().flatten() {
            for k in 0..2 {
                lo[k] = lo[k].min(n.0[k]);
                hi[k] = hi[k].max(n.0[k]);
            }
        }
        let cells = |k: usize| {
            let h = if k == 0 { step[0] } else { step[1] / scale[1] };
            (((hi[k] - lo[k]) / h).ceil() as usize).clamp(1, 256)
        };
        let (nu, nv) = (cells(0), cells(1));
        let du = (hi[0] - lo[0]) / nu as f64 * scale[0];
        let dv = (hi[1] - lo[1]) / nv as f64 * scale[1];
        let clearance = 0.35 * du.min(dv);
        for i in 1..nu {
            for j in 1..nv {
                let q = [
                    lo[0] + (hi[0] - lo[0]) * i as f64 / nu as f64,
                    lo[1] + (hi[1] - lo[1]) * j as f64 / nv as f64,
                ];
                let s = scaled(q);
                let near = segments.iter().any(|&(a, b)| {
                    let (a, b) = (points[a], points[b]);
                    let d = [b[0] - a[0], b[1] - a[1]];
                    let len = d[0] * d[0] + d[1] * d[1];
                    let t = (((s[0] - a[0]) * d[0] + (s[1] - a[1]) * d[1]) / len.max(1e-30))
                        .clamp(0.0, 1.0);
                    (s[0] - a[0] - d[0] * t).hypot(s[1] - a[1] - d[1] * t) < clearance
                });
                if near || !parity(&polys, s) {
                    continue;
                }
                points.push(s);
                positions.push(surf.point(q[0], q[1]));
                params_of.push(q);
            }
        }
    }
    let fixed: HashSet<(usize, usize)> = segments
        .iter()
        .map(|&(a, b)| (a.min(b), a.max(b)))
        .collect();
    let mut triangles;
    let mut round = 0;
    loop {
        triangles = match cdt::triangulate(&points, &segments) {
            Some(found) => found,
            None => return Ok(false),
        };
        round += 1;
        if step[0] <= 0.0 || round > 6 {
            break;
        }
        // A trimmed region can join boundary points far apart on the surface:
        // split the inner edges whose chord misses it.
        let mut seen = HashSet::new();
        let mut added = Vec::new();
        for [a, b, c] in &triangles {
            for (i, k) in [(*a, *b), (*b, *c), (*c, *a)] {
                let key = (i.min(k), i.max(k));
                if fixed.contains(&key) || !seen.insert(key) {
                    continue;
                }
                let q = [0, 1].map(|d| 0.5 * (params_of[i][d] + params_of[k][d]));
                let sag = surf
                    .point(q[0], q[1])
                    .distance(positions[i].midpoint(positions[k]));
                if sag > params.linear_deflection {
                    added.push(q);
                }
            }
        }
        if added.is_empty() || points.len() + added.len() > 20_000 {
            break;
        }
        for q in added {
            points.push(scaled(q));
            positions.push(surf.point(q[0], q[1]));
            params_of.push(q);
        }
    }
    let base = draft.mesh.positions.len() as u32;
    let flip = if sense { 1.0 } else { -1.0 };
    for (p, q) in positions.iter().zip(&params_of) {
        draft.mesh.positions.push(*p);
        draft.mesh.normals.push(surf.normal(q[0], q[1]) * flip);
        draft.uv.push(*q);
    }
    for [a, b, c] in triangles {
        let (p, q, r) = (positions[a], positions[b], positions[c]);
        if p == q || q == r || r == p {
            continue;
        }
        let tri = if sense { [a, b, c] } else { [a, c, b] };
        draft.mesh.indices.push(tri.map(|i| base + i as u32));
        draft.owner.push(draft.faces.len());
    }
    draft.faces.push((surf.clone(), sense));
    Ok(true)
}

/// Tessellates a solid with planar and analytic curved faces bounded by any
/// wires. Returns `None` when a face cannot be handled.
pub fn tessellate_trimmed_solid(
    store: &BRepStore,
    solid: SolidId,
    params: TessellationParams,
) -> KernelResult<Option<TriangleMesh>> {
    let faces = store.solid_faces(solid)?;
    let mut samples = HashMap::new();
    for id in store.solid_edges(solid)? {
        if !store.edge(id)?.is_degenerated {
            samples.insert(id, sample_edge(store, id, params)?);
        }
    }
    let mut draft = Draft::default();
    for oriented in faces {
        let face = store.face(oriented.id)?;
        let Ok(surf) = Surf::from_surface(face.surface.as_ref()) else {
            return Ok(None);
        };
        let sense = oriented.orientation.compose(face.orientation) == Orientation::Forward;
        if !face_mesh(store, face, &surf, sense, &samples, params, &mut draft)? {
            return Ok(None);
        }
    }
    cancel_folds(&mut draft);
    split_shared_chords(&mut draft);
    Ok(Some(draft.mesh))
}

/// Two faces meeting along a curved seam can both span the same three samples,
/// with opposite orientation. Such a pair encloses nothing and removing it keeps
/// the mesh closed.
fn cancel_folds(draft: &mut Draft) {
    let mesh = &mut draft.mesh;
    let bits = |i: u32| {
        let p = mesh.positions[i as usize];
        p.to_array().map(f64::to_bits)
    };
    let mut open: HashMap<[[u64; 3]; 3], Vec<(usize, bool)>> = HashMap::new();
    let mut removed = vec![false; mesh.indices.len()];
    for (i, t) in mesh.indices.iter().enumerate() {
        let mut key = t.map(bits);
        // The parity of the sorting permutation is the orientation.
        let mut odd = false;
        for (a, b) in [(0, 1), (1, 2), (0, 1)] {
            if key[a] > key[b] {
                key.swap(a, b);
                odd = !odd;
            }
        }
        let list = open.entry(key).or_default();
        if let Some(k) = list.iter().position(|x| x.1 != odd) {
            removed[list.swap_remove(k).0] = true;
            removed[i] = true;
        } else {
            list.push((i, odd));
        }
    }
    let mut keep = removed.iter();
    mesh.indices
        .retain(|_| !keep.next().copied().unwrap_or(false));
    let mut keep = removed.iter();
    draft
        .owner
        .retain(|_| !keep.next().copied().unwrap_or(false));
}

/// Two faces meeting along a curved seam can also draw the same diagonal
/// between two of its samples. Splitting one face's diagonal on its surface
/// keeps the two sheets apart.
fn split_shared_chords(draft: &mut Draft) {
    type Key = [[u64; 3]; 2];
    /// Triangle, its local edge and the direction it runs in.
    type Use = (usize, usize, bool);
    let mut uses: HashMap<Key, Vec<Use>> = HashMap::new();
    for (i, t) in draft.mesh.indices.iter().enumerate() {
        for k in 0..3 {
            let bits = |j: usize| {
                let p = draft.mesh.positions[t[j % 3] as usize];
                p.to_array().map(f64::to_bits)
            };
            let (a, b) = (bits(k), bits(k + 1));
            let key = if a < b { [a, b] } else { [b, a] };
            uses.entry(key).or_default().push((i, k, a < b));
        }
    }
    let mut crowded: Vec<(Key, Vec<Use>)> = uses.into_iter().filter(|x| x.1.len() > 2).collect();
    crowded.sort_by_key(|x| x.0);
    let mut touched = vec![false; draft.mesh.indices.len()];
    for (_, list) in crowded {
        let pair = list.iter().find_map(|&x| {
            let y = list
                .iter()
                .find(|y| y.0 != x.0 && y.2 != x.2 && draft.owner[y.0] == draft.owner[x.0])?;
            (!touched[x.0] && !touched[y.0]).then_some([x, *y])
        });
        let Some(pair) = pair else {
            continue;
        };
        let (i, k, _) = pair[0];
        let t = draft.mesh.indices[i];
        let (a, b) = (t[k] as usize, t[(k + 1) % 3] as usize);
        let q = [
            0.5 * (draft.uv[a][0] + draft.uv[b][0]),
            0.5 * (draft.uv[a][1] + draft.uv[b][1]),
        ];
        let face = draft.owner[i];
        let (surf, sense) = &draft.faces[face];
        let flip = if *sense { 1.0 } else { -1.0 };
        let middle = draft.mesh.positions.len() as u32;
        let point = surf.point(q[0], q[1]);
        let normal = surf.normal(q[0], q[1]) * flip;
        draft.mesh.positions.push(point);
        draft.mesh.normals.push(normal);
        draft.uv.push(q);
        for (i, k, _) in pair {
            touched[i] = true;
            let t = draft.mesh.indices[i];
            let (a, b, c) = (t[k], t[(k + 1) % 3], t[(k + 2) % 3]);
            draft.mesh.indices[i] = [a, middle, c];
            draft.mesh.indices.push([middle, b, c]);
            draft.owner.push(face);
            touched.push(true);
        }
    }
}
