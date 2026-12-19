//! Coplanar planar-face unification (`ShapeUpgrade_UnifySameDomain`).
//!
//! Groups adjacent coplanar planar faces in each shell, cancels opposing interior edges,
//! merges collinear boundary vertices, distinguishes outer loops from hole loops, and
//! emits clean minimal polygonal `Plane` faces sharing canonical `Line3d` edges.

use std::collections::HashMap;
use std::sync::Arc;

use occt_core::{Curve3d, KernelError, KernelResult, ParamRange, SurfaceDescriptor, UvRange};
use occt_geom::{Line3d, Plane};
use occt_math::{Ax3, Dir3, Point3, Tolerance};
use occt_topo::{
    BRepStore, Edge, EdgeId, Face, Orientation, Oriented, Shell, ShellId, Solid, SolidId, VertexId,
    Wire,
};

/// Unifies coplanar adjacent planar faces of `solid_id` into minimal polygonal faces.
pub fn unify_same_domain(
    store: &mut BRepStore,
    solid_id: SolidId,
    tol: Tolerance,
) -> KernelResult<SolidId> {
    let solid = store.solid(solid_id)?.clone();
    let mut edge_cache: HashMap<(u32, u32), EdgeId> = HashMap::new();
    let mut v_points: HashMap<VertexId, Point3> = HashMap::new();

    let new_outer = unify_shell(
        store,
        solid.outer_shell,
        tol,
        &mut edge_cache,
        &mut v_points,
    )?;
    let mut new_inners = Vec::with_capacity(solid.inner_shells.len());
    for inner_id in solid.inner_shells {
        new_inners.push(unify_shell(
            store,
            inner_id,
            tol,
            &mut edge_cache,
            &mut v_points,
        )?);
    }
    Ok(store.add_solid(Solid::new(new_outer, new_inners)))
}

struct PlaneGroup {
    normal: Dir3,
    offset: f64,
    origin: Point3,
    half_edges: Vec<(VertexId, VertexId)>,
}

fn unify_shell(
    store: &mut BRepStore,
    shell_id: ShellId,
    tol: Tolerance,
    edge_cache: &mut HashMap<(u32, u32), EdgeId>,
    v_points: &mut HashMap<VertexId, Point3>,
) -> KernelResult<ShellId> {
    let shell = store.shell(shell_id)?.clone();
    let mut groups: Vec<PlaneGroup> = Vec::new();
    let mut passthrough_faces = Vec::new();
    let plane_tol = tol.confusion.max(1e-7) * 100.0;

    for of in shell.faces {
        let face = store.face(of.id)?.clone();
        let eff_orient = of.orientation.compose(face.orientation);
        let Some(SurfaceDescriptor::Plane { frame }) = face.surface.descriptor() else {
            passthrough_faces.push(of);
            continue;
        };
        let n = if eff_orient == Orientation::Reversed {
            -frame.z_dir
        } else {
            frame.z_dir
        };
        let d = n.as_vec().dot(frame.origin - Point3::ORIGIN);

        let mut hes = Vec::new();
        for wid in std::iter::once(face.outer_wire).chain(face.inner_wires.iter().copied()) {
            let wire = store.wire(wid)?;
            let mut ring: Vec<(VertexId, VertexId)> = Vec::with_capacity(wire.edges.len());
            for oe in &wire.edges {
                let e = store.edge(oe.id)?;
                if e.is_degenerated {
                    continue;
                }
                let e_eff = oe.orientation.compose(eff_orient);
                let (vs, ve) = (e.oriented_start(e_eff), e.oriented_end(e_eff));
                v_points.entry(vs).or_insert(store.vertex(vs)?.point);
                v_points.entry(ve).or_insert(store.vertex(ve)?.point);
                ring.push((vs, ve));
            }
            if eff_orient == Orientation::Reversed {
                ring.reverse();
            }
            hes.extend(ring);
        }

        if let Some(g) = groups
            .iter_mut()
            .find(|g| g.normal.dot(n) > 1.0 - 1e-6 && (g.offset - d).abs() <= plane_tol)
        {
            g.half_edges.extend(hes);
        } else {
            groups.push(PlaneGroup {
                normal: n,
                offset: d,
                origin: frame.origin,
                half_edges: hes,
            });
        }
    }

    let mut out_faces = passthrough_faces;
    for group in groups {
        let mut counts: HashMap<(u32, u32), usize> = HashMap::new();
        let mut id_lookup: HashMap<u32, VertexId> = HashMap::new();
        for &(vs, ve) in &group.half_edges {
            id_lookup.insert(vs.index(), vs);
            id_lookup.insert(ve.index(), ve);
            *counts.entry((vs.index(), ve.index())).or_insert(0) += 1;
        }
        // Cancel opposing interior half-edges (u -> v) against (v -> u).
        let mut boundary: Vec<(VertexId, VertexId)> = Vec::new();
        let mut pairs: Vec<((u32, u32), usize)> = counts.into_iter().collect();
        pairs.sort_by_key(|&(k, _)| k);
        let mut remaining: HashMap<(u32, u32), usize> = pairs.iter().copied().collect();
        for ((u, v), _) in pairs {
            let fwd = remaining.get(&(u, v)).copied().unwrap_or(0);
            let rev = remaining.get(&(v, u)).copied().unwrap_or(0);
            let cancel = fwd.min(rev);
            if cancel > 0 {
                remaining.insert((u, v), fwd - cancel);
                remaining.insert((v, u), rev - cancel);
            }
        }
        for ((u, v), c) in remaining {
            for _ in 0..c {
                boundary.push((id_lookup[&u], id_lookup[&v]));
            }
        }

        let loops = chain_loops(&boundary, v_points, group.normal)?;
        if loops.is_empty() {
            continue;
        }
        let frame = Ax3::from_origin_and_z(group.origin, group.normal);
        struct OuterLoop {
            verts: Vec<VertexId>,
            proj: Vec<[f64; 2]>,
            holes: Vec<Vec<VertexId>>,
        }
        let mut outers: Vec<OuterLoop> = Vec::new();
        let mut holes: Vec<(Vec<VertexId>, Vec<[f64; 2]>)> = Vec::new();
        for lp in loops {
            let proj: Vec<[f64; 2]> = lp
                .iter()
                .map(|vid| {
                    let (u, v, _) = frame.to_local_coords(v_points[vid]);
                    [u, v]
                })
                .collect();
            let area2 = signed_area2(&proj);
            if area2 > 1e-12 {
                outers.push(OuterLoop {
                    verts: lp,
                    proj,
                    holes: Vec::new(),
                });
            } else if area2 < -1e-12 {
                holes.push((lp, proj));
            }
        }
        for (h_lp, h_proj) in holes {
            let test_pt = h_proj[0];
            if let Some(owner) = outers
                .iter_mut()
                .find(|o| point_in_poly_2d(test_pt, &o.proj))
            {
                owner.holes.push(h_lp);
            } else if let Some(first) = outers.first_mut() {
                first.holes.push(h_lp);
            }
        }

        for outer in outers {
            let outer_wire =
                build_wire_from_vertices(store, &outer.verts, edge_cache, v_points, tol)?;
            let mut inner_wires = Vec::with_capacity(outer.holes.len());
            for hl in outer.holes {
                inner_wires.push(build_wire_from_vertices(
                    store, &hl, edge_cache, v_points, tol,
                )?);
            }
            let (mut u0, mut u1) = (f64::INFINITY, f64::NEG_INFINITY);
            let (mut v0, mut v1) = (f64::INFINITY, f64::NEG_INFINITY);
            for &[u, v] in &outer.proj {
                u0 = u0.min(u);
                u1 = u1.max(u);
                v0 = v0.min(v);
                v1 = v1.max(v);
            }
            let uv = UvRange::new(
                ParamRange::try_new(u0, u1.max(u0 + 1e-9))?,
                ParamRange::try_new(v0, v1.max(v0 + 1e-9))?,
            );
            let fid = store.add_face(Face {
                surface: Arc::new(Plane::new(frame, uv)),
                outer_wire,
                inner_wires,
                orientation: Orientation::Forward,
                tolerance: tol.confusion,
            });
            out_faces.push(Oriented::forward(fid));
        }
    }

    Ok(store.add_shell(Shell::new(out_faces, shell.is_closed)))
}

fn chain_loops(
    edges: &[(VertexId, VertexId)],
    v_points: &HashMap<VertexId, Point3>,
    _normal: Dir3,
) -> KernelResult<Vec<Vec<VertexId>>> {
    let mut adj: HashMap<u32, Vec<(usize, VertexId)>> = HashMap::new();
    for (idx, &(vs, ve)) in edges.iter().enumerate() {
        adj.entry(vs.index()).or_default().push((idx, ve));
    }
    let mut used = vec![false; edges.len()];
    let mut loops = Vec::new();
    for start_idx in 0..edges.len() {
        if used[start_idx] {
            continue;
        }
        used[start_idx] = true;
        let (v0, mut cur) = edges[start_idx];
        let mut ring = vec![v0];
        let mut guard = 0usize;
        while cur != v0 {
            guard += 1;
            if guard > edges.len() + 2 {
                return Err(KernelError::InvalidTopology {
                    detail: "unify_same_domain failed to close boundary loop".to_owned(),
                });
            }
            ring.push(cur);
            let Some(nexts) = adj.get(&cur.index()) else {
                break;
            };
            let Some(&(ei, next_v)) = nexts.iter().find(|&&(ei, _)| !used[ei]) else {
                break;
            };
            used[ei] = true;
            cur = next_v;
        }
        if ring.len() >= 3 {
            loops.push(simplify_collinear(ring, v_points));
        }
    }
    Ok(loops)
}

fn simplify_collinear(ring: Vec<VertexId>, v_points: &HashMap<VertexId, Point3>) -> Vec<VertexId> {
    let mut out = ring;
    loop {
        let n = out.len();
        if n <= 3 {
            break;
        }
        let mut removed = false;
        for i in 0..n {
            let p_prev = v_points[&out[(i + n - 1) % n]];
            let p_curr = v_points[&out[i]];
            let p_next = v_points[&out[(i + 1) % n]];
            if let (Some(d1), Some(d2)) = (
                Dir3::try_from_vec(p_curr - p_prev),
                Dir3::try_from_vec(p_next - p_curr),
            ) && d1.dot(d2) > 1.0 - 1e-8
            {
                out.remove(i);
                removed = true;
                break;
            }
        }
        if !removed {
            break;
        }
    }
    out
}

fn build_wire_from_vertices(
    store: &mut BRepStore,
    ring: &[VertexId],
    edge_cache: &mut HashMap<(u32, u32), EdgeId>,
    v_points: &HashMap<VertexId, Point3>,
    tol: Tolerance,
) -> KernelResult<occt_topo::WireId> {
    let n = ring.len();
    let mut edges = Vec::with_capacity(n);
    for i in 0..n {
        let vs = ring[i];
        let ve = ring[(i + 1) % n];
        let (lo, hi, orient) = if vs.index() < ve.index() {
            (vs, ve, Orientation::Forward)
        } else {
            (ve, vs, Orientation::Reversed)
        };
        let key = (lo.index(), hi.index());
        let eid = if let Some(&existing) = edge_cache.get(&key) {
            existing
        } else {
            let curve = Line3d::from_points(v_points[&lo], v_points[&hi])?;
            let range = curve.domain();
            let created = store.add_edge(Edge {
                start: lo,
                end: hi,
                curve: Some(Arc::new(curve)),
                range,
                tolerance: tol.confusion,
                is_degenerated: false,
            });
            edge_cache.insert(key, created);
            created
        };
        edges.push(Oriented::new(eid, orient));
    }
    Ok(store.add_wire(Wire::new(edges, true)))
}

fn signed_area2(pts: &[[f64; 2]]) -> f64 {
    let n = pts.len();
    (0..n)
        .map(|i| {
            let a = pts[i];
            let b = pts[(i + 1) % n];
            a[0] * b[1] - b[0] * a[1]
        })
        .sum()
}

fn point_in_poly_2d(p: [f64; 2], poly: &[[f64; 2]]) -> bool {
    let mut inside = false;
    let n = poly.len();
    for i in 0..n {
        let a = poly[i];
        let b = poly[(i + 1) % n];
        let crosses = (a[1] > p[1]) != (b[1] > p[1]);
        if crosses {
            let ix = a[0] + (p[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1]);
            if p[0] < ix {
                inside = !inside;
            }
        }
    }
    inside
}
