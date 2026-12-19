//! Mesh welding and T-junction healing utilities for watertight B-Rep reconstruction.

use std::collections::HashMap;

use occt_core::TriangleMesh;
use occt_math::{BBox3, Point3, Tolerance, Vec3};

const MAX_TJUNC_PASSES: usize = 16;

/// Welds vertices within `tol.confusion` using 27-neighbor spatial cell hashing
/// and discards zero-area / collapsed triangles.
#[must_use]
pub fn weld_mesh_vertices(mesh: &TriangleMesh, tol: Tolerance) -> TriangleMesh {
    let cell = if tol.confusion > 0.0 && tol.confusion.is_finite() {
        tol.confusion
    } else {
        1e-7
    };
    let cell_sq = cell * cell;
    let mut grid: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
    let mut positions: Vec<Point3> = Vec::new();
    let mut normals: Vec<Vec3> = Vec::new();
    let mut mapped: Vec<usize> = Vec::with_capacity(mesh.positions.len());

    for (idx, &p) in mesh.positions.iter().enumerate() {
        let n = mesh.normals.get(idx).copied().unwrap_or(Vec3::Z);
        if !p.is_finite() {
            mapped.push(usize::MAX);
            continue;
        }
        let base = quantize(p, cell);
        let mut found = None;
        'search: for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let k = [base[0] + dx, base[1] + dy, base[2] + dz];
                    if let Some(bucket) = grid.get(&k) {
                        for &vi in bucket {
                            if positions[vi].distance_squared(p) <= cell_sq {
                                found = Some(vi);
                                break 'search;
                            }
                        }
                    }
                }
            }
        }
        let vi = match found {
            Some(v) => v,
            None => {
                let v = positions.len();
                positions.push(p);
                normals.push(n);
                grid.entry(base).or_default().push(v);
                v
            }
        };
        mapped.push(vi);
    }

    let mut indices = Vec::with_capacity(mesh.indices.len());
    for &[ia, ib, ic] in &mesh.indices {
        let (Some(&a), Some(&b), Some(&c)) = (
            mapped.get(ia as usize),
            mapped.get(ib as usize),
            mapped.get(ic as usize),
        ) else {
            continue;
        };
        if a == usize::MAX || b == usize::MAX || c == usize::MAX || a == b || b == c || c == a {
            continue;
        }
        let area2 = (positions[b] - positions[a])
            .cross(positions[c] - positions[a])
            .norm();
        if area2 > cell_sq {
            indices.push([a as u32, b as u32, c as u32]);
        }
    }

    TriangleMesh {
        positions,
        normals,
        indices,
    }
}

/// Splits triangle edges wherever another mesh vertex lies strictly in the interior
/// of an edge segment (within `tol.confusion`), eliminating BSP CSG T-junctions.
#[must_use]
pub fn resolve_t_junctions(mesh: &TriangleMesh, tol: Tolerance) -> TriangleMesh {
    let mut welded = weld_mesh_vertices(mesh, tol);
    let eps = if tol.confusion > 0.0 && tol.confusion.is_finite() {
        tol.confusion
    } else {
        1e-7
    };
    let eps_sq = eps * eps;
    let pts = &welded.positions;
    if pts.is_empty() || welded.indices.is_empty() {
        return welded;
    }

    for _ in 0..MAX_TJUNC_PASSES {
        let mut next_indices = Vec::with_capacity(welded.indices.len());
        let mut any_split = false;

        // Precompute vertex indices grouped by coarse AABB bucket to avoid O(T*V) full scans.
        let mut global_bbox = BBox3::from_point(pts[0]);
        for &p in &pts[1..] {
            global_bbox.expand_point(p);
        }
        let diag = global_bbox.size().norm().max(1.0);
        let cell = (diag / 16.0).max(eps * 100.0);
        let mut v_grid: HashMap<[i64; 3], Vec<u32>> = HashMap::new();
        for (vi, &p) in pts.iter().enumerate() {
            v_grid.entry(quantize(p, cell)).or_default().push(vi as u32);
        }
        let ctx = TJuncGrid {
            pts,
            buckets: &v_grid,
            cell,
            eps,
            eps_sq,
        };

        for &[ia, ib, ic] in &welded.indices {
            if let Some((edge_slot, split_v)) = find_t_junction_on_tri([ia, ib, ic], &ctx) {
                any_split = true;
                match edge_slot {
                    0 => {
                        next_indices.push([ia, split_v, ic]);
                        next_indices.push([split_v, ib, ic]);
                    }
                    1 => {
                        next_indices.push([ia, ib, split_v]);
                        next_indices.push([ia, split_v, ic]);
                    }
                    _ => {
                        next_indices.push([ia, ib, split_v]);
                        next_indices.push([split_v, ib, ic]);
                    }
                }
            } else {
                next_indices.push([ia, ib, ic]);
            }
        }

        welded.indices = next_indices;
        if !any_split {
            break;
        }
    }

    welded
}

struct TJuncGrid<'a> {
    pts: &'a [Point3],
    buckets: &'a HashMap<[i64; 3], Vec<u32>>,
    cell: f64,
    eps: f64,
    eps_sq: f64,
}

fn find_t_junction_on_tri(tri: [u32; 3], ctx: &TJuncGrid<'_>) -> Option<(usize, u32)> {
    let [ia, ib, ic] = tri;
    let edges = [(ia, ib), (ib, ic), (ic, ia)];
    for (slot, (u, v)) in edges.into_iter().enumerate() {
        let a = ctx.pts[u as usize];
        let b = ctx.pts[v as usize];
        let ab = b - a;
        let len_sq = ab.norm_squared();
        if len_sq <= ctx.eps_sq * 4.0 {
            continue;
        }
        let min_x = ((a.x.min(b.x) - ctx.eps) / ctx.cell).floor() as i64;
        let max_x = ((a.x.max(b.x) + ctx.eps) / ctx.cell).ceil() as i64;
        let min_y = ((a.y.min(b.y) - ctx.eps) / ctx.cell).floor() as i64;
        let max_y = ((a.y.max(b.y) + ctx.eps) / ctx.cell).ceil() as i64;
        let min_z = ((a.z.min(b.z) - ctx.eps) / ctx.cell).floor() as i64;
        let max_z = ((a.z.max(b.z) + ctx.eps) / ctx.cell).ceil() as i64;

        let mut best: Option<(f64, u32)> = None;
        for gx in min_x..=max_x {
            for gy in min_y..=max_y {
                for gz in min_z..=max_z {
                    let Some(bucket) = ctx.buckets.get(&[gx, gy, gz]) else {
                        continue;
                    };
                    for &cand in bucket {
                        if cand == ia || cand == ib || cand == ic {
                            continue;
                        }
                        let p = ctx.pts[cand as usize];
                        let t = (p - a).dot(ab) / len_sq;
                        if t <= 1e-6 || t >= 1.0 - 1e-6 {
                            continue;
                        }
                        let proj = a + ab * t;
                        if proj.distance_squared(p) <= ctx.eps_sq
                            && best.is_none_or(|(bt, _)| t < bt)
                        {
                            best = Some((t, cand));
                        }
                    }
                }
            }
        }
        if let Some((_, split_v)) = best {
            return Some((slot, split_v));
        }
    }
    None
}

fn quantize(p: Point3, cell: f64) -> [i64; 3] {
    // Reserve one cell at both ends for the 27-neighbour search.
    p.to_array()
        .map(|x| ((x / cell).round() as i64).clamp(i64::MIN + 1, i64::MAX - 1))
}

/// Recomputes smooth area-weighted vertex normals from triangle geometry.
#[must_use]
pub fn recompute_vertex_normals(mesh: &TriangleMesh) -> TriangleMesh {
    let mut acc = vec![Vec3::ZERO; mesh.positions.len()];
    for &[ia, ib, ic] in &mesh.indices {
        let (Some(&pa), Some(&pb), Some(&pc)) = (
            mesh.positions.get(ia as usize),
            mesh.positions.get(ib as usize),
            mesh.positions.get(ic as usize),
        ) else {
            continue;
        };
        let weighted = (pb - pa).cross(pc - pa);
        acc[ia as usize] = acc[ia as usize] + weighted;
        acc[ib as usize] = acc[ib as usize] + weighted;
        acc[ic as usize] = acc[ic as usize] + weighted;
    }
    let normals = acc
        .into_iter()
        .map(|v| {
            occt_math::Dir3::try_from_vec(v)
                .map(occt_math::Dir3::as_vec)
                .unwrap_or(Vec3::Z)
        })
        .collect();
    TriangleMesh {
        positions: mesh.positions.clone(),
        normals,
        indices: mesh.indices.clone(),
    }
}

/// Propagates consistent triangle winding across shared edges via BFS and flips
/// any closed connected component whose signed volume is negative.
#[must_use]
pub fn fix_consistent_winding(mesh: &TriangleMesh, tol: Tolerance) -> TriangleMesh {
    let mut out = weld_mesh_vertices(mesh, tol);
    let n_tris = out.indices.len();
    let mut edge_to_tris: HashMap<(u32, u32), Vec<(usize, bool)>> = HashMap::new();
    for (ti, &[a, b, c]) in out.indices.iter().enumerate() {
        for (u, v) in [(a, b), (b, c), (c, a)] {
            let (key, forward) = if u < v {
                ((u, v), true)
            } else {
                ((v, u), false)
            };
            edge_to_tris.entry(key).or_default().push((ti, forward));
        }
    }

    let mut visited = vec![false; n_tris];
    let mut queue = std::collections::VecDeque::new();
    for start in 0..n_tris {
        if visited[start] {
            continue;
        }
        visited[start] = true;
        queue.push_back(start);
        let mut comp = Vec::new();
        while let Some(ti) = queue.pop_front() {
            comp.push(ti);
            let [a, b, c] = out.indices[ti];
            for (u, v) in [(a, b), (b, c), (c, a)] {
                let (key, dir) = if u < v {
                    ((u, v), true)
                } else {
                    ((v, u), false)
                };
                if let Some(adj) = edge_to_tris.get(&key) {
                    for &(nb, nb_dir) in adj {
                        if nb != ti && !visited[nb] {
                            // Neighbor must traverse shared edge in the opposite direction.
                            if nb_dir == dir {
                                out.indices[nb].swap(1, 2);
                            }
                            visited[nb] = true;
                            queue.push_back(nb);
                        }
                    }
                }
            }
        }
        let vol: f64 = comp
            .iter()
            .map(|&ti| {
                let [a, b, c] = out.indices[ti];
                let va = out.positions[a as usize] - Point3::ORIGIN;
                let vb = out.positions[b as usize] - Point3::ORIGIN;
                let vc = out.positions[c as usize] - Point3::ORIGIN;
                va.dot(vb.cross(vc)) / 6.0
            })
            .sum();
        if vol < 0.0 {
            for &ti in &comp {
                out.indices[ti].swap(1, 2);
            }
        }
    }
    recompute_vertex_normals(&out)
}
