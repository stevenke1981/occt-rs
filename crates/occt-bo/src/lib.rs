#![forbid(unsafe_code)]

//! Pure-Rust B-Rep boolean operations crate (`TKBO` / `BRepAlgoAPI_Fuse`, `Cut`, `Common`).
//!
//! Combines `occt-mesh`'s BSP CSG engine with topological vertex welding, shared-edge
//! reconstruction, and connected-shell signed-volume classification (`outer_shell` vs
//! cavity `inner_shells`).

use std::collections::{HashMap, VecDeque};
use std::sync::Arc;

use occt_core::{Curve3d, KernelError, KernelResult, ParamRange, TriangleMesh, UvRange};
use occt_geom::{Line3d, Plane};
use occt_math::{Ax3, Dir3, Point3, Tolerance, Vec3};
use occt_mesh::{boolean_mesh, resolve_t_junctions};
use occt_topo::{
    BRepStore, Edge, EdgeId, Face, Orientation, Oriented, Shell, Solid, SolidId, VertexId, Wire,
};

pub mod clip;
mod exact;
pub use exact::{
    boolean_solids_exact, exact_solid_measure, general_boolean_solids, tessellate_height_field,
    tessellate_trimmed_solid,
};
pub mod multi;
pub mod unify;

pub use clip::{boolean_meshes_to_solid_unified, split_mesh_by_plane, split_mesh_to_solids};
pub use multi::{cut_all_meshes, fuse_all_meshes, offset_mesh_shell};
pub use occt_mesh::BooleanOp;
pub use unify::unify_same_domain;

/// Runs a boolean operation (`Fuse`, `Cut`, `Common`) on two closed solid meshes and
/// reconstructs a B-Rep solid (with cavity shells automatically placed in `inner_shells`).
pub fn boolean_meshes_to_solid(
    store: &mut BRepStore,
    mesh_a: &TriangleMesh,
    mesh_b: &TriangleMesh,
    op: BooleanOp,
    tol: Tolerance,
) -> KernelResult<SolidId> {
    let raw_mesh = boolean_mesh(mesh_a, mesh_b, op)?;
    let healed = resolve_t_junctions(&raw_mesh, tol);
    mesh_to_brep_solid(store, &healed, tol)
}

/// Convenience wrapper for [`boolean_meshes_to_solid`] with [`BooleanOp::Fuse`].
pub fn fuse_meshes(
    store: &mut BRepStore,
    a: &TriangleMesh,
    b: &TriangleMesh,
    tol: Tolerance,
) -> KernelResult<SolidId> {
    boolean_meshes_to_solid(store, a, b, BooleanOp::Fuse, tol)
}

/// Convenience wrapper for [`boolean_meshes_to_solid`] with [`BooleanOp::Cut`].
pub fn cut_meshes(
    store: &mut BRepStore,
    a: &TriangleMesh,
    b: &TriangleMesh,
    tol: Tolerance,
) -> KernelResult<SolidId> {
    boolean_meshes_to_solid(store, a, b, BooleanOp::Cut, tol)
}

/// Convenience wrapper for [`boolean_meshes_to_solid`] with [`BooleanOp::Common`].
pub fn common_meshes(
    store: &mut BRepStore,
    a: &TriangleMesh,
    b: &TriangleMesh,
    tol: Tolerance,
) -> KernelResult<SolidId> {
    boolean_meshes_to_solid(store, a, b, BooleanOp::Common, tol)
}

/// Converts a closed oriented `TriangleMesh` into a `BRepStore` `SolidId` with shared
/// `Line3d` edges, planar `Plane` faces, and signed-volume shell classification.
pub fn mesh_to_brep_solid(
    store: &mut BRepStore,
    mesh: &TriangleMesh,
    tol: Tolerance,
) -> KernelResult<SolidId> {
    let cell = tol.confusion.max(1e-7);
    let cell_sq = cell * cell;
    let deg_eps = cell_sq.max(1e-18);

    // Spatial quantization with 27-neighbor search prevents rounding-boundary splits.
    let mut grid: HashMap<[i64; 3], Vec<VertexId>> = HashMap::new();
    let mut vert_points: HashMap<VertexId, Point3> = HashMap::new();
    let mut mapped: Vec<VertexId> = Vec::with_capacity(mesh.positions.len());

    for &p in &mesh.positions {
        if !p.is_finite() {
            return Err(KernelError::InvalidParameter {
                context: "mesh_to_brep_solid",
                detail: "mesh contains non-finite vertex".to_owned(),
            });
        }
        let base_key = quantize(p, cell);
        let mut found = None;
        'search: for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let k = [base_key[0] + dx, base_key[1] + dy, base_key[2] + dz];
                    if let Some(bucket) = grid.get(&k) {
                        for &vid in bucket {
                            if vert_points
                                .get(&vid)
                                .is_some_and(|vp| vp.distance_squared(p) <= cell_sq)
                            {
                                found = Some(vid);
                                break 'search;
                            }
                        }
                    }
                }
            }
        }
        let vid = match found {
            Some(v) => v,
            None => {
                let v = store.add_vertex(p, cell);
                vert_points.insert(v, p);
                grid.entry(base_key).or_default().push(v);
                v
            }
        };
        mapped.push(vid);
    }

    let mut edge_map: HashMap<(u32, u32), EdgeId> = HashMap::new();
    let mut tri_records: Vec<(Oriented<Face>, [VertexId; 3], f64)> = Vec::new();
    let mut edge_to_tris: HashMap<EdgeId, Vec<usize>> = HashMap::new();

    for &[ia, ib, ic] in &mesh.indices {
        let (Some(&va), Some(&vb), Some(&vc)) = (
            mapped.get(ia as usize),
            mapped.get(ib as usize),
            mapped.get(ic as usize),
        ) else {
            return Err(KernelError::InvalidParameter {
                context: "mesh_to_brep_solid",
                detail: "triangle index out of bounds".to_owned(),
            });
        };
        if va == vb || vb == vc || vc == va {
            continue;
        }
        let (pa, pb, pc) = (vert_points[&va], vert_points[&vb], vert_points[&vc]);
        let cross = (pb - pa).cross(pc - pa);
        if cross.norm_squared() <= deg_eps * deg_eps {
            continue;
        }
        let Some(normal) = Dir3::try_from_vec(cross) else {
            continue;
        };
        let dv = Vec3::new(pa.x, pa.y, pa.z)
            .dot(Vec3::new(pb.x, pb.y, pb.z).cross(Vec3::new(pc.x, pc.y, pc.z)))
            / 6.0;

        let mut wire_edges = Vec::with_capacity(3);
        let mut eids = Vec::with_capacity(3);
        for (vs, ve) in [(va, vb), (vb, vc), (vc, va)] {
            let (lo, hi, orient) = if vs.index() < ve.index() {
                (vs, ve, Orientation::Forward)
            } else {
                (ve, vs, Orientation::Reversed)
            };
            let key = (lo.index(), hi.index());
            let eid = if let Some(&existing) = edge_map.get(&key) {
                existing
            } else {
                let curve = Line3d::from_points(vert_points[&lo], vert_points[&hi])?;
                let range = curve.domain();
                let created = store.add_edge(Edge {
                    start: lo,
                    end: hi,
                    curve: Some(Arc::new(curve)),
                    range,
                    tolerance: cell,
                    is_degenerated: false,
                });
                edge_map.insert(key, created);
                created
            };
            wire_edges.push(Oriented::new(eid, orient));
            eids.push(eid);
        }

        let frame = Ax3::from_origin_and_z(pa, normal);
        let uv = tri_uv(&frame, pa, pb, pc)?;
        let wire = store.add_wire(Wire::new(wire_edges, true));
        let fid = store.add_face(Face {
            surface: Arc::new(Plane::new(frame, uv)),
            outer_wire: wire,
            inner_wires: Vec::new(),
            orientation: Orientation::Forward,
            tolerance: cell,
        });
        let rec_idx = tri_records.len();
        for eid in eids {
            edge_to_tris.entry(eid).or_default().push(rec_idx);
        }
        tri_records.push((Oriented::forward(fid), [va, vb, vc], dv));
    }

    if tri_records.is_empty() {
        return Err(KernelError::DegenerateGeometry {
            context: "mesh_to_brep_solid(no valid triangles)",
        });
    }

    // Group connected face components via BFS across shared edges.
    let mut visited = vec![false; tri_records.len()];
    let mut shells: Vec<(f64, occt_topo::ShellId)> = Vec::new();
    for start in 0..tri_records.len() {
        if visited[start] {
            continue;
        }
        let mut queue = VecDeque::new();
        queue.push_back(start);
        visited[start] = true;
        let mut comp_faces = Vec::new();
        let mut comp_vol = 0.0;
        while let Some(idx) = queue.pop_front() {
            let (of, _, dv) = tri_records[idx];
            comp_faces.push(of);
            comp_vol += dv;
            let face = store.face(of.id)?;
            for oe in &store.wire(face.outer_wire)?.edges {
                if let Some(neighbors) = edge_to_tris.get(&oe.id) {
                    for &nb in neighbors {
                        if !visited[nb] {
                            visited[nb] = true;
                            queue.push_back(nb);
                        }
                    }
                }
            }
        }
        let sid = store.add_shell(Shell::new(comp_faces, true));
        shells.push((comp_vol, sid));
    }

    // Shell with the largest signed volume becomes outer_shell; remaining shells become inner cavities.
    shells.sort_by(|a, b| b.0.total_cmp(&a.0));
    let outer = shells[0].1;
    let inners: Vec<_> = shells.into_iter().skip(1).map(|(_, sid)| sid).collect();
    Ok(store.add_solid(Solid::new(outer, inners)))
}

fn quantize(p: Point3, cell: f64) -> [i64; 3] {
    [
        (p.x / cell).round() as i64,
        (p.y / cell).round() as i64,
        (p.z / cell).round() as i64,
    ]
}

fn tri_uv(frame: &Ax3, pa: Point3, pb: Point3, pc: Point3) -> KernelResult<UvRange> {
    let (mut u0, mut u1) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut v0, mut v1) = (f64::INFINITY, f64::NEG_INFINITY);
    for p in [pa, pb, pc] {
        let (u, v, _) = frame.to_local_coords(p);
        u0 = u0.min(u);
        u1 = u1.max(u);
        v0 = v0.min(v);
        v1 = v1.max(v);
    }
    Ok(UvRange::new(
        ParamRange::try_new(u0, u1.max(u0 + 1e-9))?,
        ParamRange::try_new(v0, v1.max(v0 + 1e-9))?,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use occt_topo::{validate_solid, validate_solid_geometry};

    fn box_mesh(x0: f64, y0: f64, z0: f64, x1: f64, y1: f64, z1: f64) -> TriangleMesh {
        TriangleMesh {
            positions: vec![
                Point3::new(x0, y0, z0),
                Point3::new(x1, y0, z0),
                Point3::new(x1, y1, z0),
                Point3::new(x0, y1, z0),
                Point3::new(x0, y0, z1),
                Point3::new(x1, y0, z1),
                Point3::new(x1, y1, z1),
                Point3::new(x0, y1, z1),
            ],
            normals: vec![Vec3::Z; 8],
            indices: vec![
                [0, 2, 1],
                [0, 3, 2],
                [4, 5, 6],
                [4, 6, 7],
                [0, 1, 5],
                [0, 5, 4],
                [2, 3, 7],
                [2, 7, 6],
                [1, 2, 6],
                [1, 6, 5],
                [3, 0, 4],
                [3, 4, 7],
            ],
        }
    }

    #[test]
    fn boolean_cut_cavity_produces_brep_with_inner_shell() {
        let mut store = BRepStore::new();
        let outer = box_mesh(0.0, 0.0, 0.0, 4.0, 4.0, 4.0);
        let inner = box_mesh(1.0, 1.0, 1.0, 3.0, 3.0, 3.0);
        let solid = cut_meshes(&mut store, &outer, &inner, Tolerance::STANDARD).expect("cut");
        assert_eq!(store.solid(solid).expect("s").inner_shells.len(), 1);
        let report = validate_solid(&store, solid).expect("validate");
        assert!(report.is_closed_manifold);
        assert_eq!(report.euler_characteristic, 4);
        validate_solid_geometry(&store, solid, Tolerance::STANDARD).expect("geom");

        // Unify coplanar triangles: 4x4x4 outer box (6 faces) + 2x2x2 cavity (6 faces) = 12 faces!
        let unified = unify_same_domain(&mut store, solid, Tolerance::STANDARD).expect("unify");
        let u_rep = validate_solid(&store, unified).expect("u rep");
        assert!(u_rep.is_closed_manifold);
        assert_eq!(u_rep.face_count, 12);
        assert_eq!(u_rep.euler_characteristic, 4);
        validate_solid_geometry(&store, unified, Tolerance::STANDARD).expect("u geom");

        // Fuse two overlapping boxes -> 6 merged Plane faces!
        let b1 = box_mesh(0.0, 0.0, 0.0, 2.0, 2.0, 2.0);
        let b2 = box_mesh(1.0, 0.0, 0.0, 3.0, 2.0, 2.0);
        let fused = fuse_meshes(&mut store, &b1, &b2, Tolerance::STANDARD).expect("fuse");
        let f_uni = unify_same_domain(&mut store, fused, Tolerance::STANDARD).expect("f uni");
        let f_rep = validate_solid(&store, f_uni).expect("f rep");
        assert!(f_rep.is_closed_manifold);
        assert_eq!(f_rep.face_count, 6);
        assert_eq!(f_rep.edge_count, 12);
        assert_eq!(f_rep.vertex_count, 8);
    }

    #[test]
    fn split_mesh_by_plane_halves_box_exactly() {
        let b = box_mesh(0.0, 0.0, 0.0, 4.0, 3.0, 2.0);
        let (above, below) =
            split_mesh_by_plane(&b, Point3::new(1.0, 0.0, 0.0), Dir3::X, Tolerance::STANDARD)
                .expect("split x");
        let va = above.expect("above").signed_volume();
        let vb = below.expect("below").signed_volume();
        assert!((va - 18.0).abs() < 1e-6, "va={va}");
        assert!((vb - 6.0).abs() < 1e-6, "vb={vb}");

        let diag_n = Dir3::try_new(1.0, 0.0, 1.0).expect("diag");
        let (da, db) =
            split_mesh_by_plane(&b, Point3::new(2.0, 1.5, 1.0), diag_n, Tolerance::STANDARD)
                .expect("split diag");
        let dva = da.expect("da").signed_volume();
        let dvb = db.expect("db").signed_volume();
        assert!((dva - 12.0).abs() < 1e-5, "dva={dva}");
        assert!((dvb - 12.0).abs() < 1e-5, "dvb={dvb}");

        let mut store = BRepStore::new();
        let (sa, sb) = split_mesh_to_solids(
            &mut store,
            &b,
            Point3::new(1.0, 0.0, 0.0),
            Dir3::X,
            Tolerance::STANDARD,
        )
        .expect("split solids");
        let rep_a = validate_solid(&store, sa.expect("sa")).expect("rep a");
        let rep_b = validate_solid(&store, sb.expect("sb")).expect("rep b");
        assert!(rep_a.is_closed_manifold && rep_b.is_closed_manifold);
        assert_eq!(rep_a.face_count, 6);
        assert_eq!(rep_b.face_count, 6);
    }
}
