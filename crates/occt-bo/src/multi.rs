//! Multi-tool boolean batching (`BRepAlgoAPI_Fuse` / `Cut` over lists) and closed-mesh
//! inward/outward hollow shell offsetting (`BRepOffset_MakeSimpleOffset`).

use occt_core::{KernelError, KernelResult, TriangleMesh};
use occt_math::{Tolerance, Vec3};
use occt_mesh::{
    BooleanOp, boolean_mesh, recompute_vertex_normals, resolve_t_junctions, weld_mesh_vertices,
};
use occt_topo::{BRepStore, SolidId};

use crate::{mesh_to_brep_solid, unify_same_domain};

/// Fuses one or more closed solid meshes together and returns a unified B-Rep solid.
pub fn fuse_all_meshes(
    store: &mut BRepStore,
    meshes: &[TriangleMesh],
    tol: Tolerance,
) -> KernelResult<SolidId> {
    let Some((first, rest)) = meshes.split_first() else {
        return Err(KernelError::InvalidParameter {
            context: "fuse_all_meshes",
            detail: "meshes must be non-empty".to_owned(),
        });
    };
    let mut acc = first.clone();
    for tool in rest {
        acc = boolean_mesh(&acc, tool, BooleanOp::Fuse)?;
    }
    let healed = resolve_t_junctions(&acc, tol);
    let sid = mesh_to_brep_solid(store, &healed, tol)?;
    unify_same_domain(store, sid, tol)
}

/// Sequentially subtracts every tool mesh in `tools` from `base`, returning a unified B-Rep solid.
pub fn cut_all_meshes(
    store: &mut BRepStore,
    base: &TriangleMesh,
    tools: &[TriangleMesh],
    tol: Tolerance,
) -> KernelResult<SolidId> {
    let mut acc = base.clone();
    for tool in tools {
        acc = boolean_mesh(&acc, tool, BooleanOp::Cut)?;
    }
    let healed = resolve_t_junctions(&acc, tol);
    let sid = mesh_to_brep_solid(store, &healed, tol)?;
    unify_same_domain(store, sid, tol)
}

/// Builds a closed hollow thick-walled shell mesh from a closed outward-oriented `mesh` by
/// retaining the outer shell and adding an inward-offset, inverted inner cavity shell.
///
/// Positive `thickness` places the inner wall inside `mesh`.
pub fn offset_mesh_shell(
    mesh: &TriangleMesh,
    thickness: f64,
    tol: Tolerance,
) -> KernelResult<TriangleMesh> {
    if !thickness.is_finite() || thickness <= 0.0 {
        return Err(KernelError::InvalidParameter {
            context: "offset_mesh_shell",
            detail: "thickness must be finite and > 0".to_owned(),
        });
    }
    if mesh.indices.is_empty() || mesh.positions.is_empty() {
        return Err(KernelError::InvalidParameter {
            context: "offset_mesh_shell",
            detail: "mesh must be non-empty".to_owned(),
        });
    }
    let welded = weld_mesh_vertices(mesh, tol);
    let outer = recompute_vertex_normals(&welded);

    let mut inner_pos = Vec::with_capacity(outer.positions.len());
    for (&p, &n) in outer.positions.iter().zip(&outer.normals) {
        let dir = if n.norm_squared() > 1e-18 {
            n / n.norm()
        } else {
            Vec3::ZERO
        };
        inner_pos.push(p - dir * thickness);
    }
    let inner_indices: Vec<[u32; 3]> = outer.indices.iter().map(|&[a, b, c]| [a, c, b]).collect();
    let inner = recompute_vertex_normals(&TriangleMesh {
        positions: inner_pos,
        normals: vec![Vec3::ZERO; outer.positions.len()],
        indices: inner_indices,
    });
    let mut combined = outer;
    combined.append(&inner)?;
    if combined.signed_volume() <= 0.0 {
        return Err(KernelError::InvalidParameter {
            context: "offset_mesh_shell",
            detail: "thickness exceeds shell bounds (inverted or zero volume)".to_owned(),
        });
    }
    Ok(combined)
}

#[cfg(test)]
mod tests {
    use super::*;
    use occt_math::Point3;
    use occt_topo::validate_solid;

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
    fn fuse_all_cut_all_and_offset_shell() {
        let mut store = BRepStore::new();
        let a = box_mesh(0.0, 0.0, 0.0, 2.0, 2.0, 2.0);
        let b = box_mesh(1.0, 0.0, 0.0, 3.0, 2.0, 2.0);
        let c = box_mesh(2.0, 0.0, 0.0, 4.0, 2.0, 2.0);
        let fused =
            fuse_all_meshes(&mut store, &[a.clone(), b, c], Tolerance::STANDARD).expect("fuse all");
        let rep = validate_solid(&store, fused).expect("rep");
        assert!(rep.is_closed_manifold);
        assert_eq!(rep.face_count, 6);

        let cut1 = box_mesh(0.0, 0.0, 0.0, 1.0, 2.0, 2.0);
        let cut2 = box_mesh(1.5, 0.0, 0.0, 2.0, 2.0, 2.0);
        let rem =
            cut_all_meshes(&mut store, &a, &[cut1, cut2], Tolerance::STANDARD).expect("cut all");
        let r_rep = validate_solid(&store, rem).expect("r rep");
        assert!(r_rep.is_closed_manifold);
        assert_eq!(r_rep.face_count, 6);

        let outer = box_mesh(0.0, 0.0, 0.0, 4.0, 4.0, 4.0);
        let shelled = offset_mesh_shell(&outer, 0.5, Tolerance::STANDARD).expect("shell");
        assert_eq!(shelled.triangle_count(), 24);
        assert!(shelled.signed_volume() > 0.0 && shelled.signed_volume() < 64.0);
    }
}
