//! Half-space plane clipping / splitting (`BRepAlgoAPI_Splitter`) and unified boolean helpers.

use occt_core::{KernelError, KernelResult, TriangleMesh};
use occt_math::{BBox3, Dir3, Point3, Tolerance, Vec3};
use occt_mesh::{BooleanOp, boolean_mesh, resolve_t_junctions};
use occt_topo::{BRepStore, SolidId};

use crate::{boolean_meshes_to_solid, mesh_to_brep_solid, unify_same_domain};

/// Executes a boolean operation, reconstructs a B-Rep solid, and merges coplanar faces.
pub fn boolean_meshes_to_solid_unified(
    store: &mut BRepStore,
    mesh_a: &TriangleMesh,
    mesh_b: &TriangleMesh,
    op: BooleanOp,
    tol: Tolerance,
) -> KernelResult<SolidId> {
    let raw = boolean_meshes_to_solid(store, mesh_a, mesh_b, op, tol)?;
    unify_same_domain(store, raw, tol)
}

/// Splits a closed solid triangle mesh by the plane `(origin, normal)`, returning
/// `(above, below)` watertight closed meshes (either side is `None` if empty).
pub fn split_mesh_by_plane(
    mesh: &TriangleMesh,
    plane_origin: Point3,
    plane_normal: Dir3,
    tol: Tolerance,
) -> KernelResult<(Option<TriangleMesh>, Option<TriangleMesh>)> {
    let bbox = BBox3::from_points(mesh.positions.iter().copied()).ok_or(
        KernelError::InvalidParameter {
            context: "split_mesh_by_plane",
            detail: "mesh must be non-empty".to_owned(),
        },
    )?;
    let center = bbox.center();
    let diag = bbox.size().norm().max(1.0);
    let extent = (diag + center.distance(plane_origin)) * 4.0;
    let half_w = extent;
    let u = plane_normal.any_orthogonal();
    let v = Dir3::try_from_vec(plane_normal.cross(u)).unwrap_or(Dir3::Y);

    let pos_slab = make_oriented_box(plane_origin, u, v, plane_normal, half_w, 0.0, extent);
    let neg_slab = make_oriented_box(plane_origin, u, v, plane_normal, half_w, -extent, 0.0);

    let above = clip_side(mesh, &pos_slab, tol)?;
    let below = clip_side(mesh, &neg_slab, tol)?;
    Ok((above, below))
}

/// Splits a closed mesh by `(origin, normal)` and reconstructs unified B-Rep solids `(above, below)`.
pub fn split_mesh_to_solids(
    store: &mut BRepStore,
    mesh: &TriangleMesh,
    plane_origin: Point3,
    plane_normal: Dir3,
    tol: Tolerance,
) -> KernelResult<(Option<SolidId>, Option<SolidId>)> {
    let (above_opt, below_opt) = split_mesh_by_plane(mesh, plane_origin, plane_normal, tol)?;
    let above = match above_opt {
        Some(m) => {
            let sid = mesh_to_brep_solid(store, &m, tol)?;
            Some(unify_same_domain(store, sid, tol)?)
        }
        None => None,
    };
    let below = match below_opt {
        Some(m) => {
            let sid = mesh_to_brep_solid(store, &m, tol)?;
            Some(unify_same_domain(store, sid, tol)?)
        }
        None => None,
    };
    Ok((above, below))
}

fn clip_side(
    mesh: &TriangleMesh,
    slab: &TriangleMesh,
    tol: Tolerance,
) -> KernelResult<Option<TriangleMesh>> {
    let raw = match boolean_mesh(mesh, slab, BooleanOp::Common) {
        Ok(m) => m,
        Err(KernelError::DegenerateGeometry { .. }) => return Ok(None),
        Err(e) => return Err(e),
    };
    if raw.indices.is_empty() || raw.signed_volume().abs() <= tol.confusion.max(1e-9) {
        return Ok(None);
    }
    Ok(Some(resolve_t_junctions(&raw, tol)))
}

fn make_oriented_box(
    origin: Point3,
    u: Dir3,
    v: Dir3,
    n: Dir3,
    half_uv: f64,
    z0: f64,
    z1: f64,
) -> TriangleMesh {
    let pt = |x: f64, y: f64, z: f64| origin + u * x + v * y + n * z;
    let positions = vec![
        pt(-half_uv, -half_uv, z0),
        pt(half_uv, -half_uv, z0),
        pt(half_uv, half_uv, z0),
        pt(-half_uv, half_uv, z0),
        pt(-half_uv, -half_uv, z1),
        pt(half_uv, -half_uv, z1),
        pt(half_uv, half_uv, z1),
        pt(-half_uv, half_uv, z1),
    ];
    let normals = vec![Vec3::Z; 8];
    let indices = vec![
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
    ];
    TriangleMesh {
        positions,
        normals,
        indices,
    }
}
