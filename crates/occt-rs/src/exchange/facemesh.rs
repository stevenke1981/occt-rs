//! Watertight display mesh, one patch per face. Every edge is sampled from its
//! curve alone, so neighbouring patches share identical boundary points.

use occt_core::{KernelResult, TessellationParams, TriangleMesh};
use occt_topo::{BRepStore, FaceId, Oriented, Shell, ShellId};

use super::load::unsupported;
use super::{Body, ShapeSet};

/// Triangle limit of one display mesh, as in the Forma worker.
pub const MAX_TRIANGLES: usize = 2_500_000;
/// Vertex limit of one display mesh.
pub const MAX_VERTICES: usize = 5_000_000;

/// Triangles of one face, normals pointing out of the material.
#[derive(Debug, Clone)]
pub struct FaceMesh {
    /// Index into [`ShapeSet::parts`].
    pub part: usize,
    pub face: FaceId,
    pub mesh: TriangleMesh,
}

#[derive(Debug, Clone, Default)]
pub struct DisplayMesh {
    pub faces: Vec<FaceMesh>,
    pub triangles: usize,
    pub vertices: usize,
}

/// Oriented faces of a body, void shells included.
pub(super) fn body_faces(
    store: &BRepStore,
    body: Body,
) -> KernelResult<Vec<Oriented<occt_topo::Face>>> {
    match body {
        Body::Solid(id) => store.solid_faces(id),
        Body::Shell(id) => Ok(store.shell(id)?.faces.clone()),
    }
}

/// Shells of a body, the outer one first.
pub(super) fn body_shells(store: &BRepStore, body: Body) -> KernelResult<Vec<ShellId>> {
    match body {
        Body::Solid(id) => {
            let solid = store.solid(id)?;
            Ok(std::iter::once(solid.outer_shell)
                .chain(solid.inner_shells.iter().copied())
                .collect())
        }
        Body::Shell(id) => Ok(vec![id]),
    }
}

/// Meshes a single face. A temporary one-face shell is added to the store.
pub(super) fn mesh_face(
    store: &mut BRepStore,
    face: Oriented<occt_topo::Face>,
    params: TessellationParams,
) -> KernelResult<TriangleMesh> {
    let shell = store.add_shell(Shell::new(vec![face], false));
    occt_io::tessellate_trimmed_shell(store, shell, params)
}

/// Meshes every face of every part with chord error `tolerance` in millimetres.
pub fn display_mesh(set: &mut ShapeSet, tolerance: f64) -> KernelResult<DisplayMesh> {
    if !(1e-5..=1e4).contains(&tolerance) {
        return Err(unsupported(
            "the chord tolerance must lie between 0.00001 and 10000 mm",
        ));
    }
    let params = TessellationParams {
        linear_deflection: tolerance,
        angular_deflection: 0.3,
        ..TessellationParams::default()
    };
    let mut out = DisplayMesh::default();
    for part in 0..set.parts.len() {
        for face in body_faces(&set.store, set.parts[part].body)? {
            let mesh = mesh_face(&mut set.store, face, params)?;
            if mesh.indices.is_empty() {
                return Err(unsupported("a face produced no triangles"));
            }
            out.triangles += mesh.indices.len();
            out.vertices += mesh.positions.len();
            if out.triangles > MAX_TRIANGLES || out.vertices > MAX_VERTICES {
                return Err(unsupported(
                    "too many triangles, increase the chord tolerance",
                ));
            }
            out.faces.push(FaceMesh {
                part,
                face: face.id,
                mesh,
            });
        }
    }
    Ok(out)
}
