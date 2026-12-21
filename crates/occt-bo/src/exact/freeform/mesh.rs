//! Tessellation of a recognized spline height field with matching boundary samples.

use super::graph::HeightField;
use occt_core::{KernelResult, TessellationParams, TriangleMesh};
use occt_math::{Dir3, Point3, Tolerance};
use occt_mesh::SurfaceTessellator;
use occt_topo::{BRepStore, SolidId};

/// Tessellates a recognized rectangular spline height field. Other shapes return
/// `None` so the caller can apply its ordinary B-Rep tessellation path.
pub fn tessellate_height_field(
    store: &BRepStore,
    id: SolidId,
    params: TessellationParams,
) -> KernelResult<Option<TriangleMesh>> {
    let graph = match HeightField::read(store, id, Tolerance::STANDARD.confusion) {
        Ok(Some(graph)) => graph,
        Ok(None) | Err(occt_core::KernelError::UnsupportedOperation { .. }) => return Ok(None),
        Err(error) => return Err(error),
    };
    let (nu, nv) = SurfaceTessellator::estimate_surface_subdivisions(&graph.roof, params)?;
    let mut result =
        SurfaceTessellator::tessellate_surface_with_subdivisions(&graph.roof, false, nu, nv)?;
    let stride = nu + 1;
    // Every shared position comes from the roof grid. Wall and base vertices
    // retain their own normals so the edges stay sharp.
    let boundary = [
        (0..=nu).collect::<Vec<_>>(),
        (0..=nv).map(|j| j * stride + nu).collect(),
        (0..=nu).rev().map(|i| nv * stride + i).collect(),
        (0..=nv).rev().map(|j| j * stride).collect(),
    ];
    let downward = |p: Point3| Point3::new(p.x, p.y, graph.floor);
    let mut bottom = TriangleMesh::new();
    bottom.positions.push(Point3::new(
        graph.min[0].midpoint(graph.max[0]),
        graph.min[1].midpoint(graph.max[1]),
        graph.floor,
    ));
    let mut sides = TriangleMesh::new();
    let normals = [Dir3::NEG_Y, Dir3::X, Dir3::Y, Dir3::NEG_X];
    for (edge, normal) in boundary.iter().zip(normals) {
        for &i in edge.iter().take(edge.len() - 1) {
            bottom.positions.push(downward(result.positions[i]));
        }
        let mut wall = TriangleMesh::new();
        for &i in edge {
            let top = result.positions[i];
            wall.positions.extend([downward(top), top]);
        }
        wall.normals.resize(wall.positions.len(), normal.as_vec());
        for i in (0..2 * (edge.len() - 1) as u32).step_by(2) {
            wall.indices.extend([[i, i + 2, i + 3], [i, i + 3, i + 1]]);
        }
        sides.append(&wall)?;
    }
    bottom
        .normals
        .resize(bottom.positions.len(), Dir3::NEG_Z.as_vec());
    let n = bottom.positions.len() as u32 - 1;
    bottom.indices.extend((1..=n).map(|i| [0, i % n + 1, i]));
    result.append(&sides)?;
    result.append(&bottom)?;
    Ok(Some(result))
}
