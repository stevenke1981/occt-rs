//! Watertight 1-to-4 midpoint triangle subdivision preserving outward winding.

use std::collections::HashMap;

use occt_core::TriangleMesh;
use occt_math::Vec3;

/// Splits every triangle into 4 coplanar sub-triangles using shared edge midpoints,
/// preserving watertight topology and computing smooth vertex normals afterward.
#[must_use]
pub fn subdivide_mesh_midpoint(mesh: &TriangleMesh) -> TriangleMesh {
    let mut positions = mesh.positions.clone();
    let mut midpoints: HashMap<(u32, u32), u32> = HashMap::new();
    let mut indices = Vec::with_capacity(mesh.indices.len() * 4);

    let mut get_mid = |u: u32, v: u32, pos: &mut Vec<occt_math::Point3>| -> u32 {
        let key = if u < v { (u, v) } else { (v, u) };
        if let Some(&idx) = midpoints.get(&key) {
            return idx;
        }
        let m = pos[u as usize].midpoint(pos[v as usize]);
        let idx = pos.len() as u32;
        pos.push(m);
        midpoints.insert(key, idx);
        idx
    };

    for &[a, b, c] in &mesh.indices {
        let mab = get_mid(a, b, &mut positions);
        let mbc = get_mid(b, c, &mut positions);
        let mca = get_mid(c, a, &mut positions);
        indices.push([a, mab, mca]);
        indices.push([mab, b, mbc]);
        indices.push([mca, mbc, c]);
        indices.push([mab, mbc, mca]);
    }

    let normals = vec![Vec3::Z; positions.len()];
    let out = TriangleMesh {
        positions,
        normals,
        indices,
    };
    crate::repair::recompute_vertex_normals(&out)
}
