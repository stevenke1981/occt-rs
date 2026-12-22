//! Sewing the faces of several open shapes into one shell.

use std::collections::{HashMap, HashSet};

use occt_core::KernelResult;
use occt_math::Tolerance;
use occt_topo::{BRepStore, FaceId, SewOptions, ShellId, sew_faces_with, solid_from_shell};

use super::load::unsupported;
use super::{Body, Part, ShapeSet};

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SewReport {
    pub faces: usize,
    pub merged_edges: usize,
    pub free_edges: usize,
    pub split_edges: usize,
    pub max_gap: f64,
    /// The shell was closed and became a solid.
    pub solid: bool,
}

fn connected(store: &BRepStore, shell: ShellId) -> KernelResult<bool> {
    let faces = &store.shell(shell)?.faces;
    let mut owners: HashMap<_, Vec<usize>> = HashMap::new();
    let mut edges = Vec::with_capacity(faces.len());
    for (i, face) in faces.iter().enumerate() {
        let face = store.face(face.id)?;
        let mut own = Vec::new();
        for &wire in std::iter::once(&face.outer_wire).chain(&face.inner_wires) {
            for edge in &store.wire(wire)?.edges {
                owners.entry(edge.id).or_default().push(i);
                own.push(edge.id);
            }
        }
        edges.push(own);
    }
    let mut seen = HashSet::from([0]);
    let mut stack = vec![0];
    while let Some(i) = stack.pop() {
        for id in edges.get(i).into_iter().flatten() {
            for &j in owners.get(id).into_iter().flatten() {
                if seen.insert(j) {
                    stack.push(j);
                }
            }
        }
    }
    Ok(seen.len() == faces.len())
}

/// Replaces all parts, which must be open shapes, by the one shell (or solid)
/// that sewing their faces within `tolerance` millimetres produces.
pub fn sew(set: &mut ShapeSet, tolerance: f64) -> KernelResult<SewReport> {
    if !(1e-7..=1e4).contains(&tolerance) {
        return Err(unsupported(
            "the sewing tolerance must lie between 0.0000001 and 10000 mm",
        ));
    }
    let mut faces: Vec<FaceId> = Vec::new();
    for part in &set.parts {
        let Body::Shell(id) = part.body else {
            return Err(unsupported("solids cannot be sewn, select open surfaces"));
        };
        faces.extend(set.store.shell(id)?.faces.iter().map(|f| f.id));
    }
    let tol = Tolerance {
        confusion: tolerance,
        ..Tolerance::STANDARD
    };
    let sewn = sew_faces_with(
        &mut set.store,
        &faces,
        &SewOptions {
            tolerance: tol,
            split_edges: true,
        },
    )?;
    if sewn.merged_edges == 0
        || sewn.non_manifold_edges != 0
        || sewn.inconsistent_edges != 0
        || set.store.shell(sewn.shell)?.faces.len() != faces.len()
        || !connected(&set.store, sewn.shell)?
    {
        return Err(unsupported(
            "the faces do not form a single shell, check shared edges or the tolerance",
        ));
    }
    let body = if sewn.is_closed_manifold {
        Body::Solid(solid_from_shell(&mut set.store, sewn.shell, tol)?)
    } else {
        Body::Shell(sewn.shell)
    };
    let name = set
        .parts
        .first()
        .map(|p| p.name.clone())
        .unwrap_or_default();
    set.parts = vec![Part {
        body,
        name,
        color: None,
        placement: occt_math::Trsf::IDENTITY,
    }];
    Ok(SewReport {
        faces: faces.len(),
        merged_edges: sewn.merged_edges,
        free_edges: sewn.free_edges,
        split_edges: sewn.split_edges,
        max_gap: sewn.max_gap,
        solid: sewn.is_closed_manifold,
    })
}
