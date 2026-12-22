//! Topological healing (`ShapeFix_Shape`-style): re-sews faces with orientation repair,
//! collapses edges whose endpoints welded together, clamps entity tolerances, and reports
//! the resulting manifold diagnostics without mutating the input solid.

use std::collections::HashSet;

use occt_core::{KernelError, KernelResult};
use occt_math::Tolerance;

use crate::boundary::shell_diagnostics;
use crate::curve_match::Segment;
use crate::fix::signed_volume;
use crate::sewing::{SewOptions, sew_faces_with};
use crate::store::BRepStore;
use crate::tolerance::{ToleranceStats, analyze_solid_tolerance, limit_shell_tolerances};
use crate::types::{EdgeId, Face, FaceId, Oriented, Shell, ShellId, Solid, SolidId, Wire, WireId};

/// Options controlling [`heal_shell`] and [`heal_solid`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HealOptions {
    /// Sewing/welding tolerance applied while healing.
    pub tolerance: Tolerance,
    /// Drop non-degenerate edges no longer than the tolerance whose endpoints
    /// welded to the same vertex.
    pub remove_collapsed_edges: bool,
    /// Optional inclusive `[min, max]` bounds used to clamp vertex/edge/face tolerances.
    pub clamp_tolerances: Option<(f64, f64)>,
}

impl Default for HealOptions {
    fn default() -> Self {
        Self {
            tolerance: Tolerance::STANDARD,
            remove_collapsed_edges: true,
            clamp_tolerances: None,
        }
    }
}

/// Result of healing one shell from a list of faces.
#[derive(Debug, Clone, PartialEq)]
pub struct HealShellResult {
    pub shell: ShellId,
    pub welded_vertices: usize,
    pub merged_edges: usize,
    pub removed_collapsed_edges: usize,
    pub flipped_faces: usize,
    pub free_edges: usize,
    pub non_manifold_edges: usize,
    pub inconsistent_edges: usize,
    pub is_closed_manifold: bool,
}

/// Result of healing all shells of a solid.
#[derive(Debug, Clone, PartialEq)]
pub struct HealSolidResult {
    pub solid: SolidId,
    pub shells: Vec<HealShellResult>,
    pub welded_vertices: usize,
    pub merged_edges: usize,
    pub removed_collapsed_edges: usize,
    pub flipped_faces: usize,
    pub free_edges: usize,
    pub non_manifold_edges: usize,
    pub inconsistent_edges: usize,
    pub is_closed_manifold: bool,
    pub tolerance_before: ToleranceStats,
    pub tolerance_after: ToleranceStats,
}

/// Re-sews independent faces into a healed shell.
pub fn heal_shell(
    store: &mut BRepStore,
    face_ids: &[FaceId],
    options: HealOptions,
) -> KernelResult<HealShellResult> {
    validate_options(&options)?;
    let sewn = sew_faces_with(
        store,
        face_ids,
        &SewOptions {
            tolerance: options.tolerance,
            split_edges: true,
        },
    )?;
    let mut shell = sewn.shell;
    let removed_collapsed_edges = if options.remove_collapsed_edges {
        let (healed, removed) = remove_collapsed_edges(store, shell, options.tolerance.confusion)?;
        shell = healed;
        removed
    } else {
        0
    };
    if let Some((min_tol, max_tol)) = options.clamp_tolerances {
        shell = limit_shell_tolerances(store, shell, min_tol, max_tol)?;
    }
    let diagnostics = shell_diagnostics(store, &store.shell(shell)?.faces)?;
    Ok(HealShellResult {
        shell,
        welded_vertices: sewn.welded_vertices,
        merged_edges: sewn.merged_edges,
        removed_collapsed_edges,
        flipped_faces: sewn.flipped_faces,
        free_edges: diagnostics.free_edges,
        non_manifold_edges: diagnostics.non_manifold_edges,
        inconsistent_edges: diagnostics.inconsistent_edges,
        is_closed_manifold: diagnostics.is_closed_manifold(),
    })
}

/// Re-sews every shell of `solid_id` (outer shell and inner cavity shells) without
/// mutating the input solid.
pub fn heal_solid(
    store: &mut BRepStore,
    solid_id: SolidId,
    options: HealOptions,
) -> KernelResult<HealSolidResult> {
    validate_options(&options)?;
    let tolerance_before = analyze_solid_tolerance(store, solid_id)?;
    let original = store.solid(solid_id)?.clone();
    let shell_ids: Vec<ShellId> = std::iter::once(original.outer_shell)
        .chain(original.inner_shells.iter().copied())
        .collect();

    let mut shells = Vec::with_capacity(shell_ids.len());
    for shell_id in shell_ids {
        let face_ids: Vec<FaceId> = store
            .shell(shell_id)?
            .faces
            .iter()
            .map(|face| face.id)
            .collect();
        shells.push(heal_shell(store, &face_ids, options)?);
    }

    // Outer shells face outwards, cavity shells into the cavity.
    let tol = options.tolerance.confusion;
    for (index, healed) in shells.iter_mut().enumerate() {
        if !healed.is_closed_manifold {
            continue;
        }
        let faces = &store.shell(healed.shell)?.faces;
        let wrong_side =
            signed_volume(store, faces, tol)?.is_some_and(|volume| (volume < 0.0) == (index == 0));
        if wrong_side {
            let reversed = faces.iter().map(|face| face.flipped()).collect();
            healed.shell = store.add_shell(Shell::new(reversed, true));
        }
    }

    let outer_shell = shells[0].shell;
    let inner_shells = shells[1..].iter().map(|shell| shell.shell).collect();
    let solid = store.add_solid(Solid::new(outer_shell, inner_shells));

    let mut welded_vertices = 0usize;
    let mut merged_edges = 0usize;
    let mut removed_collapsed_edges = 0usize;
    let mut flipped_faces = 0usize;
    let mut free_edges = 0usize;
    let mut non_manifold_edges = 0usize;
    let mut inconsistent_edges = 0usize;
    for shell in &shells {
        welded_vertices += shell.welded_vertices;
        merged_edges += shell.merged_edges;
        removed_collapsed_edges += shell.removed_collapsed_edges;
        flipped_faces += shell.flipped_faces;
        free_edges += shell.free_edges;
        non_manifold_edges += shell.non_manifold_edges;
        inconsistent_edges += shell.inconsistent_edges;
    }
    let is_closed_manifold = shells.iter().all(|shell| shell.is_closed_manifold);
    let tolerance_after = analyze_solid_tolerance(store, solid)?;
    Ok(HealSolidResult {
        solid,
        shells,
        welded_vertices,
        merged_edges,
        removed_collapsed_edges,
        flipped_faces,
        free_edges,
        non_manifold_edges,
        inconsistent_edges,
        is_closed_manifold,
        tolerance_before,
        tolerance_after,
    })
}

fn validate_options(options: &HealOptions) -> KernelResult<()> {
    let eps = options.tolerance.confusion;
    if !eps.is_finite() || eps < 1e-9 {
        return Err(KernelError::InvalidParameter {
            context: "heal_shell/heal_solid",
            detail: "tolerance must be finite and at least 1e-9".to_owned(),
        });
    }
    let bad_clamp = options.clamp_tolerances.is_some_and(|(min_tol, max_tol)| {
        !min_tol.is_finite() || !max_tol.is_finite() || min_tol <= 0.0 || max_tol < min_tol
    });
    if bad_clamp {
        return Err(KernelError::InvalidParameter {
            context: "heal_shell/heal_solid",
            detail: "clamp_tolerances must satisfy 0 < min_tol <= max_tol (finite)".to_owned(),
        });
    }
    Ok(())
}

fn remove_collapsed_edges(
    store: &mut BRepStore,
    shell_id: ShellId,
    tol: f64,
) -> KernelResult<(ShellId, usize)> {
    let shell = store.shell(shell_id)?.clone();
    let mut removed = HashSet::<EdgeId>::new();
    let mut new_faces = Vec::with_capacity(shell.faces.len());
    let mut changed = false;
    for of in shell.faces {
        let face = store.face(of.id)?.clone();
        let (outer_wire, outer_removed) =
            filter_collapsed_wire(store, face.outer_wire, tol, &mut removed)?;
        let mut inner_wires = Vec::with_capacity(face.inner_wires.len());
        let mut inner_removed = 0usize;
        for inner_wire in face.inner_wires {
            let (wire, removed_here) = filter_collapsed_wire(store, inner_wire, tol, &mut removed)?;
            inner_wires.push(wire);
            inner_removed += removed_here;
        }
        if outer_removed + inner_removed == 0 {
            new_faces.push(of);
        } else {
            changed = true;
            let new_face = store.add_face(Face {
                surface: face.surface,
                outer_wire,
                inner_wires,
                orientation: face.orientation,
                tolerance: face.tolerance,
            });
            new_faces.push(Oriented::new(new_face, of.orientation));
        }
    }
    let count = removed.len();
    if !changed {
        return Ok((shell_id, 0));
    }
    let new_shell = store.add_shell(Shell::new(new_faces, shell.is_closed));
    Ok((new_shell, count))
}

fn filter_collapsed_wire(
    store: &mut BRepStore,
    wire_id: WireId,
    tol: f64,
    removed: &mut HashSet<EdgeId>,
) -> KernelResult<(WireId, usize)> {
    let wire = store.wire(wire_id)?.clone();
    let mut kept = Vec::with_capacity(wire.edges.len());
    let mut filtered = 0usize;
    for oe in wire.edges {
        let edge = store.edge(oe.id)?;
        // A closed edge (a full circle) also has one vertex but real length.
        let collapsed = !edge.is_degenerated && edge.start == edge.end && {
            let p = store.vertex(edge.start)?.point;
            Segment::new(edge.curve.clone(), edge.range, [p, p]).is_within(tol)
        };
        if collapsed {
            removed.insert(oe.id);
            filtered += 1;
        } else {
            kept.push(oe);
        }
    }
    if filtered == 0 {
        return Ok((wire_id, 0));
    }
    if kept.is_empty() {
        return Err(KernelError::InvalidTopology {
            detail: "healing would empty a wire made only of collapsed edges".to_owned(),
        });
    }
    let new_wire = store.add_wire(Wire::new(kept, wire.is_closed));
    Ok((new_wire, filtered))
}
