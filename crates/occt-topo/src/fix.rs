//! Shape repair (`ShapeFix_Shape`) of loose faces: wire reordering, removal of
//! small edges, sliver and duplicate faces, sewing, and construction of
//! outward oriented solids from closed shells. Input entities are not mutated.

use std::collections::{HashMap, HashSet};

use occt_core::{KernelError, KernelResult};
use occt_math::{BBox3, Point3, Tolerance, Vec3};

use crate::boundary::{FreeBoundary, ShellDiagnostics, boundaries_of, shell_diagnostics};
use crate::curve_match::Segment;
use crate::face_uv::FaceUv;
use crate::repair_faces::{Outline, add_seams, orient_loops, overlaps, surface_gap};
use crate::sewing::{SewOptions, Stitched, orient_faces, stitch};
use crate::store::BRepStore;
use crate::types::{
    Edge, EdgeId, Face, FaceId, Orientation, Oriented, Shell, ShellId, Solid, SolidId, Wire, WireId,
};

/// Options of [`fix_shape`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FixOptions {
    pub tolerance: Tolerance,
    /// Cut edges at T-junctions while sewing.
    pub split_edges: bool,
    /// Chain the edges of each wire head to tail.
    pub reorder_wires: bool,
    /// Drop edges no longer than the tolerance.
    pub remove_small_edges: bool,
    /// Drop faces narrower than the tolerance, unless that opens the shell.
    pub remove_sliver_faces: bool,
    /// Drop faces covering the same region as an earlier one.
    pub remove_duplicate_faces: bool,
    /// Turn wires that run the wrong way about their surface normal.
    pub fix_loops: bool,
    /// Join the two rings of a cylinder or cone band by a seam edge.
    pub add_seams: bool,
}

impl Default for FixOptions {
    fn default() -> Self {
        Self {
            tolerance: Tolerance::STANDARD,
            split_edges: true,
            reorder_wires: true,
            remove_small_edges: true,
            remove_sliver_faces: true,
            remove_duplicate_faces: true,
            fix_loops: true,
            add_seams: true,
        }
    }
}

/// One connected shell of a repaired shape.
#[derive(Debug, Clone, PartialEq)]
pub struct FixedShell {
    pub shell: ShellId,
    /// Closed, manifold and consistently oriented.
    pub is_closed: bool,
    /// Present for closed shells with a resolved outward side that are not
    /// nested inside the box of another shell.
    pub solid: Option<SolidId>,
    /// The shell lies within the bounds of another closed shell; whether it is
    /// a cavity or a separate body is not decided.
    pub is_nested: bool,
}

/// Repaired shells and what had to be done to obtain them.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct FixResult {
    pub shells: Vec<FixedShell>,
    /// Every shell is closed, manifold and consistently oriented.
    pub is_closed: bool,
    pub free_edges: usize,
    pub non_manifold_edges: usize,
    pub inconsistent_edges: usize,
    /// Wires with a gap wider than the tolerance.
    pub open_wires: usize,
    pub free_boundaries: Vec<FreeBoundary>,
    pub welded_vertices: usize,
    pub merged_edges: usize,
    pub split_edges: usize,
    pub flipped_faces: usize,
    pub reordered_wires: usize,
    pub removed_small_edges: usize,
    pub removed_sliver_faces: usize,
    pub removed_duplicate_faces: usize,
    /// Largest distance closed by sewing.
    pub max_gap: f64,
    /// Faces dropped because every edge was within the tolerance.
    pub removed_small_faces: usize,
    pub reversed_loops: usize,
    pub added_seams: usize,
    /// Largest distance of any point of a face boundary, given or repaired,
    /// from the other. Never more than the tolerance.
    pub max_movement: f64,
    /// Largest distance of a repaired boundary from its surface.
    pub max_surface_gap: f64,
    /// Faces sharing area with each other, which no repair here resolves.
    pub overlapping_faces: Vec<(FaceId, FaceId)>,
    /// `(repaired, given)` for every face kept.
    pub face_origins: Vec<(FaceId, FaceId)>,
}

#[derive(Default)]
struct Prepared {
    faces: Vec<FaceId>,
    /// The given face of each entry of `faces`.
    origins: Vec<FaceId>,
    reordered_wires: usize,
    removed_small_edges: usize,
}

fn segment_of(store: &BRepStore, id: EdgeId) -> KernelResult<Segment> {
    let edge = store.edge(id)?;
    let ends = [
        store.vertex(edge.start)?.point,
        store.vertex(edge.end)?.point,
    ];
    Ok(Segment::new(edge.curve.clone(), edge.range, ends))
}

fn end_points(store: &BRepStore, oe: Oriented<Edge>) -> KernelResult<(Point3, Point3)> {
    let edge = store.edge(oe.id)?;
    Ok((
        store.vertex(edge.oriented_start(oe.orientation))?.point,
        store.vertex(edge.oriented_end(oe.orientation))?.point,
    ))
}

/// Chains `edges` head to tail within `tol`; `None` if they already are, or
/// cannot be.
fn reorder(
    store: &BRepStore,
    edges: &[Oriented<Edge>],
    tol: f64,
) -> KernelResult<Option<Vec<Oriented<Edge>>>> {
    let ends = edges
        .iter()
        .map(|&oe| end_points(store, oe))
        .collect::<KernelResult<Vec<_>>>()?;
    let n = edges.len();
    if (0..n).all(|i| ends[i].1.distance(ends[(i + 1) % n].0) <= tol) {
        return Ok(None);
    }
    let mut used = vec![false; n];
    used[0] = true;
    let mut chain = vec![edges[0]];
    let mut tip = ends[0].1;
    let mut flipped = 0;
    for _ in 1..n {
        let forward = (0..n).find(|&i| !used[i] && ends[i].0.distance(tip) <= tol);
        let next = match forward {
            Some(i) => {
                chain.push(edges[i]);
                tip = ends[i].1;
                i
            }
            None => {
                let Some(i) = (0..n).find(|&i| !used[i] && ends[i].1.distance(tip) <= tol) else {
                    return Ok(None);
                };
                chain.push(edges[i].flipped());
                flipped += 1;
                tip = ends[i].0;
                i
            }
        };
        used[next] = true;
    }
    if tip.distance(ends[0].0) > tol {
        return Ok(None);
    }
    // Keep the traversal direction most edges agreed on.
    if flipped * 2 > n {
        chain.reverse();
        chain.iter_mut().for_each(|oe| *oe = oe.flipped());
    }
    Ok(Some(chain))
}

/// Applies the wire level repairs, copying only the faces that change.
fn prepare(
    store: &mut BRepStore,
    face_ids: &[FaceId],
    options: &FixOptions,
) -> KernelResult<Prepared> {
    let tol = options.tolerance.confusion.max(1e-9);
    let mut out = Prepared::default();
    let mut small: HashMap<EdgeId, bool> = HashMap::new();
    for &face_id in face_ids {
        let face = store.face(face_id)?.clone();
        let mut wires: Vec<WireId> = Vec::new();
        let mut changed = false;
        let mut outer_gone = false;
        let originals = std::iter::once(face.outer_wire).chain(face.inner_wires.iter().copied());
        for (index, wire_id) in originals.enumerate() {
            let wire = store.wire(wire_id)?.clone();
            let mut edges = Vec::with_capacity(wire.edges.len());
            for &oe in &wire.edges {
                let is_small = match small.get(&oe.id) {
                    Some(&known) => known,
                    None => {
                        let edge = store.edge(oe.id)?;
                        let found = options.remove_small_edges
                            && !edge.is_degenerated
                            && segment_of(store, oe.id)?.is_within(tol);
                        small.insert(oe.id, found);
                        found
                    }
                };
                if !is_small {
                    edges.push(oe);
                }
            }
            let mut wire_changed = edges.len() != wire.edges.len();
            if options.reorder_wires && wire.is_closed && edges.len() > 1 {
                if let Some(chain) = reorder(store, &edges, tol)? {
                    edges = chain;
                    out.reordered_wires += 1;
                    wire_changed = true;
                }
            }
            if edges.is_empty() {
                changed = true;
                outer_gone |= index == 0;
                continue;
            }
            changed |= wire_changed;
            wires.push(if wire_changed {
                store.add_wire(Wire::new(edges, wire.is_closed))
            } else {
                wire_id
            });
        }
        if outer_gone {
            continue;
        }
        out.origins.push(face_id);
        out.faces.push(if changed {
            let outer_wire = wires.remove(0);
            store.add_face(Face {
                surface: face.surface,
                outer_wire,
                inner_wires: wires,
                orientation: face.orientation,
                tolerance: face.tolerance,
            })
        } else {
            face_id
        });
    }
    out.removed_small_edges = small.values().filter(|&&found| found).count();
    Ok(out)
}

/// A face whose boundary folds onto itself and encloses no more than a strip of
/// the tolerance's width.
fn is_sliver(store: &BRepStore, face_id: FaceId, tol: f64) -> KernelResult<bool> {
    let face = store.face(face_id)?;
    if !face.inner_wires.is_empty() {
        return Ok(false);
    }
    let mut edges = Vec::new();
    for oe in &store.wire(face.outer_wire)?.edges {
        if !store.edge(oe.id)?.is_degenerated {
            edges.push((oe.id, segment_of(store, oe.id)?));
        }
    }
    if edges.len() < 2 {
        return Ok(false);
    }
    for (id, segment) in &edges {
        // Interior samples only: end points are shared by construction.
        for i in [4, 2, 6, 1, 3, 5, 7] {
            let p = segment.point(f64::from(i) / 8.0);
            let covered = edges
                .iter()
                .any(|(other, s)| other != id && s.project(p).1 <= tol);
            if !covered {
                return Ok(false);
            }
        }
    }
    let Some(uv) = FaceUv::new(store, face, tol)? else {
        return Ok(false);
    };
    let perimeter: f64 = edges.iter().map(|(_, s)| s.length()).sum();
    // A periodic face with an empty parameter region covers its whole surface,
    // so its area is large and it is kept.
    Ok(uv.measure(Point3::ORIGIN).area.abs() <= tol * perimeter)
}

/// Removes faces that repeat an earlier face over the same shared edges.
fn remove_duplicates(store: &BRepStore, faces: &mut Vec<FaceId>, tol: f64) -> KernelResult<usize> {
    let mut groups: HashMap<Vec<(u32, u32)>, Vec<FaceId>> = HashMap::new();
    let mut removed = HashSet::new();
    for &face_id in faces.iter() {
        let face = store.face(face_id)?;
        let mut key = Vec::new();
        for wire in std::iter::once(face.outer_wire).chain(face.inner_wires.iter().copied()) {
            for oe in &store.wire(wire)?.edges {
                key.push((oe.id.index(), oe.id.generation()));
            }
        }
        key.sort_unstable();
        let group = groups.entry(key).or_default();
        let mut duplicate = false;
        if !group.is_empty() {
            let reach = tol.max(face.tolerance) * 2.0 + 1e-7;
            if let Some(point) = FaceUv::new(store, face, tol)?.and_then(|uv| uv.interior_point()) {
                for &other in group.iter() {
                    let other = store.face(other)?;
                    if FaceUv::new(store, other, tol)?
                        .is_some_and(|uv| uv.contains_point(point, reach))
                    {
                        duplicate = true;
                        break;
                    }
                }
            }
        }
        if duplicate {
            removed.insert(face_id);
        } else {
            group.push(face_id);
        }
    }
    faces.retain(|id| !removed.contains(id));
    Ok(removed.len())
}

/// Splits faces into groups connected through shared edges.
fn components(store: &BRepStore, faces: &[FaceId]) -> KernelResult<Vec<Vec<FaceId>>> {
    let mut by_edge: HashMap<EdgeId, Vec<usize>> = HashMap::new();
    let mut edges_of = vec![Vec::new(); faces.len()];
    for (i, &id) in faces.iter().enumerate() {
        let face = store.face(id)?;
        for wire in std::iter::once(face.outer_wire).chain(face.inner_wires.iter().copied()) {
            for oe in &store.wire(wire)?.edges {
                by_edge.entry(oe.id).or_default().push(i);
                edges_of[i].push(oe.id);
            }
        }
    }
    let mut seen = vec![false; faces.len()];
    let mut out = Vec::new();
    for root in 0..faces.len() {
        if seen[root] {
            continue;
        }
        seen[root] = true;
        let mut members = vec![root];
        let mut next = 0;
        while next < members.len() {
            for edge in &edges_of[members[next]] {
                for &other in &by_edge[edge] {
                    if !seen[other] {
                        seen[other] = true;
                        members.push(other);
                    }
                }
            }
            next += 1;
        }
        members.sort_unstable();
        out.push(members.into_iter().map(|i| faces[i]).collect());
    }
    Ok(out)
}

fn bounds(store: &BRepStore, faces: &[Oriented<Face>]) -> KernelResult<Option<BBox3>> {
    let mut bbox: Option<BBox3> = None;
    for of in faces {
        let face = store.face(of.id)?;
        for wire in std::iter::once(face.outer_wire).chain(face.inner_wires.iter().copied()) {
            for oe in &store.wire(wire)?.edges {
                let segment = segment_of(store, oe.id)?;
                for i in 0..=8 {
                    let p = segment.point(i as f64 / 8.0);
                    match &mut bbox {
                        Some(b) => b.expand_point(p),
                        None => bbox = Some(BBox3::from_point(p)),
                    }
                }
            }
        }
    }
    Ok(bbox)
}

/// Enclosed volume of a closed oriented shell, positive when the face normals
/// point outwards. `None` when it cannot be resolved against the tolerance.
pub(crate) fn signed_volume(
    store: &BRepStore,
    faces: &[Oriented<Face>],
    tol: f64,
) -> KernelResult<Option<f64>> {
    let Some(bbox) = bounds(store, faces)? else {
        return Ok(None);
    };
    let origin = bbox.min + (bbox.max - bbox.min) * 0.5;
    let (mut volume, mut area) = (0.0, 0.0);
    let mut closure = Vec3::ZERO;
    for of in faces {
        let face = store.face(of.id)?;
        let Some(uv) = FaceUv::new(store, face, tol)? else {
            return Ok(None);
        };
        let measure = uv.measure(origin);
        area += measure.area.abs();
        let side = match of.orientation.compose(face.orientation) {
            Orientation::Forward => 1.0,
            Orientation::Reversed => -1.0,
        };
        volume += measure.flux * side;
        closure = closure + measure.vector_area * side;
    }
    // The normals of a correctly integrated closed shell cancel; otherwise some
    // parameter region was misread and the sign cannot be trusted.
    let resolved = closure.norm() <= 0.05 * area && volume.abs() > area * tol;
    Ok((volume.is_finite() && resolved).then_some(volume))
}

/// Reverses the whole shell when its normals point inwards. Returns `false`
/// when the outward side cannot be determined.
pub(crate) fn orient_outward(
    store: &BRepStore,
    faces: &mut [Oriented<Face>],
    tol: f64,
) -> KernelResult<bool> {
    let Some(volume) = signed_volume(store, faces, tol)? else {
        return Ok(false);
    };
    if volume < 0.0 {
        faces.iter_mut().for_each(|of| *of = of.flipped());
    }
    Ok(true)
}

/// Turns a closed shell into an outward oriented solid (`ShapeFix_Solid`).
pub fn solid_from_shell(
    store: &mut BRepStore,
    shell_id: ShellId,
    tol: Tolerance,
) -> KernelResult<SolidId> {
    let mut faces = store.shell(shell_id)?.faces.clone();
    if faces.is_empty() || !shell_diagnostics(store, &faces)?.is_closed_manifold() {
        return Err(KernelError::InvalidTopology {
            detail: "a solid requires a closed, manifold, consistently oriented shell".to_owned(),
        });
    }
    if !orient_outward(store, &mut faces, tol.confusion.max(1e-9))? {
        return Err(KernelError::UnsupportedOperation {
            detail: "the outward side of the shell cannot be determined".to_owned(),
        });
    }
    let shell = store.add_shell(Shell::new(faces, true));
    Ok(store.add_solid(Solid::new(shell, Vec::new())))
}

/// Sews prepared faces and removes duplicates.
fn assemble(
    store: &mut BRepStore,
    faces: &[FaceId],
    options: &FixOptions,
) -> KernelResult<(Stitched, usize, ShellDiagnostics)> {
    let mut stitched = stitch(
        store,
        faces,
        &SewOptions {
            tolerance: options.tolerance,
            split_edges: options.split_edges,
        },
    )?;
    let tol = options.tolerance.confusion.max(1e-9);
    let sewn = stitched.faces.clone();
    let removed = if options.remove_duplicate_faces {
        remove_duplicates(store, &mut stitched.faces, tol)?
    } else {
        0
    };
    let left: HashSet<FaceId> = stitched.faces.iter().copied().collect();
    stitched.positions = (0..sewn.len())
        .filter(|&i| left.contains(&sewn[i]))
        .collect();
    let (oriented, _) = orient_faces(store, &stitched.faces)?;
    let diagnostics = shell_diagnostics(store, &oriented)?;
    Ok((stitched, removed, diagnostics))
}

/// Repairs and sews `face_ids`, returning one shell per connected component and
/// a solid for every closed one.
pub fn fix_shape(
    store: &mut BRepStore,
    face_ids: &[FaceId],
    options: &FixOptions,
) -> KernelResult<FixResult> {
    let tol = options.tolerance.confusion;
    if face_ids.is_empty() || !tol.is_finite() || tol < 1e-9 {
        return Err(KernelError::InvalidParameter {
            context: "fix_shape",
            detail: "requires faces and a finite tolerance of at least 1e-9".to_owned(),
        });
    }
    let prepared = prepare(store, face_ids, options)?;
    if prepared.faces.is_empty() {
        return Err(KernelError::InvalidTopology {
            detail: "no face is larger than the tolerance".to_owned(),
        });
    }
    let mut kept = Vec::with_capacity(prepared.faces.len());
    let mut kept_origins = Vec::with_capacity(prepared.faces.len());
    for (&face, &origin) in prepared.faces.iter().zip(&prepared.origins) {
        if !options.remove_sliver_faces || !is_sliver(store, face, tol)? {
            kept.push(face);
            kept_origins.push(origin);
        }
    }
    let mut slivers = prepared.faces.len() - kept.len();
    if kept.is_empty() {
        kept.clone_from(&prepared.faces);
        kept_origins.clone_from(&prepared.origins);
        slivers = 0;
    }
    let mut assembled = assemble(store, &kept, options)?;
    // Removing a sliver is safe only if it does not open the shell.
    if slivers > 0 && !assembled.2.is_closed_manifold() {
        let with_slivers = assemble(store, &prepared.faces, options)?;
        if with_slivers.2.free_edges < assembled.2.free_edges {
            assembled = with_slivers;
            kept_origins.clone_from(&prepared.origins);
            slivers = 0;
        }
    }
    let (mut stitched, removed_duplicate_faces, _) = assembled;
    // Sewing keeps the order of its input; duplicates were dropped from it.
    let origins: Vec<FaceId> = stitched
        .positions
        .iter()
        .map(|&i| kept_origins[i])
        .collect();
    let mut reversed_loops = 0;
    if options.fix_loops {
        for face in &mut stitched.faces {
            let (found, turned) = orient_loops(store, *face, tol)?;
            *face = found;
            reversed_loops += turned;
        }
    }
    let seams = if options.add_seams {
        add_seams(store, &mut stitched.faces, tol)?
    } else {
        Vec::new()
    };

    let added: HashSet<EdgeId> = seams.iter().copied().collect();
    let given = Outline::new(store, face_ids, &HashSet::new())?;
    let repaired = Outline::new(store, &stitched.faces, &added)?;
    let max_movement = given
        .farthest_from(store, &repaired)?
        .max(repaired.farthest_from(store, &given)?);
    let max_surface_gap = surface_gap(store, &stitched.faces, tol)?;
    let limit = tol * (1.0 + 1e-6) + 1e-9;
    if max_movement > limit || max_surface_gap > limit {
        return Err(KernelError::InvalidTopology {
            detail: format!(
                "the repair needs more than the tolerance {tol} mm: boundaries move \
                 {max_movement:.3e} mm and lie {max_surface_gap:.3e} mm off their surfaces"
            ),
        });
    }

    let mut result = FixResult {
        welded_vertices: stitched.welded_vertices,
        merged_edges: stitched.merged_edges,
        split_edges: stitched.split_edges,
        reordered_wires: prepared.reordered_wires,
        removed_small_edges: prepared.removed_small_edges,
        removed_sliver_faces: slivers,
        removed_duplicate_faces,
        max_gap: stitched.max_gap,
        removed_small_faces: face_ids.len() - prepared.faces.len(),
        reversed_loops,
        added_seams: seams.len(),
        max_movement,
        max_surface_gap,
        overlapping_faces: overlaps(store, &stitched.faces, tol)?,
        face_origins: stitched.faces.iter().copied().zip(origins).collect(),
        is_closed: true,
        ..FixResult::default()
    };
    let mut boxes = Vec::new();
    let mut outward = Vec::new();
    let mut shells = Vec::new();
    for group in components(store, &stitched.faces)? {
        let (mut oriented, mut flipped) = orient_faces(store, &group)?;
        // Keep the side most faces already agree on.
        if flipped * 2 > oriented.len() {
            oriented.iter_mut().for_each(|of| *of = of.flipped());
            flipped = oriented.len() - flipped;
        }
        let diagnostics = shell_diagnostics(store, &oriented)?;
        let closed = diagnostics.is_closed_manifold();
        result.flipped_faces += flipped;
        result.free_edges += diagnostics.free_edges;
        result.non_manifold_edges += diagnostics.non_manifold_edges;
        result.inconsistent_edges += diagnostics.inconsistent_edges;
        result.open_wires += diagnostics.open_wires;
        result.is_closed &= closed;
        result
            .free_boundaries
            .extend(boundaries_of(store, &oriented)?);
        outward.push(closed && orient_outward(store, &mut oriented, tol)?);
        boxes.push(bounds(store, &oriented)?.filter(|_| closed));
        shells.push((oriented, closed));
    }
    for (i, (faces, is_closed)) in shells.into_iter().enumerate() {
        let is_nested = boxes[i].is_some_and(|own| {
            boxes.iter().enumerate().any(|(j, other)| {
                j != i
                    && other.is_some_and(|other| {
                        other.contains_point(own.min, 0.0) && other.contains_point(own.max, 0.0)
                    })
            })
        });
        let shell = store.add_shell(Shell::new(faces, is_closed));
        let solid =
            (outward[i] && !is_nested).then(|| store.add_solid(Solid::new(shell, Vec::new())));
        result.shells.push(FixedShell {
            shell,
            is_closed,
            solid,
            is_nested,
        });
    }
    Ok(result)
}
