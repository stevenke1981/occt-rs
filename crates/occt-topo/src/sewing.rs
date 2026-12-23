//! Face sewing (`BRepBuilderAPI_Sewing`): welds vertices, shares edges that
//! coincide along their whole length, optionally cuts edges at T-junctions and
//! orients the result. Input entities are never mutated.

use std::collections::{HashMap, HashSet, VecDeque};
use std::sync::Arc;

use occt_core::{
    Curve3d, CurveDescriptor, DescriptorCurve, KernelError, KernelResult, ParamRange, Surface,
};
use occt_math::{Dir3, Point3, Tolerance};

use crate::boundary::shell_diagnostics;
use crate::curve_match::{Segment, deviation};
use crate::store::BRepStore;
use crate::types::{
    Edge, EdgeId, Face, FaceId, Orientation, Oriented, Shell, ShellId, VertexId, Wire, WireId,
};

/// Options of [`sew_faces_with`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SewOptions {
    /// Largest gap that is closed; wider gaps stay free boundaries.
    pub tolerance: Tolerance,
    /// Cut edges at vertices lying on them (T-junctions) so that one long edge
    /// can be shared with several short ones. Off, every input edge occurrence
    /// keeps exactly one output edge occurrence.
    pub split_edges: bool,
}

impl Default for SewOptions {
    fn default() -> Self {
        Self {
            tolerance: Tolerance::STANDARD,
            split_edges: true,
        }
    }
}

/// Result of sewing independent faces into a shared-topology shell.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SewResult {
    pub shell: ShellId,
    pub is_closed_manifold: bool,
    pub welded_vertices: usize,
    pub merged_edges: usize,
    pub free_edges: usize,
    /// Canonical edges referenced by more than two face-edge occurrences.
    pub non_manifold_edges: usize,
    /// Faces whose orientation was reversed to make shared edge uses opposite.
    pub flipped_faces: usize,
    /// Shared two-face edges that remain same-sense after orientation propagation
    /// (for example, a non-orientable cycle).
    pub inconsistent_edges: usize,
    /// Input edges that were cut at T-junctions.
    pub split_edges: usize,
    /// Largest distance closed by welding vertices or sharing edges.
    pub max_gap: f64,
}

/// Faces rebuilt over shared edges, before orientation.
pub(crate) struct Stitched {
    pub(crate) faces: Vec<FaceId>,
    /// Index in the input of each face that remains.
    pub(crate) positions: Vec<usize>,
    pub(crate) welded_vertices: usize,
    pub(crate) merged_edges: usize,
    pub(crate) split_edges: usize,
    pub(crate) max_gap: f64,
}

/// Welds coincident vertices and shares coincident edges across `face_ids`,
/// returning a new immutable `ShellId`. Edges are never cut; use
/// [`sew_faces_with`] for T-junctions.
pub fn sew_faces(
    store: &mut BRepStore,
    face_ids: &[FaceId],
    tol: Tolerance,
) -> KernelResult<SewResult> {
    sew_faces_with(
        store,
        face_ids,
        &SewOptions {
            tolerance: tol,
            split_edges: false,
        },
    )
}

/// Sews `face_ids` into one shell according to `options`.
pub fn sew_faces_with(
    store: &mut BRepStore,
    face_ids: &[FaceId],
    options: &SewOptions,
) -> KernelResult<SewResult> {
    let stitched = stitch(store, face_ids, options)?;
    let (oriented, flipped_faces) = orient_faces(store, &stitched.faces)?;
    let diagnostics = shell_diagnostics(store, &oriented)?;
    let is_closed_manifold = diagnostics.is_closed_manifold();
    let shell = store.add_shell(Shell::new(oriented, is_closed_manifold));
    Ok(SewResult {
        shell,
        is_closed_manifold,
        welded_vertices: stitched.welded_vertices,
        merged_edges: stitched.merged_edges,
        free_edges: diagnostics.free_edges,
        non_manifold_edges: diagnostics.non_manifold_edges,
        flipped_faces,
        inconsistent_edges: diagnostics.inconsistent_edges,
        split_edges: stitched.split_edges,
        max_gap: stitched.max_gap,
    })
}

/// One distinct input edge with welded end vertices.
struct Source {
    curve: Option<Arc<dyn Curve3d>>,
    range: ParamRange,
    start: VertexId,
    end: VertexId,
    tolerance: f64,
    is_degenerated: bool,
    /// Range fractions and vertices of interior cuts, ascending.
    cuts: Vec<(f64, VertexId)>,
}

/// A part of a source edge, the unit that is shared.
struct Piece {
    source: usize,
    fractions: [f64; 2],
    start: VertexId,
    end: VertexId,
    segment: Segment,
}

struct Welder {
    eps: f64,
    cells: HashMap<[i64; 3], Vec<VertexId>>,
    remap: HashMap<VertexId, VertexId>,
    /// Representative vertices in creation order.
    vertices: Vec<VertexId>,
    points: HashMap<VertexId, (Point3, f64)>,
    welded: usize,
    max_gap: f64,
}

impl Welder {
    fn weld(&mut self, store: &mut BRepStore, id: VertexId) -> KernelResult<VertexId> {
        if let Some(&found) = self.remap.get(&id) {
            return Ok(found);
        }
        let vertex = *store.vertex(id)?;
        let p = vertex.point;
        // Half-open cells twice the weld radius keep neighbours adjacent even
        // across zero or a floating-point boundary.
        let base = p
            .to_array()
            .map(|x| ((x * 0.5 / self.eps).floor() as i64).clamp(i64::MIN + 1, i64::MAX - 1));
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let key = [base[0] + dx, base[1] + dy, base[2] + dz];
                    for &candidate in self.cells.get(&key).into_iter().flatten() {
                        let Some(entry) = self.points.get_mut(&candidate) else {
                            continue;
                        };
                        let gap = entry.0.distance(p);
                        if gap <= self.eps {
                            entry.1 = entry.1.max(gap).max(vertex.tolerance);
                            self.max_gap = self.max_gap.max(gap);
                            self.remap.insert(id, candidate);
                            self.welded += 1;
                            return Ok(candidate);
                        }
                    }
                }
            }
        }
        let new_id = store.add_vertex(p, vertex.tolerance);
        self.cells.entry(base).or_default().push(new_id);
        self.points.insert(new_id, (p, vertex.tolerance));
        self.vertices.push(new_id);
        self.remap.insert(id, new_id);
        Ok(new_id)
    }

    fn point(&self, id: VertexId) -> Point3 {
        self.points.get(&id).map_or(Point3::ORIGIN, |entry| entry.0)
    }
}

fn wire_ids(face: &Face) -> impl Iterator<Item = WireId> + '_ {
    std::iter::once(face.outer_wire).chain(face.inner_wires.iter().copied())
}

/// Finds, for every edge, the welded vertices lying inside it.
fn find_cuts(sources: &mut [Source], welder: &Welder) {
    let eps = welder.eps;
    let used: HashSet<VertexId> = sources
        .iter()
        .filter(|s| !s.is_degenerated)
        .flat_map(|s| [s.start, s.end])
        .collect();
    let mut sorted: Vec<(Point3, VertexId)> = welder
        .vertices
        .iter()
        .filter(|id| used.contains(id))
        .map(|&id| (welder.point(id), id))
        .collect();
    sorted.sort_by(|a, b| a.0.x.total_cmp(&b.0.x));
    for source in sources.iter_mut().filter(|s| !s.is_degenerated) {
        let ends = [welder.point(source.start), welder.point(source.end)];
        let segment = Segment::new(source.curve.clone(), source.range, ends);
        let bounds = segment.bounds(eps);
        let first = sorted.partition_point(|v| v.0.x < bounds.min.x);
        let mut cuts = Vec::new();
        for &(p, id) in sorted[first..].iter().take_while(|v| v.0.x <= bounds.max.x) {
            let outside = p.y < bounds.min.y
                || p.y > bounds.max.y
                || p.z < bounds.min.z
                || p.z > bounds.max.z;
            if outside || id == source.start || id == source.end {
                continue;
            }
            let (fraction, distance) = segment.project(p);
            let foot = segment.point(fraction);
            // Cuts next to an end of the edge would leave a sliver piece.
            let near_end = (fraction < 0.5 && foot.distance(segment.point(0.0)) <= eps)
                || (fraction >= 0.5 && foot.distance(segment.point(1.0)) <= eps);
            if distance <= eps && !near_end {
                cuts.push((fraction, id, distance));
            }
        }
        cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut previous: Option<Point3> = None;
        for (fraction, id, _) in cuts {
            let foot = segment.point(fraction);
            if previous.is_none_or(|q| q.distance(foot) > eps) {
                source.cuts.push((fraction, id));
                previous = Some(foot);
            }
        }
    }
}

fn make_pieces(sources: &[Source], welder: &Welder) -> (Vec<Piece>, Vec<Vec<usize>>) {
    let mut pieces = Vec::new();
    let mut of_source = Vec::with_capacity(sources.len());
    for (index, source) in sources.iter().enumerate() {
        let mut stops = vec![(0.0, source.start)];
        stops.extend(source.cuts.iter().copied());
        stops.push((1.0, source.end));
        let mut own = Vec::with_capacity(stops.len() - 1);
        for pair in stops.windows(2) {
            let fractions = [pair[0].0, pair[1].0];
            let range = sub_range(source.range, fractions);
            let ends = [welder.point(pair[0].1), welder.point(pair[1].1)];
            own.push(pieces.len());
            pieces.push(Piece {
                source: index,
                fractions,
                start: pair[0].1,
                end: pair[1].1,
                segment: Segment::new(source.curve.clone(), range, ends),
            });
        }
        of_source.push(own);
    }
    (pieces, of_source)
}

fn sub_range(range: ParamRange, fractions: [f64; 2]) -> ParamRange {
    if fractions == [0.0, 1.0] {
        range
    } else {
        ParamRange {
            start: range.lerp(fractions[0]),
            end: range.lerp(fractions[1]),
        }
    }
}

/// The line through the welded ends of a straight piece that misses them.
/// Only its ends move, so no point moves farther than they do.
fn straightened(source: &Source, piece: &Piece, ends: [Point3; 2]) -> Option<DescriptorCurve> {
    let curve = source.curve.as_ref()?;
    if !matches!(curve.descriptor(), Some(CurveDescriptor::Line { .. })) {
        return None;
    }
    let [start, end] = ends;
    let miss = piece
        .segment
        .point(0.0)
        .distance(start)
        .max(piece.segment.point(1.0).distance(end));
    if miss <= 1e-9 {
        return None;
    }
    let dir = Dir3::try_from_vec(end - start)?;
    let range = ParamRange::try_new(0.0, start.distance(end)).ok()?;
    let line = CurveDescriptor::Line { origin: start, dir };
    Some(DescriptorCurve::new(line, range))
}

/// How a piece maps onto its shared edge.
#[derive(Clone, Copy)]
struct Match {
    canonical: usize,
    reversed: bool,
    gap: f64,
}

fn match_pieces(pieces: &[Piece], sources: &[Source], eps: f64) -> Vec<Match> {
    let mut buckets: HashMap<(VertexId, VertexId), Vec<usize>> = HashMap::new();
    let mut matches: Vec<Match> = Vec::with_capacity(pieces.len());
    for (index, piece) in pieces.iter().enumerate() {
        let own = Match {
            canonical: index,
            reversed: false,
            gap: 0.0,
        };
        if sources[piece.source].is_degenerated {
            matches.push(own);
            continue;
        }
        let key = if piece.start.index() <= piece.end.index() {
            (piece.start, piece.end)
        } else {
            (piece.end, piece.start)
        };
        let bucket = buckets.entry(key).or_default();
        let found = bucket.iter().find_map(|&canonical| {
            let other = &pieces[canonical];
            [false, true].into_iter().find_map(|reversed| {
                let ends = if reversed {
                    (other.end, other.start)
                } else {
                    (other.start, other.end)
                };
                if ends != (piece.start, piece.end) {
                    return None;
                }
                deviation(&piece.segment, &other.segment, reversed, eps).map(|gap| Match {
                    canonical,
                    reversed,
                    gap,
                })
            })
        });
        match found {
            Some(hit) => matches.push(hit),
            None => {
                bucket.push(index);
                matches.push(own);
            }
        }
    }
    matches
}

/// Drops the cuts of edges none of whose pieces is shared with another edge.
fn revert_useless_cuts(
    sources: &mut [Source],
    pieces: &[Piece],
    of_source: &[Vec<usize>],
    matches: &[Match],
) -> bool {
    let mut owners: HashMap<usize, HashSet<usize>> = HashMap::new();
    for (piece, found) in pieces.iter().zip(matches) {
        owners
            .entry(found.canonical)
            .or_default()
            .insert(piece.source);
    }
    let mut changed = false;
    for (source, own) in sources.iter_mut().zip(of_source) {
        let shared = own.iter().any(|&i| owners[&matches[i].canonical].len() > 1);
        if !source.cuts.is_empty() && !shared {
            source.cuts.clear();
            changed = true;
        }
    }
    changed
}

/// Rebuilds the faces over welded vertices and shared edges.
pub(crate) fn stitch(
    store: &mut BRepStore,
    face_ids: &[FaceId],
    options: &SewOptions,
) -> KernelResult<Stitched> {
    if face_ids.is_empty() {
        return Err(KernelError::InvalidParameter {
            context: "sew_faces",
            detail: "face_ids must be non-empty".to_owned(),
        });
    }
    if !options.tolerance.confusion.is_finite() {
        return Err(KernelError::InvalidParameter {
            context: "sew_faces",
            detail: "tolerance must be finite".to_owned(),
        });
    }
    let eps = options.tolerance.confusion.max(1e-9);
    let mut welder = Welder {
        eps,
        cells: HashMap::new(),
        remap: HashMap::new(),
        vertices: Vec::new(),
        points: HashMap::new(),
        welded: 0,
        max_gap: 0.0,
    };

    let mut faces = Vec::with_capacity(face_ids.len());
    let mut sources: Vec<Source> = Vec::new();
    let mut source_of: HashMap<EdgeId, usize> = HashMap::new();
    for &id in face_ids {
        let face = store.face(id)?.clone();
        let mut wires = Vec::with_capacity(1 + face.inner_wires.len());
        for wire_id in wire_ids(&face) {
            let wire = store.wire(wire_id)?.clone();
            for oe in &wire.edges {
                if source_of.contains_key(&oe.id) {
                    continue;
                }
                let edge = store.edge(oe.id)?.clone();
                let start = welder.weld(store, edge.start)?;
                let end = welder.weld(store, edge.end)?;
                source_of.insert(oe.id, sources.len());
                sources.push(Source {
                    curve: edge.curve,
                    range: edge.range,
                    start,
                    end,
                    tolerance: edge.tolerance,
                    is_degenerated: edge.is_degenerated,
                    cuts: Vec::new(),
                });
            }
            wires.push(wire);
        }
        faces.push((face, wires));
    }

    if options.split_edges {
        find_cuts(&mut sources, &welder);
    }
    let (mut pieces, mut of_source) = make_pieces(&sources, &welder);
    let mut matches = match_pieces(&pieces, &sources, eps);
    if revert_useless_cuts(&mut sources, &pieces, &of_source, &matches) {
        (pieces, of_source) = make_pieces(&sources, &welder);
        matches = match_pieces(&pieces, &sources, eps);
    }

    // Tolerances of shared edges cover every merged copy and both end vertices.
    let mut tolerances = vec![0.0_f64; pieces.len()];
    let mut max_gap = welder.max_gap;
    let mut merged_edges = 0;
    for (index, (piece, found)) in pieces.iter().zip(&matches).enumerate() {
        let source = &sources[piece.source];
        let mut tolerance = source.tolerance.max(found.gap);
        if !source.is_degenerated {
            for (fraction, vertex) in [(0.0, piece.start), (1.0, piece.end)] {
                let distance = piece.segment.point(fraction).distance(welder.point(vertex));
                if distance <= eps {
                    tolerance = tolerance.max(distance);
                }
            }
        }
        tolerances[found.canonical] = tolerances[found.canonical].max(tolerance);
        max_gap = max_gap.max(found.gap);
        merged_edges += usize::from(found.canonical != index);
    }
    for &vertex in &welder.vertices {
        let (point, tolerance) = welder.points[&vertex];
        if tolerance > store.vertex(vertex)?.tolerance {
            // The vertex was created by this call and is not yet referenced.
            store.set_vertex_tolerance(vertex, point, tolerance)?;
        }
    }

    let mut edges: HashMap<usize, EdgeId> = HashMap::new();
    for (index, (piece, found)) in pieces.iter().zip(&matches).enumerate() {
        if found.canonical != index {
            continue;
        }
        let source = &sources[piece.source];
        let ends = [welder.point(piece.start), welder.point(piece.end)];
        let (curve, range): (Option<Arc<dyn Curve3d>>, ParamRange) =
            match straightened(source, piece, ends) {
                Some(line) => {
                    let range = line.range;
                    (Some(Arc::new(line)), range)
                }
                None => (
                    source.curve.clone(),
                    sub_range(source.range, piece.fractions),
                ),
            };
        let id = store.add_edge(Edge {
            start: piece.start,
            end: piece.end,
            curve,
            range,
            tolerance: tolerances[index],
            is_degenerated: source.is_degenerated,
        });
        edges.insert(index, id);
    }

    let mut new_faces = Vec::with_capacity(faces.len());
    for (face, wires) in faces {
        let mut rebuilt = Vec::with_capacity(wires.len());
        for wire in wires {
            let mut new_edges = Vec::with_capacity(wire.edges.len());
            for oe in &wire.edges {
                let mut own = of_source[source_of[&oe.id]].clone();
                if oe.orientation.is_reversed() {
                    own.reverse();
                }
                for i in own {
                    let found = matches[i];
                    let orientation = if found.reversed {
                        oe.orientation.flip()
                    } else {
                        oe.orientation
                    };
                    new_edges.push(Oriented::new(edges[&found.canonical], orientation));
                }
            }
            rebuilt.push(store.add_wire(Wire::new(new_edges, wire.is_closed)));
        }
        let outer_wire = rebuilt.remove(0);
        new_faces.push(store.add_face(Face {
            surface: Arc::<dyn Surface>::clone(&face.surface),
            outer_wire,
            inner_wires: rebuilt,
            orientation: face.orientation,
            tolerance: face.tolerance.max(eps),
        }));
    }

    Ok(Stitched {
        positions: (0..new_faces.len()).collect(),
        faces: new_faces,
        welded_vertices: welder.welded,
        merged_edges,
        split_edges: sources.iter().filter(|s| !s.cuts.is_empty()).count(),
        max_gap,
    })
}

/// Flips faces within each connected component until shared edges are used in
/// opposite directions. Returns the oriented faces and the flip count.
pub(crate) fn orient_faces(
    store: &BRepStore,
    faces: &[FaceId],
) -> KernelResult<(Vec<Oriented<Face>>, usize)> {
    let mut uses: HashMap<EdgeId, Vec<(usize, Orientation)>> = HashMap::new();
    for (index, &id) in faces.iter().enumerate() {
        let face = store.face(id)?;
        for wire_id in wire_ids(face) {
            for oe in &store.wire(wire_id)?.edges {
                if !store.edge(oe.id)?.is_degenerated {
                    uses.entry(oe.id)
                        .or_default()
                        .push((index, oe.orientation.compose(face.orientation)));
                }
            }
        }
    }
    let flips = propagate_flips(faces.len(), &uses);
    let flipped = flips.iter().filter(|&&flip| flip).count();
    let oriented = faces
        .iter()
        .zip(flips)
        .map(|(&id, flip)| {
            if flip {
                Oriented::reversed(id)
            } else {
                Oriented::forward(id)
            }
        })
        .collect();
    Ok((oriented, flipped))
}

fn propagate_flips(
    count: usize,
    edge_uses: &HashMap<EdgeId, Vec<(usize, Orientation)>>,
) -> Vec<bool> {
    let mut adjacency: Vec<Vec<(usize, bool)>> = vec![Vec::new(); count];
    for uses in edge_uses.values() {
        if uses.len() != 2 || uses[0].0 == uses[1].0 {
            continue;
        }
        let (left, left_dir) = uses[0];
        let (right, right_dir) = uses[1];
        // Opposite edge directions need equal flip flags; same directions need one flip.
        let parity = left_dir == right_dir;
        adjacency[left].push((right, parity));
        adjacency[right].push((left, parity));
    }
    // The traversal must not depend on hash-map iteration order.
    for neighbours in &mut adjacency {
        neighbours.sort_unstable();
    }
    let mut flips: Vec<Option<bool>> = vec![None; count];
    for root in 0..count {
        if flips[root].is_some() {
            continue;
        }
        flips[root] = Some(false);
        let mut queue = VecDeque::from([root]);
        while let Some(current) = queue.pop_front() {
            let current_flip = flips[current].unwrap_or(false);
            for &(next, parity) in &adjacency[current] {
                if flips[next].is_none() {
                    flips[next] = Some(current_flip ^ parity);
                    queue.push_back(next);
                }
            }
        }
    }
    flips
        .into_iter()
        .map(|flip| flip.unwrap_or(false))
        .collect()
}
