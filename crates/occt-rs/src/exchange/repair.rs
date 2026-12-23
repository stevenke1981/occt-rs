//! Repair of imperfect imported geometry: sewing of loose faces, loop and face
//! directions, seams, duplicate and small faces, within a stated tolerance.

use std::collections::HashMap;

use occt_core::{KernelError, KernelResult};
use occt_math::{BBox3, Point3, Tolerance, Trsf};
use occt_topo::{
    BRepStore, FaceId, FixOptions, FixResult, FreeBoundary, ShellId, Solid, fix_shape,
    reverse_shell_orientation,
};

use super::load::unsupported;
use super::{Body, Part, PartDetails, ShapeSet};

/// A chain of edges with a face on one side only.
#[derive(Debug, Clone, PartialEq)]
pub struct Boundary {
    pub edges: usize,
    pub closed: bool,
    pub length: f64,
    pub bbox: BBox3,
}

/// What [`repair`] changed. Nothing moved farther than the tolerance.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct RepairReport {
    pub welded_vertices: usize,
    pub merged_edges: usize,
    /// Edges cut where the other side had a vertex.
    pub split_edges: usize,
    pub flipped_faces: usize,
    pub reversed_loops: usize,
    pub added_seams: usize,
    pub removed_small_edges: usize,
    pub removed_small_faces: usize,
    pub removed_sliver_faces: usize,
    pub removed_duplicate_faces: usize,
    /// Largest distance a face boundary moved.
    pub max_movement: f64,
    /// Largest distance of a boundary from its surface afterwards.
    pub max_surface_gap: f64,
    pub solids: usize,
    pub open_shells: usize,
    /// Closed shells inside another of the loose faces: cavity or separate
    /// body is not decided, so they are not made solids.
    pub nested_shells: usize,
    /// Every body is a solid or a void of one.
    pub closed: bool,
    pub free_boundaries: Vec<Boundary>,
}

fn boundary(store: &BRepStore, found: &FreeBoundary) -> KernelResult<Boundary> {
    let mut length = 0.0;
    let mut bbox: Option<BBox3> = None;
    for oriented in &found.edges {
        let edge = store.edge(oriented.id)?;
        let ends = [
            store.vertex(edge.start)?.point,
            store.vertex(edge.end)?.point,
        ];
        let at = |i: u32| {
            let s = f64::from(i) / 64.0;
            match &edge.curve {
                Some(curve) => curve.point(edge.range.lerp(s)),
                None => ends[0] + (ends[1] - ends[0]) * s,
            }
        };
        for i in 0..=64 {
            let p = at(i);
            match &mut bbox {
                Some(b) => b.expand_point(p),
                None => bbox = Some(BBox3::from_point(p)),
            }
            if i > 0 {
                length += at(i - 1).distance(p);
            }
        }
    }
    Ok(Boundary {
        edges: found.edges.len(),
        closed: found.is_closed,
        length,
        bbox: bbox.unwrap_or_else(|| BBox3::from_point(Point3::ORIGIN)),
    })
}

/// The faces of a shell with the direction the shell gives each baked into the
/// face, so that only real reversals are counted.
fn shell_faces(store: &mut BRepStore, id: ShellId) -> KernelResult<Vec<FaceId>> {
    let faces = store.shell(id)?.faces.clone();
    let mut out = Vec::with_capacity(faces.len());
    for oriented in faces {
        if oriented.orientation.is_reversed() {
            let mut face = store.face(oriented.id)?.clone();
            face.orientation = face.orientation.flip();
            out.push((store.add_face(face), oriented.id));
        } else {
            out.push((oriented.id, oriented.id));
        }
    }
    Ok(out.into_iter().map(|f| f.0).collect())
}

/// The given faces and, for each, the part and face of the set it stands for.
#[derive(Default)]
struct Input {
    faces: Vec<FaceId>,
    owners: HashMap<FaceId, (usize, FaceId)>,
}

impl Input {
    fn add(&mut self, set: &mut ShapeSet, part: usize, shell: ShellId) -> KernelResult<()> {
        let originals: Vec<FaceId> = set.store.shell(shell)?.faces.iter().map(|f| f.id).collect();
        let faces = shell_faces(&mut set.store, shell)?;
        for (&face, original) in faces.iter().zip(originals) {
            self.owners.insert(face, (part, original));
        }
        self.faces.extend(faces);
        Ok(())
    }
}

fn changed(fixed: &FixResult) -> bool {
    fixed.welded_vertices
        + fixed.merged_edges
        + fixed.split_edges
        + fixed.flipped_faces
        + fixed.reversed_loops
        + fixed.added_seams
        + fixed.reordered_wires
        + fixed.removed_small_edges
        + fixed.removed_small_faces
        + fixed.removed_sliver_faces
        + fixed.removed_duplicate_faces
        > 0
}

fn record(report: &mut RepairReport, fixed: &FixResult) {
    report.welded_vertices += fixed.welded_vertices;
    report.merged_edges += fixed.merged_edges;
    report.split_edges += fixed.split_edges;
    report.flipped_faces += fixed.flipped_faces;
    report.reversed_loops += fixed.reversed_loops;
    report.added_seams += fixed.added_seams;
    report.removed_small_edges += fixed.removed_small_edges;
    report.removed_small_faces += fixed.removed_small_faces;
    report.removed_sliver_faces += fixed.removed_sliver_faces;
    report.removed_duplicate_faces += fixed.removed_duplicate_faces;
    report.max_movement = report.max_movement.max(fixed.max_movement);
    report.max_surface_gap = report.max_surface_gap.max(fixed.max_surface_gap);
}

fn run(store: &mut BRepStore, faces: &[FaceId], tolerance: f64) -> KernelResult<FixResult> {
    let options = FixOptions {
        tolerance: Tolerance {
            confusion: tolerance,
            ..Tolerance::STANDARD
        },
        ..FixOptions::default()
    };
    let fixed = fix_shape(store, faces, &options)?;
    let fail = |detail: String| Err(KernelError::InvalidTopology { detail });
    if !fixed.overlapping_faces.is_empty() {
        return fail(format!(
            "{} pairs of faces overlap without sharing their boundaries; the repair cannot \
             decide which to keep",
            fixed.overlapping_faces.len()
        ));
    }
    if fixed.non_manifold_edges > 0 {
        return fail(format!(
            "{} edges are shared by more than two faces",
            fixed.non_manifold_edges
        ));
    }
    if fixed.inconsistent_edges > 0 || fixed.open_wires > 0 {
        return fail(format!(
            "the faces cannot be oriented consistently: {} edges disagree and {} wires are open",
            fixed.inconsistent_edges, fixed.open_wires
        ));
    }
    Ok(fixed)
}

/// Collects the repaired parts and moves face attributes to the new faces.
struct Output<'a> {
    input: &'a Input,
    origins: HashMap<FaceId, FaceId>,
}

impl Output<'_> {
    /// The part most faces of `shell` came from.
    fn owner(&self, set: &mut ShapeSet, shell: ShellId) -> KernelResult<usize> {
        let mut counts: HashMap<usize, usize> = HashMap::new();
        let faces: Vec<FaceId> = set.store.shell(shell)?.faces.iter().map(|f| f.id).collect();
        for face in faces {
            let Some(&(part, original)) = self
                .origins
                .get(&face)
                .and_then(|given| self.input.owners.get(given))
            else {
                continue;
            };
            *counts.entry(part).or_default() += 1;
            if let Some(&color) = set.face_colors.get(&original) {
                set.face_colors.insert(face, color);
            }
            if let Some(&color) = set.definition_face_colors.get(&original) {
                set.definition_face_colors.insert(face, color);
            }
            if let Some(layers) = set.face_layers.get(&original).cloned() {
                set.face_layers.insert(face, layers);
            }
        }
        Ok(counts
            .into_iter()
            .max_by_key(|&(part, count)| (count, usize::MAX - part))
            .map_or(0, |(part, _)| part))
    }
}

type Built = Vec<(usize, Body)>;

/// The bodies of one repair run. With `cavities`, closed shells inside the
/// only solid become its voids, as they were given.
fn bodies(
    set: &mut ShapeSet,
    output: &Output<'_>,
    fixed: &FixResult,
    cavities: bool,
    report: &mut RepairReport,
) -> KernelResult<Built> {
    let mut built = Vec::new();
    let mut voids = Vec::new();
    for shell in &fixed.shells {
        let part = output.owner(set, shell.shell)?;
        if let Some(solid) = shell.solid {
            report.solids += 1;
            built.push((part, Body::Solid(solid)));
        } else if shell.is_closed && shell.is_nested && cavities {
            voids.push(reverse_shell_orientation(&mut set.store, shell.shell)?);
        } else {
            if shell.is_closed && shell.is_nested {
                report.nested_shells += 1;
            } else {
                report.open_shells += 1;
            }
            built.push((part, Body::Shell(shell.shell)));
        }
    }
    if !voids.is_empty() {
        let outer = match built.as_slice() {
            [(part, Body::Solid(id))] => (*part, set.store.solid(*id)?.outer_shell),
            _ => {
                return Err(unsupported(
                    "the shells of a solid with cavities do not close up to one solid",
                ));
            }
        };
        built = vec![(
            outer.0,
            Body::Solid(set.store.add_solid(Solid::new(outer.1, voids))),
        )];
    }
    for boundary_edges in &fixed.free_boundaries {
        report
            .free_boundaries
            .push(boundary(&set.store, boundary_edges)?);
    }
    Ok(built)
}

/// Repairs every part of `set` within `tolerance` millimetres.
///
/// Loose surfaces are sewn together; each solid is repaired on its own. Parts
/// needing nothing are left as they are. What cannot be closed stays an open
/// shell listed in the report; overlapping or over-shared faces and anything
/// that would need a larger movement are errors, leaving the set unchanged.
pub fn repair(set: &mut ShapeSet, tolerance: f64) -> KernelResult<RepairReport> {
    if !(1e-7..=10.0).contains(&tolerance) {
        return Err(unsupported(
            "the repair tolerance must lie between 0.0000001 and 10 mm",
        ));
    }
    if set.parts.is_empty() {
        return Err(unsupported("there are no faces to repair"));
    }
    let mut report = RepairReport::default();
    let mut parts: Vec<(Part, Option<PartDetails>)> = Vec::new();
    let details = set.details.clone();
    let old = set.parts.clone();

    let mut loose = Input::default();
    let mut loose_parts = Vec::new();
    for (index, part) in old.iter().enumerate() {
        match part.body {
            Body::Shell(shell) => {
                loose.add(set, index, shell)?;
                loose_parts.push(index);
            }
            Body::Solid(id) => {
                let solid = set.store.solid(id)?.clone();
                let mut input = Input::default();
                let cavities = !solid.inner_shells.is_empty();
                for shell in std::iter::once(solid.outer_shell).chain(solid.inner_shells) {
                    input.add(set, index, shell)?;
                }
                let fixed = run(&mut set.store, &input.faces, tolerance)?;
                if !changed(&fixed) && fixed.is_closed {
                    report.solids += 1;
                    parts.push((part.clone(), details.get(&index).cloned()));
                    continue;
                }
                record(&mut report, &fixed);
                let output = Output {
                    input: &input,
                    origins: fixed.face_origins.iter().copied().collect(),
                };
                for (_, body) in bodies(set, &output, &fixed, cavities, &mut report)? {
                    parts.push(rebuilt(part, body, details.get(&index)));
                }
            }
        }
    }
    if !loose.faces.is_empty() {
        let fixed = run(&mut set.store, &loose.faces, tolerance)?;
        if changed(&fixed) || fixed.shells.iter().any(|s| s.solid.is_some()) {
            record(&mut report, &fixed);
            let output = Output {
                input: &loose,
                origins: fixed.face_origins.iter().copied().collect(),
            };
            for (owner, body) in bodies(set, &output, &fixed, false, &mut report)? {
                parts.push(rebuilt(&old[owner], body, details.get(&owner)));
            }
        } else {
            for &index in &loose_parts {
                report.open_shells += 1;
                parts.push((old[index].clone(), details.get(&index).cloned()));
            }
            for edges in &fixed.free_boundaries {
                report.free_boundaries.push(boundary(&set.store, edges)?);
            }
        }
    }
    report.closed = report.open_shells == 0 && report.nested_shells == 0;
    set.details = parts
        .iter()
        .enumerate()
        .filter_map(|(i, (_, d))| d.clone().map(|d| (i, d)))
        .collect();
    set.parts = parts.into_iter().map(|(part, _)| part).collect();
    Ok(report)
}

/// A part around a repaired body. The declared properties and the place in the
/// source assembly described the old geometry and are dropped.
fn rebuilt(part: &Part, body: Body, details: Option<&PartDetails>) -> (Part, Option<PartDetails>) {
    let details = details.map(|d| PartDetails {
        materials: d.materials.clone(),
        layers: d.layers.clone(),
        validation: None,
        source: None,
    });
    (
        Part {
            body,
            name: part.name.clone(),
            color: part.color,
            placement: Trsf::IDENTITY,
        },
        details,
    )
}
