//! Promotion of sewn polygon boundaries to a closed convex B-Rep solid.

use std::collections::{HashMap, HashSet};

use occt_core::{KernelError, KernelResult, SurfaceDescriptor};
use occt_math::{Ax3, Point3, Tolerance};

use crate::explore::add_line_edge;
use crate::{
    BRepStore, EdgeId, Orientation, Oriented, Shell, Solid, SolidId, VertexId, Wire,
    make_planar_face, make_polygon_wire, sew_faces, validate_solid, validate_solid_geometry,
};

/// Welds matching polygon edges and constructs one convex, outward-oriented solid.
///
/// Each input polygon is an entire, strictly convex planar facet with its vertices
/// given in boundary order. Either winding is accepted. Provide each facet once,
/// with no holes, T-junctions, collinear vertices, or shared coplanar subdivisions.
/// Vertices within `tolerance.confusion` can weld. Welded facets must still be
/// planar to within the smaller of that tolerance and the kernel's standard
/// confusion. Nonincident vertices must be strictly on one side of each facet.
/// Returns the new store, the solid handle, and its positive volume in cubic model units.
pub fn sew_convex_solid(
    polygons: &[Vec<Point3>],
    tolerance: Tolerance,
) -> KernelResult<(BRepStore, SolidId, f64)> {
    if polygons.len() < 4 || !tolerance.confusion.is_finite() || tolerance.confusion < 1e-9 {
        return Err(KernelError::InvalidParameter {
            context: "sew_convex_solid",
            detail: "requires four or more facets and a finite tolerance of at least 1e-9".into(),
        });
    }
    let mut store = BRepStore::new();
    let mut input_faces = Vec::with_capacity(polygons.len());
    for points in polygons {
        if points.iter().any(|point| !point.is_finite()) {
            return Err(invalid("facets must have finite vertices"));
        }
        let wire = make_polygon_wire(&mut store, points)?;
        input_faces.push(make_planar_face(&mut store, wire, Vec::new())?);
    }
    let sewn = sew_faces(&mut store, &input_faces, tolerance)?;
    if !sewn.is_closed_manifold {
        return Err(invalid("open or non-manifold polygon seams"));
    }
    let sewn_faces = store.shell(sewn.shell)?.faces.clone();

    let mut mapped_edges = HashMap::<EdgeId, EdgeId>::new();
    let mut unique_vertices = HashSet::new();
    let mut vertices = Vec::new();
    let mut facets = Vec::with_capacity(sewn_faces.len());
    for oriented in sewn_faces {
        let wire_id = store.face(oriented.id)?.outer_wire;
        let mut edges = store.wire(wire_id)?.edges.clone();
        let mut ring = Vec::with_capacity(edges.len());
        let mut seen = HashSet::new();
        for occurrence in &mut edges {
            let edge = store.edge(occurrence.id)?;
            let start = edge.oriented_start(occurrence.orientation);
            if !seen.insert(start) {
                return Err(invalid("a facet contains a repeated or collapsed vertex"));
            }
            let point = store.vertex(start)?.point;
            ring.push((start, point));
            if unique_vertices.insert(start) {
                vertices.push((start, point));
            }
            // Fit each line to its welded endpoints, including on the face that
            // contributed the canonical edge. The original line may miss them.
            let mapped = match mapped_edges.entry(occurrence.id) {
                std::collections::hash_map::Entry::Occupied(hit) => *hit.get(),
                std::collections::hash_map::Entry::Vacant(slot) => {
                    let (start, end) = (edge.start, edge.end);
                    *slot.insert(add_line_edge(&mut store, start, end)?)
                }
            };
            occurrence.id = mapped;
        }
        let wire = store.add_wire(Wire::new(edges, true));
        let face = make_planar_face(&mut store, wire, Vec::new())?;
        let Some(SurfaceDescriptor::Plane { frame }) = store.face(face)?.surface.descriptor()
        else {
            return Err(invalid("a facet did not produce a plane"));
        };
        facets.push((face, frame, ring));
    }

    let eps = tolerance.confusion;
    let planar_eps = eps.min(Tolerance::STANDARD.confusion);
    let mut shell_faces = Vec::with_capacity(facets.len());
    let reference = vertices[0].1;
    let mut volume6 = 0.0;
    for (face, frame, ring) in facets {
        check_convex_ring(&ring, frame, planar_eps, eps)?;
        let orientation = outward_orientation(&ring, &vertices, frame, eps)?;
        shell_faces.push(Oriented::new(face, orientation));
        let origin = frame.origin - reference;
        let face_volume6: f64 = ring[1..]
            .windows(2)
            .map(|pair| origin.dot((pair[0].1 - frame.origin).cross(pair[1].1 - frame.origin)))
            .sum();
        volume6 += match orientation {
            Orientation::Forward => face_volume6,
            Orientation::Reversed => -face_volume6,
        };
    }
    if !volume6.is_finite() || volume6 <= 0.0 {
        return Err(invalid("the shell has no finite positive volume"));
    }
    let shell = store.add_shell(Shell::new(shell_faces, true));
    let solid = store.add_solid(Solid::new(shell, Vec::new()));
    let report = validate_solid(&store, solid)?;
    if !report.is_closed_manifold || report.euler_characteristic != 2 {
        return Err(invalid("facets do not form a closed convex two-manifold"));
    }
    validate_solid_geometry(&store, solid, tolerance)?;
    Ok((store, solid, volume6 / 6.0))
}

fn check_convex_ring(
    ring: &[(VertexId, Point3)],
    frame: Ax3,
    planar_eps: f64,
    eps: f64,
) -> KernelResult<()> {
    let normal = frame.z_dir.as_vec();
    if ring
        .iter()
        .any(|&(_, point)| (point - frame.origin).dot(normal).abs() > planar_eps)
    {
        return Err(invalid("a welded facet is no longer planar"));
    }
    for (i, &(_, a)) in ring.iter().enumerate() {
        let j = (i + 1) % ring.len();
        let tangent = ring[j].1 - a;
        let inward = normal.cross(tangent) / tangent.norm();
        if ring
            .iter()
            .enumerate()
            .any(|(k, &(_, p))| k != i && k != j && (p - a).dot(inward) <= eps)
        {
            return Err(invalid("each facet must be a strictly convex polygon"));
        }
    }
    Ok(())
}

fn outward_orientation(
    ring: &[(VertexId, Point3)],
    vertices: &[(VertexId, Point3)],
    frame: Ax3,
    eps: f64,
) -> KernelResult<Orientation> {
    let incident: HashSet<_> = ring.iter().map(|&(id, _)| id).collect();
    let mut side = None;
    for &(id, point) in vertices {
        if incident.contains(&id) {
            continue;
        }
        let distance = (point - frame.origin).dot(frame.z_dir.as_vec());
        if distance.abs() <= eps {
            return Err(invalid(
                "another facet touches or shares this supporting plane",
            ));
        }
        let positive = distance.is_sign_positive();
        if side.is_some_and(|previous| previous != positive) {
            return Err(invalid("the shell is non-convex or self-intersecting"));
        }
        side = Some(positive);
    }
    match side {
        Some(false) => Ok(Orientation::Forward),
        Some(true) => Ok(Orientation::Reversed),
        None => Err(invalid("the shell is flat")),
    }
}

fn invalid(detail: &str) -> KernelError {
    KernelError::InvalidTopology {
        detail: detail.into(),
    }
}
