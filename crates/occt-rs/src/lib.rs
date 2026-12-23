#![forbid(unsafe_code)]

//! `occt-rs`: Pure-Rust native CAD B-Rep kernel replacing Open CASCADE Technology (OCCT).
//!
//! Re-exports all kernel layers (`math`, `core`, `geom`, `topo`, `prim`, `mesh`, `io`)
//! and provides end-to-end B-Rep solid tessellation, mass properties, point classification,
//! transformation, and CAD export helpers.

pub use occt_bo as bo;
pub use occt_core as core;
pub use occt_geom as geom;
pub use occt_io as io;
pub use occt_math as math;
pub use occt_mesh as mesh;
pub use occt_prim as prim;
pub use occt_topo as topo;

pub mod analysis;
pub mod draft;
pub mod exchange;
pub mod features;
pub mod forma;
pub use draft::{analyze_solid_draft, face_draft_angle};
pub mod gprop;
mod trimmed_cylinder;
pub use gprop::{PrincipalProperties, principal_properties, solid_analytic_properties};
use trimmed_cylinder::Sampling;

use std::collections::HashMap;
use std::f64::consts::TAU;

use occt_core::{KernelResult, SurfaceDescriptor, TessellationParams, TriangleMesh};
use occt_math::{Dir3, Point3, Tolerance};
use occt_mesh::{
    MassProperties, PointClassification, SurfaceTessellator, classify_point_in_mesh,
    compute_mass_properties, min_distance_between_meshes, section_mesh_by_plane,
};
use occt_topo::{BRepStore, EdgeId, Orientation, SolidId, WireId};

pub use occt_bo::{BooleanOp, boolean_solids_exact};
pub use occt_topo::{circular_pattern, linear_pattern, mirror_solid, transform_solid};

/// Slices a B-Rep solid with a plane `(origin, normal)`, returning stitched contour polylines.
pub fn slice_solid_by_plane(
    store: &BRepStore,
    solid_id: SolidId,
    origin: Point3,
    normal: Dir3,
    params: TessellationParams,
    tol: Tolerance,
) -> KernelResult<Vec<Vec<Point3>>> {
    let mesh = tessellate_solid(store, solid_id, params)?;
    Ok(section_mesh_by_plane(&mesh, origin, normal, tol))
}

/// Tests tessellated solid interiors for interference. Contact alone does not count.
pub fn check_solids_interference(
    store: &BRepStore,
    solid_a: SolidId,
    solid_b: SolidId,
    params: TessellationParams,
    tol: Tolerance,
) -> KernelResult<bool> {
    let mesh_a = tessellate_solid(store, solid_a, params)?;
    let mesh_b = tessellate_solid(store, solid_b, params)?;
    Ok(occt_mesh::meshes_intersect(&mesh_a, &mesh_b, tol))
}

/// Computes symmetric `(mean, max)` Hausdorff surface deviation between two B-Rep solids.
pub fn solid_deviation(
    store: &BRepStore,
    solid_a: SolidId,
    solid_b: SolidId,
    params: TessellationParams,
) -> KernelResult<(f64, f64)> {
    let mesh_a = tessellate_solid(store, solid_a, params)?;
    let mesh_b = tessellate_solid(store, solid_b, params)?;
    Ok(occt_mesh::mesh_deviation(&mesh_a, &mesh_b))
}

/// Computes the closest forward ray intersection against a B-Rep solid (`IntCurvesFace`).
pub fn pick_solid(
    store: &BRepStore,
    solid_id: SolidId,
    origin: Point3,
    dir: Dir3,
    params: TessellationParams,
) -> KernelResult<Option<occt_mesh::RayHit>> {
    let mesh = tessellate_solid(store, solid_id, params)?;
    let bvh = occt_mesh::MeshBvh::build(&mesh);
    Ok(bvh.raycast_closest(origin, dir))
}

/// Computes the minimum Euclidean distance and closest point pair `(p_a, p_b, dist)` between two solids.
pub fn solid_distance(
    store: &BRepStore,
    solid_a: SolidId,
    solid_b: SolidId,
    params: TessellationParams,
) -> KernelResult<(Point3, Point3, f64)> {
    let mesh_a = tessellate_solid(store, solid_a, params)?;
    let mesh_b = tessellate_solid(store, solid_b, params)?;
    min_distance_between_meshes(&mesh_a, &mesh_b)
}

/// Executes a boolean operation (`Fuse`, `Cut`, `Common`) on two B-Rep solids, reconstructs
/// the result, and merges coplanar faces via `unify_same_domain`.
pub fn boolean_solids_unified(
    store: &mut BRepStore,
    solid_a: SolidId,
    solid_b: SolidId,
    op: BooleanOp,
    params: TessellationParams,
    tol: Tolerance,
) -> KernelResult<SolidId> {
    let mesh_a = tessellate_solid(store, solid_a, params)?;
    let mesh_b = tessellate_solid(store, solid_b, params)?;
    occt_bo::boolean_meshes_to_solid_unified(store, &mesh_a, &mesh_b, op, tol)
}

/// Splits a B-Rep solid along the plane `(origin, normal)`, returning unified `(above, below)` solids.
pub fn split_solid_by_plane(
    store: &mut BRepStore,
    solid_id: SolidId,
    origin: Point3,
    normal: Dir3,
    params: TessellationParams,
    tol: Tolerance,
) -> KernelResult<(Option<SolidId>, Option<SolidId>)> {
    let mesh = tessellate_solid(store, solid_id, params)?;
    occt_bo::split_mesh_to_solids(store, &mesh, origin, normal, tol)
}

/// Executes a boolean operation (`Fuse`, `Cut`, `Common`) on two B-Rep solids and returns
/// the resulting reconstructed B-Rep `SolidId`.
pub fn boolean_solids(
    store: &mut BRepStore,
    solid_a: SolidId,
    solid_b: SolidId,
    op: BooleanOp,
    params: TessellationParams,
    tol: Tolerance,
) -> KernelResult<SolidId> {
    let mesh_a = tessellate_solid(store, solid_a, params)?;
    let mesh_b = tessellate_solid(store, solid_b, params)?;
    occt_bo::boolean_meshes_to_solid(store, &mesh_a, &mesh_b, op, tol)
}

/// Tessellates every face of a B-Rep solid (outer and inner cavity shells) into a `TriangleMesh`.
///
/// Solids whose curved faces are not representable as parameter grids (for
/// example general Boolean results) are triangulated in parameter space.
///
/// Matches curve segment counts across shared closed circular seams between curved lateral faces
/// (cylinders, cones, revolved profiles) and planar caps/annuli so closed solids remain watertight
/// at any radius and deflection. Planar faces with `inner_wires` are triangulated with hole bridging.
pub fn tessellate_solid(
    store: &BRepStore,
    solid_id: SolidId,
    params: TessellationParams,
) -> KernelResult<TriangleMesh> {
    let grid = tessellate_grid(store, solid_id, params);
    let closed =
        |m: &TriangleMesh| occt_mesh::analyze_mesh_quality(m, Tolerance::STANDARD).is_watertight;
    // Imported faces are already meshed from their wires, not their rectangles.
    let imported = occt_io::has_imported_faces(store, solid_id)?;
    if matches!(&grid, Ok(m) if closed(m) && (imported || !has_trimmed_quadric(store, solid_id)?))
        || matches!(grid, Err(occt_core::KernelError::InvalidParameter { .. }))
    {
        return grid;
    }
    match occt_bo::tessellate_trimmed_solid(store, solid_id, params) {
        Ok(Some(mesh)) if closed(&mesh) => Ok(mesh),
        // A grid over the whole parameter rectangle of a trimmed face is a
        // different shape, and an open grid mesh does not bound the solid.
        _ => match grid {
            Ok(m) if closed(&m) && (imported || !has_trimmed_quadric(store, solid_id)?) => Ok(m),
            Ok(_) => Err(occt_core::KernelError::UnsupportedOperation {
                detail: "tessellate_solid: the faces could not be triangulated watertight".into(),
            }),
            error => error,
        },
    }
}

/// True if a face the grid tessellator cannot trim is present: a sphere, cone,
/// torus or free-form face not covering its parameter rectangle, or a holed
/// cylinder.
fn has_trimmed_quadric(store: &BRepStore, solid_id: SolidId) -> KernelResult<bool> {
    for oriented in store.solid_faces(solid_id)? {
        let face = store.face(oriented.id)?;
        match face.surface.descriptor() {
            Some(SurfaceDescriptor::Cylinder { .. }) => {
                if !face.inner_wires.is_empty() {
                    return Ok(true);
                }
            }
            Some(
                descriptor @ (SurfaceDescriptor::Sphere { .. }
                | SurfaceDescriptor::Cone { .. }
                | SurfaceDescriptor::Torus { .. }),
            ) => {
                if !face.inner_wires.is_empty() {
                    return Ok(true);
                }
                // Every boundary sample must lie on an edge of the rectangle.
                let domain = face.surface.domain();
                for oe in &store.wire(face.outer_wire)?.edges {
                    let edge = store.edge(oe.id)?;
                    let Some(curve) = &edge.curve else {
                        continue;
                    };
                    for alpha in [0.21, 0.5, 0.83] {
                        let p = curve.point(edge.range.lerp(alpha));
                        if !on_rectangle(face.surface.as_ref(), descriptor, domain, p) {
                            return Ok(true);
                        }
                    }
                }
            }
            None if face.surface.nurbs_surface_data().is_some() => {
                if !face.inner_wires.is_empty() {
                    return Ok(true);
                }
                for oe in &store.wire(face.outer_wire)?.edges {
                    let edge = store.edge(oe.id)?;
                    let Some(curve) = &edge.curve else {
                        continue;
                    };
                    let tolerance = 10.0 * edge.tolerance.max(1e-5);
                    for alpha in [0.21, 0.5, 0.83] {
                        let p = curve.point(edge.range.lerp(alpha));
                        if border_distance(face.surface.as_ref(), p) > tolerance {
                            return Ok(true);
                        }
                    }
                }
            }
            _ => {}
        }
    }
    Ok(false)
}

/// Distance from `p` to the four border isolines of a surface.
fn border_distance(surface: &dyn occt_core::Surface, p: Point3) -> f64 {
    let domain = surface.domain();
    let (u, v) = (domain.u, domain.v);
    let mut best = f64::INFINITY;
    for side in 0..4 {
        let at = |t: f64| {
            let q = match side {
                0 => surface.point(u.start, v.lerp(t)),
                1 => surface.point(u.end, v.lerp(t)),
                2 => surface.point(u.lerp(t), v.start),
                _ => surface.point(u.lerp(t), v.end),
            };
            q.distance(p)
        };
        let nearest = (0..=64)
            .map(|i| f64::from(i) / 64.0)
            .min_by(|&a, &b| at(a).total_cmp(&at(b)))
            .unwrap_or(0.0);
        let (mut lo, mut hi) = (
            (nearest - 1.0 / 64.0).max(0.0),
            (nearest + 1.0 / 64.0).min(1.0),
        );
        for _ in 0..60 {
            let third = (hi - lo) / 3.0;
            if at(lo + third) < at(hi - third) {
                hi -= third;
            } else {
                lo += third;
            }
        }
        best = best.min(at(0.5 * (lo + hi)));
    }
    best
}

fn on_rectangle(
    surface: &dyn occt_core::Surface,
    descriptor: SurfaceDescriptor,
    domain: occt_core::UvRange,
    p: Point3,
) -> bool {
    let (frame, major) = match descriptor {
        SurfaceDescriptor::Sphere { frame, .. } | SurfaceDescriptor::Cone { frame, .. } => {
            (frame, 0.0)
        }
        SurfaceDescriptor::Torus {
            frame,
            major_radius,
            ..
        } => (frame, major_radius),
        _ => return true,
    };
    let (x, y, z) = frame.to_local_coords(p);
    let u = y.atan2(x);
    let v = match descriptor {
        SurfaceDescriptor::Sphere { .. } => z.atan2(x.hypot(y)),
        SurfaceDescriptor::Cone { semi_angle, .. } => z / semi_angle.cos(),
        _ => z.atan2(x.hypot(y) - major),
    };
    let near = |a: f64, b: f64| {
        let d = (a - b).rem_euclid(TAU);
        d.min(TAU - d) < 1e-6
    };
    let on_u = near(u, domain.u.start) || near(u, domain.u.end);
    let on_v = if surface.is_v_periodic() {
        near(v, domain.v.start) || near(v, domain.v.end)
    } else {
        (v - domain.v.start).abs() < 1e-6 || (v - domain.v.end).abs() < 1e-6
    };
    on_u || on_v
}

fn tessellate_grid(
    store: &BRepStore,
    solid_id: SolidId,
    params: TessellationParams,
) -> KernelResult<TriangleMesh> {
    if params.min_subdivisions == 0 || params.min_subdivisions > params.max_subdivisions {
        return Err(occt_core::KernelError::InvalidParameter {
            context: "TessellationParams::subdivisions",
            detail: "require 1 <= min_subdivisions <= max_subdivisions".into(),
        });
    }
    // Imported faces are bounded by their wires, not by a parameter rectangle. The
    // structured result is kept for imported rim solids only when it closes them.
    if occt_io::is_imported_rim_solid(store, solid_id)? {
        let closed = |mesh: &TriangleMesh| {
            occt_mesh::analyze_mesh_quality(mesh, Tolerance::STANDARD).is_watertight
        };
        match tessellate_structured(store, solid_id, params) {
            Ok(mesh) if closed(&mesh) => return Ok(mesh),
            Err(error @ occt_core::KernelError::InvalidParameter { .. }) => return Err(error),
            _ => {}
        }
    }
    if let Some(mesh) = occt_io::tessellate_trimmed_solid(store, solid_id, params)? {
        return Ok(mesh);
    }
    tessellate_structured(store, solid_id, params)
}

/// Grid tessellation of faces whose parameter rectangle is the face.
fn tessellate_structured(
    store: &BRepStore,
    solid_id: SolidId,
    params: TessellationParams,
) -> KernelResult<TriangleMesh> {
    if let Some(mesh) = occt_bo::tessellate_height_field(store, solid_id, params)? {
        return Ok(mesh);
    }
    let faces = store.solid_faces(solid_id)?;
    let fallback_segments = ((TAU / params.angular_deflection.max(1e-3)).ceil() as usize)
        .next_power_of_two()
        .max(params.min_subdivisions.max(8))
        .min(params.max_subdivisions);

    // Pass 1: estimate curved surface subdivisions and propagate U counts to shared closed seam edges.
    let mut face_subdivs: Vec<Option<(usize, usize)>> = Vec::with_capacity(faces.len());
    let mut edge_segments: HashMap<EdgeId, Sampling> = HashMap::new();
    let mut trimmed = HashMap::new();
    let mut general_trimmed = HashMap::new();
    let mut trim_segments = [0; 2];

    for oriented_face in &faces {
        let face = store.face(oriented_face.id)?;
        let surf = face.surface.as_ref();
        let is_planar_like = matches!(surf.descriptor(), Some(SurfaceDescriptor::Plane { .. }))
            || (!surf.is_u_periodic() && !surf.is_v_periodic());
        if is_planar_like {
            face_subdivs.push(None);
            continue;
        }
        if surf.is_u_periodic()
            && params.max_subdivisions < 3
            && (surf.domain().u.length() - TAU).abs() < 1e-9
        {
            return Err(occt_core::KernelError::InvalidParameter {
                context: "TessellationParams::max_subdivisions",
                detail: "a closed rim needs at least three segments".into(),
            });
        }
        let (nu, nv) = SurfaceTessellator::estimate_surface_subdivisions(surf, params)?;
        if let Some(strip) = trimmed_cylinder::Strip::detect(store, face, params, nu)? {
            let count = &mut trim_segments[strip.halves - 1];
            *count = (*count).max(strip.segments);
            trimmed.insert(oriented_face.id, strip);
        } else if let Some(gs) = trimmed_cylinder::GeneralStrip::detect(store, face, params, nu)? {
            general_trimmed.insert(oriented_face.id, gs);
        }
        record_closed_wire_segments(store, face.outer_wire, nu, &mut edge_segments)?;
        for &iw in &face.inner_wires {
            record_closed_wire_segments(store, iw, nu, &mut edge_segments)?;
        }
        face_subdivs.push(Some((nu, nv)));
    }

    // At shallow crossings the long ellipse can need many more segments
    // than the cylindrical walls. Carry that count through to all rims.
    for strip in trimmed.values() {
        strip.record(&mut edge_segments, trim_segments[strip.halves - 1]);
    }
    let mut general_counts: HashMap<EdgeId, usize> = HashMap::new();
    for gs in general_trimmed.values() {
        for eid in gs.edge_ids() {
            general_counts
                .entry(eid)
                .and_modify(|c| *c = (*c).max(gs.segments))
                .or_insert(gs.segments);
        }
    }
    loop {
        let mut changed = false;
        for gs in general_trimmed.values() {
            let ids = gs.edge_ids();
            let hi = ids
                .iter()
                .filter_map(|id| general_counts.get(id).copied())
                .max()
                .unwrap_or(gs.segments);
            for id in ids {
                let entry = general_counts.entry(id).or_insert(hi);
                if *entry < hi {
                    *entry = hi;
                    changed = true;
                }
            }
        }
        if !changed {
            break;
        }
    }
    let mut custom_fracs: HashMap<EdgeId, Vec<f64>> = HashMap::new();
    for gs in general_trimmed.values() {
        let count = gs
            .edge_ids()
            .iter()
            .filter_map(|id| general_counts.get(id).copied())
            .max()
            .unwrap_or(gs.segments);
        gs.record(&mut edge_segments, &mut custom_fracs, count);
    }

    // Pass 2: tessellate each face using matched seam subdivisions.
    let mut combined = TriangleMesh::new();
    for (idx, oriented_face) in faces.into_iter().enumerate() {
        let face = store.face(oriented_face.id)?;
        let effective_orient = oriented_face.orientation.compose(face.orientation);
        let flip = effective_orient == Orientation::Reversed;
        let surf = face.surface.as_ref();

        let face_mesh = if let Some((base_nu, nv)) = face_subdivs[idx] {
            let mut nu = base_nu;
            for oe in &store.wire(face.outer_wire)?.edges {
                if let Some(&s) = edge_segments.get(&oe.id) {
                    nu = nu.max(s.count);
                }
            }
            if let Some(strip) = trimmed.get(&oriented_face.id) {
                strip.mesh(flip, trim_segments[strip.halves - 1])?
            } else if let Some(gs) = general_trimmed.get(&oriented_face.id) {
                let count = gs
                    .edge_ids()
                    .iter()
                    .filter_map(|id| general_counts.get(id).copied())
                    .max()
                    .unwrap_or(gs.segments);
                gs.mesh(flip, count)?
            } else {
                SurfaceTessellator::tessellate_surface_with_subdivisions(surf, flip, nu, nv)?
            }
        } else {
            tessellate_planar_face(
                store,
                face,
                surf,
                flip,
                fallback_segments,
                &SeamPlan {
                    segments: &edge_segments,
                    custom_fracs: &custom_fracs,
                },
                params,
            )?
        };
        combined.append(&face_mesh)?;
    }

    Ok(combined)
}

/// Computes mesh-integrated mass properties (volume, area, centroid, inertia) of a B-Rep solid.
pub fn solid_mass_properties(
    store: &BRepStore,
    solid_id: SolidId,
    params: TessellationParams,
) -> KernelResult<MassProperties> {
    let mesh = tessellate_solid(store, solid_id, params)?;
    compute_mass_properties(&mesh)
}

/// Classifies a 3D point as `Inside`, `Outside`, or `OnBoundary` relative to a B-Rep solid.
pub fn classify_point_in_solid(
    store: &BRepStore,
    solid_id: SolidId,
    point: Point3,
    params: TessellationParams,
    tol: Tolerance,
) -> KernelResult<PointClassification> {
    let mesh = tessellate_solid(store, solid_id, params)?;
    Ok(classify_point_in_mesh(&mesh, point, tol))
}

fn record_closed_wire_segments(
    store: &BRepStore,
    wire_id: WireId,
    nu: usize,
    edge_segments: &mut HashMap<EdgeId, Sampling>,
) -> KernelResult<()> {
    let wire = store.wire(wire_id)?;
    for oe in &wire.edges {
        let edge = store.edge(oe.id)?;
        // Straight generators do not constrain either rim's angular sampling.
        // Adjacent cylindrical patches may legitimately have different sweeps.
        if !edge.is_degenerated && curved_trim(edge).is_some() {
            edge_segments
                .entry(oe.id)
                .and_modify(|cur| cur.count = cur.count.max(nu))
                .or_insert(Sampling::uniform(nu));
        }
    }
    Ok(())
}

fn curved_trim(edge: &occt_topo::Edge) -> Option<&dyn occt_core::Curve3d> {
    edge.curve.as_deref().filter(|c| {
        !matches!(
            c.descriptor(),
            Some(occt_core::CurveDescriptor::Line { .. })
        )
    })
}

struct SeamPlan<'a> {
    segments: &'a HashMap<EdgeId, Sampling>,
    custom_fracs: &'a HashMap<EdgeId, Vec<f64>>,
}

fn sample_wire_loop(
    store: &BRepStore,
    wire_id: WireId,
    fallback_segments: usize,
    seams: &SeamPlan<'_>,
) -> KernelResult<Vec<Point3>> {
    let wire = store.wire(wire_id)?;
    let mut pts = Vec::new();
    for oe in &wire.edges {
        let edge = store.edge(oe.id)?;
        if edge.is_degenerated {
            continue;
        }
        if let Some(curve) = curved_trim(edge) {
            if let Some(fracs) = seams.custom_fracs.get(&oe.id) {
                let count = fracs.len().saturating_sub(1);
                for k in 0..count {
                    let index = match oe.orientation {
                        Orientation::Forward => k,
                        Orientation::Reversed => count - k,
                    };
                    pts.push(curve.point(edge.range.lerp(fracs[index])));
                }
            } else {
                let segs = seams
                    .segments
                    .get(&oe.id)
                    .copied()
                    .unwrap_or(Sampling::uniform(fallback_segments));
                for k in 0..segs.count {
                    let index = match oe.orientation {
                        Orientation::Forward => k,
                        Orientation::Reversed => segs.count - k,
                    };
                    pts.push(curve.point(edge.range.lerp(segs.fraction(index))));
                }
            }
        } else {
            let vid = edge.oriented_start(oe.orientation);
            pts.push(store.vertex(vid)?.point);
        }
    }
    Ok(pts)
}

fn tessellate_planar_face(
    store: &BRepStore,
    face: &occt_topo::Face,
    surf: &dyn occt_core::Surface,
    flip: bool,
    fallback_segments: usize,
    seams: &SeamPlan<'_>,
    params: TessellationParams,
) -> KernelResult<TriangleMesh> {
    let dom = surf.domain();
    let n_opt = surf
        .normal(dom.u.lerp(0.5), dom.v.lerp(0.5))
        .map(|n| if flip { -n } else { n });
    let outer_pts = sample_wire_loop(store, face.outer_wire, fallback_segments, seams)?;
    let mut inner_loops = Vec::with_capacity(face.inner_wires.len());
    for &iw in &face.inner_wires {
        inner_loops.push(sample_wire_loop(store, iw, fallback_segments, seams)?);
    }

    if let (Some(n), true) = (n_opt, outer_pts.len() >= 3) {
        let origin = outer_pts[0];
        let plane_tol = Tolerance::STANDARD.confusion * 100.0;
        let outer_coplanar = outer_pts
            .iter()
            .all(|&p| (p - origin).dot(n.as_vec()).abs() <= plane_tol);
        let inners_coplanar = inner_loops.iter().all(|lp| {
            lp.len() >= 3
                && lp
                    .iter()
                    .all(|&p| (p - origin).dot(n.as_vec()).abs() <= plane_tol)
        });
        if outer_coplanar && inners_coplanar {
            return SurfaceTessellator::tessellate_planar_polygon_with_holes(
                &outer_pts,
                &inner_loops,
                n,
            );
        }
    }
    SurfaceTessellator::tessellate_surface(surf, flip, params)
}
