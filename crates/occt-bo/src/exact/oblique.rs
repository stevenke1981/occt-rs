//! Exact half-space clipping for convex planar polyhedra (no tessellation).
//!
//! Supports `Common` of any two convex planar polyhedra (arbitrary 3D orientation),
//! planar `Cut`, and overlapping, face-touching, disjoint and contained `Fuse` cases.
mod bsp;
mod fragments;
use super::{BooleanOp, blind::linear_edge, disjoint, unsupported};
use occt_core::{CurveDescriptor, KernelResult, ParamRange, SurfaceDescriptor, UvRange};
use occt_geom::Plane;
use occt_math::{Ax3, BBox3, Dir3, Point3, Tolerance, Vec3};
use occt_topo::{
    BRepStore, EdgeId, Face, Orientation, Oriented, Shell, Solid, SolidId, VertexId, Wire,
};
use std::{collections::HashMap, sync::Arc};

#[derive(Clone, Copy)]
struct HalfSpace {
    normal: Dir3,
    /// Plane equation: interior satisfies `normal · p <= offset`.
    offset: f64,
    from_b: bool,
}

struct ConvexPoly {
    planes: Vec<HalfSpace>,
    vertices: Vec<Point3>,
    bbox: BBox3,
}

pub(super) fn extract_convex_planes(
    store: &BRepStore,
    id: SolidId,
    eps: f64,
) -> Option<Vec<(Dir3, f64)>> {
    extract_convex(store, id, eps, false)
        .ok()
        .map(|p| p.planes.into_iter().map(|h| (h.normal, h.offset)).collect())
}

fn extract_convex(
    store: &BRepStore,
    id: SolidId,
    eps: f64,
    from_b: bool,
) -> KernelResult<ConvexPoly> {
    let solid = store.solid(id)?;
    if !solid.inner_shells.is_empty() {
        return Err(unsupported(
            "oblique clipping requires convex solids without voids",
        ));
    }
    let faces = store.solid_faces(id)?;
    let vertices: Vec<Point3> = store
        .solid_vertices(id)?
        .into_iter()
        .map(|vid| Ok(store.vertex(vid)?.point))
        .collect::<KernelResult<_>>()?;
    let bbox = BBox3::from_points(vertices.iter().copied())
        .ok_or_else(|| unsupported("solid has no vertices"))?;
    let scale = bbox
        .min
        .to_array()
        .into_iter()
        .chain(bbox.max.to_array())
        .fold(1.0_f64, |m, v| m.max(v.abs()));
    let plane_eps = eps.max(1e-12 * scale) * 16.0;

    let mut planes: Vec<HalfSpace> = Vec::new();
    for of in faces {
        let f = store.face(of.id)?;
        let Some(SurfaceDescriptor::Plane { frame }) = f.surface.descriptor() else {
            return Err(unsupported("oblique clipping requires planar faces"));
        };
        if !f.inner_wires.is_empty() {
            return Err(unsupported(
                "oblique clipping requires untrimmed convex faces",
            ));
        }
        let wire = store.wire(f.outer_wire)?;
        if wire.edges.len() < 3 {
            return Err(unsupported("face wire has fewer than 3 edges"));
        }
        for oe in &wire.edges {
            let e = store.edge(oe.id)?;
            if !matches!(
                e.curve.as_ref().and_then(|c| c.descriptor()),
                Some(CurveDescriptor::Line { .. })
            ) {
                return Err(unsupported("oblique clipping requires straight edges"));
            }
        }
        let eff = of.orientation.compose(f.orientation);
        let normal = if eff == Orientation::Reversed {
            -frame.z_dir
        } else {
            frame.z_dir
        };
        let offset = normal.as_vec().dot(frame.origin - Point3::ORIGIN);
        if vertices
            .iter()
            .any(|v| normal.as_vec().dot(*v - Point3::ORIGIN) > offset + plane_eps)
        {
            return Err(unsupported("non-convex planar solid"));
        }
        if !planes
            .iter()
            .any(|p| p.normal.dot(normal) > 1.0 - 1e-10 && (p.offset - offset).abs() <= plane_eps)
        {
            planes.push(HalfSpace {
                normal,
                offset,
                from_b,
            });
        }
    }
    Ok(ConvexPoly {
        planes,
        vertices,
        bbox,
    })
}

fn contains_all(poly: &ConvexPoly, points: &[Point3], eps: f64) -> bool {
    points.iter().all(|v| {
        poly.planes
            .iter()
            .all(|h| h.normal.as_vec().dot(*v - Point3::ORIGIN) <= h.offset + eps)
    })
}

fn clip_polygon_by_plane(poly: &[Point3], h: HalfSpace, eps: f64) -> Vec<Point3> {
    if poly.is_empty() {
        return Vec::new();
    }
    let n = h.normal.as_vec();
    let mut out = Vec::with_capacity(poly.len() + 1);
    for i in 0..poly.len() {
        let p = poly[i];
        let q = poly[(i + 1) % poly.len()];
        let sp = n.dot(p - Point3::ORIGIN) - h.offset;
        let sq = n.dot(q - Point3::ORIGIN) - h.offset;
        let p_in = sp <= eps;
        let q_in = sq <= eps;
        if p_in {
            out.push(p);
        }
        if (sp > eps && sq < -eps) || (sp < -eps && sq > eps) {
            let t = sp / (sp - sq);
            out.push(p + (q - p) * t);
        } else if !p_in && q_in && sq.abs() <= eps {
            out.push(q);
        }
    }
    out.dedup_by(|a, b| a.distance(*b) <= eps);
    if out.len() >= 2 && out[0].distance(*out.last().unwrap_or(&out[0])) <= eps {
        out.pop();
    }
    out
}

fn polygon_area(poly: &[Point3], normal: Dir3) -> f64 {
    if poly.len() < 3 {
        return 0.0;
    }
    let p0 = poly[0];
    let sum = poly[1..poly.len() - 1]
        .iter()
        .zip(&poly[2..])
        .fold(Vec3::ZERO, |acc, (&a, &b)| acc + (a - p0).cross(b - p0));
    0.5 * sum.dot(normal.as_vec())
}

fn intersect_planes(planes: &[HalfSpace], bbox: BBox3, eps: f64) -> Vec<(HalfSpace, Vec<Point3>)> {
    let center = bbox.center();
    let extent = bbox.size().norm().max(1.0) * 4.0;
    let min_area = (eps * 10.0).powi(2).max(1e-12);
    let mut faces = Vec::new();
    for (idx, &h) in planes.iter().enumerate() {
        let u = h.normal.any_orthogonal();
        let v = Dir3::try_from_vec(h.normal.cross(u)).unwrap_or(Dir3::Y);
        let dist = h.normal.as_vec().dot(center - Point3::ORIGIN) - h.offset;
        let anchor = center - h.normal * dist;
        let mut poly = vec![
            anchor + u * (-extent) + v * (-extent),
            anchor + u * extent + v * (-extent),
            anchor + u * extent + v * extent,
            anchor + u * (-extent) + v * extent,
        ];
        for (j, &other) in planes.iter().enumerate() {
            if j == idx {
                continue;
            }
            poly = clip_polygon_by_plane(&poly, other, eps);
            if poly.len() < 3 {
                break;
            }
        }
        if poly.len() >= 3 && polygon_area(&poly, h.normal) > min_area {
            faces.push((h, poly));
        }
    }
    faces
}

fn build_poly_solid(
    store: &mut BRepStore,
    faces_in: &[(HalfSpace, Vec<Point3>)],
    eps: f64,
) -> KernelResult<SolidId> {
    let mut canonical: Vec<(Point3, VertexId)> = Vec::new();
    let mut intern = |store: &mut BRepStore, p: Point3| -> VertexId {
        if let Some(&(_, vid)) = canonical.iter().find(|(q, _)| q.distance(p) <= eps) {
            return vid;
        }
        let vid = store.add_vertex(p, eps);
        canonical.push((p, vid));
        vid
    };
    let mut edge_cache: HashMap<(u32, u32), EdgeId> = HashMap::new();
    let mut faces = Vec::with_capacity(faces_in.len());
    for (h, poly) in faces_in {
        let mut verts: Vec<VertexId> = poly.iter().map(|&p| intern(store, p)).collect();
        verts.dedup();
        if verts.len() >= 2 && verts.first() == verts.last() {
            verts.pop();
        }
        if verts.len() < 3 {
            continue;
        }
        let mut edges = Vec::with_capacity(verts.len());
        for i in 0..verts.len() {
            let a = verts[i];
            let b = verts[(i + 1) % verts.len()];
            let (ak, bk) = (a.index(), b.index());
            let (lo, hi, forward) = if ak < bk { (a, b, true) } else { (b, a, false) };
            let key = (lo.index(), hi.index());
            let eid = match edge_cache.get(&key) {
                Some(&eid) => eid,
                None => {
                    let eid = linear_edge(store, lo, hi, eps)?;
                    edge_cache.insert(key, eid);
                    eid
                }
            };
            edges.push(if forward {
                Oriented::forward(eid)
            } else {
                Oriented::reversed(eid)
            });
        }
        let origin = store.vertex(verts[0])?.point;
        let frame = Ax3::from_origin_and_z(origin, h.normal);
        let (mut u0, mut u1) = (f64::INFINITY, f64::NEG_INFINITY);
        let (mut v0, mut v1) = (f64::INFINITY, f64::NEG_INFINITY);
        for &vid in &verts {
            let (u, v, _) = frame.to_local_coords(store.vertex(vid)?.point);
            u0 = u0.min(u);
            u1 = u1.max(u);
            v0 = v0.min(v);
            v1 = v1.max(v);
        }
        let uv = UvRange::new(
            ParamRange::try_new(u0, u1.max(u0 + eps))?,
            ParamRange::try_new(v0, v1.max(v0 + eps))?,
        );
        let wire = store.add_wire(Wire::new(edges, true));
        let fid = store.add_face(Face {
            surface: Arc::new(Plane::new(frame, uv)),
            outer_wire: wire,
            inner_wires: Vec::new(),
            orientation: Orientation::Forward,
            tolerance: eps,
        });
        faces.push(Oriented::forward(fid));
    }
    if faces.len() < 4 {
        return Err(unsupported("degenerate oblique clipping result"));
    }
    let shell = store.add_shell(Shell::new(faces, true));
    Ok(store.add_solid(Solid::new(shell, Vec::new())))
}

pub(super) fn apply(
    store: &mut BRepStore,
    a: SolidId,
    b: SolidId,
    op: BooleanOp,
    tol: Tolerance,
) -> KernelResult<Vec<SolidId>> {
    let eps = tol.confusion.max(1e-7);
    let (poly_a, poly_b) = match (
        extract_convex(store, a, eps, false),
        extract_convex(store, b, eps, true),
    ) {
        (Ok(pa), Ok(pb)) => (pa, pb),
        (Err(_), _) | (_, Err(_)) => return bsp::apply(store, a, b, op, tol),
    };
    let snap = eps * 16.0;
    let mut combined = poly_a.planes.clone();
    for hb in &poly_b.planes {
        if !combined.iter().any(|ha| {
            ha.normal.dot(hb.normal) > 1.0 - 1e-10 && (ha.offset - hb.offset).abs() <= snap
        }) {
            combined.push(*hb);
        }
    }
    let common_faces = intersect_planes(&combined, poly_a.bbox, snap);
    match op {
        BooleanOp::Common => {
            if common_faces.len() < 4 {
                Ok(vec![])
            } else {
                Ok(vec![build_poly_solid(store, &common_faces, eps)?])
            }
        }
        BooleanOp::Cut => {
            if common_faces.len() < 4 {
                return Ok(vec![a]);
            }
            if contains_all(&poly_b, &poly_a.vertices, snap) {
                return Ok(vec![]);
            }
            // Keep the established one-plane path; more planes require a concave boundary.
            let cutting: Vec<HalfSpace> = common_faces
                .iter()
                .filter_map(|&(h, _)| h.from_b.then_some(h))
                .collect();
            let [cut_plane] = cutting.as_slice() else {
                return fragments::cut(store, &poly_a, &poly_b, eps, snap);
            };
            let mut cut_planes = poly_a.planes.clone();
            cut_planes.push(HalfSpace {
                normal: -cut_plane.normal,
                offset: -cut_plane.offset,
                from_b: true,
            });
            let result = intersect_planes(&cut_planes, poly_a.bbox, snap);
            if result.len() < 4 {
                Ok(vec![])
            } else {
                Ok(vec![build_poly_solid(store, &result, eps)?])
            }
        }
        BooleanOp::Fuse => {
            if common_faces.len() < 4 {
                // A positive-area intersection of opposite boundary planes is a
                // shared face, even though the intersection has zero volume.
                // Edge and point contact produce no positive-area common face.
                if !common_faces.is_empty() {
                    return fragments::fuse(store, &poly_a, &poly_b, snap);
                }
                return Ok(disjoint(a, b, op));
            }
            if contains_all(&poly_a, &poly_b.vertices, snap) {
                return Ok(vec![a]);
            }
            if contains_all(&poly_b, &poly_a.vertices, snap) {
                return Ok(vec![b]);
            }
            fragments::fuse(store, &poly_a, &poly_b, snap)
        }
    }
}
