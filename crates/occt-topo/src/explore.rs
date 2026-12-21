//! Typed shape explorer (`TopExp_Explorer`), ergonomic polygon/wire/face builders
//! (`BRepBuilderAPI_MakePolygon`, `BRepBuilderAPI_MakeFace`), and optimal B-Rep bounding box
//! (`BRepBndLib::AddOptimal`).

use std::collections::HashSet;
use std::sync::Arc;

use occt_core::{
    DescriptorCurve, DescriptorSurface, KernelError, KernelResult, ParamRange, SurfaceDescriptor,
    UvRange,
};
use occt_math::{Ax3, BBox3, Dir3, Point3, Tolerance, Vec3};

use crate::store::BRepStore;
use crate::types::{
    CompoundId, Edge, EdgeId, Face, FaceId, Orientation, Oriented, ShellId, SolidId, VertexId,
    Wire, WireId,
};

/// Deduplicated topological entity sets harvested from a solid or compound (`TopExp_Explorer`).
#[derive(Debug, Clone, Default)]
pub struct TopExp {
    pub solids: Vec<SolidId>,
    pub shells: Vec<ShellId>,
    pub faces: Vec<FaceId>,
    pub wires: Vec<WireId>,
    pub edges: Vec<EdgeId>,
    pub vertices: Vec<VertexId>,
}

impl TopExp {
    /// Explores all unique topological sub-shapes reachable from a single solid.
    pub fn from_solid(store: &BRepStore, solid_id: SolidId) -> KernelResult<Self> {
        let mut exp = Self::default();
        let mut seen_sh = HashSet::new();
        let mut seen_f = HashSet::new();
        let mut seen_w = HashSet::new();
        let mut seen_e = HashSet::new();
        let mut seen_v = HashSet::new();
        exp.solids.push(solid_id);
        let solid = store.solid(solid_id)?;
        for sid in std::iter::once(solid.outer_shell).chain(solid.inner_shells.iter().copied()) {
            if seen_sh.insert(sid) {
                exp.shells.push(sid);
                explore_shell(
                    store,
                    sid,
                    &mut exp,
                    &mut seen_f,
                    &mut seen_w,
                    &mut seen_e,
                    &mut seen_v,
                )?;
            }
        }
        Ok(exp)
    }

    /// Explores all unique topological sub-shapes reachable from a compound.
    pub fn from_compound(store: &BRepStore, compound_id: CompoundId) -> KernelResult<Self> {
        let mut exp = Self::default();
        let mut seen_s = HashSet::new();
        let mut seen_sh = HashSet::new();
        let mut seen_f = HashSet::new();
        let mut seen_w = HashSet::new();
        let mut seen_e = HashSet::new();
        let mut seen_v = HashSet::new();
        let comp = store.compound(compound_id)?;
        for &sol in &comp.solids {
            if seen_s.insert(sol) {
                exp.solids.push(sol);
                let s = store.solid(sol)?;
                for sid in std::iter::once(s.outer_shell).chain(s.inner_shells.iter().copied()) {
                    if seen_sh.insert(sid) {
                        exp.shells.push(sid);
                        explore_shell(
                            store,
                            sid,
                            &mut exp,
                            &mut seen_f,
                            &mut seen_w,
                            &mut seen_e,
                            &mut seen_v,
                        )?;
                    }
                }
            }
        }
        for &sid in &comp.shells {
            if seen_sh.insert(sid) {
                exp.shells.push(sid);
                explore_shell(
                    store,
                    sid,
                    &mut exp,
                    &mut seen_f,
                    &mut seen_w,
                    &mut seen_e,
                    &mut seen_v,
                )?;
            }
        }
        for &fid in &comp.faces {
            if seen_f.insert(fid) {
                exp.faces.push(fid);
                explore_face(store, fid, &mut exp, &mut seen_w, &mut seen_e, &mut seen_v)?;
            }
        }
        Ok(exp)
    }
}

fn explore_shell(
    store: &BRepStore,
    sid: ShellId,
    exp: &mut TopExp,
    seen_f: &mut HashSet<FaceId>,
    seen_w: &mut HashSet<WireId>,
    seen_e: &mut HashSet<EdgeId>,
    seen_v: &mut HashSet<VertexId>,
) -> KernelResult<()> {
    for of in &store.shell(sid)?.faces {
        if seen_f.insert(of.id) {
            exp.faces.push(of.id);
            explore_face(store, of.id, exp, seen_w, seen_e, seen_v)?;
        }
    }
    Ok(())
}

fn explore_face(
    store: &BRepStore,
    fid: FaceId,
    exp: &mut TopExp,
    seen_w: &mut HashSet<WireId>,
    seen_e: &mut HashSet<EdgeId>,
    seen_v: &mut HashSet<VertexId>,
) -> KernelResult<()> {
    let face = store.face(fid)?;
    for wid in std::iter::once(face.outer_wire).chain(face.inner_wires.iter().copied()) {
        if seen_w.insert(wid) {
            exp.wires.push(wid);
            for oe in &store.wire(wid)?.edges {
                if seen_e.insert(oe.id) {
                    exp.edges.push(oe.id);
                    let e = store.edge(oe.id)?;
                    if seen_v.insert(e.start) {
                        exp.vertices.push(e.start);
                    }
                    if seen_v.insert(e.end) {
                        exp.vertices.push(e.end);
                    }
                }
            }
        }
    }
    Ok(())
}

/// Builds a closed polygonal wire from 3D points (`BRepBuilderAPI_MakePolygon`).
pub fn make_polygon_wire(store: &mut BRepStore, points: &[Point3]) -> KernelResult<WireId> {
    if points.len() < 3 {
        return Err(KernelError::InvalidParameter {
            context: "make_polygon_wire",
            detail: "closed polygon wire requires at least 3 points".to_owned(),
        });
    }
    let tol = Tolerance::STANDARD.confusion;
    let vids: Vec<VertexId> = points.iter().map(|&p| store.add_vertex(p, tol)).collect();
    let n = vids.len();
    let mut edges = Vec::with_capacity(n);
    for i in 0..n {
        let j = (i + 1) % n;
        edges.push(Oriented::forward(add_line_edge(store, vids[i], vids[j])?));
    }
    Ok(store.add_wire(Wire::new(edges, true)))
}

pub(crate) fn add_line_edge(
    store: &mut BRepStore,
    start: VertexId,
    end: VertexId,
) -> KernelResult<EdgeId> {
    let origin = store.vertex(start)?.point;
    let delta = store.vertex(end)?.point - origin;
    let dir = Dir3::try_from_vec(delta).ok_or(KernelError::DegenerateGeometry {
        context: "make_polygon_wire(zero-length edge)",
    })?;
    let range = ParamRange::try_new(0.0, delta.norm())?;
    let desc = occt_core::CurveDescriptor::Line { origin, dir };
    Ok(store.add_edge(Edge {
        start,
        end,
        curve: Some(Arc::new(DescriptorCurve::new(desc, range))),
        range,
        tolerance: Tolerance::STANDARD.confusion,
        is_degenerated: false,
    }))
}

/// Builds a planar B-Rep face from a closed outer wire and optional inner hole wires
/// (`BRepBuilderAPI_MakeFace`).
pub fn make_planar_face(
    store: &mut BRepStore,
    outer_wire: WireId,
    inner_wires: Vec<WireId>,
) -> KernelResult<FaceId> {
    let tol = Tolerance::STANDARD.confusion;
    let wire = store.wire(outer_wire)?;
    let mut pts = Vec::with_capacity(wire.edges.len());
    for oe in &wire.edges {
        let e = store.edge(oe.id)?;
        pts.push(store.vertex(e.oriented_start(oe.orientation))?.point);
    }
    if pts.len() < 3 {
        return Err(KernelError::InvalidTopology {
            detail: "outer wire needs at least 3 distinct vertices".to_owned(),
        });
    }
    // Accumulate oriented area about a local origin. A thin wire far from
    // the world origin can otherwise lose its normal to cancellation.
    let origin = pts[0];
    let area = pts[1..].windows(2).fold(Vec3::ZERO, |sum, pair| {
        sum + (pair[0] - origin).cross(pair[1] - origin)
    });
    let normal = Dir3::try_from_vec(area).ok_or(KernelError::DegenerateGeometry {
        context: "make_planar_face(degenerate outer wire)",
    })?;
    if pts
        .iter()
        .any(|&p| (p - origin).dot(normal.as_vec()).abs() > tol * 100.0)
    {
        return Err(KernelError::InvalidTopology {
            detail: "outer wire vertices are not coplanar".to_owned(),
        });
    }
    let frame = Ax3::from_origin_and_z(origin, normal);
    let (mut u0, mut u1) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut v0, mut v1) = (f64::INFINITY, f64::NEG_INFINITY);
    for p in pts {
        let (u, v, _) = frame.to_local_coords(p);
        u0 = u0.min(u);
        u1 = u1.max(u);
        v0 = v0.min(v);
        v1 = v1.max(v);
    }
    let domain = UvRange::new(
        ParamRange::try_new(u0, u1.max(u0 + 1e-9))?,
        ParamRange::try_new(v0, v1.max(v0 + 1e-9))?,
    );
    Ok(store.add_face(Face {
        surface: Arc::new(DescriptorSurface::new(
            SurfaceDescriptor::Plane { frame },
            domain,
        )),
        outer_wire,
        inner_wires,
        orientation: Orientation::Forward,
        tolerance: tol,
    }))
}

/// Computes a tight bounding box including exact analytic extrema of spheres, tori,
/// cylinders, and cones (`BRepBndLib::AddOptimal`).
pub fn solid_optimal_bbox(store: &BRepStore, solid_id: SolidId) -> KernelResult<BBox3> {
    let mut bbox = store.solid_bbox(solid_id)?;
    for of in store.solid_faces(solid_id)? {
        let surf = &store.face(of.id)?.surface;
        match surf.descriptor() {
            Some(SurfaceDescriptor::Sphere { frame, radius }) => {
                let c = frame.origin;
                bbox.expand_point(Point3::new(c.x - radius, c.y - radius, c.z - radius));
                bbox.expand_point(Point3::new(c.x + radius, c.y + radius, c.z + radius));
            }
            Some(SurfaceDescriptor::Torus { .. }) => {
                let dom = surf.domain();
                for iu in 0..=16 {
                    let u = dom.u.lerp(iu as f64 / 16.0);
                    for iv in 0..=16 {
                        let v = dom.v.lerp(iv as f64 / 16.0);
                        let p = surf.point(u, v);
                        if p.is_finite() {
                            bbox.expand_point(p);
                        }
                    }
                }
            }
            Some(SurfaceDescriptor::Cylinder { .. } | SurfaceDescriptor::Cone { .. }) => {
                let dom = surf.domain();
                for iu in 0..=32 {
                    let u = dom.u.lerp(iu as f64 / 32.0);
                    bbox.expand_point(surf.point(u, dom.v.start));
                    bbox.expand_point(surf.point(u, dom.v.end));
                }
            }
            _ => {}
        }
    }
    Ok(bbox)
}
