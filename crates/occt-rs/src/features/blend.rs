//! The blend of one edge: the sweep of a two-dimensional cross section along
//! a line or about an axis.

use std::collections::HashSet;

use occt_core::{KernelResult, SurfaceDescriptor};
use occt_math::{Point3, Vec3};
use occt_topo::{BRepStore, EdgeId, FaceId, VertexId};

use super::adjacency::{Topology, normal, surface, tangent};
use super::curves::{Path, path};
use super::section::{Trace, V, add, dot, length, meet, mul, sub, unit};
use super::{Profile, too_large, unsupported};

#[derive(Debug, Clone)]
pub(super) struct Blend {
    pub edge: EdgeId,
    pub path: Path,
    pub vertices: [VertexId; 2],
    /// The first face traverses the edge forward, the second backward.
    pub faces: [FaceId; 2],
    /// Section axes; for a circle the radial and axial directions at angle 0.
    x: Vec3,
    y: Vec3,
    /// Material fills less than half a turn at the edge.
    pub convex: bool,
    /// Centre of the rolling ball, for fillets.
    pub centre: Option<V>,
    /// Where the blend leaves each face.
    pub contact: [V; 2],
}

impl Blend {
    /// Point of the section `q` at distance or angle `s` along the edge.
    pub fn point(&self, s: f64, q: V) -> Point3 {
        match self.path {
            Path::Line { start, dir, .. } => start + dir * s + self.x * q[0] + self.y * q[1],
            Path::Circle { frame, .. } => {
                let (sin, cos) = s.sin_cos();
                frame.origin + (frame.x_dir * cos + frame.y_dir * sin) * q[0] + self.y * q[1]
            }
        }
    }

    /// Position along the edge of its start or end.
    pub fn end(&self, end: usize) -> f64 {
        match self.path {
            Path::Line { length, .. } => [0.0, length][end],
            Path::Circle { sweep, .. } => [0.0, sweep][end],
        }
    }
}

/// Traces of the two faces in the section at the start of the edge, and the
/// directions in which each face leaves the edge.
struct Cross {
    x: Vec3,
    y: Vec3,
    edge: V,
    traces: [Trace; 2],
    into: [V; 2],
    normals: [V; 2],
}

fn cross(
    store: &BRepStore,
    topo: &Topology,
    faces: [FaceId; 2],
    path: &Path,
) -> KernelResult<Cross> {
    let along = tangent(path, 0);
    let (origin, p, x, y) = match *path {
        Path::Line { start, dir, .. } => {
            let n = normal(store, topo, faces[0], start)?;
            let x = (n - dir * n.dot(dir.as_vec()))
                .try_normalize()
                .ok_or_else(|| unsupported("a face is not tangent to its edge"))?
                .as_vec();
            (start, start, x, dir.as_vec().cross(x))
        }
        Path::Circle { frame, radius, .. } => (
            frame.origin,
            frame.origin + frame.x_dir * radius,
            frame.x_dir.as_vec(),
            frame.z_dir.as_vec(),
        ),
    };
    let flat = |v: Vec3| [v.dot(x), v.dot(y)];
    let edge = flat(p - origin);
    let mut traces = [Trace::Line {
        point: edge,
        normal: [1.0, 0.0],
    }; 2];
    let mut into = [[0.0; 2]; 2];
    let mut normals = [[0.0; 2]; 2];
    for i in 0..2 {
        let n = normal(store, topo, faces[i], p)?;
        if n.dot(along).abs() > 1e-7 {
            return Err(unsupported("a face is not tangent to its edge"));
        }
        // Left of the travel, seen from outside: the side the face is on.
        let travel = if i == 0 { along } else { -along };
        let t = flat(n.cross(travel));
        let n = unit(flat(n)).ok_or_else(|| unsupported("a face normal is degenerate"))?;
        into[i] = unit(t).ok_or_else(|| unsupported("a face direction is degenerate"))?;
        normals[i] = n;
        traces[i] = trace(surface(store, faces[i])?, path, origin, [x, y], edge, n)?;
    }
    Ok(Cross {
        x,
        y,
        edge,
        traces,
        into,
        normals,
    })
}

/// The face as a line or circle of the section plane, requiring the surface to
/// be swept by the same motion as the edge.
fn trace(
    surface: SurfaceDescriptor,
    path: &Path,
    origin: Point3,
    [x, y]: [Vec3; 2],
    edge: V,
    n: V,
) -> KernelResult<Trace> {
    let swept = |ok: bool| {
        if ok {
            Ok(())
        } else {
            Err(unsupported(
                "a neighbouring face does not follow the edge (only extruded faces along a straight edge and coaxial faces about a circular edge)",
            ))
        }
    };
    let flat = |p: Point3| [(p - origin).dot(x), (p - origin).dot(y)];
    let line = Trace::Line {
        point: edge,
        normal: n,
    };
    let circle = |centre: V, radius: f64| {
        let radial = dot(sub(edge, centre), n);
        Trace::Circle {
            centre,
            radius,
            sign: radial.signum(),
        }
    };
    match *path {
        Path::Line { dir, .. } => match surface {
            SurfaceDescriptor::Plane { frame } => {
                swept(frame.z_dir.dot(dir).abs() < 1e-9)?;
                Ok(line)
            }
            SurfaceDescriptor::Cylinder { frame, radius } => {
                swept(frame.z_dir.cross(dir).norm() < 1e-9)?;
                Ok(circle(flat(frame.origin), radius))
            }
            _ => {
                swept(false)?;
                Ok(line)
            }
        },
        Path::Circle { frame: ring, .. } => {
            let axis = ring.z_dir;
            let coaxial = |p: Point3, z: occt_math::Dir3| {
                z.cross(axis).norm() < 1e-9 && (p - origin).cross(axis.as_vec()).norm() < 1e-7
            };
            let height = |p: Point3| (p - origin).dot(axis.as_vec());
            match surface {
                SurfaceDescriptor::Plane { frame } => {
                    swept(frame.z_dir.cross(axis).norm() < 1e-9)?;
                    Ok(line)
                }
                SurfaceDescriptor::Cylinder { frame, .. }
                | SurfaceDescriptor::Cone { frame, .. } => {
                    swept(coaxial(frame.origin, frame.z_dir))?;
                    Ok(line)
                }
                SurfaceDescriptor::Sphere { frame, radius } => {
                    swept((frame.origin - origin).cross(axis.as_vec()).norm() < 1e-7)?;
                    Ok(circle([0.0, height(frame.origin)], radius))
                }
                SurfaceDescriptor::Torus {
                    frame,
                    major_radius,
                    minor_radius,
                } => {
                    swept(coaxial(frame.origin, frame.z_dir))?;
                    Ok(circle([major_radius, height(frame.origin)], minor_radius))
                }
                _ => {
                    swept(false)?;
                    Ok(line)
                }
            }
        }
    }
}

/// Whether two faces join without a crease along an edge.
fn smooth(cross: &Cross) -> bool {
    length(sub(cross.normals[0], cross.normals[1])) < 1e-6
}

/// Builds the blend of `edge`, or `None` if its faces meet smoothly.
fn blend(
    store: &BRepStore,
    topo: &Topology,
    edge: EdgeId,
    profile: Profile,
) -> KernelResult<Option<Blend>> {
    let data = store.edge(edge)?;
    let ends = [
        store.vertex(data.start)?.point,
        store.vertex(data.end)?.point,
    ];
    let path = path(data.curve.as_deref(), data.range, ends)?;
    let uses = &topo.uses[&edge];
    let (Some(a), Some(b)) = (
        uses.iter().find(|u| u.forward),
        uses.iter().find(|u| !u.forward),
    ) else {
        return Err(unsupported(
            "the faces at an edge are inconsistently oriented",
        ));
    };
    if a.face == b.face {
        return Ok(None);
    }
    let faces = [a.face, b.face];
    let c = cross(store, topo, faces, &path)?;
    if smooth(&c) {
        return Ok(None);
    }
    let bend = dot(c.into[1], c.normals[0]);
    if bend.abs() < 1e-7 {
        return Err(unsupported("the faces at an edge form a zero angle"));
    }
    let convex = bend < 0.0;
    let size = profile.size();
    let (centre, contact) = match profile {
        Profile::Fillet(_) => {
            let shift = if convex { -size } else { size };
            let (Some(first), Some(second)) =
                (c.traces[0].offset(shift), c.traces[1].offset(shift))
            else {
                return Err(too_large("the radius exceeds the curvature of a face"));
            };
            let centre = meet(first, second)
                .into_iter()
                .min_by(|a, b| length(sub(*a, c.edge)).total_cmp(&length(sub(*b, c.edge))))
                .ok_or_else(|| too_large("no ball of this radius touches both faces"))?;
            let [Some(first), Some(second)] = c.traces.map(|t| t.foot(centre)) else {
                return Err(too_large("no ball of this radius touches both faces"));
            };
            let contact = [first, second];
            (Some(centre), contact)
        }
        Profile::Chamfer(_) => {
            if c.traces.iter().any(|t| !matches!(t, Trace::Line { .. })) {
                return Err(unsupported("chamfer on a face curved across the edge"));
            }
            let contact = c.into.map(|t| add(c.edge, mul(t, size)));
            (None, contact)
        }
    };
    for (point, into) in contact.into_iter().zip(c.into) {
        if dot(sub(point, c.edge), into) <= 1e-7 {
            return Err(too_large("the blend leaves a face"));
        }
    }
    if let Path::Circle { .. } = path {
        if contact.iter().any(|p| p[0] <= 1e-6) || centre.is_some_and(|o| o[0] <= 1e-6) {
            return Err(too_large("the blend reaches the axis of the circular edge"));
        }
    }
    Ok(Some(Blend {
        edge,
        path,
        vertices: [data.start, data.end],
        faces,
        x: c.x,
        y: c.y,
        convex,
        centre,
        contact,
    }))
}

/// Tangent of an edge at one end, pointing away from that vertex.
fn leaving(store: &BRepStore, edge: EdgeId, end: usize) -> KernelResult<Vec3> {
    let data = store.edge(edge)?;
    let ends = [
        store.vertex(data.start)?.point,
        store.vertex(data.end)?.point,
    ];
    let t = tangent(&path(data.curve.as_deref(), data.range, ends)?, end);
    Ok(if end == 0 { t } else { -t })
}

/// Whether two edges continue each other through a shared vertex.
pub(super) fn continues(
    store: &BRepStore,
    a: (EdgeId, usize),
    b: (EdgeId, usize),
) -> KernelResult<bool> {
    let Ok(u) = leaving(store, a.0, a.1) else {
        return Ok(false);
    };
    let Ok(v) = leaving(store, b.0, b.1) else {
        return Ok(false);
    };
    Ok(u.dot(v) < -1.0 + 1e-9)
}

/// Blends of the selected edges and of every sharp edge tangent to them.
pub(super) fn chain(
    store: &BRepStore,
    topo: &Topology,
    edges: &[EdgeId],
    profile: Profile,
) -> KernelResult<Vec<Blend>> {
    let mut seen = HashSet::new();
    let mut out = Vec::new();
    for &edge in edges {
        if !seen.insert(edge) {
            continue;
        }
        if store.edge(edge)?.is_degenerated {
            return Err(unsupported("a degenerate edge cannot be blended"));
        }
        match blend(store, topo, edge, profile)? {
            Some(b) => out.push(b),
            None => return Err(unsupported("a selected edge is already smooth")),
        }
    }
    let mut next = 0;
    while next < out.len() {
        let current = out[next].clone();
        next += 1;
        for end in 0..2 {
            for &(other, other_end) in &topo.at[&current.vertices[end]] {
                if seen.contains(&other)
                    || !continues(store, (current.edge, end), (other, other_end))?
                {
                    continue;
                }
                // A seam or a tangent line continuing the edge is not a crease.
                let Some(b) = blend(store, topo, other, profile)? else {
                    continue;
                };
                if b.convex == current.convex {
                    seen.insert(other);
                    out.push(b);
                }
            }
        }
    }
    Ok(out)
}
