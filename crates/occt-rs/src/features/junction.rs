//! What happens to the blends at each vertex: they continue into each other,
//! run into an end face, meet in a mitre, or close with a corner face.

use std::collections::HashMap;
use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use occt_core::{Curve3d, KernelResult, ParamRange, SurfaceDescriptor};
use occt_geom::Ellipse3d;
use occt_math::{Ax3, Dir3, Mat3, Point3, Vec3};
use occt_topo::{BRepStore, EdgeId, FaceId, VertexId};

use super::adjacency::{Topology, normal, surface};
use super::blend::{Blend, continues};
use super::curves::{Path, path, segment, short_arc};
use super::{Profile, too_large, unsupported};

const NEAR: f64 = 1e-6;

/// An edge across a blend, between points of the plan.
#[derive(Debug, Clone)]
pub(super) struct CrossEdge {
    pub ends: [usize; 2],
    pub curve: Arc<dyn Curve3d>,
    pub range: ParamRange,
}

/// Where one end of a blend stops.
#[derive(Debug, Clone, Copy)]
pub(super) struct End {
    /// Points on the first and second face.
    pub q: [usize; 2],
    pub cross: usize,
}

/// The face closing three blends.
#[derive(Debug, Clone, Copy)]
pub(super) struct Corner {
    pub surface: SurfaceDescriptor,
    /// The outward normal is the natural one.
    pub outward: bool,
    pub crosses: [usize; 3],
    /// A face of the shell that receives the corner.
    pub beside: FaceId,
}

#[derive(Debug, Default)]
pub(super) struct Plan {
    pub points: Vec<Point3>,
    pub ends: Vec<[End; 2]>,
    pub crosses: Vec<CrossEdge>,
    /// New point of an end of an unselected edge.
    pub moved: HashMap<(EdgeId, usize), usize>,
    pub corners: Vec<Corner>,
}

impl Plan {
    pub fn point(&mut self, p: Point3) -> usize {
        self.points.push(p);
        self.points.len() - 1
    }

    fn cross(&mut self, ends: [usize; 2], curve: (Arc<dyn Curve3d>, ParamRange)) -> usize {
        self.crosses.push(CrossEdge {
            ends,
            curve: curve.0,
            range: curve.1,
        });
        self.crosses.len() - 1
    }
}

struct Context<'a> {
    store: &'a BRepStore,
    topo: &'a Topology,
    blends: &'a [Blend],
    profile: Profile,
}

type BlendEnd = (usize, usize);

impl Context<'_> {
    /// The curve joining two points across `blend` in the section at `s`.
    fn across(
        &self,
        blend: &Blend,
        s: f64,
        a: Point3,
        b: Point3,
    ) -> KernelResult<(Arc<dyn Curve3d>, ParamRange)> {
        match blend.centre {
            Some(centre) => short_arc(blend.point(s, centre), a, b),
            None => segment(a, b),
        }
    }

    fn contact_point(&self, (k, end): BlendEnd, side: usize) -> Point3 {
        let b = &self.blends[k];
        b.point(b.end(end), b.contact[side])
    }

    fn normal_at(&self, face: FaceId, vertex: VertexId) -> KernelResult<Vec3> {
        let p = self.store.vertex(vertex)?.point;
        normal(self.store, self.topo, face, p)
    }

    /// The two blends continue each other.
    fn smooth(
        &self,
        plan: &mut Plan,
        v: VertexId,
        a: BlendEnd,
        b: BlendEnd,
        others: &[(EdgeId, usize)],
    ) -> KernelResult<Vec<(BlendEnd, End)>> {
        let (first, second) = (&self.blends[a.0], &self.blends[b.0]);
        if first.convex != second.convex {
            return Err(unsupported("a chain of edges turns from convex to concave"));
        }
        let mut side = [0; 2];
        for (i, matched) in side.iter_mut().enumerate() {
            let n = self.normal_at(first.faces[i], v)?;
            let mut found = None;
            for j in 0..2 {
                if (self.normal_at(second.faces[j], v)? - n).norm() < 1e-6 {
                    found = Some(j);
                }
            }
            *matched =
                found.ok_or_else(|| unsupported("tangent edges between faces that are not"))?;
            let other = self.contact_point(b, *matched);
            if self.contact_point(a, i).distance(other) > NEAR {
                return Err(unsupported("tangent edges whose blends do not match"));
            }
        }
        if side[0] == side[1] {
            return Err(unsupported("tangent edges between faces that are not"));
        }
        let q0 = plan.point(self.contact_point(a, 0));
        let q1 = plan.point(self.contact_point(a, 1));
        let q = [q0, q1];
        let mut used = vec![false; others.len()];
        for (i, &matched) in side.iter().enumerate() {
            let pair = [first.faces[i], second.faces[matched]];
            let mut count = 0;
            for (n, &(edge, end)) in others.iter().enumerate() {
                let f = self.topo.faces(edge);
                if f == pair || f == [pair[1], pair[0]] {
                    used[n] = true;
                    count += 1;
                    plan.moved.insert((edge, end), q[i]);
                }
            }
            if pair[0] != pair[1] && count != 1 {
                return Err(unsupported(
                    "faces of a tangent chain that are not adjacent",
                ));
            }
        }
        if used.contains(&false) {
            return Err(unsupported("a vertex of the chain has further edges"));
        }
        let curve = self.across(first, first.end(a.1), plan.points[q0], plan.points[q1])?;
        let cross = plan.cross(q, curve);
        let mut back = [0; 2];
        back[side[0]] = q0;
        back[side[1]] = q1;
        Ok(vec![(a, End { q, cross }), (b, End { q: back, cross })])
    }

    /// One blend stops at the face across the end of its edge.
    fn end_face(
        &self,
        plan: &mut Plan,
        v: VertexId,
        a: BlendEnd,
        others: [(EdgeId, usize); 2],
    ) -> KernelResult<Vec<(BlendEnd, End)>> {
        let blend = &self.blends[a.0];
        let other_face = |edge: EdgeId, face: FaceId| {
            let f = self.topo.faces(edge);
            match (f[0] == face, f[1] == face) {
                (true, false) => Some(f[1]),
                (false, true) => Some(f[0]),
                _ => None,
            }
        };
        let mut found = None;
        for order in [[0, 1], [1, 0]] {
            let (x, y) = (others[order[0]], others[order[1]]);
            if let (Some(f), Some(g)) = (
                other_face(x.0, blend.faces[0]),
                other_face(y.0, blend.faces[1]),
            ) {
                if f == g && !blend.faces.contains(&f) {
                    found = Some((f, x, y));
                }
            }
        }
        let (end_face, side0, side1) =
            found.ok_or_else(|| unsupported("the end of an edge is not a simple corner"))?;
        let SurfaceDescriptor::Plane { frame } = surface(self.store, end_face)? else {
            return Err(unsupported("a blend ending on a curved face"));
        };
        let m = frame.z_dir.as_vec();
        let vertex = self.store.vertex(v)?.point;
        let (q, curve) = match blend.path {
            Path::Line { dir, .. } => {
                let d = dir.as_vec();
                let slope = d.dot(m);
                if slope.abs() < 1e-6 {
                    return Err(unsupported("an end face parallel to the blended edge"));
                }
                let at = |side: usize| {
                    let p = blend.point(0.0, blend.contact[side]);
                    let s = (frame.origin - p).dot(m) / slope;
                    (s, blend.point(s, blend.contact[side]))
                };
                let (p0, p1) = (at(0).1, at(1).1);
                let curve = match blend.centre {
                    None => segment(p0, p1)?,
                    Some(centre) => {
                        let s = (frame.origin - blend.point(0.0, centre)).dot(m) / slope;
                        let o = blend.point(s, centre);
                        if d.cross(m).norm() < 1e-9 {
                            short_arc(o, p0, p1)?
                        } else {
                            ellipse(o, d, m, self.profile.size(), [p0, p1])?
                        }
                    }
                };
                ([p0, p1], curve)
            }
            Path::Circle { frame: ring, .. } => {
                if m.dot(ring.z_dir.as_vec()).abs() > 1e-9
                    || (ring.origin - frame.origin).dot(m).abs() > 1e-7
                    || (vertex - frame.origin).dot(m).abs() > 1e-7
                {
                    return Err(unsupported(
                        "a circular edge ending on a face not through its axis",
                    ));
                }
                let (p0, p1) = (self.contact_point(a, 0), self.contact_point(a, 1));
                let curve = self.across(blend, blend.end(a.1), p0, p1)?;
                ([p0, p1], curve)
            }
        };
        let q = [plan.point(q[0]), plan.point(q[1])];
        plan.moved.insert(side0, q[0]);
        plan.moved.insert(side1, q[1]);
        let cross = plan.cross(q, curve);
        Ok(vec![(a, End { q, cross })])
    }

    /// Point where the contact line of a straight blend meets a line.
    fn meet_line(&self, k: usize, side: usize, p: Point3, d: Vec3) -> KernelResult<Point3> {
        let blend = &self.blends[k];
        let Path::Line { dir, .. } = blend.path else {
            return Err(unsupported("a corner between curved edges"));
        };
        let base = blend.point(0.0, blend.contact[side]);
        lines(base, dir.as_vec(), p, d)
    }

    fn planar(&self, faces: &[FaceId]) -> KernelResult<()> {
        for &f in faces {
            if !matches!(surface(self.store, f)?, SurfaceDescriptor::Plane { .. }) {
                return Err(unsupported("a corner on a curved face"));
            }
        }
        Ok(())
    }

    /// Two blends meet where a third, unselected edge leaves the corner.
    fn mitre(
        &self,
        plan: &mut Plan,
        v: VertexId,
        a: BlendEnd,
        b: BlendEnd,
        third: (EdgeId, usize),
    ) -> KernelResult<Vec<(BlendEnd, End)>> {
        let (first, second) = (&self.blends[a.0], &self.blends[b.0]);
        if first.convex != second.convex {
            return Err(unsupported("a corner of a convex and a concave edge"));
        }
        let shared: Vec<(usize, usize)> = (0..2)
            .flat_map(|i| (0..2).map(move |j| (i, j)))
            .filter(|&(i, j)| first.faces[i] == second.faces[j])
            .collect();
        let [(i, j)] = shared[..] else {
            return Err(unsupported("two edges of a corner do not share one face"));
        };
        let faces = [first.faces[i], first.faces[1 - i], second.faces[1 - j]];
        self.planar(&faces)?;
        let f = self.topo.faces(third.0);
        if f != [faces[1], faces[2]] && f != [faces[2], faces[1]] {
            return Err(unsupported("the corner has faces beside the two edges"));
        }
        let (Path::Line { dir: d1, .. }, Path::Line { dir: d2, .. }) = (first.path, second.path)
        else {
            return Err(unsupported("a corner between curved edges"));
        };
        let vertex = self.store.vertex(v)?.point;
        let edge = self.store.edge(third.0)?;
        let ends = [
            self.store.vertex(edge.start)?.point,
            self.store.vertex(edge.end)?.point,
        ];
        let Path::Line { dir: c, .. } = path(edge.curve.as_deref(), edge.range, ends)? else {
            return Err(unsupported("a corner between curved edges"));
        };
        let base = second.point(0.0, second.contact[j]);
        let q = self.meet_line(a.0, i, base, d2.as_vec())?;
        let p = self.meet_line(a.0, 1 - i, vertex, c.as_vec())?;
        let other = self.meet_line(b.0, 1 - j, vertex, c.as_vec())?;
        if p.distance(other) > NEAR {
            return Err(unsupported(
                "two edges meeting with unequal setbacks on their common neighbour",
            ));
        }
        let curve = match (first.centre, second.centre) {
            (Some(c1), Some(c2)) => {
                let o = lines(
                    first.point(0.0, c1),
                    d1.as_vec(),
                    second.point(0.0, c2),
                    d2.as_vec(),
                )?;
                let away = |d: Dir3, end: usize| if end == 0 { d.as_vec() } else { -d.as_vec() };
                let (u, w) = (away(d1, a.1), away(d2, b.1));
                let m = (u - w)
                    .try_normalize()
                    .ok_or_else(|| unsupported("two edges of a corner are parallel"))?;
                ellipse(o, u, m.as_vec(), self.profile.size(), [q, p])?
            }
            _ => segment(q, p)?,
        };
        let (q, p) = (plan.point(q), plan.point(p));
        plan.moved.insert(third, p);
        let cross = plan.cross([q, p], curve);
        let mut x = [p; 2];
        x[i] = q;
        let mut y = [p; 2];
        y[j] = q;
        Ok(vec![(a, End { q: x, cross }), (b, End { q: y, cross })])
    }

    /// Three blends closed by a sphere patch or a triangle.
    fn corner(
        &self,
        plan: &mut Plan,
        v: VertexId,
        ends: [BlendEnd; 3],
    ) -> KernelResult<Vec<(BlendEnd, End)>> {
        let convex = self.blends[ends[0].0].convex;
        let mut faces: Vec<FaceId> = Vec::new();
        for &(k, _) in &ends {
            if self.blends[k].convex != convex {
                return Err(unsupported("a corner of convex and concave edges"));
            }
            for f in self.blends[k].faces {
                if !faces.contains(&f) {
                    faces.push(f);
                }
            }
        }
        let [f0, f1, f2] = faces[..] else {
            return Err(unsupported("a corner of three edges needs three faces"));
        };
        let faces = [f0, f1, f2];
        self.planar(&faces)?;
        let vertex = self.store.vertex(v)?.point;
        let mut normals = [Vec3::ZERO; 3];
        for (n, &f) in normals.iter_mut().zip(&faces) {
            *n = self.normal_at(f, v)?;
        }
        let size = self.profile.size();
        let shift = if convex { -size } else { size };
        let mut points = [vertex; 3];
        let ball = match self.profile {
            Profile::Fillet(_) => {
                let rows = Mat3::new(normals.map(Vec3::to_array));
                let inverse = rows
                    .try_inverse()
                    .ok_or_else(|| unsupported("a flat corner"))?;
                let rhs = Vec3::new(shift, shift, shift);
                let centre = vertex + inverse.mul_vec(rhs);
                for (p, n) in points.iter_mut().zip(normals) {
                    *p = centre - n * shift;
                }
                Some(centre)
            }
            Profile::Chamfer(_) => {
                for (p, &face) in points.iter_mut().zip(&faces) {
                    let sides: Vec<(usize, usize)> = ends
                        .iter()
                        .filter_map(|&(k, _)| {
                            let side = self.blends[k].faces.iter().position(|&f| f == face)?;
                            Some((k, side))
                        })
                        .collect();
                    let [(k, i), (l, j)] = sides[..] else {
                        return Err(unsupported("a corner of three edges needs three faces"));
                    };
                    let Path::Line { dir, .. } = self.blends[l].path else {
                        return Err(unsupported("a corner between curved edges"));
                    };
                    let base = self.blends[l].point(0.0, self.blends[l].contact[j]);
                    *p = self.meet_line(k, i, base, dir.as_vec())?;
                }
                None
            }
        };
        let q = points.map(|p| plan.point(p));
        let mut crosses = [0; 3];
        let mut out = Vec::new();
        for (n, &(k, end)) in ends.iter().enumerate() {
            let blend = &self.blends[k];
            let mut ids = [0; 2];
            for (id, face) in ids.iter_mut().zip(blend.faces) {
                let at = faces
                    .iter()
                    .position(|&f| f == face)
                    .ok_or_else(|| unsupported("a corner of three edges needs three faces"))?;
                *id = q[at];
            }
            let (a, b) = (plan.points[ids[0]], plan.points[ids[1]]);
            let curve = match (ball, blend.centre, blend.path) {
                (Some(o), Some(centre), Path::Line { start, dir, .. }) => {
                    let s = (o - start).dot(dir.as_vec());
                    if blend.point(s, centre).distance(o) > NEAR {
                        return Err(unsupported("the blends of a corner do not meet"));
                    }
                    short_arc(o, a, b)?
                }
                (None, None, Path::Line { .. }) => segment(a, b)?,
                _ => return Err(unsupported("a corner between curved edges")),
            };
            crosses[n] = plan.cross(ids, curve);
            out.push((
                (k, end),
                End {
                    q: ids,
                    cross: crosses[n],
                },
            ));
        }
        let outward_corner = |p: Point3| {
            // Away from the material: towards the old vertex on a convex corner.
            if convex { vertex - p } else { p - vertex }
        };
        let (surface, outward) = match ball {
            Some(o) => {
                let middle = points.iter().fold(Vec3::ZERO, |sum, &p| sum + (p - o));
                let x = Dir3::try_from_vec(middle).ok_or_else(|| unsupported("a flat corner"))?;
                let frame = Ax3::try_from_origin_z_x(o, x.any_orthogonal(), x)
                    .ok_or_else(|| unsupported("a flat corner"))?;
                (
                    SurfaceDescriptor::Sphere {
                        frame,
                        radius: size,
                    },
                    convex,
                )
            }
            None => {
                let mut n = (points[1] - points[0]).cross(points[2] - points[0]);
                if n.dot(outward_corner(points[0])) < 0.0 {
                    n = -n;
                }
                let z = n
                    .try_normalize()
                    .ok_or_else(|| unsupported("a flat corner"))?;
                let frame = Ax3::from_origin_and_z(points[0], z);
                (SurfaceDescriptor::Plane { frame }, true)
            }
        };
        plan.corners.push(Corner {
            surface,
            outward,
            crosses,
            beside: faces[0],
        });
        Ok(out)
    }
}

/// Intersection of two lines that are expected to meet.
fn lines(p: Point3, d: Vec3, q: Point3, e: Vec3) -> KernelResult<Point3> {
    let w = q - p;
    let n = d.cross(e);
    let det = n.norm_squared();
    if det < 1e-12 * d.norm_squared() * e.norm_squared() {
        return Err(unsupported("two edges of a corner are parallel"));
    }
    let a = p + d * (w.cross(e).dot(n) / det);
    let b = q + e * (w.cross(d).dot(n) / det);
    if a.distance(b) > NEAR {
        return Err(unsupported("the blends of a corner do not meet"));
    }
    Ok(a.midpoint(b))
}

/// The arc from `ends[0]` to `ends[1]` of the section of a cylinder (axis
/// through `centre` along `d`) by the plane through `centre` with normal `m`.
fn ellipse(
    centre: Point3,
    d: Vec3,
    m: Vec3,
    radius: f64,
    ends: [Point3; 2],
) -> KernelResult<(Arc<dyn Curve3d>, ParamRange)> {
    let flat = || unsupported("a cross section of the blend is degenerate");
    let tilt = d.dot(m).abs();
    let major = (d - m * d.dot(m)).try_normalize();
    let minor = d.cross(m).try_normalize();
    let (Some(major), Some(minor)) = (major, minor) else {
        return short_arc(centre, ends[0], ends[1]);
    };
    if tilt < 1e-9 {
        return Err(flat());
    }
    let long = radius / tilt;
    let mut normal = major.cross(minor).try_normalize().ok_or_else(flat)?;
    let angle = |p: Point3, side: f64| {
        let r = p - centre;
        (side * r.dot(minor.as_vec()) / radius).atan2(r.dot(major.as_vec()) / long)
    };
    let mut side = 1.0;
    let mut sweep = (angle(ends[1], side) - angle(ends[0], side)).rem_euclid(TAU);
    if sweep > PI {
        side = -1.0;
        normal = -normal;
        sweep = TAU - sweep;
    }
    let frame = Ax3::try_from_origin_z_x(centre, normal, major).ok_or_else(flat)?;
    let start = angle(ends[0], side);
    let range = ParamRange::try_new(start, start + sweep)?;
    let curve = Ellipse3d::new(frame, long, radius, range)?;
    for (t, p) in [(range.start, ends[0]), (range.end, ends[1])] {
        if curve.point(t).distance(p) > NEAR {
            return Err(flat());
        }
    }
    Ok((Arc::new(curve), range))
}

pub(super) fn resolve(
    store: &BRepStore,
    topo: &Topology,
    blends: &[Blend],
    profile: Profile,
) -> KernelResult<Plan> {
    let context = Context {
        store,
        topo,
        blends,
        profile,
    };
    let selected: HashMap<EdgeId, usize> = blends
        .iter()
        .enumerate()
        .map(|(k, b)| (b.edge, k))
        .collect();
    let mut vertices = Vec::new();
    for b in blends {
        for v in b.vertices {
            if !vertices.contains(&v) {
                vertices.push(v);
            }
        }
    }
    let mut plan = Plan::default();
    let mut found: HashMap<BlendEnd, End> = HashMap::new();
    for v in vertices {
        if topo.degenerate.contains(&v) {
            return Err(unsupported("an edge ending at a pole or apex"));
        }
        let mut ends = Vec::new();
        let mut others = Vec::new();
        for &(edge, end) in &topo.at[&v] {
            match selected.get(&edge) {
                Some(&k) => ends.push((k, end)),
                None => others.push((edge, end)),
            }
        }
        let tangent = ends.len() == 2
            && continues(
                store,
                (blends[ends[0].0].edge, ends[0].1),
                (blends[ends[1].0].edge, ends[1].1),
            )?;
        let results = match (ends.len(), others.len()) {
            (2, _) if tangent => context.smooth(&mut plan, v, ends[0], ends[1], &others)?,
            (1, 2) => context.end_face(&mut plan, v, ends[0], [others[0], others[1]])?,
            (2, 1) => context.mitre(&mut plan, v, ends[0], ends[1], others[0])?,
            (3, 0) => context.corner(&mut plan, v, [ends[0], ends[1], ends[2]])?,
            (n, m) => {
                return Err(unsupported(format!(
                    "a vertex where {n} selected and {m} other edges meet"
                )));
            }
        };
        found.extend(results);
    }
    for k in 0..blends.len() {
        let (Some(&a), Some(&b)) = (found.get(&(k, 0)), found.get(&(k, 1))) else {
            return Err(too_large("a blend end could not be built"));
        };
        plan.ends.push([a, b]);
    }
    Ok(plan)
}
