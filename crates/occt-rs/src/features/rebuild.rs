//! Writes the blended solid: neighbouring edges and faces are trimmed and the
//! blend faces added.

use std::collections::HashMap;
use std::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use occt_core::{
    Curve3d, DescriptorSurface, KernelResult, ParamRange, Surface, SurfaceDescriptor, UvRange,
};
use occt_geom::{Cone, Cylinder, Plane, Sphere, Torus};
use occt_math::{Ax3, Point3, Vec3};
use occt_topo::{
    BRepStore, Edge, EdgeId, Face, FaceId, Orientation, Oriented, Shell, Solid, SolidId, VertexId,
    Wire,
};

use super::adjacency::{Topology, invert};
use super::blend::Blend;
use super::curves::{Path, arc, retrim, segment};
use super::framed::Framed;
use super::junction::Plan;
use super::roll::Item;
use super::section::{V, add, dot, mul, sub};
use super::{too_large, unsupported};

pub(super) const TOLERANCE: f64 = 1e-7;

pub(super) struct Builder<'a> {
    pub store: &'a mut BRepStore,
    /// The vertex of each point of the plan.
    pub points: Vec<VertexId>,
    vertices: HashMap<VertexId, VertexId>,
    edges: HashMap<EdgeId, EdgeId>,
    crosses: Vec<EdgeId>,
    /// Contact edges of each blend on its first and second face.
    contacts: Vec<[EdgeId; 2]>,
    /// How the blend faces traverse each cross edge.
    crossed: HashMap<usize, bool>,
}

impl<'a> Builder<'a> {
    pub fn new(store: &'a mut BRepStore, plan: &Plan) -> Self {
        let points = plan
            .points
            .iter()
            .map(|&p| store.add_vertex(p, TOLERANCE))
            .collect();
        Self {
            store,
            points,
            vertices: HashMap::new(),
            edges: HashMap::new(),
            crosses: Vec::new(),
            contacts: Vec::new(),
            crossed: HashMap::new(),
        }
    }

    pub fn edge(
        &mut self,
        start: VertexId,
        end: VertexId,
        curve: Option<Arc<dyn Curve3d>>,
        range: ParamRange,
        tolerance: f64,
        is_degenerated: bool,
    ) -> EdgeId {
        self.store.add_edge(Edge {
            start,
            end,
            curve,
            range,
            tolerance,
            is_degenerated,
        })
    }

    fn vertex(&mut self, old: VertexId) -> KernelResult<VertexId> {
        if let Some(&v) = self.vertices.get(&old) {
            return Ok(v);
        }
        let v = *self.store.vertex(old)?;
        let new = self.store.add_vertex(v.point, v.tolerance);
        self.vertices.insert(old, new);
        Ok(new)
    }

    /// The copy of an unselected edge, shortened or extended where a blend
    /// moved its ends.
    fn side_edge(&mut self, plan: &Plan, id: EdgeId) -> KernelResult<EdgeId> {
        if let Some(&e) = self.edges.get(&id) {
            return Ok(e);
        }
        let edge = self.store.edge(id)?.clone();
        let moved = [plan.moved.get(&(id, 0)), plan.moved.get(&(id, 1))];
        let old = [
            self.store.vertex(edge.start)?.point,
            self.store.vertex(edge.end)?.point,
        ];
        let mut ids = [edge.start, edge.end];
        let mut new = old;
        for k in 0..2 {
            match moved[k] {
                Some(&p) => {
                    ids[k] = self.points[p];
                    new[k] = plan.points[p];
                }
                None => ids[k] = self.vertex(ids[k])?,
            }
        }
        let (curve, range) = if moved.iter().all(Option::is_none) {
            (edge.curve.clone(), edge.range)
        } else {
            let (curve, range) = retrim(edge.curve.as_ref(), edge.range, old, new)?;
            (Some(curve), range)
        };
        let out = self.edge(
            ids[0],
            ids[1],
            curve,
            range,
            edge.tolerance,
            edge.is_degenerated,
        );
        self.edges.insert(id, out);
        Ok(out)
    }

    fn contact(
        &mut self,
        plan: &Plan,
        blend: &Blend,
        k: usize,
        side: usize,
    ) -> KernelResult<EdgeId> {
        let q = [plan.ends[k][0].q[side], plan.ends[k][1].q[side]];
        let (a, b) = (plan.points[q[0]], plan.points[q[1]]);
        let (curve, range) = match blend.path {
            Path::Line { dir, .. } => {
                if (b - a).dot(dir.as_vec()) <= 1e-6 {
                    return Err(too_large("the blends at both ends of an edge overlap"));
                }
                segment(a, b)?
            }
            Path::Circle { frame, sweep, .. } => {
                let q = blend.contact[side];
                let z = blend.point(0.0, [0.0, q[1]]);
                arc(Ax3 { origin: z, ..frame }, q[0], sweep)?
            }
        };
        if curve.point(range.start).distance(a) > 1e-6 || curve.point(range.end).distance(b) > 1e-6
        {
            return Err(unsupported("a contact curve does not meet its ends"));
        }
        Ok(self.edge(
            self.points[q[0]],
            self.points[q[1]],
            Some(curve),
            range,
            TOLERANCE,
            false,
        ))
    }

    fn ends(&self, oe: Oriented<Edge>) -> KernelResult<[VertexId; 2]> {
        let e = self.store.edge(oe.id)?;
        Ok([
            e.oriented_start(oe.orientation),
            e.oriented_end(oe.orientation),
        ])
    }

    /// Copies one wire of a face from its items, bridging the gaps left at
    /// end faces.
    fn wire(
        &mut self,
        plan: &Plan,
        items: Vec<Item>,
        changed: &mut bool,
    ) -> KernelResult<Vec<Oriented<Edge>>> {
        let mut uses = Vec::new();
        for item in items {
            uses.push(match item {
                Item::New(oe) => {
                    *changed = true;
                    oe
                }
                Item::Keep(oe) => {
                    *changed |= (0..2).any(|k| plan.moved.contains_key(&(oe.id, k)));
                    Oriented::new(self.side_edge(plan, oe.id)?, oe.orientation)
                }
            });
        }
        let mut out: Vec<Oriented<Edge>> = Vec::new();
        for (i, &oe) in uses.iter().enumerate() {
            out.push(oe);
            let end = self.ends(oe)?[1];
            let next = self.ends(uses[(i + 1) % uses.len()])?[0];
            if end == next {
                continue;
            }
            *changed = true;
            let mut bridge = None;
            for &cross in &self.crosses {
                for orientation in [Orientation::Forward, Orientation::Reversed] {
                    let candidate = Oriented::new(cross, orientation);
                    if self.ends(candidate)? == [end, next] {
                        bridge = Some(candidate);
                    }
                }
            }
            out.push(bridge.ok_or_else(|| unsupported("a face boundary was left open"))?);
        }
        Ok(out)
    }

    fn face<F>(
        &mut self,
        topo: &Topology,
        plan: &Plan,
        id: FaceId,
        rewrite: &F,
    ) -> KernelResult<FaceId>
    where
        F: Fn(&Self, FaceId, &[Oriented<Edge>]) -> KernelResult<Vec<Item>>,
    {
        let face = self.store.face(id)?.clone();
        let mut changed = false;
        let mut wires = Vec::new();
        for w in &topo.wires[&id] {
            let items = rewrite(self, id, w)?;
            wires.push(self.wire(plan, items, &mut changed)?);
        }
        let surface = match face.surface.descriptor() {
            Some(descriptor) if changed => {
                make_surface(descriptor, self.window(descriptor, &wires)?)?
            }
            _ => Framed::wrap(face.surface.clone()),
        };
        let mut ids = wires
            .into_iter()
            .map(|w| self.store.add_wire(Wire::new(w, true)))
            .collect::<Vec<_>>();
        let outer_wire = ids.remove(0);
        Ok(self.store.add_face(Face {
            surface,
            outer_wire,
            inner_wires: ids,
            orientation: face.orientation,
            tolerance: face.tolerance,
        }))
    }

    /// A face bounded by one loop, `natural` if its outward normal is the
    /// surface normal.
    pub fn face_with(
        &mut self,
        surface: Arc<dyn Surface>,
        uses: Vec<Oriented<Edge>>,
        natural: bool,
        tolerance: f64,
    ) -> FaceId {
        let outer_wire = self.store.add_wire(Wire::new(uses, true));
        self.store.add_face(Face {
            surface,
            outer_wire,
            inner_wires: Vec::new(),
            orientation: if natural {
                Orientation::Forward
            } else {
                Orientation::Reversed
            },
            tolerance,
        })
    }

    /// Copies every face, rewritten by `rewrite`, and adds `added` to the
    /// shells of the faces they sit beside.
    pub fn assemble<F>(
        &mut self,
        topo: &Topology,
        plan: &Plan,
        added: Vec<(FaceId, FaceId)>,
        rewrite: F,
    ) -> KernelResult<SolidId>
    where
        F: Fn(&Self, FaceId, &[Oriented<Edge>]) -> KernelResult<Vec<Item>>,
    {
        let mut shells: Vec<Vec<Oriented<Face>>> = Vec::new();
        for faces in &topo.shells {
            let mut out = Vec::new();
            for of in faces {
                let new = self.face(topo, plan, of.id, &rewrite)?;
                out.push(Oriented::new(new, of.orientation));
            }
            shells.push(out);
        }
        for (beside, face) in added {
            let shell = topo
                .shells
                .iter()
                .position(|s| s.iter().any(|f| f.id == beside))
                .unwrap_or(0);
            shells[shell].push(Oriented::forward(face));
        }
        let mut ids = shells
            .into_iter()
            .map(|faces| self.store.add_shell(Shell::new(faces, true)))
            .collect::<Vec<_>>();
        let outer = ids.remove(0);
        Ok(self.store.add_solid(Solid::new(outer, ids)))
    }

    /// Parameter rectangle of the boundary on an analytic surface.
    fn window(
        &self,
        surface: SurfaceDescriptor,
        wires: &[Vec<Oriented<Edge>>],
    ) -> KernelResult<UvRange> {
        let mut lo = [f64::INFINITY; 2];
        let mut hi = [f64::NEG_INFINITY; 2];
        let periodic = [surface.is_u_periodic(), surface.is_v_periodic()];
        let mut around = false;
        let mut previous: Option<[f64; 2]> = None;
        for (n, wire) in wires.iter().enumerate() {
            let mut first: Option<f64> = None;
            let mut last = 0.0;
            for oe in wire {
                let edge = self.store.edge(oe.id)?;
                let Some(curve) = &edge.curve else {
                    continue;
                };
                for k in 0..=32 {
                    let s = f64::from(k) / 32.0;
                    let s = if oe.orientation == Orientation::Forward {
                        s
                    } else {
                        1.0 - s
                    };
                    let p = curve.point(edge.range.lerp(s));
                    if singular(surface, p) {
                        continue;
                    }
                    let mut uv = invert(surface, p);
                    if let Some(prev) = previous {
                        for i in 0..2 {
                            if periodic[i] {
                                uv[i] += TAU * ((prev[i] - uv[i]) / TAU).round();
                            }
                        }
                    }
                    previous = Some(uv);
                    first.get_or_insert(uv[0]);
                    last = uv[0];
                    let outer = n == 0 || !periodic[0];
                    for i in 0..2 {
                        if i == 1 || outer {
                            lo[i] = lo[i].min(uv[i]);
                            hi[i] = hi[i].max(uv[i]);
                        }
                    }
                }
            }
            around |= periodic[0] && first.is_some_and(|f| (last - f).abs() > TAU - 0.1);
        }
        if !lo[0].is_finite() || !lo[1].is_finite() {
            return Err(unsupported("a face has no boundary"));
        }
        if periodic[0] && (around || hi[0] - lo[0] > TAU - 1e-9) {
            hi[0] = lo[0] + TAU;
        }
        if matches!(surface, SurfaceDescriptor::Sphere { .. }) {
            lo[1] = lo[1].max(-FRAC_PI_2);
            hi[1] = hi[1].min(FRAC_PI_2);
        }
        Ok(UvRange::new(
            ParamRange::try_new(lo[0], hi[0].max(lo[0] + 1e-9))?,
            ParamRange::try_new(lo[1], hi[1].max(lo[1] + 1e-9))?,
        ))
    }

    /// Adds a face whose loop is given as seen from outside the material.
    fn outward_face(
        &mut self,
        surface: SurfaceDescriptor,
        natural: bool,
        mut uses: Vec<Oriented<Edge>>,
        domain: Option<UvRange>,
    ) -> KernelResult<FaceId> {
        if !natural {
            uses.reverse();
            for u in &mut uses {
                *u = u.flipped();
            }
        }
        let domain = match domain {
            Some(d) => d,
            None => self.window(surface, std::slice::from_ref(&uses))?,
        };
        let surface = make_surface(surface, domain)?;
        Ok(self.face_with(surface, uses, natural, TOLERANCE))
    }

    fn cross_use(&mut self, plan: &Plan, cross: usize, from: usize) -> Oriented<Edge> {
        let forward = plan.crosses[cross].ends[0] == from;
        self.crossed.insert(cross, forward);
        let orientation = if forward {
            Orientation::Forward
        } else {
            Orientation::Reversed
        };
        Oriented::new(self.crosses[cross], orientation)
    }

    fn blend_face(&mut self, plan: &Plan, blend: &Blend, k: usize) -> KernelResult<FaceId> {
        let [start, end] = plan.ends[k];
        let uses = vec![
            Oriented::reversed(self.contacts[k][0]),
            self.cross_use(plan, start.cross, start.q[0]),
            Oriented::forward(self.contacts[k][1]),
            self.cross_use(plan, end.cross, end.q[1]),
        ];
        let (surface, outward, probe) = blend_surface(plan, blend, k)?;
        let uv = invert(surface, probe);
        if surface.point(uv[0], uv[1]).distance(probe) > 1e-6 {
            return Err(unsupported("the blend surface misses its boundary"));
        }
        let (du, dv) = surface.d1(uv[0], uv[1]);
        let natural = du.cross(dv).dot(outward) > 0.0;
        self.outward_face(surface, natural, uses, None)
    }
}

/// Whether `u` is undefined at a point of the surface.
fn singular(surface: SurfaceDescriptor, p: Point3) -> bool {
    let frame = match surface {
        SurfaceDescriptor::Sphere { frame, .. } | SurfaceDescriptor::Cone { frame, .. } => frame,
        _ => return false,
    };
    let (x, y, _) = frame.to_local_coords(p);
    x.hypot(y) < 1e-7
}

fn make_surface(descriptor: SurfaceDescriptor, uv: UvRange) -> KernelResult<Arc<dyn Surface>> {
    Ok(match descriptor {
        SurfaceDescriptor::Plane { frame } => Arc::new(Plane::new(frame, uv)),
        SurfaceDescriptor::Cylinder { frame, radius } => {
            Arc::new(Cylinder::new(frame, radius, uv)?)
        }
        SurfaceDescriptor::Cone {
            frame,
            ref_radius,
            semi_angle,
        } => Arc::new(Cone::new(frame, ref_radius, semi_angle, uv)?),
        SurfaceDescriptor::Sphere { frame, radius } => Arc::new(Sphere::new(frame, radius, uv)?),
        SurfaceDescriptor::Torus {
            frame,
            major_radius,
            minor_radius,
        } if major_radius > minor_radius => {
            Arc::new(Torus::new(frame, major_radius, minor_radius, uv)?)
        }
        // A tube wider than its ring; only the outer part is used.
        other => Arc::new(DescriptorSurface::new(other, uv)),
    })
}

/// Surface of a blend face, the direction out of the material and the point of
/// it where that direction holds.
fn blend_surface(
    plan: &Plan,
    blend: &Blend,
    k: usize,
) -> KernelResult<(SurfaceDescriptor, Vec3, Point3)> {
    let [q0, q1] = blend.contact;
    let flat = || unsupported("a degenerate blend face");
    // The point of the section midway across and its outward direction.
    let (middle, out): (V, V) = match blend.centre {
        Some(o) => {
            let (a, b) = (sub(q0, o), sub(q1, o));
            let sum = add(a, b);
            let n = super::section::unit(sum).ok_or_else(flat)?;
            let radius = super::section::length(a);
            let out = if blend.convex { n } else { mul(n, -1.0) };
            (add(o, mul(n, radius)), out)
        }
        None => {
            let d = sub(q1, q0);
            let mut n = super::section::unit([-d[1], d[0]]).ok_or_else(flat)?;
            // The old edge lies outside a convex chamfer and inside a concave one.
            let towards_edge = dot(n, sub(edge_point(blend), q0));
            if (towards_edge > 0.0) != blend.convex {
                n = mul(n, -1.0);
            }
            (mul(add(q0, q1), 0.5), n)
        }
    };
    match blend.path {
        Path::Line { dir, .. } => {
            let position = |end: usize, side: usize| {
                (plan.points[plan.ends[k][end].q[side]] - blend.point(0.0, blend.contact[side]))
                    .dot(dir.as_vec())
            };
            let s = 0.25 * (position(0, 0) + position(0, 1) + position(1, 0) + position(1, 1));
            let probe = blend.point(s, middle);
            let outward = blend.point(s, add(middle, out)) - probe;
            let surface = match blend.centre {
                Some(o) => {
                    let a = blend.point(0.0, q0) - blend.point(0.0, o);
                    let b = blend.point(0.0, q1) - blend.point(0.0, o);
                    let z = if a.cross(b).dot(dir.as_vec()) > 0.0 {
                        dir
                    } else {
                        -dir
                    };
                    let x = a.try_normalize().ok_or_else(flat)?;
                    SurfaceDescriptor::Cylinder {
                        frame: Ax3::try_from_origin_z_x(blend.point(0.0, o), z, x)
                            .ok_or_else(flat)?,
                        radius: a.norm(),
                    }
                }
                None => {
                    let z = outward.try_normalize().ok_or_else(flat)?;
                    let frame =
                        Ax3::try_from_origin_z_x(blend.point(0.0, q0), z, dir).ok_or_else(flat)?;
                    SurfaceDescriptor::Plane { frame }
                }
            };
            Ok((surface, outward, probe))
        }
        Path::Circle { frame, sweep, .. } => {
            let axis = frame.z_dir;
            let probe = blend.point(0.5 * sweep, middle);
            let outward = blend.point(0.5 * sweep, add(middle, out)) - probe;
            let at = |height: f64| Ax3 {
                origin: frame.origin + axis * height,
                ..frame
            };
            let surface = match blend.centre {
                Some(o) => SurfaceDescriptor::Torus {
                    frame: at(o[1]),
                    major_radius: o[0],
                    minor_radius: super::section::length(sub(q0, o)),
                },
                None => {
                    let (low, high) = if q0[1] <= q1[1] { (q0, q1) } else { (q1, q0) };
                    let (dr, dz) = (high[0] - low[0], high[1] - low[1]);
                    if dz.abs() < 1e-9 {
                        let z = if outward.dot(axis.as_vec()) > 0.0 {
                            axis
                        } else {
                            -axis
                        };
                        let frame = Ax3::try_from_origin_z_x(at(low[1]).origin, z, frame.x_dir)
                            .ok_or_else(flat)?;
                        SurfaceDescriptor::Plane { frame }
                    } else if dr.abs() < 1e-9 {
                        SurfaceDescriptor::Cylinder {
                            frame: at(low[1]),
                            radius: low[0],
                        }
                    } else {
                        SurfaceDescriptor::Cone {
                            frame: at(low[1]),
                            ref_radius: low[0],
                            semi_angle: (dr / dz).atan(),
                        }
                    }
                }
            };
            Ok((surface, outward, probe))
        }
    }
}

/// The blended edge in its own section.
fn edge_point(blend: &Blend) -> V {
    match blend.path {
        Path::Line { .. } => [0.0, 0.0],
        Path::Circle { radius, .. } => [radius, 0.0],
    }
}

pub(super) fn solid(
    store: &mut BRepStore,
    topo: &Topology,
    blends: &[Blend],
    plan: &Plan,
) -> KernelResult<SolidId> {
    let mut b = Builder::new(store, plan);
    for cross in &plan.crosses {
        let id = b.edge(
            b.points[cross.ends[0]],
            b.points[cross.ends[1]],
            Some(cross.curve.clone()),
            cross.range,
            TOLERANCE,
            false,
        );
        b.crosses.push(id);
    }
    for (k, blend) in blends.iter().enumerate() {
        let pair = [b.contact(plan, blend, k, 0)?, b.contact(plan, blend, k, 1)?];
        b.contacts.push(pair);
    }
    let mut added = Vec::new();
    for (k, blend) in blends.iter().enumerate() {
        let face = b.blend_face(plan, blend, k)?;
        added.push((blend.faces[0], face));
    }
    for corner in &plan.corners {
        let mut arcs = Vec::new();
        for &cross in &corner.crosses {
            let forward = b.crossed.get(&cross).copied().unwrap_or(true);
            let orientation = if forward {
                Orientation::Reversed
            } else {
                Orientation::Forward
            };
            arcs.push(Oriented::new(b.crosses[cross], orientation));
        }
        let mut uses = vec![arcs.remove(0)];
        while !arcs.is_empty() {
            let end = b.ends(uses[uses.len() - 1])?[1];
            let mut found = None;
            for (n, &candidate) in arcs.iter().enumerate() {
                if b.ends(candidate)?[0] == end {
                    found = Some(n);
                }
            }
            let n = found.ok_or_else(|| unsupported("a corner face is not closed"))?;
            uses.push(arcs.remove(n));
        }
        let face = b.outward_face(corner.surface, corner.outward, uses, None)?;
        added.push((corner.beside, face));
    }
    b.assemble(topo, plan, added, |b, face, wire| {
        Ok(wire
            .iter()
            .map(|&oe| match blends.iter().position(|x| x.edge == oe.id) {
                Some(k) => {
                    let side = usize::from(blends[k].faces[1] == face);
                    Item::New(Oriented::new(b.contacts[k][side], oe.orientation))
                }
                None => Item::Keep(oe),
            })
            .collect())
    })
}
