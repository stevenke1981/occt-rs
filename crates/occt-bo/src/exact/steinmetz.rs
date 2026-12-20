//! Equal-radius cylinders whose axes cross. The intersection lies in the
//! two bisector planes. Each plane cuts both cylinders in the same ellipse.
use super::{BooleanOp, blind::linear_edge, unsupported};
use occt_core::{CurveDescriptor, KernelResult, ParamRange, SurfaceDescriptor, UvRange};
use occt_geom::{Circle3d, Cylinder, Ellipse3d, Plane};
use occt_math::{Ax3, Dir3, Point3, Tolerance, Vec3};
use occt_topo::{
    BRepStore, Edge, EdgeId, Face, Orientation, Oriented, Shell, Solid, SolidId, VertexId, Wire,
};
use std::{
    f64::consts::{FRAC_PI_2, PI, TAU},
    sync::Arc,
};

pub(super) struct Tube {
    pub(super) base: Point3,
    pub(super) axis: Dir3,
    pub(super) radius: f64,
    pub(super) height: f64,
}

pub(super) fn tube(s: &BRepStore, id: SolidId, eps: f64) -> KernelResult<Option<Tube>> {
    let solid = s.solid(id)?;
    let faces = &s.shell(solid.outer_shell)?.faces;
    if !solid.inner_shells.is_empty() || faces.len() != 3 {
        return Ok(None);
    }
    let mut side = None;
    let mut ends = Vec::new();
    for of in faces {
        let f = s.face(of.id)?;
        if !f.inner_wires.is_empty() {
            return Ok(None);
        }
        match f.surface.descriptor() {
            Some(SurfaceDescriptor::Cylinder { frame, radius })
                if (f.surface.domain().u.length() - TAU).abs() < 1e-9
                    && f.orientation.compose(of.orientation).is_forward() =>
            {
                side = Some((frame, radius))
            }
            Some(SurfaceDescriptor::Plane { frame }) => {
                let [oe] = s.wire(f.outer_wire)?.edges.as_slice() else {
                    return Ok(None);
                };
                let edge = s.edge(oe.id)?;
                let Some(CurveDescriptor::Circle { frame: rim, radius }) =
                    edge.curve.as_ref().and_then(|c| c.descriptor())
                else {
                    return Ok(None);
                };
                if edge.start != edge.end
                    || (edge.range.length() - TAU).abs() > 1e-9
                    || rim.z_dir.cross(frame.z_dir).norm() > 1e-12
                {
                    return Ok(None);
                }
                ends.push((rim, radius));
            }
            _ => return Ok(None),
        }
    }
    let (Some((frame, radius)), [(p, _), (q, _)]) = (side, ends.as_slice()) else {
        return Ok(None);
    };
    let axis = frame.z_dir;
    if radius <= eps
        || ends.iter().any(|(rim, r)| {
            (radius - r).abs() > eps
                || rim.z_dir.cross(axis).norm() > 1e-12
                || (rim.origin - frame.origin).cross(axis.as_vec()).norm() > eps
        })
    {
        return Ok(None);
    }
    let h = (q.origin - p.origin).dot(axis.as_vec());
    Ok(Some(Tube {
        base: if h > 0. { p.origin } else { q.origin },
        axis,
        radius,
        height: h.abs(),
    }))
}

pub(super) fn unit(v: Vec3) -> KernelResult<Dir3> {
    Dir3::try_from_vec(v).ok_or_else(|| unsupported("ill-conditioned cylinder intersection"))
}

pub(super) fn axes(o: Point3, z: Dir3, x: Dir3) -> KernelResult<Ax3> {
    Ax3::try_from_origin_z_x(o, z, x).ok_or_else(|| unsupported("invalid intersection frame"))
}

// The two opposite singular points are shared by all four arcs. Each patch
// spans a half-turn from one pole to the other. The second half-turn uses
// the same edge coordinates in reverse.
struct Crossing {
    center: Point3,
    normal: Dir3,
    radius: f64,
    poles: [VertexId; 2],
    arcs: [EdgeId; 4],
    eps: f64,
}

impl Crossing {
    fn patch(
        &self,
        s: &mut BRepStore,
        frame: Ax3,
        edges: Vec<Oriented<Edge>>,
        reversed: bool,
    ) -> KernelResult<Oriented<Face>> {
        let mut low = f64::INFINITY;
        let mut high = f64::NEG_INFINITY;
        for oe in &edges {
            let edge = s.edge(oe.id)?;
            let curve = edge
                .curve
                .as_ref()
                .ok_or_else(|| unsupported("missing trim curve"))?;
            for t in [0., 0.5, 1.] {
                let (_, _, z) = frame.to_local_coords(curve.point(edge.range.lerp(t)));
                low = low.min(z);
                high = high.max(z);
            }
        }
        let domain = UvRange::new(
            ParamRange::try_new(0., PI)?,
            ParamRange::try_new(low, high)?,
        );
        let outer_wire = s.add_wire(Wire::new(edges, true));
        let face = s.add_face(Face {
            surface: Arc::new(Cylinder::new(frame, self.radius, domain)?),
            outer_wire,
            inner_wires: vec![],
            orientation: if reversed {
                Orientation::Reversed
            } else {
                Orientation::Forward
            },
            tolerance: self.eps,
        });
        Ok(Oriented::forward(face))
    }

    fn middle(
        &self,
        s: &mut BRepStore,
        z: Dir3,
        pair: [usize; 2],
        positive: bool,
        reverse: bool,
    ) -> KernelResult<Oriented<Face>> {
        let [lo, hi] = pair.map(|i| Oriented::forward(self.arcs[i]));
        let (x, wire) = if positive {
            (self.normal, vec![lo, hi.flipped()])
        } else {
            (-self.normal, vec![lo.flipped(), hi])
        };
        self.patch(s, axes(self.center, z, x)?, wire, reverse)
    }

    // One end of a cylinder, outside the other one. The two straight
    // generators join the shared intersection poles to the circular cap.
    fn end(
        &self,
        s: &mut BRepStore,
        axis: Dir3,
        offset: f64,
        indices: [usize; 2],
    ) -> KernelResult<Vec<Oriented<Face>>> {
        let top = offset > 0.;
        let origin = self.center + axis * offset;
        let cap = axes(origin, axis, self.normal)?;
        let verts = self.poles.map(|p| -> KernelResult<VertexId> {
            let point = s.vertex(p)?.point + axis * offset;
            Ok(s.add_vertex(point, self.eps))
        });
        let [v0, v1] = verts;
        let vs: [VertexId; 2] = [v0?, v1?];
        let mut faces = Vec::new();
        let mut rim = Vec::new();
        let mut generators = Vec::new();
        for (p, v) in self.poles.into_iter().zip(vs) {
            generators.push(Oriented::forward(linear_edge(s, p, v, self.eps)?));
        }
        for (i, arc) in indices.into_iter().enumerate() {
            let j = 1 - i;
            let range = ParamRange::try_new(i as f64 * PI, (i + 1) as f64 * PI)?;
            let e = Oriented::forward(s.add_edge(Edge {
                start: vs[i],
                end: vs[j],
                curve: Some(Arc::new(Circle3d::new(cap, self.radius, range)?)),
                range,
                tolerance: self.eps,
                is_degenerated: false,
            }));
            rim.push(e);
            let (x, trim) = if i == 0 {
                (self.normal, Oriented::forward(self.arcs[arc]))
            } else {
                (-self.normal, Oriented::reversed(self.arcs[arc]))
            };
            let wire = if top {
                vec![trim, generators[j], e.flipped(), generators[i].flipped()]
            } else {
                vec![e, generators[j].flipped(), trim.flipped(), generators[i]]
            };
            faces.push(self.patch(s, axes(self.center, axis, x)?, wire, false)?);
        }
        let range = ParamRange::try_new(-self.radius, self.radius)?;
        let outer_wire = s.add_wire(Wire::new(rim, true));
        faces.push(Oriented::forward(s.add_face(Face {
            surface: Arc::new(Plane::new(cap, UvRange::new(range, range))),
            outer_wire,
            inner_wires: vec![],
            orientation: if top {
                Orientation::Forward
            } else {
                Orientation::Reversed
            },
            tolerance: self.eps,
        })));
        Ok(faces)
    }
}

pub(super) fn solid(s: &mut BRepStore, faces: Vec<Oriented<Face>>) -> SolidId {
    let shell = s.add_shell(Shell::new(faces, true));
    s.add_solid(Solid::new(shell, vec![]))
}

pub(super) fn apply(
    s: &mut BRepStore,
    a: SolidId,
    b: SolidId,
    op: BooleanOp,
    tol: Tolerance,
) -> KernelResult<Option<Vec<SolidId>>> {
    let eps = tol.confusion;
    let (Some(ta), Some(tb)) = (tube(s, a, eps)?, tube(s, b, eps)?) else {
        return Ok(None);
    };
    let (u, v) = (ta.axis, tb.axis);
    let cross = u.cross(v);
    let sin = cross.norm();
    if sin <= 1e-12 {
        return Ok(None);
    }
    let n = unit(cross)?;
    let delta = tb.base - ta.base;
    let r = ta.radius;
    if delta.dot(n.as_vec()).abs() > eps || (r - tb.radius).abs() > eps {
        return Ok(None);
    }
    let along_a = delta.cross(v.as_vec()).dot(n.as_vec()) / sin;
    let along_b = delta.cross(u.as_vec()).dot(n.as_vec()) / sin;
    let center = ta.base + u * along_a;
    let cos = u.dot(v);
    let extent = r * (1. + cos.abs()) / sin;
    if [along_a, along_b, ta.height - along_a, tb.height - along_b]
        .iter()
        .any(|d| *d <= extent + eps)
    {
        return Err(unsupported("cylinder ends intersect the Steinmetz region"));
    }
    let poles = [
        s.add_vertex(center + n * r, eps),
        s.add_vertex(center - n * r, eps),
    ];
    // In A's section, the transverse coordinate measured in B's frame
    // must be plus or minus that in A's frame. Solve for the axial offset.
    let k = u.cross(n);
    let pos = k + u * ((1. - cos) / sin);
    let neg = k - u * ((1. + cos) / sin);
    let span = ParamRange::try_new(-FRAC_PI_2, FRAC_PI_2)?;
    let mut make_arc = |p: Vec3| -> KernelResult<EdgeId> {
        let x = unit(p)?;
        let frame = axes(center, unit(n.cross(x))?, x)?;
        Ok(s.add_edge(Edge {
            start: poles[0],
            end: poles[1],
            curve: Some(Arc::new(Ellipse3d::new(frame, r * p.norm(), r, span)?)),
            range: span,
            tolerance: eps,
            is_degenerated: false,
        }))
    };
    let arcs = [
        make_arc(pos)?,
        make_arc(neg)?,
        make_arc(-pos)?,
        make_arc(-neg)?,
    ];
    let c = Crossing {
        center,
        normal: n,
        radius: r,
        poles,
        arcs,
        eps,
    };
    let ids = match op {
        BooleanOp::Common => {
            let faces = vec![
                c.middle(s, u, [1, 0], true, false)?,
                c.middle(s, u, [2, 3], false, false)?,
                c.middle(s, v, [0, 3], true, false)?,
                c.middle(s, v, [1, 2], false, false)?,
            ];
            vec![solid(s, faces)]
        }
        BooleanOp::Cut => {
            let mut lower = c.end(s, u, -along_a, [1, 2])?;
            lower.push(c.middle(s, v, [1, 2], false, true)?);
            let mut upper = c.end(s, u, ta.height - along_a, [0, 3])?;
            upper.push(c.middle(s, v, [0, 3], true, true)?);
            vec![solid(s, lower), solid(s, upper)]
        }
        BooleanOp::Fuse => {
            let mut faces = c.end(s, u, -along_a, [1, 2])?;
            faces.extend(c.end(s, u, ta.height - along_a, [0, 3])?);
            faces.extend(c.end(s, v, -along_b, [0, 1])?);
            faces.extend(c.end(s, v, tb.height - along_b, [3, 2])?);
            vec![solid(s, faces)]
        }
    };
    Ok(Some(ids))
}
