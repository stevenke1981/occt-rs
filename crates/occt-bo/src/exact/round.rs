//! Analytic cylindrical intersections. Recognize complete finite primitives,
//! never substitute the bounding box of an arbitrary model.
use super::{BooleanOp, disjoint, unsupported};
use occt_core::{CurveDescriptor, KernelResult, SurfaceDescriptor};
use occt_math::{Ax3, BBox3, Dir3, Point3, Tolerance};
use occt_prim::{AxialHole, MakeCylinder, MakeHollowCylinder, MakePlateWithHoles};
use occt_topo::{BRepStore, Orientation, SolidId};
use std::f64::consts::TAU;

#[derive(Clone, Copy)]
struct Cylinder {
    id: SolidId,
    x: f64,
    y: f64,
    lo: f64,
    hi: f64,
    r: f64,
}
impl Cylinder {
    fn frame(self, z: f64) -> Ax3 {
        Ax3 {
            origin: Point3::new(self.x, self.y, z),
            ..Ax3::STANDARD
        }
    }
    fn segment(self, s: &mut BRepStore, lo: f64, hi: f64) -> KernelResult<SolidId> {
        MakeCylinder::new(self.frame(lo), self.r, hi - lo).build(s)
    }
}

fn cylinder(s: &BRepStore, id: SolidId, eps: f64) -> KernelResult<Option<Cylinder>> {
    let faces = s.solid_faces(id)?;
    if faces.len() != 3 || !s.solid(id)?.inner_shells.is_empty() {
        return Ok(None);
    }
    let mut caps = Vec::new();
    let mut side = None;
    for of in faces {
        let f = s.face(of.id)?;
        if !f.inner_wires.is_empty() {
            return Ok(None);
        }
        let outer = s.wire(f.outer_wire)?;
        match f.surface.descriptor() {
            Some(SurfaceDescriptor::Cylinder { frame, radius })
                if frame.z_dir.cross(Dir3::Z).norm() < 1e-12
                    && (f.surface.domain().u.length() - TAU).abs() < 1e-9
                    && of.orientation.compose(f.orientation) == Orientation::Forward =>
            {
                side = Some((frame, radius));
            }
            Some(SurfaceDescriptor::Plane { frame })
                if frame.z_dir.cross(Dir3::Z).norm() < 1e-12 && outer.edges.len() == 1 =>
            {
                let e = s.edge(outer.edges[0].id)?;
                let Some(CurveDescriptor::Circle { frame: rim, radius }) =
                    e.curve.as_ref().and_then(|c| c.descriptor())
                else {
                    return Ok(None);
                };
                if e.start != e.end
                    || (e.range.length() - TAU).abs() > 1e-9
                    || rim.z_dir.cross(Dir3::Z).norm() > 1e-12
                {
                    return Ok(None);
                }
                caps.push((rim.origin, radius));
            }
            _ => return Ok(None),
        }
    }
    let (Some((frame, r)), [(a, ra), (b, rb)]) = (side, caps.as_slice()) else {
        return Ok(None);
    };
    let (x, y) = (frame.origin.x, frame.origin.y);
    if r <= eps
        || (ra - r).abs() > eps
        || (rb - r).abs() > eps
        || [a, b].iter().any(|p| (p.x - x).hypot(p.y - y) > eps)
    {
        return Ok(None);
    }
    Ok(Some(Cylinder {
        id,
        x,
        y,
        lo: a.z.min(b.z),
        hi: a.z.max(b.z),
        r,
    }))
}

fn box_bounds(s: &BRepStore, id: SolidId, eps: f64) -> KernelResult<BBox3> {
    let faces = s.solid_faces(id)?;
    if faces.len() != 6 || s.solid_vertices(id)?.len() != 8 || !s.solid(id)?.inner_shells.is_empty()
    {
        return Err(unsupported("drilling requires a rectangular box"));
    }
    let bb = s.solid_bbox(id)?;
    for of in faces {
        let f = s.face(of.id)?;
        let wire = s.wire(f.outer_wire)?;
        if !matches!(
            f.surface.descriptor(),
            Some(SurfaceDescriptor::Plane { .. })
        ) || !f.inner_wires.is_empty()
            || wire.edges.len() != 4
        {
            return Err(unsupported("expected untrimmed rectangular box faces"));
        }
        for oe in &wire.edges {
            let e = s.edge(oe.id)?;
            let p = s.vertex(e.start)?.point;
            let v = s.vertex(e.end)?.point - p;
            if !matches!(
                e.curve.as_ref().and_then(|c| c.descriptor()),
                Some(CurveDescriptor::Line { .. })
            ) || v.to_array().iter().filter(|d| d.abs() > eps).count() != 1
                || (0..3).any(|k| {
                    (p.to_array()[k] - bb.min.to_array()[k])
                        .abs()
                        .min((p.to_array()[k] - bb.max.to_array()[k]).abs())
                        > eps
                })
            {
                return Err(unsupported("expected axis-aligned box corners"));
            }
        }
    }
    Ok(bb)
}

pub(super) fn apply(
    s: &mut BRepStore,
    a: SolidId,
    b: SolidId,
    op: BooleanOp,
    tol: Tolerance,
) -> KernelResult<Option<Vec<SolidId>>> {
    let eps = tol.confusion;
    let (c, stock) = match (cylinder(s, a, eps)?, cylinder(s, b, eps)?) {
        (None, None) => return Ok(None),
        (Some(left), Some(right)) => return coaxial(s, left, right, op, eps).map(Some),
        (Some(c), None) => (c, b),
        (None, Some(c)) => (c, a),
    };
    let bb = box_bounds(s, stock, eps)?;
    let lo = c.lo.max(bb.min.z);
    let hi = c.hi.min(bb.max.z);
    let d = (c.x - c.x.clamp(bb.min.x, bb.max.x)).hypot(c.y - c.y.clamp(bb.min.y, bb.max.y));
    if hi - lo <= eps || d >= c.r - eps {
        if op == BooleanOp::Fuse && (hi - lo).abs() <= eps && d < c.r - eps {
            return Err(unsupported("flush cylindrical boss"));
        }
        return Ok(Some(disjoint(a, b, op)));
    }
    if c.x - c.r <= bb.min.x + eps
        || c.x + c.r >= bb.max.x - eps
        || c.y - c.r <= bb.min.y + eps
        || c.y + c.r >= bb.max.y - eps
    {
        return Err(unsupported("cylinder reaches a lateral box face"));
    }
    let ids = match op {
        BooleanOp::Common => vec![c.segment(s, lo, hi)?],
        BooleanOp::Cut if stock == a && c.lo <= bb.min.z + eps && c.hi >= bb.max.z - eps => {
            let hole = AxialHole {
                cx: c.x - bb.min.x,
                cy: c.y - bb.min.y,
                radius: c.r,
            };
            let size = bb.size();
            vec![MakePlateWithHoles::new(bb.min, size.x, size.y, size.z, vec![hole]).build(s)?]
        }
        BooleanOp::Cut if c.id == a => remainder(s, c, lo, hi, eps)?,
        BooleanOp::Fuse if c.lo >= bb.min.z - eps && c.hi <= bb.max.z + eps => vec![stock],
        _ => {
            return Err(unsupported(
                "only complete through-bores and contained cylinders are supported",
            ));
        }
    };
    Ok(Some(ids))
}

fn remainder(
    s: &mut BRepStore,
    c: Cylinder,
    lo: f64,
    hi: f64,
    eps: f64,
) -> KernelResult<Vec<SolidId>> {
    let mut parts = Vec::new();
    if lo - c.lo > eps {
        parts.push(c.segment(s, c.lo, lo)?);
    }
    if c.hi - hi > eps {
        parts.push(c.segment(s, hi, c.hi)?);
    }
    Ok(parts)
}

fn coaxial(
    s: &mut BRepStore,
    a: Cylinder,
    b: Cylinder,
    op: BooleanOp,
    eps: f64,
) -> KernelResult<Vec<SolidId>> {
    let lo = a.lo.max(b.lo);
    let hi = a.hi.min(b.hi);
    let dist = (a.x - b.x).hypot(a.y - b.y);
    if dist >= a.r + b.r - eps || hi < lo - eps {
        return Ok(disjoint(a.id, b.id, op));
    }
    if dist > eps {
        return Err(unsupported("expected coaxial cylinders"));
    }
    if op == BooleanOp::Fuse && (a.r - b.r).abs() <= eps {
        return Ok(vec![a.segment(s, a.lo.min(b.lo), a.hi.max(b.hi))?]);
    }
    if hi <= lo + eps && op != BooleanOp::Fuse {
        return Ok(disjoint(a.id, b.id, op));
    }
    match op {
        BooleanOp::Common => Ok(vec![
            Cylinder {
                r: a.r.min(b.r),
                ..a
            }
            .segment(s, lo, hi)?,
        ]),
        BooleanOp::Cut if b.r >= a.r - eps => remainder(s, a, lo, hi, eps),
        BooleanOp::Cut if lo <= a.lo + eps && hi >= a.hi - eps => Ok(vec![
            MakeHollowCylinder::new(a.frame(a.lo), a.r, b.r, a.hi - a.lo).build(s)?,
        ]),
        BooleanOp::Fuse if a.r >= b.r && a.lo <= b.lo + eps && a.hi >= b.hi - eps => Ok(vec![a.id]),
        BooleanOp::Fuse if b.r >= a.r && b.lo <= a.lo + eps && b.hi >= a.hi - eps => Ok(vec![b.id]),
        _ => Err(unsupported("stepped cylinders require a new profile")),
    }
}
