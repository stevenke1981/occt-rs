//! Exact oblique-plane slicing of a complete cylinder by a convex planar solid
//! when one tilted face plane crosses the full cylinder section clear of both caps.
//! Produces an analytic `Plane` + `Cylinder` + split `Ellipse3d` B-Rep (no mesh fallback).
use super::{BooleanOp, oblique::extract_convex_planes, unsupported};
use crate::exact::blind::linear_edge;
use occt_core::{CurveDescriptor, KernelResult, ParamRange, SurfaceDescriptor, UvRange};
use occt_geom::{Circle3d, Cylinder, Ellipse3d, Plane};
use occt_math::{Ax3, Dir3, Point3, Tolerance};
use occt_topo::{BRepStore, Edge, Face, Orientation, Oriented, Shell, Solid, SolidId, Wire};
use std::{
    f64::consts::{PI, TAU},
    sync::Arc,
};

struct CylInfo {
    base: Point3,
    axis: Dir3,
    radius: f64,
    height: f64,
}

fn read_cylinder(s: &BRepStore, id: SolidId, eps: f64) -> KernelResult<Option<CylInfo>> {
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
            Some(SurfaceDescriptor::Cylinder { frame, radius }) => {
                if (f.surface.domain().u.length() - TAU).abs() < 1e-9
                    && f.orientation.compose(of.orientation).is_forward()
                {
                    side = Some((frame, radius));
                }
            }
            Some(SurfaceDescriptor::Plane { frame }) => {
                let wire = s.wire(f.outer_wire)?;
                let [oe] = wire.edges.as_slice() else {
                    return Ok(None);
                };
                let e = s.edge(oe.id)?;
                let rim = match e.curve.as_ref().and_then(|c| c.descriptor()) {
                    Some(CurveDescriptor::Circle { frame: rim, radius }) => (rim, radius),
                    _ => return Ok(None),
                };
                if e.start != e.end
                    || (e.range.length() - TAU).abs() > 1e-9
                    || rim.0.z_dir.cross(frame.z_dir).norm() > 1e-12
                {
                    return Ok(None);
                }
                ends.push(rim);
            }
            _ => return Ok(None),
        }
    }
    let (Some((frame, r)), [(p, _), (q, _)]) = (side, ends.as_slice()) else {
        return Ok(None);
    };
    if r <= eps {
        return Ok(None);
    }
    let h = (q.origin - p.origin).dot(frame.z_dir.as_vec());
    if h.abs() <= eps {
        return Ok(None);
    }
    Ok(Some(CylInfo {
        base: if h > 0.0 { p.origin } else { q.origin },
        axis: frame.z_dir,
        radius: r,
        height: h.abs(),
    }))
}

struct CutPlaneSpec {
    x_dir: Dir3,
    t_center: f64,
    z_el: Dir3,
    x_el: Dir3,
    lower: bool,
}

fn build_half(
    s: &mut BRepStore,
    cyl: &CylInfo,
    spec: CutPlaneSpec,
    eps: f64,
) -> KernelResult<SolidId> {
    let CutPlaneSpec {
        x_dir,
        t_center,
        z_el,
        x_el,
        lower,
    } = spec;
    let nz = z_el.dot(cyl.axis);
    let major = cyl.radius / nz.abs();
    let el_center = cyl.base + cyl.axis * t_center;
    let cyl_frame = Ax3::try_from_origin_z_x(cyl.base, cyl.axis, x_dir)
        .ok_or_else(|| unsupported("invalid cylinder frame"))?;
    let el_frame = Ax3::try_from_origin_z_x(el_center, z_el, x_el)
        .ok_or_else(|| unsupported("invalid ellipse frame"))?;
    let p_a = el_frame.to_world_point(major, 0.0, 0.0);
    let p_b = el_frame.to_world_point(-major, 0.0, 0.0);
    let z_end = if lower { 0.0 } else { cyl.height };
    let end_frame = Ax3::try_from_origin_z_x(cyl.base + cyl.axis * z_end, cyl.axis, x_dir)
        .ok_or_else(|| unsupported("invalid end cap frame"))?;
    let p_end_a = end_frame.to_world_point(cyl.radius, 0.0, 0.0);
    let v_end = s.add_vertex(p_end_a, eps);
    let v_a = s.add_vertex(p_a, eps);
    let v_b = s.add_vertex(p_b, eps);
    let circle_range = ParamRange::try_new(0.0, TAU)?;
    let e_end = s.add_edge(Edge {
        start: v_end,
        end: v_end,
        curve: Some(Arc::new(Circle3d::full(end_frame, cyl.radius)?)),
        range: circle_range,
        tolerance: eps,
        is_degenerated: false,
    });
    let e_seam = if lower {
        linear_edge(s, v_end, v_a, eps)?
    } else {
        linear_edge(s, v_a, v_end, eps)?
    };
    let r1 = ParamRange::try_new(0.0, PI)?;
    let r2 = ParamRange::try_new(PI, TAU)?;
    let e_el1 = s.add_edge(Edge {
        start: v_a,
        end: v_b,
        curve: Some(Arc::new(Ellipse3d::new(el_frame, major, cyl.radius, r1)?)),
        range: r1,
        tolerance: eps,
        is_degenerated: false,
    });
    let e_el2 = s.add_edge(Edge {
        start: v_b,
        end: v_a,
        curve: Some(Arc::new(Ellipse3d::new(el_frame, major, cyl.radius, r2)?)),
        range: r2,
        tolerance: eps,
        is_degenerated: false,
    });
    let (wall_edges, end_edge, end_orient, el_edges, el_orient) = if lower {
        (
            vec![
                Oriented::forward(e_end),
                Oriented::forward(e_seam),
                Oriented::reversed(e_el2),
                Oriented::reversed(e_el1),
                Oriented::reversed(e_seam),
            ],
            Oriented::reversed(e_end),
            Orientation::Forward,
            vec![Oriented::forward(e_el1), Oriented::forward(e_el2)],
            Orientation::Forward,
        )
    } else {
        (
            vec![
                Oriented::forward(e_el1),
                Oriented::forward(e_el2),
                Oriented::forward(e_seam),
                Oriented::reversed(e_end),
                Oriented::reversed(e_seam),
            ],
            Oriented::forward(e_end),
            Orientation::Forward,
            vec![Oriented::forward(e_el1), Oriented::forward(e_el2)],
            Orientation::Reversed,
        )
    };
    let t_a = (p_a - cyl.base).dot(cyl.axis.as_vec());
    let t_b = (p_b - cyl.base).dot(cyl.axis.as_vec());
    let (v_lo, v_hi) = if lower {
        (0.0, t_a.max(t_b))
    } else {
        (t_a.min(t_b), cyl.height)
    };
    let wall_uv = UvRange::new(circle_range, ParamRange::try_new(v_lo, v_hi)?);
    let wall_wire = s.add_wire(Wire::new(wall_edges, true));
    let wall = s.add_face(Face {
        surface: Arc::new(Cylinder::new(cyl_frame, cyl.radius, wall_uv)?),
        outer_wire: wall_wire,
        inner_wires: Vec::new(),
        orientation: Orientation::Forward,
        tolerance: eps,
    });
    let cap_uv = UvRange::new(
        ParamRange::try_new(-cyl.radius, cyl.radius)?,
        ParamRange::try_new(-cyl.radius, cyl.radius)?,
    );
    let end_cap_frame = if lower {
        Ax3::try_from_origin_z_x(end_frame.origin, -cyl.axis, x_dir).unwrap_or(end_frame)
    } else {
        end_frame
    };
    let end_wire = s.add_wire(Wire::new(vec![end_edge], true));
    let end_cap = s.add_face(Face {
        surface: Arc::new(Plane::new(end_cap_frame, cap_uv)),
        outer_wire: end_wire,
        inner_wires: Vec::new(),
        orientation: end_orient,
        tolerance: eps,
    });
    let el_uv = UvRange::new(
        ParamRange::try_new(-major, major)?,
        ParamRange::try_new(-cyl.radius, cyl.radius)?,
    );
    let el_wire = s.add_wire(Wire::new(el_edges, true));
    let el_cap = s.add_face(Face {
        surface: Arc::new(Plane::new(el_frame, el_uv)),
        outer_wire: el_wire,
        inner_wires: Vec::new(),
        orientation: el_orient,
        tolerance: eps,
    });
    let shell = s.add_shell(Shell::new(
        vec![
            Oriented::forward(wall),
            Oriented::forward(end_cap),
            Oriented::forward(el_cap),
        ],
        true,
    ));
    Ok(s.add_solid(Solid::new(shell, Vec::new())))
}

pub(super) fn apply(
    s: &mut BRepStore,
    a: SolidId,
    b: SolidId,
    op: BooleanOp,
    tol: Tolerance,
) -> KernelResult<Option<Vec<SolidId>>> {
    if !matches!(op, BooleanOp::Cut | BooleanOp::Common) {
        return Ok(None);
    }
    let eps = tol.confusion;
    let (cyl, poly_id, cyl_is_a) = match (read_cylinder(s, a, eps)?, read_cylinder(s, b, eps)?) {
        (Some(c), None) => (c, b, true),
        (None, Some(c)) => (c, a, false),
        _ => return Ok(None),
    };
    if !cyl_is_a && op == BooleanOp::Cut {
        return Ok(None);
    }
    let planes = match extract_convex_planes(s, poly_id, eps) {
        Some(p) => p,
        None => return Ok(None),
    };
    // Identify the unique oblique face plane of the convex solid crossing the cylinder axis.
    let mut hits = Vec::new();
    for (idx, &(n, d)) in planes.iter().enumerate() {
        let nz = n.dot(cyl.axis);
        let nr = n.as_vec() - cyl.axis.as_vec() * nz;
        let sin_tilt = nr.norm();
        if nz.abs() <= 1e-6 || sin_tilt <= 1e-6 {
            continue;
        }
        let t_c = (d - n.as_vec().dot(cyl.base - Point3::ORIGIN)) / nz;
        let span = cyl.radius * sin_tilt / nz.abs();
        let t_min = t_c - span;
        let t_max = t_c + span;
        if t_min > eps && t_max < cyl.height - eps {
            // Confirm sample points around the ellipse lie on the inside of all other planes.
            let x_dir = match Dir3::try_from_vec(nr) {
                Some(v) => v,
                None => continue,
            };
            let y_dir = match Dir3::try_from_vec(cyl.axis.cross(x_dir)) {
                Some(v) => v,
                None => continue,
            };
            let inside_others = (0..8).all(|k| {
                let th = TAU * k as f64 / 8.0;
                let (st, ct) = th.sin_cos();
                let t = t_c - (sin_tilt / nz) * cyl.radius * ct;
                let pt =
                    cyl.base + cyl.axis * t + x_dir * (cyl.radius * ct) + y_dir * (cyl.radius * st);
                planes.iter().enumerate().all(|(j, &(on, od))| {
                    j == idx || on.as_vec().dot(pt - Point3::ORIGIN) <= od + eps * 16.0
                })
            });
            let end_t = if nz > 0.0 { 0.0 } else { cyl.height };
            let end_ok = (0..8).all(|k| {
                let th = TAU * k as f64 / 8.0;
                let (st, ct) = th.sin_cos();
                let pt = cyl.base
                    + cyl.axis * end_t
                    + x_dir * (cyl.radius * ct)
                    + y_dir * (cyl.radius * st);
                planes.iter().enumerate().all(|(j, &(on, od))| {
                    j == idx || on.as_vec().dot(pt - Point3::ORIGIN) <= od + eps * 16.0
                })
            });
            if inside_others && end_ok {
                hits.push((n, d, t_c, nz, x_dir, sin_tilt));
            }
        }
    }
    let [(n, _d, t_c, nz, x_dir, sin_tilt)] = hits.as_slice() else {
        return Ok(None);
    };
    let z_el = if *nz > 0.0 { *n } else { -*n };
    let el_center = cyl.base + cyl.axis * *t_c;
    let p_a = el_center + *x_dir * cyl.radius - cyl.axis * (*sin_tilt / *nz * cyl.radius);
    let x_el = Dir3::try_from_vec(p_a - el_center)
        .ok_or_else(|| unsupported("degenerate ellipse major axis"))?;
    let keep_lower = match op {
        BooleanOp::Common => *nz > 0.0,
        BooleanOp::Cut => *nz < 0.0,
        BooleanOp::Fuse => return Ok(None),
    };
    let spec = CutPlaneSpec {
        x_dir: *x_dir,
        t_center: *t_c,
        z_el,
        x_el,
        lower: keep_lower,
    };
    let solid = build_half(s, &cyl, spec, eps)?;
    Ok(Some(vec![solid]))
}
