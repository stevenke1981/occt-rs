//! Exact union of an axis-aligned rectangular box with one coaxial cylindrical
//! boss protruding from its top and/or bottom face (fully contained in XY).
use occt_core::{KernelError, KernelResult, ParamRange, UvRange};
use occt_geom::{Circle3d, Cylinder, Plane};
use occt_math::{Ax3, BBox3, Dir3, Point3};
use occt_topo::{BRepStore, Edge, Face, Orientation, Oriented, Shell, Solid, SolidId, Wire};
use std::f64::consts::TAU;
use std::sync::Arc;

use super::super::blind::{linear_edge, plane_face};

#[derive(Clone, Copy)]
pub(super) struct BossCenter {
    pub(super) x: f64,
    pub(super) y: f64,
    pub(super) r: f64,
}

fn boss_side(
    store: &mut BRepStore,
    center: BossCenter,
    z_base: f64,
    z_cap: f64,
    tol: f64,
    cap_at_top: bool,
) -> KernelResult<(Oriented<Face>, Oriented<Face>, occt_topo::EdgeId)> {
    let BossCenter { x: cx, y: cy, r } = center;
    let circle_range = ParamRange::try_new(0.0, TAU)?;
    let base_frame = Ax3 {
        origin: Point3::new(cx, cy, z_base),
        ..Ax3::STANDARD
    };
    let cap_frame = Ax3 {
        origin: Point3::new(cx, cy, z_cap),
        ..Ax3::STANDARD
    };
    let v_base = store.add_vertex(base_frame.to_world_point(r, 0.0, 0.0), tol);
    let v_cap = store.add_vertex(cap_frame.to_world_point(r, 0.0, 0.0), tol);
    let e_base = store.add_edge(Edge {
        start: v_base,
        end: v_base,
        curve: Some(Arc::new(Circle3d::full(base_frame, r)?)),
        range: circle_range,
        tolerance: tol,
        is_degenerated: false,
    });
    let e_cap = store.add_edge(Edge {
        start: v_cap,
        end: v_cap,
        curve: Some(Arc::new(Circle3d::full(cap_frame, r)?)),
        range: circle_range,
        tolerance: tol,
        is_degenerated: false,
    });
    let e_seam = linear_edge(store, v_base, v_cap, tol)?;
    let wall_wire = store.add_wire(Wire::new(
        vec![
            Oriented::forward(e_base),
            Oriented::forward(e_seam),
            Oriented::reversed(e_cap),
            Oriented::reversed(e_seam),
        ],
        true,
    ));
    let wall_surf = Cylinder::new(
        base_frame,
        r,
        UvRange::new(circle_range, ParamRange::try_new(0.0, z_cap - z_base)?),
    )?;
    let wall_face = store.add_face(Face {
        surface: Arc::new(wall_surf),
        outer_wire: wall_wire,
        inner_wires: Vec::new(),
        orientation: Orientation::Forward,
        tolerance: tol,
    });

    let cap_uv = UvRange::new(ParamRange::try_new(-r, r)?, ParamRange::try_new(-r, r)?);
    let (cap_face, embedded) = if cap_at_top {
        let wire = store.add_wire(Wire::new(vec![Oriented::forward(e_cap)], true));
        let face = store.add_face(Face {
            surface: Arc::new(Plane::new(cap_frame, cap_uv)),
            outer_wire: wire,
            inner_wires: Vec::new(),
            orientation: Orientation::Forward,
            tolerance: tol,
        });
        (Oriented::forward(face), e_base)
    } else {
        let frame = Ax3::try_from_origin_z_x(base_frame.origin, Dir3::NEG_Z, Dir3::X).ok_or(
            KernelError::DegenerateGeometry {
                context: "exact::boss(cap)",
            },
        )?;
        let wire = store.add_wire(Wire::new(vec![Oriented::reversed(e_base)], true));
        let face = store.add_face(Face {
            surface: Arc::new(Plane::new(frame, cap_uv)),
            outer_wire: wire,
            inner_wires: Vec::new(),
            orientation: Orientation::Forward,
            tolerance: tol,
        });
        (Oriented::forward(face), e_cap)
    };
    Ok((Oriented::forward(wall_face), cap_face, embedded))
}

/// Builds `bb` fused with up to two cylindrical bosses protruding above
/// `bb.max.z` (`top_cap = Some(z)`) and/or below `bb.min.z` (`bottom_cap = Some(z)`).
pub(super) fn build_boss_box(
    store: &mut BRepStore,
    bb: BBox3,
    center: BossCenter,
    top_cap: Option<f64>,
    bottom_cap: Option<f64>,
    tol: f64,
) -> KernelResult<SolidId> {
    let (x0, y0, z0) = (bb.min.x, bb.min.y, bb.min.z);
    let (dx, dy, dz) = (bb.max.x - x0, bb.max.y - y0, bb.max.z - z0);
    let z1 = bb.max.z;
    let pts = [
        Point3::new(x0, y0, z0),
        Point3::new(x0 + dx, y0, z0),
        Point3::new(x0 + dx, y0 + dy, z0),
        Point3::new(x0, y0 + dy, z0),
        Point3::new(x0, y0, z1),
        Point3::new(x0 + dx, y0, z1),
        Point3::new(x0 + dx, y0 + dy, z1),
        Point3::new(x0, y0 + dy, z1),
    ];
    let v: Vec<_> = pts.iter().map(|&p| store.add_vertex(p, tol)).collect();
    let e01 = linear_edge(store, v[0], v[1], tol)?;
    let e12 = linear_edge(store, v[1], v[2], tol)?;
    let e23 = linear_edge(store, v[2], v[3], tol)?;
    let e30 = linear_edge(store, v[3], v[0], tol)?;
    let e45 = linear_edge(store, v[4], v[5], tol)?;
    let e56 = linear_edge(store, v[5], v[6], tol)?;
    let e67 = linear_edge(store, v[6], v[7], tol)?;
    let e74 = linear_edge(store, v[7], v[4], tol)?;
    let e04 = linear_edge(store, v[0], v[4], tol)?;
    let e15 = linear_edge(store, v[1], v[5], tol)?;
    let e26 = linear_edge(store, v[2], v[6], tol)?;
    let e37 = linear_edge(store, v[3], v[7], tol)?;

    let mut faces = Vec::new();
    let mut bot_inners = Vec::new();
    let mut top_inners = Vec::new();

    if let Some(z_top) = top_cap {
        let (wall, cap, e_base) = boss_side(store, center, z1, z_top, tol, true)?;
        faces.push(wall);
        faces.push(cap);
        top_inners.push(store.add_wire(Wire::new(vec![Oriented::reversed(e_base)], true)));
    }
    if let Some(z_bot) = bottom_cap {
        let (wall, cap, e_top) = boss_side(store, center, z_bot, z0, tol, false)?;
        faces.push(wall);
        faces.push(cap);
        bot_inners.push(store.add_wire(Wire::new(vec![Oriented::forward(e_top)], true)));
    }

    faces.push(plane_face(
        store,
        pts[0],
        Dir3::Y,
        Dir3::NEG_Z,
        dy,
        dx,
        vec![
            Oriented::reversed(e30),
            Oriented::reversed(e23),
            Oriented::reversed(e12),
            Oriented::reversed(e01),
        ],
        bot_inners,
        tol,
    )?);
    faces.push(plane_face(
        store,
        pts[4],
        Dir3::X,
        Dir3::Z,
        dx,
        dy,
        vec![
            Oriented::forward(e45),
            Oriented::forward(e56),
            Oriented::forward(e67),
            Oriented::forward(e74),
        ],
        top_inners,
        tol,
    )?);
    faces.push(plane_face(
        store,
        pts[0],
        Dir3::X,
        Dir3::NEG_Y,
        dx,
        dz,
        vec![
            Oriented::forward(e01),
            Oriented::forward(e15),
            Oriented::reversed(e45),
            Oriented::reversed(e04),
        ],
        Vec::new(),
        tol,
    )?);
    faces.push(plane_face(
        store,
        pts[2],
        Dir3::NEG_X,
        Dir3::Y,
        dx,
        dz,
        vec![
            Oriented::forward(e23),
            Oriented::forward(e37),
            Oriented::reversed(e67),
            Oriented::reversed(e26),
        ],
        Vec::new(),
        tol,
    )?);
    faces.push(plane_face(
        store,
        pts[1],
        Dir3::Y,
        Dir3::X,
        dy,
        dz,
        vec![
            Oriented::forward(e12),
            Oriented::forward(e26),
            Oriented::reversed(e56),
            Oriented::reversed(e15),
        ],
        Vec::new(),
        tol,
    )?);
    faces.push(plane_face(
        store,
        pts[3],
        Dir3::NEG_Y,
        Dir3::NEG_X,
        dy,
        dz,
        vec![
            Oriented::forward(e30),
            Oriented::forward(e04),
            Oriented::reversed(e74),
            Oriented::reversed(e37),
        ],
        Vec::new(),
        tol,
    )?);

    let shell = store.add_shell(Shell::new(faces, true));
    Ok(store.add_solid(Solid::new(shell, Vec::new())))
}
