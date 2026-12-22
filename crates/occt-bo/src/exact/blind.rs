//! Exact analytic rectangular box with a single circular blind hole entering from `+Z` or `-Z`.
use occt_core::{KernelError, KernelResult, ParamRange, UvRange};
use occt_geom::{Circle3d, Cylinder, Line3d, Plane};
use occt_math::{Ax3, BBox3, Dir3, Point3};
use occt_topo::{
    BRepStore, Edge, Face, Orientation, Oriented, Shell, Solid, SolidId, VertexId, Wire,
};
use std::f64::consts::TAU;
use std::sync::Arc;

pub(super) fn linear_edge(
    store: &mut BRepStore,
    a: VertexId,
    b: VertexId,
    tol: f64,
) -> KernelResult<occt_topo::EdgeId> {
    let pa = store.vertex(a)?.point;
    let pb = store.vertex(b)?.point;
    let line = Line3d::from_points(pa, pb)?;
    let len = pa.distance(pb);
    Ok(store.add_edge(Edge {
        start: a,
        end: b,
        curve: Some(Arc::new(line)),
        range: ParamRange::try_new(0.0, len)?,
        tolerance: tol,
        is_degenerated: false,
    }))
}

#[allow(clippy::too_many_arguments)]
pub(super) fn plane_face(
    store: &mut BRepStore,
    origin: Point3,
    x_dir: Dir3,
    z_dir: Dir3,
    u_len: f64,
    v_len: f64,
    outer_edges: Vec<Oriented<Edge>>,
    inner_wires: Vec<occt_topo::WireId>,
    tol: f64,
) -> KernelResult<Oriented<Face>> {
    let frame =
        Ax3::try_from_origin_z_x(origin, z_dir, x_dir).ok_or(KernelError::DegenerateGeometry {
            context: "exact::blind_hole_box(plane)",
        })?;
    let uv = UvRange::new(
        ParamRange::try_new(0.0, u_len)?,
        ParamRange::try_new(0.0, v_len)?,
    );
    let outer_wire = store.add_wire(Wire::new(outer_edges, true));
    let fid = store.add_face(Face {
        surface: Arc::new(Plane::new(frame, uv)),
        outer_wire,
        inner_wires,
        orientation: Orientation::Forward,
        tolerance: tol,
    });
    Ok(Oriented::forward(fid))
}

#[derive(Clone, Copy)]
pub(super) struct BlindHoleSpec {
    pub(super) cx: f64,
    pub(super) cy: f64,
    pub(super) radius: f64,
    pub(super) z_floor: f64,
    pub(super) from_top: bool,
}

/// Builds an axis-aligned rectangular box `bb` with a circular blind bore entering from `+Z`
/// down to `spec.z_floor` (`spec.from_top = true`) or from `-Z` up to `spec.z_floor`.
pub(super) fn build_blind_hole_box(
    store: &mut BRepStore,
    bb: BBox3,
    spec: BlindHoleSpec,
    tol: f64,
) -> KernelResult<SolidId> {
    let BlindHoleSpec {
        cx,
        cy,
        radius: r,
        z_floor,
        from_top,
    } = spec;
    let (x0, y0, z0) = (bb.min.x, bb.min.y, bb.min.z);
    let (dx, dy, dz) = (bb.max.x - x0, bb.max.y - y0, bb.max.z - z0);
    let pts = [
        Point3::new(x0, y0, z0),
        Point3::new(x0 + dx, y0, z0),
        Point3::new(x0 + dx, y0 + dy, z0),
        Point3::new(x0, y0 + dy, z0),
        Point3::new(x0, y0, z0 + dz),
        Point3::new(x0 + dx, y0, z0 + dz),
        Point3::new(x0 + dx, y0 + dy, z0 + dz),
        Point3::new(x0, y0 + dy, z0 + dz),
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

    let (z_lo, z_hi) = if from_top {
        (z_floor, bb.max.z)
    } else {
        (bb.min.z, z_floor)
    };
    let circle_range = ParamRange::try_new(0.0, TAU)?;
    let lo_frame = Ax3 {
        origin: Point3::new(cx, cy, z_lo),
        ..Ax3::STANDARD
    };
    let hi_frame = Ax3 {
        origin: Point3::new(cx, cy, z_hi),
        ..Ax3::STANDARD
    };
    let v_lo = store.add_vertex(lo_frame.to_world_point(r, 0.0, 0.0), tol);
    let v_hi = store.add_vertex(hi_frame.to_world_point(r, 0.0, 0.0), tol);
    let e_lo = store.add_edge(Edge {
        start: v_lo,
        end: v_lo,
        curve: Some(Arc::new(Circle3d::full(lo_frame, r)?)),
        range: circle_range,
        tolerance: tol,
        is_degenerated: false,
    });
    let e_hi = store.add_edge(Edge {
        start: v_hi,
        end: v_hi,
        curve: Some(Arc::new(Circle3d::full(hi_frame, r)?)),
        range: circle_range,
        tolerance: tol,
        is_degenerated: false,
    });
    let e_seam = linear_edge(store, v_lo, v_hi, tol)?;

    // Inward cylindrical wall (face orientation Reversed -> effective e_lo Rev, e_hi Fwd).
    let wall_wire = store.add_wire(Wire::new(
        vec![
            Oriented::forward(e_lo),
            Oriented::forward(e_seam),
            Oriented::reversed(e_hi),
            Oriented::reversed(e_seam),
        ],
        true,
    ));
    let wall_surf = Cylinder::new(
        lo_frame,
        r,
        UvRange::new(circle_range, ParamRange::try_new(0.0, z_hi - z_lo)?),
    )?;
    let wall_face = store.add_face(Face {
        surface: Arc::new(wall_surf),
        outer_wire: wall_wire,
        inner_wires: Vec::new(),
        orientation: Orientation::Reversed,
        tolerance: tol,
    });

    // Blind hole disk cap (normal points into the cavity) & inner wire on the entry box face.
    let disk_uv = UvRange::new(ParamRange::try_new(-r, r)?, ParamRange::try_new(-r, r)?);
    let (bot_inners, top_inners, disk_face) = if from_top {
        let disk_wire = store.add_wire(Wire::new(vec![Oriented::forward(e_lo)], true));
        let disk = store.add_face(Face {
            surface: Arc::new(Plane::new(lo_frame, disk_uv)),
            outer_wire: disk_wire,
            inner_wires: Vec::new(),
            orientation: Orientation::Forward,
            tolerance: tol,
        });
        let top_inner = store.add_wire(Wire::new(vec![Oriented::reversed(e_hi)], true));
        (Vec::new(), vec![top_inner], Oriented::forward(disk))
    } else {
        let disk_frame = Ax3::try_from_origin_z_x(hi_frame.origin, Dir3::NEG_Z, Dir3::X).ok_or(
            KernelError::DegenerateGeometry {
                context: "exact::blind_hole_box(disk)",
            },
        )?;
        let disk_wire = store.add_wire(Wire::new(vec![Oriented::reversed(e_hi)], true));
        let disk = store.add_face(Face {
            surface: Arc::new(Plane::new(disk_frame, disk_uv)),
            outer_wire: disk_wire,
            inner_wires: Vec::new(),
            orientation: Orientation::Forward,
            tolerance: tol,
        });
        let bot_inner = store.add_wire(Wire::new(vec![Oriented::forward(e_lo)], true));
        (vec![bot_inner], Vec::new(), Oriented::forward(disk))
    };

    let faces = vec![
        Oriented::forward(wall_face),
        disk_face,
        plane_face(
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
        )?,
        plane_face(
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
        )?,
        plane_face(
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
        )?,
        plane_face(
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
        )?,
        plane_face(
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
        )?,
        plane_face(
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
        )?,
    ];
    let shell = store.add_shell(Shell::new(faces, true));
    Ok(store.add_solid(Solid::new(shell, Vec::new())))
}
