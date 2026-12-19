//! Common CNC / sheet-metal B-Rep builders: `MakeSlotPlate` (plate with stadium oblong slot),
//! `MakeAngleBracket` (extruded L-bracket), and `MakeCounterboreWasher` (stepped bore via `MakeRevol`).

use std::f64::consts::FRAC_PI_2;
use std::sync::Arc;

use occt_core::{KernelError, KernelResult, ParamRange, UvRange};
use occt_geom::{Circle3d, Cylinder, Plane};
use occt_math::{Ax3, Dir3, Point3, Tolerance, Vec3};
use occt_topo::{BRepStore, Edge, Face, Orientation, Oriented, Shell, Solid, SolidId, Wire};

use crate::{MakePrism, MakeRevol, make_linear_edge};

/// Extruded L-section angle bracket along the Y axis of width `width`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MakeAngleBracket {
    pub width: f64,
    pub leg_x: f64,
    pub leg_z: f64,
    pub thickness: f64,
}

impl MakeAngleBracket {
    #[must_use]
    pub const fn new(width: f64, leg_x: f64, leg_z: f64, thickness: f64) -> Self {
        Self {
            width,
            leg_x,
            leg_z,
            thickness,
        }
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SolidId> {
        let ok = self.width.is_finite()
            && self.leg_x.is_finite()
            && self.leg_z.is_finite()
            && self.thickness.is_finite()
            && self.width > 0.0
            && self.thickness > 0.0
            && self.leg_x > self.thickness
            && self.leg_z > self.thickness;
        if !ok {
            return Err(KernelError::InvalidParameter {
                context: "MakeAngleBracket::build",
                detail: "require width, thickness > 0 and legs > thickness".to_owned(),
            });
        }
        let (lx, lz, t) = (self.leg_x, self.leg_z, self.thickness);
        let poly = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(lx, 0.0, 0.0),
            Point3::new(lx, 0.0, t),
            Point3::new(t, 0.0, t),
            Point3::new(t, 0.0, lz),
            Point3::new(0.0, 0.0, lz),
        ];
        MakePrism::extrude_polygon(&poly, Vec3::new(0.0, self.width, 0.0)).build(store)
    }
}

/// Exact analytic counterbored cylindrical washer / collar built via [`MakeRevol`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MakeCounterboreWasher {
    pub frame: Ax3,
    pub outer_radius: f64,
    pub through_radius: f64,
    pub cbore_radius: f64,
    pub height: f64,
    pub cbore_depth: f64,
}

impl MakeCounterboreWasher {
    #[must_use]
    pub const fn new(
        frame: Ax3,
        outer_radius: f64,
        through_radius: f64,
        cbore_radius: f64,
        height: f64,
        cbore_depth: f64,
    ) -> Self {
        Self {
            frame,
            outer_radius,
            through_radius,
            cbore_radius,
            height,
            cbore_depth,
        }
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SolidId> {
        let ok = self.outer_radius.is_finite()
            && self.through_radius.is_finite()
            && self.cbore_radius.is_finite()
            && self.height.is_finite()
            && self.cbore_depth.is_finite()
            && self.through_radius > 0.0
            && self.cbore_radius > self.through_radius
            && self.outer_radius > self.cbore_radius
            && self.cbore_depth > 0.0
            && self.height > self.cbore_depth;
        if !ok {
            return Err(KernelError::InvalidParameter {
                context: "MakeCounterboreWasher::build",
                detail: "require 0 < r_through < r_cbore < r_out and 0 < cbore_depth < height"
                    .to_owned(),
            });
        }
        let z_step = self.height - self.cbore_depth;
        let profile = [
            [self.through_radius, 0.0],
            [self.outer_radius, 0.0],
            [self.outer_radius, self.height],
            [self.cbore_radius, self.height],
            [self.cbore_radius, z_step],
            [self.through_radius, z_step],
        ];
        MakeRevol::new(self.frame, &profile).build(store)
    }
}

/// Exact analytic rectangular plate centered at `(dx/2, dy/2)` with an oblong stadium slot
/// through-hole (`2` planar slot sides + `2` semicircular `Cylinder` ends + `4` outer walls + `2` caps).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MakeSlotPlate {
    pub dx: f64,
    pub dy: f64,
    pub dz: f64,
    pub slot_length: f64,
    pub slot_width: f64,
}

impl MakeSlotPlate {
    #[must_use]
    pub const fn new(dx: f64, dy: f64, dz: f64, slot_length: f64, slot_width: f64) -> Self {
        Self {
            dx,
            dy,
            dz,
            slot_length,
            slot_width,
        }
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SolidId> {
        let ok = self.dx.is_finite()
            && self.dy.is_finite()
            && self.dz.is_finite()
            && self.slot_length.is_finite()
            && self.slot_width.is_finite()
            && self.dx > 0.0
            && self.dy > 0.0
            && self.dz > 0.0
            && self.slot_width > 0.0
            && self.slot_length > self.slot_width
            && self.slot_length < self.dx
            && self.slot_width < self.dy;
        if !ok {
            return Err(KernelError::InvalidParameter {
                context: "MakeSlotPlate::build",
                detail: "require 0 < slot_width < slot_length < dx and slot_width < dy".to_owned(),
            });
        }
        let tol = Tolerance::STANDARD.confusion;
        let (dx, dy, dz) = (self.dx, self.dy, self.dz);
        let (cx, cy) = (0.5 * dx, 0.5 * dy);
        let r = 0.5 * self.slot_width;
        let half_s = 0.5 * (self.slot_length - self.slot_width);

        // Outer box vertices & edges.
        let ob_pts = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(dx, 0.0, 0.0),
            Point3::new(dx, dy, 0.0),
            Point3::new(0.0, dy, 0.0),
        ];
        let ob_v: Vec<_> = ob_pts.iter().map(|&p| store.add_vertex(p, tol)).collect();
        let ot_v: Vec<_> = ob_pts
            .iter()
            .map(|&p| store.add_vertex(Point3::new(p.x, p.y, dz), tol))
            .collect();
        let mut ob_e = Vec::with_capacity(4);
        let mut ot_e = Vec::with_capacity(4);
        let mut ov_e = Vec::with_capacity(4);
        for k in 0..4 {
            let kn = (k + 1) % 4;
            ob_e.push(make_linear_edge(store, ob_v[k], ob_v[kn], tol)?);
            ot_e.push(make_linear_edge(store, ot_v[k], ot_v[kn], tol)?);
            ov_e.push(make_linear_edge(store, ob_v[k], ot_v[k], tol)?);
        }

        let mut faces = Vec::with_capacity(10);
        for k in 0..4 {
            let kn = (k + 1) % 4;
            let pa = ob_pts[k];
            let pb = ob_pts[kn];
            let ev = pb - pa;
            let x_dir = Dir3::try_from_vec(ev).ok_or(KernelError::DegenerateGeometry {
                context: "MakeSlotPlate(outer wall x)",
            })?;
            let out_n = Dir3::try_from_vec(ev.cross(Vec3::Z * dz)).ok_or(
                KernelError::DegenerateGeometry {
                    context: "MakeSlotPlate(outer wall n)",
                },
            )?;
            let frame = Ax3::try_from_origin_z_x(pa, out_n, x_dir).ok_or(
                KernelError::DegenerateGeometry {
                    context: "MakeSlotPlate(outer wall frame)",
                },
            )?;
            let uv = UvRange::new(
                ParamRange::try_new(0.0, ev.norm())?,
                ParamRange::try_new(0.0, dz)?,
            );
            let w = store.add_wire(Wire::new(
                vec![
                    Oriented::forward(ob_e[k]),
                    Oriented::forward(ov_e[kn]),
                    Oriented::reversed(ot_e[k]),
                    Oriented::reversed(ov_e[k]),
                ],
                true,
            ));
            faces.push(Oriented::forward(store.add_face(Face {
                surface: Arc::new(Plane::new(frame, uv)),
                outer_wire: w,
                inner_wires: Vec::new(),
                orientation: Orientation::Forward,
                tolerance: tol,
            })));
        }

        // Inner stadium slot loop (CCW around slot center).
        let sp = [
            Point3::new(cx - half_s, cy - r, 0.0),
            Point3::new(cx + half_s, cy - r, 0.0),
            Point3::new(cx + half_s, cy + r, 0.0),
            Point3::new(cx - half_s, cy + r, 0.0),
        ];
        let sb_v: Vec<_> = sp.iter().map(|&p| store.add_vertex(p, tol)).collect();
        let st_v: Vec<_> = sp
            .iter()
            .map(|&p| store.add_vertex(Point3::new(p.x, p.y, dz), tol))
            .collect();
        let sv_e: Vec<_> = (0..4)
            .map(|k| make_linear_edge(store, sb_v[k], st_v[k], tol))
            .collect::<KernelResult<_>>()?;

        let mut sb_e = Vec::with_capacity(4);
        let mut st_e = Vec::with_capacity(4);

        // Segment 0: straight bottom (0 -> 1)
        let e0b = make_linear_edge(store, sb_v[0], sb_v[1], tol)?;
        let e0t = make_linear_edge(store, st_v[0], st_v[1], tol)?;
        sb_e.push(e0b);
        st_e.push(e0t);
        faces.push(Oriented::forward(make_reversed_planar_wall(
            store, sp[0], sp[1], dz, e0b, e0t, sv_e[0], sv_e[1], tol,
        )?));

        // Segment 1: right semicircle centered at (cx + half_s, cy), angle [-pi/2, +pi/2]
        let (e1b, e1t, f1) = make_reversed_arc_wall(
            store,
            cx + half_s,
            cy,
            dz,
            r,
            -FRAC_PI_2,
            FRAC_PI_2,
            sb_v[1],
            sb_v[2],
            st_v[1],
            st_v[2],
            sv_e[1],
            sv_e[2],
            tol,
        )?;
        sb_e.push(e1b);
        st_e.push(e1t);
        faces.push(Oriented::forward(f1));

        // Segment 2: straight top (2 -> 3)
        let e2b = make_linear_edge(store, sb_v[2], sb_v[3], tol)?;
        let e2t = make_linear_edge(store, st_v[2], st_v[3], tol)?;
        sb_e.push(e2b);
        st_e.push(e2t);
        faces.push(Oriented::forward(make_reversed_planar_wall(
            store, sp[2], sp[3], dz, e2b, e2t, sv_e[2], sv_e[3], tol,
        )?));

        // Segment 3: left semicircle centered at (cx - half_s, cy), angle [+pi/2, 3*pi/2]
        let (e3b, e3t, f3) = make_reversed_arc_wall(
            store,
            cx - half_s,
            cy,
            dz,
            r,
            FRAC_PI_2,
            3.0 * FRAC_PI_2,
            sb_v[3],
            sb_v[0],
            st_v[3],
            st_v[0],
            sv_e[3],
            sv_e[0],
            tol,
        )?;
        sb_e.push(e3b);
        st_e.push(e3t);
        faces.push(Oriented::forward(f3));

        // Caps with inner slot loop.
        let cap_uv = UvRange::new(ParamRange::try_new(0.0, dx)?, ParamRange::try_new(0.0, dy)?);
        let bot_outer = store.add_wire(Wire::new(
            ob_e.iter().rev().map(|&e| Oriented::reversed(e)).collect(),
            true,
        ));
        let bot_inner = store.add_wire(Wire::new(
            sb_e.iter().rev().map(|&e| Oriented::reversed(e)).collect(),
            true,
        ));
        let f_bot = store.add_face(Face {
            surface: Arc::new(Plane::new(
                Ax3::from_origin_and_z(Point3::ORIGIN, Dir3::NEG_Z),
                cap_uv,
            )),
            outer_wire: bot_outer,
            inner_wires: vec![bot_inner],
            orientation: Orientation::Forward,
            tolerance: tol,
        });
        let top_outer = store.add_wire(Wire::new(
            ot_e.iter().map(|&e| Oriented::forward(e)).collect(),
            true,
        ));
        let top_inner = store.add_wire(Wire::new(
            st_e.iter().map(|&e| Oriented::forward(e)).collect(),
            true,
        ));
        let f_top = store.add_face(Face {
            surface: Arc::new(Plane::new(
                Ax3::from_origin_and_z(Point3::new(0.0, 0.0, dz), Dir3::Z),
                cap_uv,
            )),
            outer_wire: top_outer,
            inner_wires: vec![top_inner],
            orientation: Orientation::Forward,
            tolerance: tol,
        });
        faces.push(Oriented::forward(f_bot));
        faces.push(Oriented::forward(f_top));

        let shell = store.add_shell(Shell::new(faces, true));
        Ok(store.add_solid(Solid::new(shell, Vec::new())))
    }
}

#[allow(clippy::too_many_arguments)]
fn make_reversed_planar_wall(
    store: &mut BRepStore,
    pa: Point3,
    pb: Point3,
    dz: f64,
    eb: occt_topo::EdgeId,
    et: occt_topo::EdgeId,
    vs: occt_topo::EdgeId,
    ve: occt_topo::EdgeId,
    tol: f64,
) -> KernelResult<occt_topo::FaceId> {
    let ev = pb - pa;
    let x_dir = Dir3::try_from_vec(ev).ok_or(KernelError::DegenerateGeometry {
        context: "MakeSlotPlate(slot wall x)",
    })?;
    let out_n =
        Dir3::try_from_vec(ev.cross(Vec3::Z * dz)).ok_or(KernelError::DegenerateGeometry {
            context: "MakeSlotPlate(slot wall n)",
        })?;
    let frame =
        Ax3::try_from_origin_z_x(pa, out_n, x_dir).ok_or(KernelError::DegenerateGeometry {
            context: "MakeSlotPlate(slot wall frame)",
        })?;
    let uv = UvRange::new(
        ParamRange::try_new(0.0, ev.norm())?,
        ParamRange::try_new(0.0, dz)?,
    );
    // Reversed face => effective eb Forward, et Reversed (matching bot Rev / top Fwd caps).
    let w = store.add_wire(Wire::new(
        vec![
            Oriented::reversed(eb),
            Oriented::forward(vs),
            Oriented::forward(et),
            Oriented::reversed(ve),
        ],
        true,
    ));
    Ok(store.add_face(Face {
        surface: Arc::new(Plane::new(frame, uv)),
        outer_wire: w,
        inner_wires: Vec::new(),
        orientation: Orientation::Reversed,
        tolerance: tol,
    }))
}

#[allow(clippy::too_many_arguments)]
fn make_reversed_arc_wall(
    store: &mut BRepStore,
    cx: f64,
    cy: f64,
    dz: f64,
    radius: f64,
    a0: f64,
    a1: f64,
    vb_s: occt_topo::VertexId,
    vb_e: occt_topo::VertexId,
    vt_s: occt_topo::VertexId,
    vt_e: occt_topo::VertexId,
    vs: occt_topo::EdgeId,
    ve: occt_topo::EdgeId,
    tol: f64,
) -> KernelResult<(occt_topo::EdgeId, occt_topo::EdgeId, occt_topo::FaceId)> {
    let f_bot = Ax3 {
        origin: Point3::new(cx, cy, 0.0),
        x_dir: Dir3::X,
        y_dir: Dir3::Y,
        z_dir: Dir3::Z,
    };
    let f_top = Ax3 {
        origin: Point3::new(cx, cy, dz),
        x_dir: Dir3::X,
        y_dir: Dir3::Y,
        z_dir: Dir3::Z,
    };
    let range = ParamRange::try_new(a0, a1)?;
    let eb = store.add_edge(Edge {
        start: vb_s,
        end: vb_e,
        curve: Some(Arc::new(Circle3d::new(f_bot, radius, range)?)),
        range,
        tolerance: tol,
        is_degenerated: false,
    });
    let et = store.add_edge(Edge {
        start: vt_s,
        end: vt_e,
        curve: Some(Arc::new(Circle3d::new(f_top, radius, range)?)),
        range,
        tolerance: tol,
        is_degenerated: false,
    });
    let w = store.add_wire(Wire::new(
        vec![
            Oriented::reversed(eb),
            Oriented::forward(vs),
            Oriented::forward(et),
            Oriented::reversed(ve),
        ],
        true,
    ));
    let uv = UvRange::new(range, ParamRange::try_new(0.0, dz)?);
    let fid = store.add_face(Face {
        surface: Arc::new(Cylinder::new(f_bot, radius, uv)?),
        outer_wire: w,
        inner_wires: Vec::new(),
        orientation: Orientation::Reversed,
        tolerance: tol,
    });
    Ok((eb, et, fid))
}
