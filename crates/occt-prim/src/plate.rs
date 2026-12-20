//! Exact analytic plate with cylindrical through-holes (`BRepAlgoAPI_Cut` analytic fast-path)
//! and 2D corner-filleted/chamfered extruded prisms (`BRepFilletAPI_MakeFillet2d`).

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use occt_core::{KernelError, KernelResult, ParamRange, UvRange};
use occt_geom::{Circle3d, Cylinder, Plane};
use occt_math::{Ax3, Dir3, Point3, Tolerance};
use occt_topo::{BRepStore, Edge, Face, Orientation, Oriented, Shell, Solid, SolidId, Wire};

use crate::make_linear_edge;

/// Specification of a single axial circular through-hole in a rectangular plate.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AxialHole {
    pub cx: f64,
    pub cy: f64,
    pub radius: f64,
}

/// Exact analytic rectangular plate with zero or more circular through-holes (`Plane` + `Cylinder` faces).
#[derive(Debug, Clone)]
pub struct MakePlateWithHoles {
    pub origin: Point3,
    pub dx: f64,
    pub dy: f64,
    pub dz: f64,
    pub holes: Vec<AxialHole>,
}

impl MakePlateWithHoles {
    #[must_use]
    pub fn new(origin: Point3, dx: f64, dy: f64, dz: f64, holes: Vec<AxialHole>) -> Self {
        Self {
            origin,
            dx,
            dy,
            dz,
            holes,
        }
    }

    /// Generates an axis-aligned rectangular mounting plate with a symmetric 4-corner bolt pattern.
    #[must_use]
    pub fn bolt_plate(dx: f64, dy: f64, dz: f64, inset: f64, hole_radius: f64) -> Self {
        Self::new(
            Point3::ORIGIN,
            dx,
            dy,
            dz,
            vec![
                AxialHole {
                    cx: inset,
                    cy: inset,
                    radius: hole_radius,
                },
                AxialHole {
                    cx: dx - inset,
                    cy: inset,
                    radius: hole_radius,
                },
                AxialHole {
                    cx: dx - inset,
                    cy: dy - inset,
                    radius: hole_radius,
                },
                AxialHole {
                    cx: inset,
                    cy: dy - inset,
                    radius: hole_radius,
                },
            ],
        )
    }

    /// Check dimensions, containment and clearance without allocating topology.
    pub fn validate(&self) -> KernelResult<()> {
        let tol = Tolerance::STANDARD.confusion;
        if !self.origin.is_finite()
            || !self.dx.is_finite()
            || !self.dy.is_finite()
            || !self.dz.is_finite()
            || self.dx <= 0.0
            || self.dy <= 0.0
            || self.dz <= 0.0
        {
            return Err(KernelError::InvalidParameter {
                context: "MakePlateWithHoles::build",
                detail: "origin must be finite and dimensions > 0".to_owned(),
            });
        }
        // Validate holes lie strictly inside plate and do not overlap each other.
        for (i, h) in self.holes.iter().enumerate() {
            if !h.cx.is_finite()
                || !h.cy.is_finite()
                || !h.radius.is_finite()
                || h.radius <= tol
                || h.cx - h.radius <= tol
                || h.cx + h.radius >= self.dx - tol
                || h.cy - h.radius <= tol
                || h.cy + h.radius >= self.dy - tol
            {
                return Err(KernelError::InvalidParameter {
                    context: "MakePlateWithHoles::build",
                    detail: format!("hole {i} lies outside or intersects plate boundary"),
                });
            }
        }
        // Keep insertion order in the store. Sorting only indices also preserves
        // stable hole identifiers in validation errors and downstream STEP output.
        let overlap = |i: usize, j: usize| -> KernelResult<()> {
            let (a, b) = (self.holes[i], self.holes[j]);
            let limit = a.radius + b.radius + tol;
            let dy = (a.cy - b.cy).abs();
            if dy <= limit && (a.cx - b.cx).hypot(dy) <= limit {
                return Err(KernelError::InvalidParameter {
                    context: "MakePlateWithHoles::build",
                    detail: format!("holes {} and {} overlap", i.min(j), i.max(j)),
                });
            }
            Ok(())
        };
        if self.holes.len() < 32 {
            for i in 0..self.holes.len() {
                for j in i + 1..self.holes.len() {
                    overlap(i, j)?;
                }
            }
        } else {
            let mut order: Vec<_> = (0..self.holes.len()).collect();
            let coord = |i: usize| {
                if self.dx >= self.dy {
                    self.holes[i].cx
                } else {
                    self.holes[i].cy
                }
            };
            order.sort_unstable_by(|a, b| coord(*a).total_cmp(&coord(*b)).then(a.cmp(b)));
            let radius = self.holes.iter().map(|h| h.radius).fold(0.0, f64::max);
            for (k, &i) in order.iter().enumerate() {
                let span = self.holes[i].radius + radius + tol;
                for &j in &order[k + 1..] {
                    if coord(j) - coord(i) > span {
                        break;
                    }
                    overlap(i, j)?;
                }
            }
        }
        Ok(())
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SolidId> {
        self.validate()?;
        let tol = Tolerance::STANDARD.confusion;
        let o = self.origin;
        let pts = [
            Point3::new(o.x, o.y, o.z),
            Point3::new(o.x + self.dx, o.y, o.z),
            Point3::new(o.x + self.dx, o.y + self.dy, o.z),
            Point3::new(o.x, o.y + self.dy, o.z),
            Point3::new(o.x, o.y, o.z + self.dz),
            Point3::new(o.x + self.dx, o.y, o.z + self.dz),
            Point3::new(o.x + self.dx, o.y + self.dy, o.z + self.dz),
            Point3::new(o.x, o.y + self.dy, o.z + self.dz),
        ];
        let v: Vec<_> = pts.iter().map(|&p| store.add_vertex(p, tol)).collect();

        let e01 = make_linear_edge(store, v[0], v[1], tol)?;
        let e12 = make_linear_edge(store, v[1], v[2], tol)?;
        let e23 = make_linear_edge(store, v[2], v[3], tol)?;
        let e30 = make_linear_edge(store, v[3], v[0], tol)?;
        let e45 = make_linear_edge(store, v[4], v[5], tol)?;
        let e56 = make_linear_edge(store, v[5], v[6], tol)?;
        let e67 = make_linear_edge(store, v[6], v[7], tol)?;
        let e74 = make_linear_edge(store, v[7], v[4], tol)?;
        let e04 = make_linear_edge(store, v[0], v[4], tol)?;
        let e15 = make_linear_edge(store, v[1], v[5], tol)?;
        let e26 = make_linear_edge(store, v[2], v[6], tol)?;
        let e37 = make_linear_edge(store, v[3], v[7], tol)?;

        let mut bot_inners = Vec::with_capacity(self.holes.len());
        let mut top_inners = Vec::with_capacity(self.holes.len());
        let mut faces = Vec::with_capacity(6 + self.holes.len());
        let circle_range = ParamRange::try_new(0.0, TAU)?;

        for h in &self.holes {
            let bot_frame =
                Ax3::from_origin_and_z(Point3::new(o.x + h.cx, o.y + h.cy, o.z), Dir3::Z);
            let top_frame = Ax3 {
                origin: Point3::new(o.x + h.cx, o.y + h.cy, o.z + self.dz),
                ..bot_frame
            };
            let vb = store.add_vertex(bot_frame.to_world_point(h.radius, 0.0, 0.0), tol);
            let vt = store.add_vertex(top_frame.to_world_point(h.radius, 0.0, 0.0), tol);
            let e_bot = store.add_edge(Edge {
                start: vb,
                end: vb,
                curve: Some(Arc::new(Circle3d::full(bot_frame, h.radius)?)),
                range: circle_range,
                tolerance: tol,
                is_degenerated: false,
            });
            let e_top = store.add_edge(Edge {
                start: vt,
                end: vt,
                curve: Some(Arc::new(Circle3d::full(top_frame, h.radius)?)),
                range: circle_range,
                tolerance: tol,
                is_degenerated: false,
            });
            let e_seam = make_linear_edge(store, vb, vt, tol)?;

            // Inner bore wall (Reversed face orientation so normal points inward into hole!).
            // Effective orientation: e_bot Fwd, e_top Rev (matches cap pairing: bot cap Rev, top cap Fwd).
            // Wait: with face_orient = Reversed, wire [e_bot Rev, e_seam Fwd, e_top Fwd, e_seam Rev]
            // gives effective e_bot Fwd and e_top Rev!
            let wall_wire = store.add_wire(Wire::new(
                vec![
                    Oriented::reversed(e_bot),
                    Oriented::forward(e_seam),
                    Oriented::forward(e_top),
                    Oriented::reversed(e_seam),
                ],
                true,
            ));
            let wall_surf = Cylinder::new(
                bot_frame,
                h.radius,
                UvRange::new(circle_range, ParamRange::try_new(0.0, self.dz)?),
            )?;
            let f_wall = store.add_face(Face {
                surface: Arc::new(wall_surf),
                outer_wire: wall_wire,
                inner_wires: Vec::new(),
                orientation: Orientation::Reversed,
                tolerance: tol,
            });
            faces.push(Oriented::forward(f_wall));

            // Bot cap (-Z) inner wire uses e_bot Reversed; Top cap (+Z) inner wire uses e_top Forward.
            // Wait: cap edges pair with wall effective orientations (e_bot Fwd, e_top Rev)!
            bot_inners.push(store.add_wire(Wire::new(vec![Oriented::reversed(e_bot)], true)));
            top_inners.push(store.add_wire(Wire::new(vec![Oriented::forward(e_top)], true)));
        }

        let add_plane = |store: &mut BRepStore,
                         origin_p: Point3,
                         x_dir: Dir3,
                         z_dir: Dir3,
                         u_len: f64,
                         v_len: f64,
                         outer_e: Vec<Oriented<Edge>>,
                         inner_w: Vec<occt_topo::WireId>|
         -> KernelResult<Oriented<Face>> {
            let frame = Ax3::try_from_origin_z_x(origin_p, z_dir, x_dir).ok_or(
                KernelError::DegenerateGeometry {
                    context: "MakePlateWithHoles::build(plane)",
                },
            )?;
            let uv = UvRange::new(
                ParamRange::try_new(0.0, u_len)?,
                ParamRange::try_new(0.0, v_len)?,
            );
            let outer_wire = store.add_wire(Wire::new(outer_e, true));
            let fid = store.add_face(Face {
                surface: Arc::new(Plane::new(frame, uv)),
                outer_wire,
                inner_wires: inner_w,
                orientation: Orientation::Forward,
                tolerance: tol,
            });
            Ok(Oriented::forward(fid))
        };

        // Bot (-Z) & Top (+Z)
        faces.push(add_plane(
            store,
            pts[0],
            Dir3::Y,
            Dir3::NEG_Z,
            self.dy,
            self.dx,
            vec![
                Oriented::reversed(e30),
                Oriented::reversed(e23),
                Oriented::reversed(e12),
                Oriented::reversed(e01),
            ],
            bot_inners,
        )?);
        faces.push(add_plane(
            store,
            pts[4],
            Dir3::X,
            Dir3::Z,
            self.dx,
            self.dy,
            vec![
                Oriented::forward(e45),
                Oriented::forward(e56),
                Oriented::forward(e67),
                Oriented::forward(e74),
            ],
            top_inners,
        )?);
        // 4 outer side walls
        faces.push(add_plane(
            store,
            pts[0],
            Dir3::X,
            Dir3::NEG_Y,
            self.dx,
            self.dz,
            vec![
                Oriented::forward(e01),
                Oriented::forward(e15),
                Oriented::reversed(e45),
                Oriented::reversed(e04),
            ],
            Vec::new(),
        )?);
        faces.push(add_plane(
            store,
            pts[2],
            Dir3::NEG_X,
            Dir3::Y,
            self.dx,
            self.dz,
            vec![
                Oriented::forward(e23),
                Oriented::forward(e37),
                Oriented::reversed(e67),
                Oriented::reversed(e26),
            ],
            Vec::new(),
        )?);
        faces.push(add_plane(
            store,
            pts[1],
            Dir3::Y,
            Dir3::X,
            self.dy,
            self.dz,
            vec![
                Oriented::forward(e12),
                Oriented::forward(e26),
                Oriented::reversed(e56),
                Oriented::reversed(e15),
            ],
            Vec::new(),
        )?);
        faces.push(add_plane(
            store,
            pts[3],
            Dir3::NEG_Y,
            Dir3::NEG_X,
            self.dy,
            self.dz,
            vec![
                Oriented::forward(e30),
                Oriented::forward(e04),
                Oriented::reversed(e74),
                Oriented::reversed(e37),
            ],
            Vec::new(),
        )?);

        let shell = store.add_shell(Shell::new(faces, true));
        Ok(store.add_solid(Solid::new(shell, Vec::new())))
    }
}

/// Generates a corner-chamfered or corner-filleted 2D rectangle extruded into a B-Rep solid
/// (`BRepFilletAPI_MakeFillet2d` + `BRepPrimAPI_MakePrism`).
#[derive(Debug, Clone, Copy)]
pub struct MakeRoundedRectPrism {
    pub origin: Point3,
    pub dx: f64,
    pub dy: f64,
    pub dz: f64,
    pub corner_radius: f64,
    pub arc_segments: usize,
}

impl MakeRoundedRectPrism {
    #[must_use]
    pub const fn new(
        origin: Point3,
        dx: f64,
        dy: f64,
        dz: f64,
        corner_radius: f64,
        rounded: bool,
    ) -> Self {
        Self {
            origin,
            dx,
            dy,
            dz,
            corner_radius,
            arc_segments: if rounded { 8 } else { 1 },
        }
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SolidId> {
        let r = self.corner_radius;
        if !r.is_finite() || r <= 0.0 || 2.0 * r >= self.dx.min(self.dy) || self.dz <= 0.0 {
            return Err(KernelError::InvalidParameter {
                context: "MakeRoundedRectPrism::build",
                detail: "require 0 < r < min(dx,dy)/2 and dz > 0".to_owned(),
            });
        }
        let segs = self.arc_segments.max(1);
        let o = self.origin;
        let corners = [
            (o.x + self.dx - r, o.y + r, -0.5 * PI, 0.0),
            (o.x + self.dx - r, o.y + self.dy - r, 0.0, 0.5 * PI),
            (o.x + r, o.y + self.dy - r, 0.5 * PI, PI),
            (o.x + r, o.y + r, PI, 1.5 * PI),
        ];
        let mut pts = Vec::with_capacity(4 * (segs + 1));
        for (cx, cy, a0, a1) in corners {
            for k in 0..=segs {
                let a = a0 + (a1 - a0) * (k as f64 / segs as f64);
                pts.push(Point3::new(cx + r * a.cos(), cy + r * a.sin(), o.z));
            }
        }
        crate::MakePrism::extrude_polygon(&pts, occt_math::Vec3::new(0.0, 0.0, self.dz))
            .build(store)
    }
}
