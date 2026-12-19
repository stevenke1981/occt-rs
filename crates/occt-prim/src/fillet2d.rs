//! Arbitrary 2D polygon corner chamfering & exact analytic arc filleting extruded into
//! B-Rep solids (`BRepFilletAPI_MakeFillet2d` + `BRepPrimAPI_MakePrism`).

use std::sync::Arc;

use occt_core::{KernelError, KernelResult, ParamRange, UvRange};
use occt_geom::{Circle3d, Cylinder, Plane};
use occt_math::{Ax3, Dir3, Point3, Tolerance, Vec3};
use occt_topo::{BRepStore, Edge, Face, Orientation, Oriented, Shell, Solid, SolidId, Wire};

use crate::make_linear_edge;

/// Extrudes a 2D XY polygon with every corner chamfered by setback distance `chamfer`.
#[derive(Debug, Clone)]
pub struct MakeChamferPrism {
    poly_xy: Vec<[f64; 2]>,
    height: f64,
    chamfer: f64,
}

impl MakeChamferPrism {
    #[must_use]
    pub fn new(poly_xy: &[[f64; 2]], height: f64, chamfer: f64) -> Self {
        Self {
            poly_xy: poly_xy.to_vec(),
            height,
            chamfer,
        }
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SolidId> {
        let poly = ensure_ccw(&self.poly_xy, "MakeChamferPrism::build")?;
        if !self.height.is_finite()
            || self.height <= 0.0
            || !self.chamfer.is_finite()
            || self.chamfer <= 0.0
        {
            return Err(KernelError::InvalidParameter {
                context: "MakeChamferPrism::build",
                detail: "height and chamfer must be finite and > 0".to_owned(),
            });
        }
        let n = poly.len();
        let mut pts = Vec::with_capacity(n * 2);
        for i in 0..n {
            let prev = poly[(i + n - 1) % n];
            let curr = poly[i];
            let next = poly[(i + 1) % n];
            let d_in = unit2(prev[0] - curr[0], prev[1] - curr[1], "MakeChamferPrism")?;
            let d_out = unit2(next[0] - curr[0], next[1] - curr[1], "MakeChamferPrism")?;
            let max_len = (prev[0] - curr[0])
                .hypot(prev[1] - curr[1])
                .min((next[0] - curr[0]).hypot(next[1] - curr[1]))
                * 0.45;
            if self.chamfer > max_len {
                return Err(KernelError::InvalidParameter {
                    context: "MakeChamferPrism::build",
                    detail: format!(
                        "chamfer {} exceeds safe corner limit {max_len}",
                        self.chamfer
                    ),
                });
            }
            pts.push(Point3::new(
                curr[0] + d_in[0] * self.chamfer,
                curr[1] + d_in[1] * self.chamfer,
                0.0,
            ));
            pts.push(Point3::new(
                curr[0] + d_out[0] * self.chamfer,
                curr[1] + d_out[1] * self.chamfer,
                0.0,
            ));
        }
        crate::MakePrism::extrude_polygon(&pts, Vec3::new(0.0, 0.0, self.height)).build(store)
    }
}

/// Extrudes a 2D XY polygon with exact analytic `Cylinder` corner fillets (supporting
/// both convex and concave/reflex corners) and `Plane` side walls and caps.
#[derive(Debug, Clone)]
pub struct MakeFilletPrism {
    poly_xy: Vec<[f64; 2]>,
    height: f64,
    radius: f64,
}

impl MakeFilletPrism {
    #[must_use]
    pub fn new(poly_xy: &[[f64; 2]], height: f64, radius: f64) -> Self {
        Self {
            poly_xy: poly_xy.to_vec(),
            height,
            radius,
        }
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SolidId> {
        let poly = ensure_ccw(&self.poly_xy, "MakeFilletPrism::build")?;
        if !self.height.is_finite()
            || self.height <= 0.0
            || !self.radius.is_finite()
            || self.radius <= 0.0
        {
            return Err(KernelError::InvalidParameter {
                context: "MakeFilletPrism::build",
                detail: "height and radius must be finite and > 0".to_owned(),
            });
        }
        let tol = Tolerance::STANDARD.confusion;
        let r = self.radius;
        let h = self.height;
        let n = poly.len();

        struct CornerArc {
            t_in: Point3,
            t_out: Point3,
            center: [f64; 2],
            is_convex: bool,
            a_start: f64,
            a_end: f64,
        }
        let mut corners = Vec::with_capacity(n);
        for i in 0..n {
            let prev = poly[(i + n - 1) % n];
            let curr = poly[i];
            let next = poly[(i + 1) % n];
            let u1 = unit2(prev[0] - curr[0], prev[1] - curr[1], "MakeFilletPrism")?;
            let u2 = unit2(next[0] - curr[0], next[1] - curr[1], "MakeFilletPrism")?;
            // Cross(u2, u1) > 0 means CCW left turn (convex corner); < 0 means reflex (concave).
            let cross = u2[0] * u1[1] - u2[1] * u1[0];
            let dot = (u1[0] * u2[0] + u1[1] * u2[1]).clamp(-1.0, 1.0);
            let interior = dot.acos();
            let half = 0.5 * interior;
            let tan_half = half.tan();
            if tan_half <= 1e-6 {
                return Err(KernelError::DegenerateGeometry {
                    context: "MakeFilletPrism::build(collinear corner)",
                });
            }
            let dist_t = r / tan_half;
            let max_edge = (prev[0] - curr[0])
                .hypot(prev[1] - curr[1])
                .min((next[0] - curr[0]).hypot(next[1] - curr[1]))
                * 0.48;
            if dist_t > max_edge {
                return Err(KernelError::InvalidParameter {
                    context: "MakeFilletPrism::build",
                    detail: format!(
                        "fillet setback {dist_t:.4} exceeds corner limit {max_edge:.4}"
                    ),
                });
            }
            let bis = unit2(u1[0] + u2[0], u1[1] + u2[1], "MakeFilletPrism(bisector)")?;
            let dist_c = r / half.sin();
            let center = [curr[0] + bis[0] * dist_c, curr[1] + bis[1] * dist_c];
            let t_in = [curr[0] + u1[0] * dist_t, curr[1] + u1[1] * dist_t];
            let t_out = [curr[0] + u2[0] * dist_t, curr[1] + u2[1] * dist_t];
            let is_convex = cross > 0.0;
            // Parameterize circle CCW around +Z for convex corners; for concave swap endpoints so arc sweeps CCW.
            let a_in = (t_in[1] - center[1]).atan2(t_in[0] - center[0]);
            let a_out = (t_out[1] - center[1]).atan2(t_out[0] - center[0]);
            let (a_start, mut a_end) = if is_convex {
                (a_in, a_out)
            } else {
                (a_out, a_in)
            };
            if a_end <= a_start {
                a_end += std::f64::consts::TAU;
            }
            corners.push(CornerArc {
                t_in: Point3::new(t_in[0], t_in[1], 0.0),
                t_out: Point3::new(t_out[0], t_out[1], 0.0),
                center,
                is_convex,
                a_start,
                a_end,
            });
        }

        // Create vertices (2 per corner on bottom and top).
        let mut bot_v = Vec::with_capacity(2 * n);
        let mut top_v = Vec::with_capacity(2 * n);
        for c in &corners {
            bot_v.push(store.add_vertex(c.t_in, tol));
            bot_v.push(store.add_vertex(c.t_out, tol));
            top_v.push(store.add_vertex(Point3::new(c.t_in.x, c.t_in.y, h), tol));
            top_v.push(store.add_vertex(Point3::new(c.t_out.x, c.t_out.y, h), tol));
        }

        let mut bot_edges = Vec::with_capacity(2 * n);
        let mut top_edges = Vec::with_capacity(2 * n);
        let mut vert_edges = Vec::with_capacity(2 * n);
        for k in 0..(2 * n) {
            vert_edges.push(make_linear_edge(store, bot_v[k], top_v[k], tol)?);
        }

        let mut faces = Vec::with_capacity(2 * n + 2);
        // Alternating: corner arc face (2*i -> 2*i+1), then straight wall face (2*i+1 -> (2*i+2)%(2*n)).
        for (i, c) in corners.iter().enumerate() {
            let k0 = 2 * i;
            let k1 = k0 + 1;
            let k_next = (k1 + 1) % (2 * n);

            let arc_bot_frame = Ax3 {
                origin: Point3::new(c.center[0], c.center[1], 0.0),
                x_dir: Dir3::X,
                y_dir: Dir3::Y,
                z_dir: Dir3::Z,
            };
            let arc_top_frame = Ax3 {
                origin: Point3::new(c.center[0], c.center[1], h),
                x_dir: Dir3::X,
                y_dir: Dir3::Y,
                z_dir: Dir3::Z,
            };
            let arc_range = ParamRange::try_new(c.a_start, c.a_end)?;
            let (vs_b, ve_b, vs_t, ve_t, arc_orient) = if c.is_convex {
                (
                    bot_v[k0],
                    bot_v[k1],
                    top_v[k0],
                    top_v[k1],
                    Orientation::Forward,
                )
            } else {
                (
                    bot_v[k1],
                    bot_v[k0],
                    top_v[k1],
                    top_v[k0],
                    Orientation::Reversed,
                )
            };
            let eb_arc = store.add_edge(Edge {
                start: vs_b,
                end: ve_b,
                curve: Some(Arc::new(Circle3d::new(arc_bot_frame, r, arc_range)?)),
                range: arc_range,
                tolerance: tol,
                is_degenerated: false,
            });
            let et_arc = store.add_edge(Edge {
                start: vs_t,
                end: ve_t,
                curve: Some(Arc::new(Circle3d::new(arc_top_frame, r, arc_range)?)),
                range: arc_range,
                tolerance: tol,
                is_degenerated: false,
            });
            bot_edges.push(Oriented::new(eb_arc, arc_orient));
            top_edges.push(Oriented::new(et_arc, arc_orient));

            // Arc cylinder wall effective orientations match straight walls:
            // bot_edges[k0] Fwd, top_edges[k0] Rev.
            let arc_wall_wire = if c.is_convex {
                store.add_wire(Wire::new(
                    vec![
                        Oriented::forward(eb_arc),
                        Oriented::forward(vert_edges[k1]),
                        Oriented::reversed(et_arc),
                        Oriented::reversed(vert_edges[k0]),
                    ],
                    true,
                ))
            } else {
                // With face_orient = Reversed, wire [eb_arc Fwd, vert_k0 Fwd, et_arc Rev, vert_k1 Rev]
                // yields effective: eb_arc Rev (= bot_edges[k0] Fwd!), et_arc Fwd (= top_edges[k0] Rev!).
                store.add_wire(Wire::new(
                    vec![
                        Oriented::forward(eb_arc),
                        Oriented::forward(vert_edges[k0]),
                        Oriented::reversed(et_arc),
                        Oriented::reversed(vert_edges[k1]),
                    ],
                    true,
                ))
            };
            let cyl_uv = UvRange::new(arc_range, ParamRange::try_new(0.0, h)?);
            let f_arc = store.add_face(Face {
                surface: Arc::new(Cylinder::new(arc_bot_frame, r, cyl_uv)?),
                outer_wire: arc_wall_wire,
                inner_wires: Vec::new(),
                orientation: if c.is_convex {
                    Orientation::Forward
                } else {
                    Orientation::Reversed
                },
                tolerance: tol,
            });
            faces.push(Oriented::forward(f_arc));

            // Straight wall from k1 -> k_next
            let p_a = c.t_out;
            let p_b = corners[(i + 1) % n].t_in;
            let eb_lin = make_linear_edge(store, bot_v[k1], bot_v[k_next], tol)?;
            let et_lin = make_linear_edge(store, top_v[k1], top_v[k_next], tol)?;
            bot_edges.push(Oriented::forward(eb_lin));
            top_edges.push(Oriented::forward(et_lin));

            let ev = p_b - p_a;
            let x_dir = Dir3::try_from_vec(ev).ok_or(KernelError::DegenerateGeometry {
                context: "MakeFilletPrism::build(zero straight segment)",
            })?;
            let out_n = Dir3::try_from_vec(ev.cross(Vec3::Z * h)).ok_or(
                KernelError::DegenerateGeometry {
                    context: "MakeFilletPrism::build(side normal)",
                },
            )?;
            let w_frame = Ax3::try_from_origin_z_x(p_a, out_n, x_dir).ok_or(
                KernelError::DegenerateGeometry {
                    context: "MakeFilletPrism::build(side frame)",
                },
            )?;
            let w_uv = UvRange::new(
                ParamRange::try_new(0.0, ev.norm())?,
                ParamRange::try_new(0.0, h)?,
            );
            let w_wire = store.add_wire(Wire::new(
                vec![
                    Oriented::forward(eb_lin),
                    Oriented::forward(vert_edges[k_next]),
                    Oriented::reversed(et_lin),
                    Oriented::reversed(vert_edges[k1]),
                ],
                true,
            ));
            let f_wall = store.add_face(Face {
                surface: Arc::new(Plane::new(w_frame, w_uv)),
                outer_wire: w_wire,
                inner_wires: Vec::new(),
                orientation: Orientation::Forward,
                tolerance: tol,
            });
            faces.push(Oriented::forward(f_wall));
        }

        // Bottom cap (-Z) uses reversed bot_edges; Top cap (+Z) uses forward top_edges.
        let (mut u0, mut u1) = (f64::INFINITY, f64::NEG_INFINITY);
        let (mut v0, mut v1) = (f64::INFINITY, f64::NEG_INFINITY);
        for &[x, y] in &poly {
            u0 = u0.min(x);
            u1 = u1.max(x);
            v0 = v0.min(y);
            v1 = v1.max(y);
        }
        let cap_uv = UvRange::new(ParamRange::try_new(u0, u1)?, ParamRange::try_new(v0, v1)?);
        let bot_wire = store.add_wire(Wire::new(
            bot_edges.iter().rev().map(|oe| oe.flipped()).collect(),
            true,
        ));
        let f_bot = store.add_face(Face {
            surface: Arc::new(Plane::new(
                Ax3::from_origin_and_z(Point3::ORIGIN, Dir3::NEG_Z),
                cap_uv,
            )),
            outer_wire: bot_wire,
            inner_wires: Vec::new(),
            orientation: Orientation::Forward,
            tolerance: tol,
        });
        let top_wire = store.add_wire(Wire::new(top_edges, true));
        let f_top = store.add_face(Face {
            surface: Arc::new(Plane::new(
                Ax3::from_origin_and_z(Point3::new(0.0, 0.0, h), Dir3::Z),
                cap_uv,
            )),
            outer_wire: top_wire,
            inner_wires: Vec::new(),
            orientation: Orientation::Forward,
            tolerance: tol,
        });
        faces.push(Oriented::forward(f_bot));
        faces.push(Oriented::forward(f_top));

        let shell = store.add_shell(Shell::new(faces, true));
        Ok(store.add_solid(Solid::new(shell, Vec::new())))
    }
}

fn ensure_ccw(poly: &[[f64; 2]], ctx: &'static str) -> KernelResult<Vec<[f64; 2]>> {
    if poly.len() < 3 || poly.iter().any(|p| !p[0].is_finite() || !p[1].is_finite()) {
        return Err(KernelError::InvalidParameter {
            context: ctx,
            detail: "polygon requires >= 3 finite 2D points".to_owned(),
        });
    }
    let area2: f64 = (0..poly.len())
        .map(|i| {
            let a = poly[i];
            let b = poly[(i + 1) % poly.len()];
            a[0] * b[1] - b[0] * a[1]
        })
        .sum();
    if area2.abs() <= 1e-12 {
        return Err(KernelError::DegenerateGeometry { context: ctx });
    }
    let mut out = poly.to_vec();
    if area2 < 0.0 {
        out.reverse();
    }
    Ok(out)
}

fn unit2(x: f64, y: f64, ctx: &'static str) -> KernelResult<[f64; 2]> {
    let l = x.hypot(y);
    if l <= Tolerance::STANDARD.confusion {
        return Err(KernelError::DegenerateGeometry { context: ctx });
    }
    Ok([x / l, y / l])
}
