//! Box and linear extrusion prism builders (`BRepPrimAPI_MakeBox`, `BRepPrimAPI_MakePrism`).

use std::sync::Arc;

use occt_core::{KernelError, KernelResult, ParamRange, UvRange};
use occt_geom::Plane;
use occt_math::{Ax3, Dir3, Point3, Tolerance, Vec3};
use occt_topo::{BRepStore, Edge, Face, Orientation, Oriented, Shell, Solid, SolidId, Wire};

use crate::make_linear_edge;

/// Axis-aligned rectangular box builder (`BRepPrimAPI_MakeBox`).
#[derive(Debug, Clone, Copy)]
pub struct MakeBox {
    pub origin: Point3,
    pub dx: f64,
    pub dy: f64,
    pub dz: f64,
}

impl MakeBox {
    #[must_use]
    pub const fn new(origin: Point3, dx: f64, dy: f64, dz: f64) -> Self {
        Self { origin, dx, dy, dz }
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SolidId> {
        if !self.origin.is_finite()
            || !self.dx.is_finite()
            || !self.dy.is_finite()
            || !self.dz.is_finite()
            || self.dx <= 0.0
            || self.dy <= 0.0
            || self.dz <= 0.0
        {
            return Err(KernelError::InvalidParameter {
                context: "MakeBox::build",
                detail: "origin must be finite and dimensions strictly positive".to_owned(),
            });
        }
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

        let mut add_quad = |origin_p: Point3,
                            x_dir: Dir3,
                            z_dir: Dir3,
                            u_len: f64,
                            v_len: f64,
                            edges: [Oriented<Edge>; 4]|
         -> KernelResult<Oriented<Face>> {
            let frame = Ax3::try_from_origin_z_x(origin_p, z_dir, x_dir).ok_or(
                KernelError::DegenerateGeometry {
                    context: "MakeBox::build(face_frame)",
                },
            )?;
            let uv = UvRange::new(
                ParamRange::try_new(0.0, u_len)?,
                ParamRange::try_new(0.0, v_len)?,
            );
            let wire = store.add_wire(Wire::new(edges.to_vec(), true));
            let face = store.add_face(Face {
                surface: Arc::new(Plane::new(frame, uv)),
                outer_wire: wire,
                inner_wires: Vec::new(),
                orientation: Orientation::Forward,
                tolerance: tol,
            });
            Ok(Oriented::forward(face))
        };

        let faces = vec![
            add_quad(
                pts[0],
                Dir3::Y,
                Dir3::NEG_Z,
                self.dy,
                self.dx,
                [
                    Oriented::reversed(e30),
                    Oriented::reversed(e23),
                    Oriented::reversed(e12),
                    Oriented::reversed(e01),
                ],
            )?,
            add_quad(
                pts[4],
                Dir3::X,
                Dir3::Z,
                self.dx,
                self.dy,
                [
                    Oriented::forward(e45),
                    Oriented::forward(e56),
                    Oriented::forward(e67),
                    Oriented::forward(e74),
                ],
            )?,
            add_quad(
                pts[0],
                Dir3::X,
                Dir3::NEG_Y,
                self.dx,
                self.dz,
                [
                    Oriented::forward(e01),
                    Oriented::forward(e15),
                    Oriented::reversed(e45),
                    Oriented::reversed(e04),
                ],
            )?,
            add_quad(
                pts[2],
                Dir3::NEG_X,
                Dir3::Y,
                self.dx,
                self.dz,
                [
                    Oriented::forward(e23),
                    Oriented::forward(e37),
                    Oriented::reversed(e67),
                    Oriented::reversed(e26),
                ],
            )?,
            add_quad(
                pts[1],
                Dir3::Y,
                Dir3::X,
                self.dy,
                self.dz,
                [
                    Oriented::forward(e12),
                    Oriented::forward(e26),
                    Oriented::reversed(e56),
                    Oriented::reversed(e15),
                ],
            )?,
            add_quad(
                pts[3],
                Dir3::NEG_Y,
                Dir3::NEG_X,
                self.dy,
                self.dz,
                [
                    Oriented::forward(e30),
                    Oriented::forward(e04),
                    Oriented::reversed(e74),
                    Oriented::reversed(e37),
                ],
            )?,
        ];

        let shell = store.add_shell(Shell::new(faces, true));
        Ok(store.add_solid(Solid::new(shell, Vec::new())))
    }
}

/// Linear extrusion prism builder supporting simple polygons and inner through-holes (`BRepPrimAPI_MakePrism`).
#[derive(Debug, Clone)]
pub struct MakePrism {
    base_points: Vec<Point3>,
    holes: Vec<Vec<Point3>>,
    height_vec: Vec3,
}

impl MakePrism {
    #[must_use]
    pub fn extrude_polygon(base_points: &[Point3], height_vec: Vec3) -> Self {
        Self {
            base_points: base_points.to_vec(),
            holes: Vec::new(),
            height_vec,
        }
    }

    #[must_use]
    pub fn extrude_polygon_with_holes(
        outer: &[Point3],
        holes: &[Vec<Point3>],
        height_vec: Vec3,
    ) -> Self {
        Self {
            base_points: outer.to_vec(),
            holes: holes.to_vec(),
            height_vec,
        }
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SolidId> {
        let h_dir = Dir3::try_from_vec(self.height_vec).ok_or(KernelError::DegenerateGeometry {
            context: "MakePrism::build(height_vec)",
        })?;
        let h_len = self.height_vec.norm();
        let tol = Tolerance::STANDARD.confusion;

        let (outer_pts, top_normal) = orient_loop(
            &self.base_points,
            h_dir,
            true,
            "MakePrism::build(outer polygon)",
        )?;
        let outer_ring = build_extruded_ring(store, &outer_pts, self.height_vec, h_len, tol)?;

        let mut bot_inner_wires = Vec::with_capacity(self.holes.len());
        let mut top_inner_wires = Vec::with_capacity(self.holes.len());
        let mut faces = Vec::new();
        faces.extend(outer_ring.side_faces);

        for hole in &self.holes {
            let (h_pts, _) = orient_loop(hole, h_dir, false, "MakePrism::build(hole polygon)")?;
            let h_ring = build_extruded_ring(store, &h_pts, self.height_vec, h_len, tol)?;
            bot_inner_wires.push(h_ring.bot_rev_wire);
            top_inner_wires.push(h_ring.top_fwd_wire);
            faces.extend(h_ring.side_faces);
        }

        let bot_frame = Ax3::from_origin_and_z(outer_pts[0], -top_normal);
        let top_frame = Ax3::from_origin_and_z(outer_pts[0] + self.height_vec, top_normal);
        let bot_uv = polygon_uv_bounds(&bot_frame, &outer_pts)?;
        let top_pts: Vec<Point3> = outer_pts.iter().map(|&p| p + self.height_vec).collect();
        let top_uv = polygon_uv_bounds(&top_frame, &top_pts)?;

        let f_bot = store.add_face(Face {
            surface: Arc::new(Plane::new(bot_frame, bot_uv)),
            outer_wire: outer_ring.bot_rev_wire,
            inner_wires: bot_inner_wires,
            orientation: Orientation::Forward,
            tolerance: tol,
        });
        let f_top = store.add_face(Face {
            surface: Arc::new(Plane::new(top_frame, top_uv)),
            outer_wire: outer_ring.top_fwd_wire,
            inner_wires: top_inner_wires,
            orientation: Orientation::Forward,
            tolerance: tol,
        });
        faces.insert(0, Oriented::forward(f_top));
        faces.insert(0, Oriented::forward(f_bot));

        let shell = store.add_shell(Shell::new(faces, true));
        Ok(store.add_solid(Solid::new(shell, Vec::new())))
    }
}

struct ExtrudedRing {
    bot_rev_wire: occt_topo::WireId,
    top_fwd_wire: occt_topo::WireId,
    side_faces: Vec<Oriented<Face>>,
}

fn orient_loop(
    points: &[Point3],
    h_dir: Dir3,
    positive_align: bool,
    ctx: &'static str,
) -> KernelResult<(Vec<Point3>, Dir3)> {
    let n = points.len();
    if n < 3 {
        return Err(KernelError::InvalidParameter {
            context: ctx,
            detail: "polygon requires at least 3 vertices".to_owned(),
        });
    }
    let mut newell = Vec3::ZERO;
    for i in 0..n {
        let p0 = points[i];
        let p1 = points[(i + 1) % n];
        newell = newell
            + Vec3::new(
                (p0.y - p1.y) * (p0.z + p1.z),
                (p0.z - p1.z) * (p0.x + p1.x),
                (p0.x - p1.x) * (p0.y + p1.y),
            );
    }
    let poly_dir =
        Dir3::try_from_vec(newell).ok_or(KernelError::DegenerateGeometry { context: ctx })?;
    let mut pts = points.to_vec();
    let dot = poly_dir.dot(h_dir);
    let should_flip = if positive_align { dot < 0.0 } else { dot > 0.0 };
    if should_flip {
        pts.reverse();
    }
    let aligned = if should_flip { -poly_dir } else { poly_dir };
    Ok((pts, aligned))
}

fn build_extruded_ring(
    store: &mut BRepStore,
    pts: &[Point3],
    height_vec: Vec3,
    h_len: f64,
    tol: f64,
) -> KernelResult<ExtrudedRing> {
    let n = pts.len();
    let bot_v: Vec<_> = pts.iter().map(|&p| store.add_vertex(p, tol)).collect();
    let top_v: Vec<_> = pts
        .iter()
        .map(|&p| store.add_vertex(p + height_vec, tol))
        .collect();

    let mut bot_e = Vec::with_capacity(n);
    let mut top_e = Vec::with_capacity(n);
    let mut side_e = Vec::with_capacity(n);
    for i in 0..n {
        let j = (i + 1) % n;
        bot_e.push(make_linear_edge(store, bot_v[i], bot_v[j], tol)?);
        top_e.push(make_linear_edge(store, top_v[i], top_v[j], tol)?);
        side_e.push(make_linear_edge(store, bot_v[i], top_v[i], tol)?);
    }

    let bot_rev_wire = store.add_wire(Wire::new(
        (0..n).rev().map(|i| Oriented::reversed(bot_e[i])).collect(),
        true,
    ));
    let top_fwd_wire = store.add_wire(Wire::new(
        (0..n).map(|i| Oriented::forward(top_e[i])).collect(),
        true,
    ));

    let mut side_faces = Vec::with_capacity(n);
    for i in 0..n {
        let j = (i + 1) % n;
        let edge_vec = pts[j] - pts[i];
        let edge_len = edge_vec.norm();
        let x_dir = Dir3::try_from_vec(edge_vec).ok_or(KernelError::DegenerateGeometry {
            context: "MakePrism::build(side_edge)",
        })?;
        let out_n = Dir3::try_from_vec(edge_vec.cross(height_vec)).ok_or(
            KernelError::DegenerateGeometry {
                context: "MakePrism::build(side_normal)",
            },
        )?;
        let frame = Ax3::try_from_origin_z_x(pts[i], out_n, x_dir).ok_or(
            KernelError::DegenerateGeometry {
                context: "MakePrism::build(side_frame)",
            },
        )?;
        let wire = store.add_wire(Wire::new(
            vec![
                Oriented::forward(bot_e[i]),
                Oriented::forward(side_e[j]),
                Oriented::reversed(top_e[i]),
                Oriented::reversed(side_e[i]),
            ],
            true,
        ));
        let uv = UvRange::new(
            ParamRange::try_new(0.0, edge_len)?,
            ParamRange::try_new(0.0, h_len)?,
        );
        let f_side = store.add_face(Face {
            surface: Arc::new(Plane::new(frame, uv)),
            outer_wire: wire,
            inner_wires: Vec::new(),
            orientation: Orientation::Forward,
            tolerance: tol,
        });
        side_faces.push(Oriented::forward(f_side));
    }

    Ok(ExtrudedRing {
        bot_rev_wire,
        top_fwd_wire,
        side_faces,
    })
}

fn polygon_uv_bounds(frame: &Ax3, pts: &[Point3]) -> KernelResult<UvRange> {
    let mut u_min = f64::INFINITY;
    let mut u_max = f64::NEG_INFINITY;
    let mut v_min = f64::INFINITY;
    let mut v_max = f64::NEG_INFINITY;
    for &p in pts {
        let (u, v, _) = frame.to_local_coords(p);
        u_min = u_min.min(u);
        u_max = u_max.max(u);
        v_min = v_min.min(v);
        v_max = v_max.max(v);
    }
    Ok(UvRange::new(
        ParamRange::try_new(u_min, u_max.max(u_min + 1e-9))?,
        ParamRange::try_new(v_min, v_max.max(v_min + 1e-9))?,
    ))
}
