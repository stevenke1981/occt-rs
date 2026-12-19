#![forbid(unsafe_code)]

//! Pure-Rust analytic B-Rep primitive builders (`BRepPrimAPI_*` equivalent):
//! `MakeBox`, `MakeCylinder`, `MakeSphere`, and `MakePrism`.

use std::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use occt_core::{Curve3d, KernelError, KernelResult, ParamRange, Surface, UvRange};
use occt_math::{Ax3, Dir3, Point3, Tolerance, Vec3};
use occt_topo::{BRepStore, Edge, Face, Orientation, Oriented, Shell, Solid, SolidId, Wire};

// ---------------------------------------------------------------------------
// Lightweight self-contained analytic surface & curve adapters
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy)]
struct LinearEdgeCurve {
    origin: Point3,
    dir: Dir3,
    range: ParamRange,
}

impl LinearEdgeCurve {
    fn from_points(a: Point3, b: Point3) -> KernelResult<Self> {
        let d = b - a;
        let len = d.norm();
        let dir = Dir3::try_from_vec(d).ok_or(KernelError::DegenerateGeometry {
            context: "LinearEdgeCurve::from_points",
        })?;
        Ok(Self {
            origin: a,
            dir,
            range: ParamRange::try_new(0.0, len)?,
        })
    }
}

impl Curve3d for LinearEdgeCurve {
    fn domain(&self) -> ParamRange {
        self.range
    }
    fn point(&self, t: f64) -> Point3 {
        self.origin + self.dir * t
    }
    fn d1(&self, _t: f64) -> Vec3 {
        self.dir.as_vec()
    }
    fn d2(&self, _t: f64) -> Vec3 {
        Vec3::ZERO
    }
}

#[derive(Debug, Clone, Copy)]
struct CircularEdgeCurve {
    frame: Ax3,
    radius: f64,
    range: ParamRange,
}

impl Curve3d for CircularEdgeCurve {
    fn domain(&self) -> ParamRange {
        self.range
    }
    fn point(&self, t: f64) -> Point3 {
        let (s, c) = t.sin_cos();
        self.frame
            .to_world_point(self.radius * c, self.radius * s, 0.0)
    }
    fn d1(&self, t: f64) -> Vec3 {
        let (s, c) = t.sin_cos();
        self.frame.x_dir * (-self.radius * s) + self.frame.y_dir * (self.radius * c)
    }
    fn d2(&self, t: f64) -> Vec3 {
        let (s, c) = t.sin_cos();
        self.frame.x_dir * (-self.radius * c) + self.frame.y_dir * (-self.radius * s)
    }
}

#[derive(Debug, Clone, Copy)]
struct PlanarFaceSurface {
    frame: Ax3,
    domain: UvRange,
}

impl Surface for PlanarFaceSurface {
    fn domain(&self) -> UvRange {
        self.domain
    }
    fn point(&self, u: f64, v: f64) -> Point3 {
        self.frame.to_world_point(u, v, 0.0)
    }
    fn d1(&self, _u: f64, _v: f64) -> (Vec3, Vec3) {
        (self.frame.x_dir.as_vec(), self.frame.y_dir.as_vec())
    }
    fn normal(&self, _u: f64, _v: f64) -> Option<Dir3> {
        Some(self.frame.z_dir)
    }
}

#[derive(Debug, Clone, Copy)]
struct CylindricalFaceSurface {
    frame: Ax3,
    radius: f64,
    domain: UvRange,
}

impl Surface for CylindricalFaceSurface {
    fn domain(&self) -> UvRange {
        self.domain
    }
    fn point(&self, u: f64, v: f64) -> Point3 {
        let (su, cu) = u.sin_cos();
        self.frame
            .to_world_point(self.radius * cu, self.radius * su, v)
    }
    fn d1(&self, u: f64, _v: f64) -> (Vec3, Vec3) {
        let (su, cu) = u.sin_cos();
        let du = self.frame.x_dir * (-self.radius * su) + self.frame.y_dir * (self.radius * cu);
        (du, self.frame.z_dir.as_vec())
    }
    fn normal(&self, u: f64, _v: f64) -> Option<Dir3> {
        let (su, cu) = u.sin_cos();
        Dir3::try_from_vec(self.frame.x_dir * cu + self.frame.y_dir * su)
    }
    fn is_u_periodic(&self) -> bool {
        true
    }
}

#[derive(Debug, Clone, Copy)]
struct SphericalFaceSurface {
    frame: Ax3,
    radius: f64,
    domain: UvRange,
}

impl Surface for SphericalFaceSurface {
    fn domain(&self) -> UvRange {
        self.domain
    }
    fn point(&self, u: f64, v: f64) -> Point3 {
        let (su, cu) = u.sin_cos();
        let (sv, cv) = v.sin_cos();
        self.frame
            .to_world_point(self.radius * cv * cu, self.radius * cv * su, self.radius * sv)
    }
    fn d1(&self, u: f64, v: f64) -> (Vec3, Vec3) {
        let (su, cu) = u.sin_cos();
        let (sv, cv) = v.sin_cos();
        let du = self.frame.x_dir * (-self.radius * cv * su)
            + self.frame.y_dir * (self.radius * cv * cu);
        let dv = self.frame.x_dir * (-self.radius * sv * cu)
            + self.frame.y_dir * (-self.radius * sv * su)
            + self.frame.z_dir * (self.radius * cv);
        (du, dv)
    }
    fn normal(&self, u: f64, v: f64) -> Option<Dir3> {
        let (su, cu) = u.sin_cos();
        let (sv, cv) = v.sin_cos();
        Dir3::try_from_vec(
            self.frame.x_dir * (cv * cu) + self.frame.y_dir * (cv * su) + self.frame.z_dir * sv,
        )
    }
    fn is_u_periodic(&self) -> bool {
        true
    }
}

fn make_linear_edge(
    store: &mut BRepStore,
    start: occt_topo::VertexId,
    end: occt_topo::VertexId,
    tol: f64,
) -> KernelResult<occt_topo::EdgeId> {
    let pa = store.vertex(start)?.point;
    let pb = store.vertex(end)?.point;
    let curve = LinearEdgeCurve::from_points(pa, pb)?;
    let range = curve.domain();
    Ok(store.add_edge(Edge {
        start,
        end,
        curve: Some(Arc::new(curve)),
        range,
        tolerance: tol,
        is_degenerated: false,
    }))
}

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
            Point3::new(o.x, o.y, o.z),                             // 0
            Point3::new(o.x + self.dx, o.y, o.z),                   // 1
            Point3::new(o.x + self.dx, o.y + self.dy, o.z),         // 2
            Point3::new(o.x, o.y + self.dy, o.z),                   // 3
            Point3::new(o.x, o.y, o.z + self.dz),                   // 4
            Point3::new(o.x + self.dx, o.y, o.z + self.dz),         // 5
            Point3::new(o.x + self.dx, o.y + self.dy, o.z + self.dz), // 6
            Point3::new(o.x, o.y + self.dy, o.z + self.dz),         // 7
        ];
        let v: Vec<_> = pts.iter().map(|&p| store.add_vertex(p, tol)).collect();

        // 12 edges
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

        let mut add_quad_face = |origin_p: Point3,
                                 x_dir: Dir3,
                                 z_dir: Dir3,
                                 u_len: f64,
                                 v_len: f64,
                                 edges: [Oriented<Edge>; 4]|
         -> KernelResult<Oriented<Face>> {
            let frame = Ax3::try_from_origin_z_x(origin_p, z_dir, x_dir)
                .ok_or(KernelError::DegenerateGeometry {
                    context: "MakeBox::build(face_frame)",
                })?;
            let surf = PlanarFaceSurface {
                frame,
                domain: UvRange::new(
                    ParamRange::try_new(0.0, u_len)?,
                    ParamRange::try_new(0.0, v_len)?,
                ),
            };
            let wire = store.add_wire(Wire::new(edges.to_vec(), true));
            let face = store.add_face(Face {
                surface: Arc::new(surf),
                outer_wire: wire,
                inner_wires: Vec::new(),
                orientation: Orientation::Forward,
                tolerance: tol,
            });
            Ok(Oriented::forward(face))
        };

        let faces = vec![
            // Bottom (-Z): v0 -> v3 -> v2 -> v1
            add_quad_face(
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
            // Top (+Z): v4 -> v5 -> v6 -> v7
            add_quad_face(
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
            // Front (-Y): v0 -> v1 -> v5 -> v4
            add_quad_face(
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
            // Back (+Y): v2 -> v3 -> v7 -> v6
            add_quad_face(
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
            // Right (+X): v1 -> v2 -> v6 -> v5
            add_quad_face(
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
            // Left (-X): v3 -> v0 -> v4 -> v7
            add_quad_face(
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

/// Right circular cylinder builder (`BRepPrimAPI_MakeCylinder`).
#[derive(Debug, Clone, Copy)]
pub struct MakeCylinder {
    pub frame: Ax3,
    pub radius: f64,
    pub height: f64,
}

impl MakeCylinder {
    #[must_use]
    pub const fn new(frame: Ax3, radius: f64, height: f64) -> Self {
        Self {
            frame,
            radius,
            height,
        }
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SolidId> {
        if !self.radius.is_finite()
            || !self.height.is_finite()
            || self.radius <= 0.0
            || self.height <= 0.0
        {
            return Err(KernelError::InvalidParameter {
                context: "MakeCylinder::build",
                detail: "radius and height must be finite and positive".to_owned(),
            });
        }
        let tol = Tolerance::STANDARD.confusion;
        let p_bot = self.frame.to_world_point(self.radius, 0.0, 0.0);
        let p_top = self.frame.to_world_point(self.radius, 0.0, self.height);
        let v_bot = store.add_vertex(p_bot, tol);
        let v_top = store.add_vertex(p_top, tol);

        let top_frame = Ax3 {
            origin: self.frame.to_world_point(0.0, 0.0, self.height),
            ..self.frame
        };
        let circle_range = ParamRange::try_new(0.0, TAU)?;
        let e_bot = store.add_edge(Edge {
            start: v_bot,
            end: v_bot,
            curve: Some(Arc::new(CircularEdgeCurve {
                frame: self.frame,
                radius: self.radius,
                range: circle_range,
            })),
            range: circle_range,
            tolerance: tol,
            is_degenerated: false,
        });
        let e_top = store.add_edge(Edge {
            start: v_top,
            end: v_top,
            curve: Some(Arc::new(CircularEdgeCurve {
                frame: top_frame,
                radius: self.radius,
                range: circle_range,
            })),
            range: circle_range,
            tolerance: tol,
            is_degenerated: false,
        });
        let e_seam = make_linear_edge(store, v_bot, v_top, tol)?;

        // Side face: e_bot (fwd) -> e_seam (fwd) -> e_top (rev) -> e_seam (rev)
        let side_wire = store.add_wire(Wire::new(
            vec![
                Oriented::forward(e_bot),
                Oriented::forward(e_seam),
                Oriented::reversed(e_top),
                Oriented::reversed(e_seam),
            ],
            true,
        ));
        let side_surf = CylindricalFaceSurface {
            frame: self.frame,
            radius: self.radius,
            domain: UvRange::new(circle_range, ParamRange::try_new(0.0, self.height)?),
        };
        let f_side = store.add_face(Face {
            surface: Arc::new(side_surf),
            outer_wire: side_wire,
            inner_wires: Vec::new(),
            orientation: Orientation::Forward,
            tolerance: tol,
        });

        // Top cap (+Z): e_top (fwd)
        let cap_uv = UvRange::new(
            ParamRange::try_new(-self.radius, self.radius)?,
            ParamRange::try_new(-self.radius, self.radius)?,
        );
        let top_wire = store.add_wire(Wire::new(vec![Oriented::forward(e_top)], true));
        let f_top = store.add_face(Face {
            surface: Arc::new(PlanarFaceSurface {
                frame: top_frame,
                domain: cap_uv,
            }),
            outer_wire: top_wire,
            inner_wires: Vec::new(),
            orientation: Orientation::Forward,
            tolerance: tol,
        });

        // Bottom cap (-Z): e_bot (rev)
        let bot_frame = Ax3::try_from_origin_z_x(
            self.frame.origin,
            -self.frame.z_dir,
            self.frame.x_dir,
        )
        .unwrap_or(self.frame);
        let bot_wire = store.add_wire(Wire::new(vec![Oriented::reversed(e_bot)], true));
        let f_bot = store.add_face(Face {
            surface: Arc::new(PlanarFaceSurface {
                frame: bot_frame,
                domain: cap_uv,
            }),
            outer_wire: bot_wire,
            inner_wires: Vec::new(),
            orientation: Orientation::Forward,
            tolerance: tol,
        });

        let shell = store.add_shell(Shell::new(
            vec![
                Oriented::forward(f_side),
                Oriented::forward(f_top),
                Oriented::forward(f_bot),
            ],
            true,
        ));
        Ok(store.add_solid(Solid::new(shell, Vec::new())))
    }
}

/// Sphere builder (`BRepPrimAPI_MakeSphere`).
#[derive(Debug, Clone, Copy)]
pub struct MakeSphere {
    pub center: Point3,
    pub radius: f64,
}

impl MakeSphere {
    #[must_use]
    pub const fn new(center: Point3, radius: f64) -> Self {
        Self { center, radius }
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SolidId> {
        if !self.center.is_finite() || !self.radius.is_finite() || self.radius <= 0.0 {
            return Err(KernelError::InvalidParameter {
                context: "MakeSphere::build",
                detail: "center must be finite and radius positive".to_owned(),
            });
        }
        let tol = Tolerance::STANDARD.confusion;
        let frame = Ax3 {
            origin: self.center,
            ..Ax3::STANDARD
        };
        let v_south = store.add_vertex(Point3::new(self.center.x, self.center.y, self.center.z - self.radius), tol);
        let v_north = store.add_vertex(Point3::new(self.center.x, self.center.y, self.center.z + self.radius), tol);

        let meridian_frame =
            Ax3::try_from_origin_z_x(self.center, Dir3::NEG_Y, Dir3::X).unwrap_or(frame);
        let meridian_range = ParamRange::try_new(-FRAC_PI_2, FRAC_PI_2)?;
        let e_seam = store.add_edge(Edge {
            start: v_south,
            end: v_north,
            curve: Some(Arc::new(CircularEdgeCurve {
                frame: meridian_frame,
                radius: self.radius,
                range: meridian_range,
            })),
            range: meridian_range,
            tolerance: tol,
            is_degenerated: false,
        });
        let e_north = store.add_edge(Edge {
            start: v_north,
            end: v_north,
            curve: None,
            range: ParamRange::try_new(0.0, TAU)?,
            tolerance: tol,
            is_degenerated: true,
        });
        let e_south = store.add_edge(Edge {
            start: v_south,
            end: v_south,
            curve: None,
            range: ParamRange::try_new(0.0, TAU)?,
            tolerance: tol,
            is_degenerated: true,
        });

        let wire = store.add_wire(Wire::new(
            vec![
                Oriented::forward(e_south),
                Oriented::forward(e_seam),
                Oriented::reversed(e_north),
                Oriented::reversed(e_seam),
            ],
            true,
        ));
        let surf = SphericalFaceSurface {
            frame,
            radius: self.radius,
            domain: UvRange::new(
                ParamRange::try_new(0.0, TAU)?,
                ParamRange::try_new(-FRAC_PI_2, FRAC_PI_2)?,
            ),
        };
        let face = store.add_face(Face {
            surface: Arc::new(surf),
            outer_wire: wire,
            inner_wires: Vec::new(),
            orientation: Orientation::Forward,
            tolerance: tol,
        });
        let shell = store.add_shell(Shell::new(vec![Oriented::forward(face)], true));
        Ok(store.add_solid(Solid::new(shell, Vec::new())))
    }
}

/// Linear extrusion prism builder (`BRepPrimAPI_MakePrism`).
#[derive(Debug, Clone)]
pub struct MakePrism {
    base_points: Vec<Point3>,
    height_vec: Vec3,
}

impl MakePrism {
    #[must_use]
    pub fn extrude_polygon(base_points: &[Point3], height_vec: Vec3) -> Self {
        Self {
            base_points: base_points.to_vec(),
            height_vec,
        }
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SolidId> {
        let n = self.base_points.len();
        if n < 3 {
            return Err(KernelError::InvalidParameter {
                context: "MakePrism::build",
                detail: "base polygon requires at least 3 vertices".to_owned(),
            });
        }
        let h_dir = Dir3::try_from_vec(self.height_vec).ok_or(KernelError::DegenerateGeometry {
            context: "MakePrism::build(height_vec)",
        })?;
        let h_len = self.height_vec.norm();
        let tol = Tolerance::STANDARD.confusion;

        // Compute Newell normal of base polygon to ensure consistent outward orientation.
        let mut newell = Vec3::ZERO;
        for i in 0..n {
            let p0 = self.base_points[i];
            let p1 = self.base_points[(i + 1) % n];
            newell = newell
                + Vec3::new(
                    (p0.y - p1.y) * (p0.z + p1.z),
                    (p0.z - p1.z) * (p0.x + p1.x),
                    (p0.x - p1.x) * (p0.y + p1.y),
                );
        }
        let poly_dir = Dir3::try_from_vec(newell).ok_or(KernelError::DegenerateGeometry {
            context: "MakePrism::build(degenerate polygon)",
        })?;
        let mut pts = self.base_points;
        if poly_dir.dot(h_dir) < 0.0 {
            pts.reverse();
        }
        let top_normal = if poly_dir.dot(h_dir) < 0.0 {
            -poly_dir
        } else {
            poly_dir
        };

        let bot_v: Vec<_> = pts.iter().map(|&p| store.add_vertex(p, tol)).collect();
        let top_v: Vec<_> = pts
            .iter()
            .map(|&p| store.add_vertex(p + self.height_vec, tol))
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

        let mut faces = Vec::with_capacity(n + 2);

        // Bottom cap (-top_normal): reversed base edges
        let bot_wire_edges: Vec<_> = (0..n).rev().map(|i| Oriented::reversed(bot_e[i])).collect();
        let bot_wire = store.add_wire(Wire::new(bot_wire_edges, true));
        let cap_uv = UvRange::new(ParamRange::try_new(0.0, 1.0)?, ParamRange::try_new(0.0, 1.0)?);
        let f_bot = store.add_face(Face {
            surface: Arc::new(PlanarFaceSurface {
                frame: Ax3::from_origin_and_z(pts[0], -top_normal),
                domain: cap_uv,
            }),
            outer_wire: bot_wire,
            inner_wires: Vec::new(),
            orientation: Orientation::Forward,
            tolerance: tol,
        });
        faces.push(Oriented::forward(f_bot));

        // Top cap (+top_normal): forward top edges
        let top_wire_edges: Vec<_> = (0..n).map(|i| Oriented::forward(top_e[i])).collect();
        let top_wire = store.add_wire(Wire::new(top_wire_edges, true));
        let f_top = store.add_face(Face {
            surface: Arc::new(PlanarFaceSurface {
                frame: Ax3::from_origin_and_z(pts[0] + self.height_vec, top_normal),
                domain: cap_uv,
            }),
            outer_wire: top_wire,
            inner_wires: Vec::new(),
            orientation: Orientation::Forward,
            tolerance: tol,
        });
        faces.push(Oriented::forward(f_top));

        // N side quad faces
        for i in 0..n {
            let j = (i + 1) % n;
            let edge_vec = pts[j] - pts[i];
            let edge_len = edge_vec.norm();
            let x_dir = Dir3::try_from_vec(edge_vec).ok_or(KernelError::DegenerateGeometry {
                context: "MakePrism::build(side_edge)",
            })?;
            let out_n = Dir3::try_from_vec(edge_vec.cross(self.height_vec)).ok_or(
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
            let f_side = store.add_face(Face {
                surface: Arc::new(PlanarFaceSurface {
                    frame,
                    domain: UvRange::new(
                        ParamRange::try_new(0.0, edge_len)?,
                        ParamRange::try_new(0.0, h_len)?,
                    ),
                }),
                outer_wire: wire,
                inner_wires: Vec::new(),
                orientation: Orientation::Forward,
                tolerance: tol,
            });
            faces.push(Oriented::forward(f_side));
        }

        let shell = store.add_shell(Shell::new(faces, true));
        Ok(store.add_solid(Solid::new(shell, Vec::new())))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use occt_topo::validate_solid;

    #[test]
    fn box_topology_euler_and_bbox() {
        let mut store = BRepStore::new();
        let solid = MakeBox::new(Point3::new(1.0, 2.0, 3.0), 4.0, 5.0, 6.0)
            .build(&mut store)
            .expect("valid box");
        let report = validate_solid(&store, solid).expect("valid topology");
        assert_eq!(report.vertex_count, 8);
        assert_eq!(report.edge_count, 12);
        assert_eq!(report.face_count, 6);
        assert_eq!(report.euler_characteristic, 2);
        assert!(report.is_closed_manifold);

        let bbox = store.solid_bbox(solid).expect("bbox");
        assert_eq!(bbox.min, Point3::new(1.0, 2.0, 3.0));
        assert_eq!(bbox.max, Point3::new(5.0, 7.0, 9.0));
    }

    #[test]
    fn cylinder_and_sphere_topology() {
        let mut store = BRepStore::new();
        let cyl = MakeCylinder::new(Ax3::STANDARD, 2.0, 5.0)
            .build(&mut store)
            .expect("valid cyl");
        let r_cyl = validate_solid(&store, cyl).expect("cyl report");
        assert_eq!(r_cyl.vertex_count, 2);
        assert_eq!(r_cyl.edge_count, 3);
        assert_eq!(r_cyl.face_count, 3);
        assert_eq!(r_cyl.euler_characteristic, 2);
        assert!(r_cyl.is_closed_manifold);

        let sph = MakeSphere::new(Point3::ORIGIN, 3.0)
            .build(&mut store)
            .expect("valid sphere");
        let r_sph = validate_solid(&store, sph).expect("sph report");
        assert_eq!(r_sph.vertex_count, 2);
        assert_eq!(r_sph.edge_count, 1);
        assert_eq!(r_sph.face_count, 1);
        assert_eq!(r_sph.euler_characteristic, 2);
        assert!(r_sph.is_closed_manifold);
    }

    #[test]
    fn prism_extrusion_euler_manifold() {
        let mut store = BRepStore::new();
        let tri = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(1.0, 2.0, 0.0),
        ];
        let prism = MakePrism::extrude_polygon(&tri, Vec3::new(0.0, 0.0, 4.0))
            .build(&mut store)
            .expect("valid prism");
        let report = validate_solid(&store, prism).expect("prism report");
        assert_eq!(report.vertex_count, 6);
        assert_eq!(report.edge_count, 9);
        assert_eq!(report.face_count, 5);
        assert_eq!(report.euler_characteristic, 2);
        assert!(report.is_closed_manifold);
    }
}
