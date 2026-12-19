//! Analytic curved B-Rep primitive builders: `MakeCylinder`, `MakeCone`, `MakeSphere`, `MakeTorus`.

use std::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use occt_core::{KernelError, KernelResult, ParamRange, Surface, UvRange};
use occt_geom::{Circle3d, Cone, Cylinder, Plane, Sphere, Torus};
use occt_math::{Ax3, Dir3, Point3, Tolerance};
use occt_topo::{BRepStore, Edge, Face, Orientation, Oriented, Shell, Solid, SolidId, Wire};

use crate::make_linear_edge;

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
        let side_uv = UvRange::new(
            ParamRange::try_new(0.0, TAU)?,
            ParamRange::try_new(0.0, self.height)?,
        );
        let side_surf = Arc::new(Cylinder::new(self.frame, self.radius, side_uv)?);
        build_frustum_like(
            store,
            self.frame,
            self.radius,
            self.radius,
            self.height,
            side_surf,
        )
    }
}

/// Right circular cone or frustum builder (`BRepPrimAPI_MakeCone`).
#[derive(Debug, Clone, Copy)]
pub struct MakeCone {
    pub frame: Ax3,
    pub r1: f64,
    pub r2: f64,
    pub height: f64,
}

impl MakeCone {
    #[must_use]
    pub const fn new(frame: Ax3, r1: f64, r2: f64, height: f64) -> Self {
        Self {
            frame,
            r1,
            r2,
            height,
        }
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SolidId> {
        if !self.r1.is_finite()
            || !self.r2.is_finite()
            || !self.height.is_finite()
            || self.r1 < 0.0
            || self.r2 < 0.0
            || self.height <= 0.0
            || (self.r1 <= Tolerance::STANDARD.confusion
                && self.r2 <= Tolerance::STANDARD.confusion)
        {
            return Err(KernelError::InvalidParameter {
                context: "MakeCone::build",
                detail: "height > 0, r1/r2 >= 0, and at least one radius must be positive"
                    .to_owned(),
            });
        }
        if (self.r1 - self.r2).abs() <= Tolerance::STANDARD.confusion {
            return MakeCylinder::new(self.frame, self.r1.max(self.r2), self.height).build(store);
        }
        let dr = self.r2 - self.r1;
        let slant = dr.hypot(self.height);
        let semi_angle = dr.atan2(self.height);
        let side_uv = UvRange::new(
            ParamRange::try_new(0.0, TAU)?,
            ParamRange::try_new(0.0, slant)?,
        );
        let side_surf = Arc::new(Cone::new(self.frame, self.r1, semi_angle, side_uv)?);
        build_frustum_like(store, self.frame, self.r1, self.r2, self.height, side_surf)
    }
}

fn build_frustum_like(
    store: &mut BRepStore,
    frame: Ax3,
    r1: f64,
    r2: f64,
    height: f64,
    side_surf: Arc<dyn Surface>,
) -> KernelResult<SolidId> {
    let tol = Tolerance::STANDARD.confusion;
    let circle_range = ParamRange::try_new(0.0, TAU)?;
    let top_frame = Ax3 {
        origin: frame.to_world_point(0.0, 0.0, height),
        ..frame
    };
    let bot_has_rad = r1 > tol;
    let top_has_rad = r2 > tol;

    let v_bot = store.add_vertex(frame.to_world_point(r1, 0.0, 0.0), tol);
    let v_top = store.add_vertex(frame.to_world_point(r2, 0.0, height), tol);
    let e_bot = if bot_has_rad {
        store.add_edge(Edge {
            start: v_bot,
            end: v_bot,
            curve: Some(Arc::new(Circle3d::full(frame, r1)?)),
            range: circle_range,
            tolerance: tol,
            is_degenerated: false,
        })
    } else {
        store.add_edge(Edge {
            start: v_bot,
            end: v_bot,
            curve: None,
            range: circle_range,
            tolerance: tol,
            is_degenerated: true,
        })
    };
    let e_top = if top_has_rad {
        store.add_edge(Edge {
            start: v_top,
            end: v_top,
            curve: Some(Arc::new(Circle3d::full(top_frame, r2)?)),
            range: circle_range,
            tolerance: tol,
            is_degenerated: false,
        })
    } else {
        store.add_edge(Edge {
            start: v_top,
            end: v_top,
            curve: None,
            range: circle_range,
            tolerance: tol,
            is_degenerated: true,
        })
    };
    let e_seam = make_linear_edge(store, v_bot, v_top, tol)?;

    let side_wire = store.add_wire(Wire::new(
        vec![
            Oriented::forward(e_bot),
            Oriented::forward(e_seam),
            Oriented::reversed(e_top),
            Oriented::reversed(e_seam),
        ],
        true,
    ));
    let f_side = store.add_face(Face {
        surface: side_surf,
        outer_wire: side_wire,
        inner_wires: Vec::new(),
        orientation: Orientation::Forward,
        tolerance: tol,
    });
    let mut shell_faces = vec![Oriented::forward(f_side)];

    if top_has_rad {
        let cap_uv = UvRange::new(ParamRange::try_new(-r2, r2)?, ParamRange::try_new(-r2, r2)?);
        let top_wire = store.add_wire(Wire::new(vec![Oriented::forward(e_top)], true));
        let f_top = store.add_face(Face {
            surface: Arc::new(Plane::new(top_frame, cap_uv)),
            outer_wire: top_wire,
            inner_wires: Vec::new(),
            orientation: Orientation::Forward,
            tolerance: tol,
        });
        shell_faces.push(Oriented::forward(f_top));
    }

    if bot_has_rad {
        let bot_frame =
            Ax3::try_from_origin_z_x(frame.origin, -frame.z_dir, frame.x_dir).unwrap_or(frame);
        let cap_uv = UvRange::new(ParamRange::try_new(-r1, r1)?, ParamRange::try_new(-r1, r1)?);
        let bot_wire = store.add_wire(Wire::new(vec![Oriented::reversed(e_bot)], true));
        let f_bot = store.add_face(Face {
            surface: Arc::new(Plane::new(bot_frame, cap_uv)),
            outer_wire: bot_wire,
            inner_wires: Vec::new(),
            orientation: Orientation::Forward,
            tolerance: tol,
        });
        shell_faces.push(Oriented::forward(f_bot));
    }

    let shell = store.add_shell(Shell::new(shell_faces, true));
    Ok(store.add_solid(Solid::new(shell, Vec::new())))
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
        let v_south = store.add_vertex(
            Point3::new(self.center.x, self.center.y, self.center.z - self.radius),
            tol,
        );
        let v_north = store.add_vertex(
            Point3::new(self.center.x, self.center.y, self.center.z + self.radius),
            tol,
        );

        let meridian_frame =
            Ax3::try_from_origin_z_x(self.center, Dir3::NEG_Y, Dir3::X).unwrap_or(frame);
        let meridian_range = ParamRange::try_new(-FRAC_PI_2, FRAC_PI_2)?;
        let e_seam = store.add_edge(Edge {
            start: v_south,
            end: v_north,
            curve: Some(Arc::new(Circle3d::new(
                meridian_frame,
                self.radius,
                meridian_range,
            )?)),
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
        let uv = UvRange::new(
            ParamRange::try_new(0.0, TAU)?,
            ParamRange::try_new(-FRAC_PI_2, FRAC_PI_2)?,
        );
        let face = store.add_face(Face {
            surface: Arc::new(Sphere::new(frame, self.radius, uv)?),
            outer_wire: wire,
            inner_wires: Vec::new(),
            orientation: Orientation::Forward,
            tolerance: tol,
        });
        let shell = store.add_shell(Shell::new(vec![Oriented::forward(face)], true));
        Ok(store.add_solid(Solid::new(shell, Vec::new())))
    }
}

/// Torus builder (`BRepPrimAPI_MakeTorus`).
#[derive(Debug, Clone, Copy)]
pub struct MakeTorus {
    pub frame: Ax3,
    pub major_radius: f64,
    pub minor_radius: f64,
}

impl MakeTorus {
    #[must_use]
    pub const fn new(frame: Ax3, major_radius: f64, minor_radius: f64) -> Self {
        Self {
            frame,
            major_radius,
            minor_radius,
        }
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SolidId> {
        let uv = UvRange::new(
            ParamRange::try_new(0.0, TAU)?,
            ParamRange::try_new(0.0, TAU)?,
        );
        let surf = Torus::new(self.frame, self.major_radius, self.minor_radius, uv)?;
        let tol = Tolerance::STANDARD.confusion;
        let seam_pt = self
            .frame
            .to_world_point(self.major_radius + self.minor_radius, 0.0, 0.0);
        let v0 = store.add_vertex(seam_pt, tol);

        let circle_range = ParamRange::try_new(0.0, TAU)?;
        let e_u = store.add_edge(Edge {
            start: v0,
            end: v0,
            curve: Some(Arc::new(Circle3d::full(
                self.frame,
                self.major_radius + self.minor_radius,
            )?)),
            range: circle_range,
            tolerance: tol,
            is_degenerated: false,
        });
        let tube_center = self.frame.to_world_point(self.major_radius, 0.0, 0.0);
        let tube_frame = Ax3::try_from_origin_z_x(tube_center, -self.frame.y_dir, self.frame.x_dir)
            .ok_or(KernelError::DegenerateGeometry {
                context: "MakeTorus::build(tube_frame)",
            })?;
        let e_v = store.add_edge(Edge {
            start: v0,
            end: v0,
            curve: Some(Arc::new(Circle3d::full(tube_frame, self.minor_radius)?)),
            range: circle_range,
            tolerance: tol,
            is_degenerated: false,
        });

        let wire = store.add_wire(Wire::new(
            vec![
                Oriented::forward(e_u),
                Oriented::forward(e_v),
                Oriented::reversed(e_u),
                Oriented::reversed(e_v),
            ],
            true,
        ));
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
