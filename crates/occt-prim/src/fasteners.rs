//! Mechanical fastener & flange builders: `MakeHexPrism`, `MakeHexNut` (hex prism with central
//! analytic cylindrical bore), and `MakeFlange` (annular disc with bolt-hole circle pattern).

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use occt_core::{KernelError, KernelResult, ParamRange, UvRange};
use occt_geom::{Circle3d, Cylinder, Plane};
use occt_math::{Ax3, Dir3, Point3, Tolerance, Vec3};
use occt_topo::{BRepStore, Face, Orientation, Oriented, Shell, Solid, SolidId, Wire, WireId};

use crate::{MakePrism, make_linear_edge};

/// Regular hexagonal prism centered at `origin` in XY extending to `origin.z + height`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MakeHexPrism {
    pub origin: Point3,
    pub flat_to_flat: f64,
    pub height: f64,
}

impl MakeHexPrism {
    #[must_use]
    pub const fn new(origin: Point3, flat_to_flat: f64, height: f64) -> Self {
        Self {
            origin,
            flat_to_flat,
            height,
        }
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SolidId> {
        let pts = hex_polygon(self.origin, self.flat_to_flat, "MakeHexPrism::build")?;
        if !self.height.is_finite() || self.height <= 0.0 {
            return Err(KernelError::InvalidParameter {
                context: "MakeHexPrism::build",
                detail: "height must be finite and > 0".to_owned(),
            });
        }
        MakePrism::extrude_polygon(&pts, Vec3::new(0.0, 0.0, self.height)).build(store)
    }
}

/// Exact analytic hexagonal nut (`6` planar side walls, `1` cylindrical bore wall, `2` holed caps).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MakeHexNut {
    pub origin: Point3,
    pub flat_to_flat: f64,
    pub height: f64,
    pub bore_radius: f64,
}

impl MakeHexNut {
    #[must_use]
    pub const fn new(origin: Point3, flat_to_flat: f64, height: f64, bore_radius: f64) -> Self {
        Self {
            origin,
            flat_to_flat,
            height,
            bore_radius,
        }
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SolidId> {
        let pts = hex_polygon(self.origin, self.flat_to_flat, "MakeHexNut::build")?;
        if !self.height.is_finite()
            || self.height <= 0.0
            || !self.bore_radius.is_finite()
            || self.bore_radius <= 0.0
            || self.bore_radius >= 0.5 * self.flat_to_flat
        {
            return Err(KernelError::InvalidParameter {
                context: "MakeHexNut::build",
                detail: "require 0 < bore_radius < flat_to_flat / 2 and height > 0".to_owned(),
            });
        }
        let tol = Tolerance::STANDARD.confusion;
        let h = self.height;
        let z0 = self.origin.z;
        let z1 = z0 + h;
        let n = pts.len();

        let bot_v: Vec<_> = pts.iter().map(|&p| store.add_vertex(p, tol)).collect();
        let top_v: Vec<_> = pts
            .iter()
            .map(|&p| store.add_vertex(Point3::new(p.x, p.y, z1), tol))
            .collect();
        let mut bot_edges = Vec::with_capacity(n);
        let mut top_edges = Vec::with_capacity(n);
        let mut vert_edges = Vec::with_capacity(n);
        for k in 0..n {
            let kn = (k + 1) % n;
            bot_edges.push(make_linear_edge(store, bot_v[k], bot_v[kn], tol)?);
            top_edges.push(make_linear_edge(store, top_v[k], top_v[kn], tol)?);
            vert_edges.push(make_linear_edge(store, bot_v[k], top_v[k], tol)?);
        }

        let mut faces = Vec::with_capacity(n + 3);
        for k in 0..n {
            let kn = (k + 1) % n;
            let pa = pts[k];
            let pb = pts[kn];
            let ev = pb - pa;
            let x_dir = Dir3::try_from_vec(ev).ok_or(KernelError::DegenerateGeometry {
                context: "MakeHexNut(edge)",
            })?;
            let out_n = Dir3::try_from_vec(ev.cross(Vec3::Z * h)).ok_or(
                KernelError::DegenerateGeometry {
                    context: "MakeHexNut(wall normal)",
                },
            )?;
            let frame = Ax3::try_from_origin_z_x(pa, out_n, x_dir).ok_or(
                KernelError::DegenerateGeometry {
                    context: "MakeHexNut(wall frame)",
                },
            )?;
            let uv = UvRange::new(
                ParamRange::try_new(0.0, ev.norm())?,
                ParamRange::try_new(0.0, h)?,
            );
            let w = store.add_wire(Wire::new(
                vec![
                    Oriented::forward(bot_edges[k]),
                    Oriented::forward(vert_edges[kn]),
                    Oriented::reversed(top_edges[k]),
                    Oriented::reversed(vert_edges[k]),
                ],
                true,
            ));
            let fid = store.add_face(Face {
                surface: Arc::new(Plane::new(frame, uv)),
                outer_wire: w,
                inner_wires: Vec::new(),
                orientation: Orientation::Forward,
                tolerance: tol,
            });
            faces.push(Oriented::forward(fid));
        }

        let (bore_f, bore_bot, bore_top) = add_vertical_hole(
            store,
            self.origin.x,
            self.origin.y,
            z0,
            h,
            self.bore_radius,
            tol,
        )?;
        faces.push(Oriented::forward(bore_f));

        let r_ext = self.flat_to_flat / 3.0_f64.sqrt();
        let cap_uv = UvRange::new(
            ParamRange::try_new(self.origin.x - r_ext, self.origin.x + r_ext)?,
            ParamRange::try_new(self.origin.y - r_ext, self.origin.y + r_ext)?,
        );
        let bot_outer = store.add_wire(Wire::new(
            bot_edges
                .iter()
                .rev()
                .map(|&e| Oriented::reversed(e))
                .collect(),
            true,
        ));
        let top_outer = store.add_wire(Wire::new(
            top_edges.iter().map(|&e| Oriented::forward(e)).collect(),
            true,
        ));
        let f_bot = store.add_face(Face {
            surface: Arc::new(Plane::new(
                Ax3::from_origin_and_z(Point3::new(0.0, 0.0, z0), Dir3::NEG_Z),
                cap_uv,
            )),
            outer_wire: bot_outer,
            inner_wires: vec![bore_bot],
            orientation: Orientation::Forward,
            tolerance: tol,
        });
        let f_top = store.add_face(Face {
            surface: Arc::new(Plane::new(
                Ax3::from_origin_and_z(Point3::new(0.0, 0.0, z1), Dir3::Z),
                cap_uv,
            )),
            outer_wire: top_outer,
            inner_wires: vec![bore_top],
            orientation: Orientation::Forward,
            tolerance: tol,
        });
        faces.push(Oriented::forward(f_bot));
        faces.push(Oriented::forward(f_top));

        let shell = store.add_shell(Shell::new(faces, true));
        Ok(store.add_solid(Solid::new(shell, Vec::new())))
    }
}

/// Exact analytic circular piping/machinery flange with central bore and `bolt_count` bolt holes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MakeFlange {
    pub outer_radius: f64,
    pub inner_radius: f64,
    pub thickness: f64,
    pub bolt_circle_radius: f64,
    pub bolt_count: usize,
    pub bolt_radius: f64,
}

impl MakeFlange {
    #[must_use]
    pub const fn new(
        outer_radius: f64,
        inner_radius: f64,
        thickness: f64,
        bolt_circle_radius: f64,
        bolt_count: usize,
        bolt_radius: f64,
    ) -> Self {
        Self {
            outer_radius,
            inner_radius,
            thickness,
            bolt_circle_radius,
            bolt_count,
            bolt_radius,
        }
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SolidId> {
        let valid_dims = self.outer_radius.is_finite()
            && self.inner_radius.is_finite()
            && self.thickness.is_finite()
            && self.bolt_circle_radius.is_finite()
            && self.bolt_radius.is_finite()
            && self.inner_radius > 0.0
            && self.outer_radius > self.inner_radius
            && self.thickness > 0.0
            && self.bolt_radius > 0.0;
        let valid_pcd = self.bolt_count == 0
            || (self.bolt_circle_radius - self.bolt_radius > self.inner_radius
                && self.bolt_circle_radius + self.bolt_radius < self.outer_radius);
        if !valid_dims || !valid_pcd {
            return Err(KernelError::InvalidParameter {
                context: "MakeFlange::build",
                detail: "invalid flange or bolt-circle dimensions".to_owned(),
            });
        }
        if self.bolt_count >= 2 {
            let chord = 2.0 * self.bolt_circle_radius * (PI / self.bolt_count as f64).sin();
            if chord <= 2.0 * self.bolt_radius {
                return Err(KernelError::InvalidParameter {
                    context: "MakeFlange::build",
                    detail: "bolt holes overlap".to_owned(),
                });
            }
        }

        let tol = Tolerance::STANDARD.confusion;
        let h = self.thickness;
        let r_out = self.outer_radius;
        let mut faces = Vec::with_capacity(self.bolt_count + 4);
        let mut bot_inners = Vec::with_capacity(self.bolt_count + 1);
        let mut top_inners = Vec::with_capacity(self.bolt_count + 1);

        // Outer cylinder (Forward orientation, matches bot Rev and top Fwd).
        let (out_f, out_bot, out_top) = add_outer_cylinder(store, r_out, h, tol)?;
        faces.push(Oriented::forward(out_f));

        // Central bore.
        let (bore_f, bore_bot, bore_top) =
            add_vertical_hole(store, 0.0, 0.0, 0.0, h, self.inner_radius, tol)?;
        faces.push(Oriented::forward(bore_f));
        bot_inners.push(bore_bot);
        top_inners.push(bore_top);

        // Bolt-hole circle pattern.
        for i in 0..self.bolt_count {
            let a = TAU * i as f64 / self.bolt_count as f64;
            let (s, c) = a.sin_cos();
            let (hf, hb, ht) = add_vertical_hole(
                store,
                self.bolt_circle_radius * c,
                self.bolt_circle_radius * s,
                0.0,
                h,
                self.bolt_radius,
                tol,
            )?;
            faces.push(Oriented::forward(hf));
            bot_inners.push(hb);
            top_inners.push(ht);
        }

        let cap_uv = UvRange::new(
            ParamRange::try_new(-r_out, r_out)?,
            ParamRange::try_new(-r_out, r_out)?,
        );
        let f_bot = store.add_face(Face {
            surface: Arc::new(Plane::new(
                Ax3 {
                    origin: Point3::ORIGIN,
                    x_dir: Dir3::X,
                    y_dir: Dir3::Y,
                    z_dir: Dir3::NEG_Z,
                },
                cap_uv,
            )),
            outer_wire: out_bot,
            inner_wires: bot_inners,
            orientation: Orientation::Forward,
            tolerance: tol,
        });
        let f_top = store.add_face(Face {
            surface: Arc::new(Plane::new(
                Ax3 {
                    origin: Point3::new(0.0, 0.0, h),
                    x_dir: Dir3::X,
                    y_dir: Dir3::Y,
                    z_dir: Dir3::Z,
                },
                cap_uv,
            )),
            outer_wire: out_top,
            inner_wires: top_inners,
            orientation: Orientation::Forward,
            tolerance: tol,
        });
        faces.push(Oriented::forward(f_bot));
        faces.push(Oriented::forward(f_top));

        let shell = store.add_shell(Shell::new(faces, true));
        Ok(store.add_solid(Solid::new(shell, Vec::new())))
    }
}

fn hex_polygon(origin: Point3, flat_to_flat: f64, ctx: &'static str) -> KernelResult<Vec<Point3>> {
    if !origin.is_finite() || !flat_to_flat.is_finite() || flat_to_flat <= 0.0 {
        return Err(KernelError::InvalidParameter {
            context: ctx,
            detail: "origin must be finite and flat_to_flat > 0".to_owned(),
        });
    }
    let circum = flat_to_flat / 3.0_f64.sqrt();
    Ok((0..6)
        .map(|i| {
            let a = TAU * i as f64 / 6.0;
            let (s, c) = a.sin_cos();
            Point3::new(origin.x + circum * c, origin.y + circum * s, origin.z)
        })
        .collect())
}

fn add_outer_cylinder(
    store: &mut BRepStore,
    radius: f64,
    height: f64,
    tol: f64,
) -> KernelResult<(occt_topo::FaceId, WireId, WireId)> {
    let f_bot = Ax3 {
        origin: Point3::ORIGIN,
        x_dir: Dir3::X,
        y_dir: Dir3::Y,
        z_dir: Dir3::Z,
    };
    let f_top = Ax3 {
        origin: Point3::new(0.0, 0.0, height),
        x_dir: Dir3::X,
        y_dir: Dir3::Y,
        z_dir: Dir3::Z,
    };
    let vb = store.add_vertex(Point3::new(radius, 0.0, 0.0), tol);
    let vt = store.add_vertex(Point3::new(radius, 0.0, height), tol);
    let full = ParamRange::try_new(0.0, TAU)?;
    let eb = store.add_edge(occt_topo::Edge {
        start: vb,
        end: vb,
        curve: Some(Arc::new(Circle3d::new(f_bot, radius, full)?)),
        range: full,
        tolerance: tol,
        is_degenerated: false,
    });
    let et = store.add_edge(occt_topo::Edge {
        start: vt,
        end: vt,
        curve: Some(Arc::new(Circle3d::new(f_top, radius, full)?)),
        range: full,
        tolerance: tol,
        is_degenerated: false,
    });
    let e_seam = make_linear_edge(store, vb, vt, tol)?;
    let cyl_wire = store.add_wire(Wire::new(
        vec![
            Oriented::forward(eb),
            Oriented::forward(e_seam),
            Oriented::reversed(et),
            Oriented::reversed(e_seam),
        ],
        true,
    ));
    let cyl_uv = UvRange::new(full, ParamRange::try_new(0.0, height)?);
    let fid = store.add_face(Face {
        surface: Arc::new(Cylinder::new(f_bot, radius, cyl_uv)?),
        outer_wire: cyl_wire,
        inner_wires: Vec::new(),
        orientation: Orientation::Forward,
        tolerance: tol,
    });
    let w_bot = store.add_wire(Wire::new(vec![Oriented::reversed(eb)], true));
    let w_top = store.add_wire(Wire::new(vec![Oriented::forward(et)], true));
    Ok((fid, w_bot, w_top))
}

fn add_vertical_hole(
    store: &mut BRepStore,
    cx: f64,
    cy: f64,
    z0: f64,
    height: f64,
    radius: f64,
    tol: f64,
) -> KernelResult<(occt_topo::FaceId, WireId, WireId)> {
    let f_bot = Ax3 {
        origin: Point3::new(cx, cy, z0),
        x_dir: Dir3::X,
        y_dir: Dir3::Y,
        z_dir: Dir3::Z,
    };
    let f_top = Ax3 {
        origin: Point3::new(cx, cy, z0 + height),
        x_dir: Dir3::X,
        y_dir: Dir3::Y,
        z_dir: Dir3::Z,
    };
    let vb = store.add_vertex(Point3::new(cx + radius, cy, z0), tol);
    let vt = store.add_vertex(Point3::new(cx + radius, cy, z0 + height), tol);
    let full = ParamRange::try_new(0.0, TAU)?;
    let eb = store.add_edge(occt_topo::Edge {
        start: vb,
        end: vb,
        curve: Some(Arc::new(Circle3d::new(f_bot, radius, full)?)),
        range: full,
        tolerance: tol,
        is_degenerated: false,
    });
    let et = store.add_edge(occt_topo::Edge {
        start: vt,
        end: vt,
        curve: Some(Arc::new(Circle3d::new(f_top, radius, full)?)),
        range: full,
        tolerance: tol,
        is_degenerated: false,
    });
    let e_seam = make_linear_edge(store, vb, vt, tol)?;
    // Face orientation = Reversed => effective eb is Forward, et is Reversed.
    let cyl_wire = store.add_wire(Wire::new(
        vec![
            Oriented::reversed(eb),
            Oriented::forward(e_seam),
            Oriented::forward(et),
            Oriented::reversed(e_seam),
        ],
        true,
    ));
    let cyl_uv = UvRange::new(full, ParamRange::try_new(0.0, height)?);
    let fid = store.add_face(Face {
        surface: Arc::new(Cylinder::new(f_bot, radius, cyl_uv)?),
        outer_wire: cyl_wire,
        inner_wires: Vec::new(),
        orientation: Orientation::Reversed,
        tolerance: tol,
    });
    let w_bot = store.add_wire(Wire::new(vec![Oriented::reversed(eb)], true));
    let w_top = store.add_wire(Wire::new(vec![Oriented::forward(et)], true));
    Ok((fid, w_bot, w_top))
}
