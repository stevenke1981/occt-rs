//! Exact analytic solid of revolution builder (`BRepPrimAPI_MakeRevol`).

use std::f64::consts::TAU;
use std::sync::Arc;

use occt_core::{KernelError, KernelResult, ParamRange, Surface, UvRange};
use occt_geom::{Circle3d, Cone, Cylinder, Plane};
use occt_math::{Ax3, Tolerance};
use occt_topo::{BRepStore, Edge, Face, Orientation, Oriented, Shell, Solid, SolidId, Wire};

use crate::make_linear_edge;

/// Revolves a closed `(radius, z)` profile 360° around `frame.z_dir`, emitting exact analytic
/// `Plane` caps/steps, `Cylinder` walls, and `Cone` transitions.
#[derive(Debug, Clone)]
pub struct MakeRevol {
    frame: Ax3,
    profile: Vec<[f64; 2]>,
}

impl MakeRevol {
    #[must_use]
    pub fn new(frame: Ax3, profile_rz: &[[f64; 2]]) -> Self {
        Self {
            frame,
            profile: profile_rz.to_vec(),
        }
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SolidId> {
        let tol = Tolerance::STANDARD.confusion;
        let mut pts = self.profile;
        if pts.len() >= 2
            && (pts[0][0] - pts[pts.len() - 1][0]).abs() <= tol
            && (pts[0][1] - pts[pts.len() - 1][1]).abs() <= tol
        {
            pts.pop();
        }
        let n = pts.len();
        if n < 3 {
            return Err(KernelError::InvalidParameter {
                context: "MakeRevol::build",
                detail: "closed (r, z) profile requires at least 3 distinct points".to_owned(),
            });
        }
        for &[r, z] in &pts {
            if !r.is_finite() || !z.is_finite() || r < -tol {
                return Err(KernelError::InvalidParameter {
                    context: "MakeRevol::build",
                    detail: format!("profile points must be finite with r >= 0, got ({r}, {z})"),
                });
            }
        }
        let area2: f64 = (0..n)
            .map(|i| {
                let [r0, z0] = pts[i];
                let [r1, z1] = pts[(i + 1) % n];
                r0 * z1 - r1 * z0
            })
            .sum();
        if area2.abs() <= tol {
            return Err(KernelError::DegenerateGeometry {
                context: "MakeRevol::build(zero-area profile)",
            });
        }
        // Orient CCW in (r, z) so outward normal is right-hand side of each segment.
        if area2 < 0.0 {
            pts.reverse();
        }

        let circle_range = ParamRange::try_new(0.0, TAU)?;
        let mut verts = Vec::with_capacity(n);
        let mut rings = Vec::with_capacity(n);
        for &[r_raw, z] in &pts {
            let r = r_raw.max(0.0);
            let vid = store.add_vertex(self.frame.to_world_point(r, 0.0, z), tol);
            verts.push(vid);
            if r > tol {
                let ring_frame = Ax3 {
                    origin: self.frame.to_world_point(0.0, 0.0, z),
                    ..self.frame
                };
                let eid = store.add_edge(Edge {
                    start: vid,
                    end: vid,
                    curve: Some(Arc::new(Circle3d::full(ring_frame, r)?)),
                    range: circle_range,
                    tolerance: tol,
                    is_degenerated: false,
                });
                rings.push(Some(eid));
            } else {
                rings.push(None);
            }
        }

        let mut faces = Vec::new();
        for i in 0..n {
            let j = (i + 1) % n;
            let [r0_raw, z0] = pts[i];
            let [r1_raw, z1] = pts[j];
            let r0 = r0_raw.max(0.0);
            let r1 = r1_raw.max(0.0);
            let dr = r1 - r0;
            let dz = z1 - z0;
            if dr.hypot(dz) <= tol || (r0 <= tol && r1 <= tol) {
                continue;
            }
            if dz.abs() <= tol {
                faces.push(build_horizontal_face(
                    store, self.frame, z0, r0, r1, rings[i], rings[j], tol,
                )?);
            } else {
                faces.push(build_lateral_face(
                    store,
                    self.frame,
                    [r0, z0],
                    [r1, z1],
                    verts[i],
                    verts[j],
                    rings[i],
                    rings[j],
                    tol,
                )?);
            }
        }

        let shell = store.add_shell(Shell::new(faces, true));
        Ok(store.add_solid(Solid::new(shell, Vec::new())))
    }
}

#[allow(clippy::too_many_arguments)]
fn build_horizontal_face(
    store: &mut BRepStore,
    frame: Ax3,
    z: f64,
    r0: f64,
    r1: f64,
    ring0: Option<occt_topo::EdgeId>,
    ring1: Option<occt_topo::EdgeId>,
    tol: f64,
) -> KernelResult<Oriented<Face>> {
    let origin = frame.to_world_point(0.0, 0.0, z);
    let r_max = r0.max(r1);
    let uv = UvRange::new(
        ParamRange::try_new(-r_max, r_max)?,
        ParamRange::try_new(-r_max, r_max)?,
    );
    let (face_frame, outer_edge, inner_edge) = if r1 > r0 {
        let f = Ax3::try_from_origin_z_x(origin, -frame.z_dir, frame.x_dir).unwrap_or(frame);
        let outer = ring1.ok_or(KernelError::InvalidTopology {
            detail: "missing outer ring on horizontal cap".to_owned(),
        })?;
        (f, Oriented::reversed(outer), ring0.map(Oriented::forward))
    } else {
        let f = Ax3 { origin, ..frame };
        let outer = ring0.ok_or(KernelError::InvalidTopology {
            detail: "missing outer ring on horizontal cap".to_owned(),
        })?;
        (f, Oriented::forward(outer), ring1.map(Oriented::reversed))
    };
    let outer_wire = store.add_wire(Wire::new(vec![outer_edge], true));
    let mut inner_wires = Vec::new();
    if let Some(ie) = inner_edge {
        inner_wires.push(store.add_wire(Wire::new(vec![ie], true)));
    }
    let face = store.add_face(Face {
        surface: Arc::new(Plane::new(face_frame, uv)),
        outer_wire,
        inner_wires,
        orientation: Orientation::Forward,
        tolerance: tol,
    });
    Ok(Oriented::forward(face))
}

#[allow(clippy::too_many_arguments)]
fn build_lateral_face(
    store: &mut BRepStore,
    frame: Ax3,
    p0: [f64; 2],
    p1: [f64; 2],
    v0: occt_topo::VertexId,
    v1: occt_topo::VertexId,
    ring0: Option<occt_topo::EdgeId>,
    ring1: Option<occt_topo::EdgeId>,
    tol: f64,
) -> KernelResult<Oriented<Face>> {
    let [r0, z0] = p0;
    let [r1, z1] = p1;
    let circle_range = ParamRange::try_new(0.0, TAU)?;
    let (v_lo, v_hi, r_lo, z_lo, r_hi, z_hi, ring_lo, ring_hi, face_orient) = if z1 > z0 {
        (v0, v1, r0, z0, r1, z1, ring0, ring1, Orientation::Forward)
    } else {
        (v1, v0, r1, z1, r0, z0, ring1, ring0, Orientation::Reversed)
    };

    let lo_frame = Ax3 {
        origin: frame.to_world_point(0.0, 0.0, z_lo),
        ..frame
    };
    let dz = z_hi - z_lo;
    let dr = r_hi - r_lo;
    let surf: Arc<dyn Surface> = if dr.abs() <= tol {
        let uv = UvRange::new(circle_range, ParamRange::try_new(0.0, dz)?);
        Arc::new(Cylinder::new(lo_frame, r_lo, uv)?)
    } else {
        let slant = dr.hypot(dz);
        let semi_angle = dr.atan2(dz);
        let uv = UvRange::new(circle_range, ParamRange::try_new(0.0, slant)?);
        Arc::new(Cone::new(lo_frame, r_lo, semi_angle, uv)?)
    };

    let e_lo = match ring_lo {
        Some(eid) => eid,
        None => store.add_edge(Edge {
            start: v_lo,
            end: v_lo,
            curve: None,
            range: circle_range,
            tolerance: tol,
            is_degenerated: true,
        }),
    };
    let e_hi = match ring_hi {
        Some(eid) => eid,
        None => store.add_edge(Edge {
            start: v_hi,
            end: v_hi,
            curve: None,
            range: circle_range,
            tolerance: tol,
            is_degenerated: true,
        }),
    };
    let e_seam = make_linear_edge(store, v_lo, v_hi, tol)?;
    // Effective ring orientation: Forward at segment start (i), Reversed at segment end (j).
    // When face_orient is Reversed (z1 < z0), v_lo == v1 (end) and v_hi == v0 (start),
    // so using e_lo Forward & e_hi Reversed gives effective Rev on e_lo and Fwd on e_hi!
    let wire = store.add_wire(Wire::new(
        vec![
            Oriented::forward(e_lo),
            Oriented::forward(e_seam),
            Oriented::reversed(e_hi),
            Oriented::reversed(e_seam),
        ],
        true,
    ));
    let face = store.add_face(Face {
        surface: surf,
        outer_wire: wire,
        inner_wires: Vec::new(),
        orientation: face_orient,
        tolerance: tol,
    });
    Ok(Oriented::forward(face))
}
