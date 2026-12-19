//! Analytic rounded-edge (`MakeFilletBox`), chamfered (`MakeChamferBox`),
//! and thickened cavity (`MakeHollowBox`, `BREP_WITH_VOIDS`) B-Rep builders.

use std::f64::consts::FRAC_PI_2;
use std::sync::Arc;

use occt_core::{KernelError, KernelResult, ParamRange, Surface, UvRange};
use occt_geom::{Circle3d, Cylinder, Plane, Sphere};
use occt_math::{Ax3, Dir3, Point3, Tolerance, Trsf};
use occt_topo::{
    BRepStore, Edge, EdgeId, Face, Orientation, Oriented, Shell, Solid, SolidId, VertexId, Wire,
    transform_solid,
};

use crate::{MakeBox, make_linear_edge};

/// Exact analytic filleted box (`6` `Plane` + `12` quarter-`Cylinder` + `8` octant-`Sphere` = `26` faces).
#[derive(Debug, Clone, Copy)]
pub struct MakeFilletBox {
    pub origin: Point3,
    pub dx: f64,
    pub dy: f64,
    pub dz: f64,
    pub radius: f64,
}

impl MakeFilletBox {
    #[must_use]
    pub const fn new(origin: Point3, dx: f64, dy: f64, dz: f64, radius: f64) -> Self {
        Self {
            origin,
            dx,
            dy,
            dz,
            radius,
        }
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SolidId> {
        build_beveled_box(
            store,
            self.origin,
            self.dx,
            self.dy,
            self.dz,
            self.radius,
            true,
        )
    }
}

/// Exact analytic chamfered box (`6` main `Plane` + `12` bevel `Plane` + `8` corner `Plane` = `26` faces).
#[derive(Debug, Clone, Copy)]
pub struct MakeChamferBox {
    pub origin: Point3,
    pub dx: f64,
    pub dy: f64,
    pub dz: f64,
    pub chamfer: f64,
}

impl MakeChamferBox {
    #[must_use]
    pub const fn new(origin: Point3, dx: f64, dy: f64, dz: f64, chamfer: f64) -> Self {
        Self {
            origin,
            dx,
            dy,
            dz,
            chamfer,
        }
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SolidId> {
        build_beveled_box(
            store,
            self.origin,
            self.dx,
            self.dy,
            self.dz,
            self.chamfer,
            false,
        )
    }
}

/// Thickened closed hollow box (`BRepOffsetAPI_MakeThickSolid`) with an outward `outer_shell`
/// and an inward-oriented cavity `inner_shell` (`BREP_WITH_VOIDS` in STEP AP214).
#[derive(Debug, Clone, Copy)]
pub struct MakeHollowBox {
    pub origin: Point3,
    pub dx: f64,
    pub dy: f64,
    pub dz: f64,
    pub wall_thickness: f64,
}

impl MakeHollowBox {
    #[must_use]
    pub const fn new(origin: Point3, dx: f64, dy: f64, dz: f64, wall_thickness: f64) -> Self {
        Self {
            origin,
            dx,
            dy,
            dz,
            wall_thickness,
        }
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SolidId> {
        let t = self.wall_thickness;
        if !t.is_finite() || t <= 0.0 || 2.0 * t >= self.dx.min(self.dy).min(self.dz) {
            return Err(KernelError::InvalidParameter {
                context: "MakeHollowBox::build",
                detail: "wall_thickness must be positive and < min(dx,dy,dz)/2".to_owned(),
            });
        }
        let outer = MakeBox::new(self.origin, self.dx, self.dy, self.dz).build(store)?;
        let inner_origin = Point3::new(self.origin.x + t, self.origin.y + t, self.origin.z + t);
        let raw_inner = MakeBox::new(
            inner_origin,
            self.dx - 2.0 * t,
            self.dy - 2.0 * t,
            self.dz - 2.0 * t,
        )
        .build(store)?;
        // Mirror in place across its own center plane to invert every inner face orientation inward.
        let inner_center = Point3::new(
            self.origin.x + 0.5 * self.dx,
            self.origin.y + 0.5 * self.dy,
            self.origin.z + 0.5 * self.dz,
        );
        let mirrored_inner =
            transform_solid(store, raw_inner, &Trsf::mirror_plane(inner_center, Dir3::Z))?;
        let outer_shell = store.solid(outer)?.outer_shell;
        let inner_shell = store.solid(mirrored_inner)?.outer_shell;
        Ok(store.add_solid(Solid::new(outer_shell, vec![inner_shell])))
    }
}

/// Shared `(24V, 48E, 26F)` topology builder for both filleted and chamfered boxes.
///
/// For corner index `c = ix | (iy << 1) | (iz << 2)` (`ix, iy, iz in {0, 1}`),
/// inner corner `p_c` sits at distance `r` from all three outer faces. Each corner holds
/// 3 offset vertices: `v[c][0]` (`±r X`), `v[c][1]` (`±r Y`), `v[c][2]` (`±r Z`).
fn build_beveled_box(
    store: &mut BRepStore,
    origin: Point3,
    dx: f64,
    dy: f64,
    dz: f64,
    r: f64,
    rounded: bool,
) -> KernelResult<SolidId> {
    if !origin.is_finite()
        || !dx.is_finite()
        || !dy.is_finite()
        || !dz.is_finite()
        || !r.is_finite()
        || dx <= 0.0
        || dy <= 0.0
        || dz <= 0.0
        || r <= 0.0
        || 2.0 * r >= dx.min(dy).min(dz)
    {
        return Err(KernelError::InvalidParameter {
            context: if rounded {
                "MakeFilletBox::build"
            } else {
                "MakeChamferBox::build"
            },
            detail: "dimensions must be positive and 0 < r < min(dx,dy,dz)/2".to_owned(),
        });
    }
    let tol = Tolerance::STANDARD.confusion;
    let dims = [dx, dy, dz];
    let o_arr = origin.to_array();
    let idx = |ix: usize, iy: usize, iz: usize| ix | (iy << 1) | (iz << 2);
    let sign = |bit: usize| if bit == 0 { -1.0 } else { 1.0 };

    let mut inner_pts = [Point3::ORIGIN; 8];
    let mut v: [[VertexId; 3]; 8] = [[VertexId::new(0, 0); 3]; 8];
    let mut v_pts: [[Point3; 3]; 8] = [[Point3::ORIGIN; 3]; 8];

    for ix in 0..2 {
        for iy in 0..2 {
            for iz in 0..2 {
                let c = idx(ix, iy, iz);
                let cx = o_arr[0] + if ix == 0 { r } else { dims[0] - r };
                let cy = o_arr[1] + if iy == 0 { r } else { dims[1] - r };
                let cz = o_arr[2] + if iz == 0 { r } else { dims[2] - r };
                inner_pts[c] = Point3::new(cx, cy, cz);
                let sx = sign(ix);
                let sy = sign(iy);
                let sz = sign(iz);
                v_pts[c][0] = Point3::new(cx + sx * r, cy, cz);
                v_pts[c][1] = Point3::new(cx, cy + sy * r, cz);
                v_pts[c][2] = Point3::new(cx, cy, cz + sz * r);
                for a in 0..3 {
                    v[c][a] = store.add_vertex(v_pts[c][a], tol);
                }
            }
        }
    }

    // 24 corner edges: arc_e[c][pair] connects axis pairs (0->1, 1->2, 2->0).
    let mut arc_e = [[EdgeId::new(0, 0); 3]; 8];
    for c in 0..8 {
        for (pair, (a, b)) in [(0usize, 1usize), (1, 2), (2, 0)].into_iter().enumerate() {
            arc_e[c][pair] = if rounded {
                make_quarter_arc_edge(
                    store,
                    inner_pts[c],
                    v[c][a],
                    v_pts[c][a],
                    v[c][b],
                    v_pts[c][b],
                    r,
                    tol,
                )?
            } else {
                make_linear_edge(store, v[c][a], v[c][b], tol)?
            };
        }
    }

    // 24 straight edges parallel to each axis (0=X, 1=Y, 2=Z), indexed explicitly by
    // (axis, b_other1, b_other2, norm_ax) for unambiguous lookup.
    let mut straight: [[[[EdgeId; 3]; 2]; 2]; 3] = [[[[EdgeId::new(0, 0); 3]; 2]; 2]; 3];
    for (axis, ax_slot) in straight.iter_mut().enumerate() {
        let o1 = (axis + 1) % 3;
        let o2 = (axis + 2) % 3;
        for (b1, b1_slot) in ax_slot.iter_mut().enumerate() {
            for (b2, norm_slot) in b1_slot.iter_mut().enumerate() {
                let mut bits = [0usize; 3];
                bits[o1] = b1;
                bits[o2] = b2;
                let c0 = idx(bits[0], bits[1], bits[2]);
                bits[axis] = 1;
                let c1 = idx(bits[0], bits[1], bits[2]);
                for norm_ax in [o1, o2] {
                    norm_slot[norm_ax] =
                        make_linear_edge(store, v[c0][norm_ax], v[c1][norm_ax], tol)?;
                }
            }
        }
    }

    let mut faces = Vec::with_capacity(26);

    // 6 shrunk outer Plane faces
    for axis in 0..3 {
        let o1 = (axis + 1) % 3;
        let o2 = (axis + 2) % 3;
        let mut n_arr = [0.0; 3];
        for side in [0usize, 1usize] {
            n_arr[axis] = sign(side);
            let normal = Dir3::try_new(n_arr[0], n_arr[1], n_arr[2]).unwrap_or(Dir3::Z);
            let (e_o1_0, e_o2_1, e_o1_1, e_o2_0) = (
                straight[o1][0][side][axis],
                straight[o2][side][1][axis],
                straight[o1][1][side][axis],
                straight[o2][side][0][axis],
            );
            // Verify CCW: (o1 x o2) = +axis.
            let edges = if side == 1 {
                vec![
                    Oriented::forward(e_o1_0),
                    Oriented::forward(e_o2_1),
                    Oriented::reversed(e_o1_1),
                    Oriented::reversed(e_o2_0),
                ]
            } else {
                vec![
                    Oriented::forward(e_o2_0),
                    Oriented::forward(e_o1_1),
                    Oriented::reversed(e_o2_1),
                    Oriented::reversed(e_o1_0),
                ]
            };
            let mut b_org = [0usize; 3];
            b_org[axis] = side;
            let p_org = v_pts[idx(b_org[0], b_org[1], b_org[2])][axis];
            let wire = store.add_wire(Wire::new(edges, true));
            let frame = Ax3::from_origin_and_z(p_org, normal);
            let uv = UvRange::new(
                ParamRange::try_new(-dims[o1] - dims[o2], dims[o1] + dims[o2])?,
                ParamRange::try_new(-dims[o1] - dims[o2], dims[o1] + dims[o2])?,
            );
            faces.push(Oriented::forward(store.add_face(Face {
                surface: Arc::new(Plane::new(frame, uv)),
                outer_wire: wire,
                inner_wires: Vec::new(),
                orientation: Orientation::Forward,
                tolerance: tol,
            })));
        }
    }

    // 12 edge fillets (quarter-Cylinders) or bevel quads (Planes)
    for (axis, ax_slot) in straight.iter().enumerate() {
        let o1 = (axis + 1) % 3;
        let o2 = (axis + 2) % 3;
        let edge_len = dims[axis] - 2.0 * r;
        for (b1, b1_slot) in ax_slot.iter().enumerate() {
            for (b2, norm_slot) in b1_slot.iter().enumerate() {
                let mut bits = [0usize; 3];
                bits[o1] = b1;
                bits[o2] = b2;
                let c0 = idx(bits[0], bits[1], bits[2]);
                bits[axis] = 1;
                let c1 = idx(bits[0], bits[1], bits[2]);
                let e_n1 = norm_slot[o1];
                let e_n2 = norm_slot[o2];
                // arc between o1 and o2 at each end:
                let a0 = arc_e[c0][o1]; // o1 -> o2 because pair 0=(0->1), 1=(1->2), 2=(2->0)
                let a1 = arc_e[c1][o1];
                // Check cross(dir_axis, dir_o1->o2): outward normal is (s1*o1 + s2*o2)/sqrt(2).
                let s1 = sign(b1);
                let s2 = sign(b2);
                // When s1*s2 > 0: moving along +axis then o1->o2 gives CCW?
                // (e_n1 fwd -> a1 fwd -> e_n2 rev -> a0 rev): tangent1 = +axis, tangent2 = (o2 - o1) = (-s1*o1 + s2*o2).
                // tangent1 x tangent2 = axis x (-s1*o1 + s2*o2) = -s1*o2 - s2*o1 (INWARD if s1*s2 > 0!).
                // Flip when s1 * s2 > 0 so outward normal points along (s1*o1 + s2*o2)!
                let flip_loop = s1 * s2 > 0.0;
                let edges = if flip_loop {
                    vec![
                        Oriented::forward(e_n2),
                        Oriented::reversed(a1),
                        Oriented::reversed(e_n1),
                        Oriented::forward(a0),
                    ]
                } else {
                    vec![
                        Oriented::forward(e_n1),
                        Oriented::forward(a1),
                        Oriented::reversed(e_n2),
                        Oriented::reversed(a0),
                    ]
                };
                let wire = store.add_wire(Wire::new(edges, true));
                let surf: Arc<dyn Surface> = if rounded {
                    let mut z_a = [0.0; 3];
                    z_a[axis] = 1.0;
                    let z_dir = Dir3::try_new(z_a[0], z_a[1], z_a[2]).unwrap_or(Dir3::Z);
                    // Cylinder frame starts at x_dir pointing from inner_pts[c0] to either v[c0][o1] or v[c0][o2]
                    // such that z_dir x x_dir == y_dir points toward the other endpoint!
                    let x_try =
                        Dir3::try_from_vec(v_pts[c0][o1] - inner_pts[c0]).unwrap_or(Dir3::X);
                    let y_cand = z_dir.cross(x_try);
                    let x_dir = if y_cand.dot(v_pts[c0][o2] - inner_pts[c0]) > 0.0 {
                        x_try
                    } else {
                        Dir3::try_from_vec(v_pts[c0][o2] - inner_pts[c0]).unwrap_or(Dir3::Y)
                    };
                    let cyl_frame = Ax3::try_from_origin_z_x(inner_pts[c0], z_dir, x_dir)
                        .unwrap_or_else(|| Ax3::from_origin_and_z(inner_pts[c0], z_dir));
                    Arc::new(Cylinder::new(
                        cyl_frame,
                        r,
                        UvRange::new(
                            ParamRange::try_new(0.0, FRAC_PI_2)?,
                            ParamRange::try_new(0.0, edge_len)?,
                        ),
                    )?)
                } else {
                    let mut n_a = [0.0; 3];
                    n_a[o1] = s1;
                    n_a[o2] = s2;
                    let n = Dir3::try_new(n_a[0], n_a[1], n_a[2]).unwrap_or(Dir3::Z);
                    let frame = Ax3::from_origin_and_z(v_pts[c0][o1], n);
                    let uv = UvRange::new(
                        ParamRange::try_new(-edge_len - r, edge_len + r)?,
                        ParamRange::try_new(-edge_len - r, edge_len + r)?,
                    );
                    Arc::new(Plane::new(frame, uv))
                };
                faces.push(Oriented::forward(store.add_face(Face {
                    surface: surf,
                    outer_wire: wire,
                    inner_wires: Vec::new(),
                    orientation: Orientation::Forward,
                    tolerance: tol,
                })));
            }
        }
    }

    // 8 corner octant-Spheres or corner triangles (Planes)
    for ix in 0..2 {
        for iy in 0..2 {
            for iz in 0..2 {
                let c = idx(ix, iy, iz);
                let (sx, sy, sz) = (sign(ix), sign(iy), sign(iz));
                let ccw = sx * sy * sz > 0.0;
                // arc_e[c]: 0=(x->y), 1=(y->z), 2=(z->x).
                let edges = if ccw {
                    vec![
                        Oriented::forward(arc_e[c][0]),
                        Oriented::forward(arc_e[c][1]),
                        Oriented::forward(arc_e[c][2]),
                    ]
                } else {
                    vec![
                        Oriented::reversed(arc_e[c][2]),
                        Oriented::reversed(arc_e[c][1]),
                        Oriented::reversed(arc_e[c][0]),
                    ]
                };
                let wire = store.add_wire(Wire::new(edges, true));
                let surf: Arc<dyn Surface> = if rounded {
                    // Build right-handed octant sphere frame: z = sz*Z, x = sx*X or sy*Y so y points to the other.
                    let z_dir = Dir3::try_new(0.0, 0.0, sz).unwrap_or(Dir3::Z);
                    let x_try = Dir3::try_new(sx, 0.0, 0.0).unwrap_or(Dir3::X);
                    let x_dir = if z_dir.cross(x_try).y * sy > 0.0 {
                        x_try
                    } else {
                        Dir3::try_new(0.0, sy, 0.0).unwrap_or(Dir3::Y)
                    };
                    let sph_frame = Ax3::try_from_origin_z_x(inner_pts[c], z_dir, x_dir)
                        .unwrap_or_else(|| Ax3::from_origin_and_z(inner_pts[c], z_dir));
                    Arc::new(Sphere::new(
                        sph_frame,
                        r,
                        UvRange::new(
                            ParamRange::try_new(0.0, FRAC_PI_2)?,
                            ParamRange::try_new(0.0, FRAC_PI_2)?,
                        ),
                    )?)
                } else {
                    let n = Dir3::try_new(sx, sy, sz).unwrap_or(Dir3::Z);
                    let frame = Ax3::from_origin_and_z(v_pts[c][0], n);
                    let uv = UvRange::new(
                        ParamRange::try_new(-2.0 * r, 2.0 * r)?,
                        ParamRange::try_new(-2.0 * r, 2.0 * r)?,
                    );
                    Arc::new(Plane::new(frame, uv))
                };
                faces.push(Oriented::forward(store.add_face(Face {
                    surface: surf,
                    outer_wire: wire,
                    inner_wires: Vec::new(),
                    orientation: Orientation::Forward,
                    tolerance: tol,
                })));
            }
        }
    }

    let shell = store.add_shell(Shell::new(faces, true));
    Ok(store.add_solid(Solid::new(shell, Vec::new())))
}

#[allow(clippy::too_many_arguments)]
fn make_quarter_arc_edge(
    store: &mut BRepStore,
    center: Point3,
    va: VertexId,
    pa: Point3,
    vb: VertexId,
    pb: Point3,
    r: f64,
    tol: f64,
) -> KernelResult<EdgeId> {
    let x_dir = Dir3::try_from_vec(pa - center).ok_or(KernelError::DegenerateGeometry {
        context: "make_quarter_arc_edge(x)",
    })?;
    let y_dir = Dir3::try_from_vec(pb - center).ok_or(KernelError::DegenerateGeometry {
        context: "make_quarter_arc_edge(y)",
    })?;
    let z_dir = Dir3::try_from_vec(x_dir.cross(y_dir)).ok_or(KernelError::DegenerateGeometry {
        context: "make_quarter_arc_edge(z)",
    })?;
    let frame =
        Ax3::try_from_origin_z_x(center, z_dir, x_dir).ok_or(KernelError::DegenerateGeometry {
            context: "make_quarter_arc_edge(frame)",
        })?;
    let range = ParamRange::try_new(0.0, FRAC_PI_2)?;
    let curve = Circle3d::new(frame, r, range)?;
    Ok(store.add_edge(Edge {
        start: va,
        end: vb,
        curve: Some(Arc::new(curve)),
        range,
        tolerance: tol,
        is_degenerated: false,
    }))
}
