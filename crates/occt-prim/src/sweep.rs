//! Tapered wedge, multi-section loft (`ThruSections`), and RMF-swept pipe builders.

use std::sync::Arc;

use occt_core::{KernelError, KernelResult, ParamRange, UvRange};
use occt_geom::Plane;
use occt_math::{Ax3, Dir3, Point3, Tolerance, Vec3};
use occt_topo::{BRepStore, Face, Orientation, Oriented, Shell, Solid, SolidId, Wire};

use crate::make_linear_edge;

/// Tapered rectangular wedge builder (`BRepPrimAPI_MakeWedge`).
///
/// Base spans `[0, dx] x [0, dy]` at `z = 0`; top spans `[0, ltx] x [0, dy]` at `z = dz`.
/// When `ltx == 0`, produces a triangular prism wedge (`V=6, E=9, F=5`).
#[derive(Debug, Clone, Copy)]
pub struct MakeWedge {
    pub origin: Point3,
    pub dx: f64,
    pub dy: f64,
    pub dz: f64,
    pub ltx: f64,
}

impl MakeWedge {
    #[must_use]
    pub const fn new(origin: Point3, dx: f64, dy: f64, dz: f64, ltx: f64) -> Self {
        Self {
            origin,
            dx,
            dy,
            dz,
            ltx,
        }
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SolidId> {
        let tol = Tolerance::STANDARD.confusion;
        if !self.origin.is_finite()
            || !self.dx.is_finite()
            || !self.dy.is_finite()
            || !self.dz.is_finite()
            || !self.ltx.is_finite()
            || self.dx <= 0.0
            || self.dy <= 0.0
            || self.dz <= 0.0
            || self.ltx < 0.0
        {
            return Err(KernelError::InvalidParameter {
                context: "MakeWedge::build",
                detail: "dx/dy/dz must be > 0, ltx >= 0, all finite".to_owned(),
            });
        }
        let o = self.origin;
        if self.ltx <= tol {
            let p0 = o;
            let p1 = Point3::new(o.x + self.dx, o.y, o.z);
            let p2 = Point3::new(o.x, o.y, o.z + self.dz);
            let base = [p0, p1, p2];
            return crate::MakePrism::extrude_polygon(&base, Vec3::new(0.0, self.dy, 0.0))
                .build(store);
        }
        let s0 = vec![
            o,
            Point3::new(o.x + self.dx, o.y, o.z),
            Point3::new(o.x + self.dx, o.y + self.dy, o.z),
            Point3::new(o.x, o.y + self.dy, o.z),
        ];
        let s1 = vec![
            Point3::new(o.x, o.y, o.z + self.dz),
            Point3::new(o.x + self.ltx, o.y, o.z + self.dz),
            Point3::new(o.x + self.ltx, o.y + self.dy, o.z + self.dz),
            Point3::new(o.x, o.y + self.dy, o.z + self.dz),
        ];
        MakeLoft::new(vec![s0, s1]).build(store)
    }
}

/// Multi-section lofted solid builder (`BRepOffsetAPI_ThruSections`).
///
/// Connects consecutive closed polygon rings with guaranteed-planar triangular lateral faces
/// so twisted or non-uniform sections remain strictly valid B-Rep `Plane` faces.
#[derive(Debug, Clone)]
pub struct MakeLoft {
    sections: Vec<Vec<Point3>>,
}

impl MakeLoft {
    #[must_use]
    pub fn new(sections: Vec<Vec<Point3>>) -> Self {
        Self { sections }
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SolidId> {
        if self.sections.len() < 2 {
            return Err(KernelError::InvalidParameter {
                context: "MakeLoft::build",
                detail: "loft requires at least 2 cross-sections".to_owned(),
            });
        }
        let n = self.sections[0].len();
        if n < 3 || self.sections.iter().any(|s| s.len() != n) {
            return Err(KernelError::InvalidParameter {
                context: "MakeLoft::build",
                detail: "all sections must have identical vertex count >= 3".to_owned(),
            });
        }
        let tol = Tolerance::STANDARD.confusion;
        let c_first = section_centroid(&self.sections[0]);
        let c_last = section_centroid(&self.sections[self.sections.len() - 1]);
        let spine_dir =
            Dir3::try_from_vec(c_last - c_first).ok_or(KernelError::DegenerateGeometry {
                context: "MakeLoft::build(coincident section centroids)",
            })?;

        let mut sections = self.sections;
        let n0 = polygon_newell(&sections[0]);
        if n0.dot(spine_dir.as_vec()) < 0.0 {
            for sec in &mut sections {
                sec.reverse();
            }
        }

        let m = sections.len();
        let mut verts = Vec::with_capacity(m);
        for sec in &sections {
            verts.push(
                sec.iter()
                    .map(|&p| store.add_vertex(p, tol))
                    .collect::<Vec<_>>(),
            );
        }

        // Create ring edges for each section.
        let mut ring_e = Vec::with_capacity(m);
        for ring in &verts {
            let mut edges = Vec::with_capacity(n);
            for i in 0..n {
                let j = (i + 1) % n;
                edges.push(make_linear_edge(store, ring[i], ring[j], tol)?);
            }
            ring_e.push(edges);
        }

        let mut faces = Vec::with_capacity(2 + (m - 1) * n * 2);
        // Bottom cap (-normal): reversed ring 0 edges
        let bot_n = Dir3::try_from_vec(-polygon_newell(&sections[0])).ok_or(
            KernelError::DegenerateGeometry {
                context: "MakeLoft::build(bottom cap)",
            },
        )?;
        let bot_wire = store.add_wire(Wire::new(
            (0..n)
                .rev()
                .map(|i| Oriented::reversed(ring_e[0][i]))
                .collect(),
            true,
        ));
        faces.push(add_planar_face(store, &sections[0], bot_n, bot_wire, tol)?);

        // Top cap (+normal): forward ring m-1 edges
        let top_n = Dir3::try_from_vec(polygon_newell(&sections[m - 1])).ok_or(
            KernelError::DegenerateGeometry {
                context: "MakeLoft::build(top cap)",
            },
        )?;
        let top_wire = store.add_wire(Wire::new(
            (0..n)
                .map(|i| Oriented::forward(ring_e[m - 1][i]))
                .collect(),
            true,
        ));
        faces.push(add_planar_face(
            store,
            &sections[m - 1],
            top_n,
            top_wire,
            tol,
        )?);

        // Lateral triangular strips between consecutive sections s -> s + 1
        for s in 0..(m - 1) {
            let mut vert_e = Vec::with_capacity(n);
            let mut diag_e = Vec::with_capacity(n);
            for i in 0..n {
                let j = (i + 1) % n;
                vert_e.push(make_linear_edge(store, verts[s][i], verts[s + 1][i], tol)?);
                diag_e.push(make_linear_edge(store, verts[s][i], verts[s + 1][j], tol)?);
            }
            for i in 0..n {
                let j = (i + 1) % n;
                let (p00, p10, p11, p01) = (
                    sections[s][i],
                    sections[s][j],
                    sections[s + 1][j],
                    sections[s + 1][i],
                );
                // Triangle 1: p00 -> p10 -> p11
                let n1 = Dir3::try_from_vec((p10 - p00).cross(p11 - p00)).ok_or(
                    KernelError::DegenerateGeometry {
                        context: "MakeLoft::build(tri1)",
                    },
                )?;
                let w1 = store.add_wire(Wire::new(
                    vec![
                        Oriented::forward(ring_e[s][i]),
                        Oriented::forward(vert_e[j]),
                        Oriented::reversed(diag_e[i]),
                    ],
                    true,
                ));
                faces.push(add_planar_face(store, &[p00, p10, p11], n1, w1, tol)?);

                // Triangle 2: p00 -> p11 -> p01
                let n2 = Dir3::try_from_vec((p11 - p00).cross(p01 - p00)).ok_or(
                    KernelError::DegenerateGeometry {
                        context: "MakeLoft::build(tri2)",
                    },
                )?;
                let w2 = store.add_wire(Wire::new(
                    vec![
                        Oriented::forward(diag_e[i]),
                        Oriented::reversed(ring_e[s + 1][i]),
                        Oriented::reversed(vert_e[i]),
                    ],
                    true,
                ));
                faces.push(add_planar_face(store, &[p00, p11, p01], n2, w2, tol)?);
            }
        }

        let shell = store.add_shell(Shell::new(faces, true));
        Ok(store.add_solid(Solid::new(shell, Vec::new())))
    }
}

/// Pipe sweep builder sweeping a 2D closed profile along a 3D polyline spine using
/// rotation-minimizing parallel-transport frames (`BRepOffsetAPI_MakePipe`).
#[derive(Debug, Clone)]
pub struct MakePipe {
    profile_2d: Vec<[f64; 2]>,
    spine: Vec<Point3>,
}

impl MakePipe {
    #[must_use]
    pub fn new(profile_2d: &[[f64; 2]], spine: &[Point3]) -> Self {
        Self {
            profile_2d: profile_2d.to_vec(),
            spine: spine.to_vec(),
        }
    }

    pub fn build(self, store: &mut BRepStore) -> KernelResult<SolidId> {
        if self.profile_2d.len() < 3 || self.spine.len() < 2 {
            return Err(KernelError::InvalidParameter {
                context: "MakePipe::build",
                detail: "require profile >= 3 points and spine >= 2 points".to_owned(),
            });
        }
        let mut directions = Vec::with_capacity(self.spine.len() - 1);
        for pair in self.spine.windows(2) {
            directions.push(Dir3::try_from_vec(pair[1] - pair[0]).ok_or(
                KernelError::DegenerateGeometry {
                    context: "MakePipe::build(spine segment)",
                },
            )?);
        }

        let frame = Ax3::from_origin_and_z(self.spine[0], directions[0]);
        let mut ring: Vec<Point3> = self
            .profile_2d
            .iter()
            .map(|&[px, py]| frame.to_world_point(px, py, 0.0))
            .collect();
        let mut sections = vec![ring.clone()];
        // Each segment is a prism along its own direction, cut at every corner by
        // the bisecting plane, so the profile keeps its size on both sides.
        for (i, &direction) in directions.iter().enumerate() {
            let end = self.spine[i + 1];
            let d = direction.as_vec();
            let normal = match directions.get(i + 1) {
                Some(next) => Dir3::try_from_vec(d + next.as_vec()).ok_or(
                    KernelError::DegenerateGeometry {
                        context: "MakePipe::build(spine turns back on itself)",
                    },
                )?,
                None => direction,
            }
            .as_vec();
            for p in &mut ring {
                let travel = (end - *p).dot(normal) / d.dot(normal);
                if !travel.is_finite() || travel <= 0.0 {
                    return Err(KernelError::InvalidParameter {
                        context: "MakePipe::build",
                        detail: "a spine corner is too sharp for the profile and segment length"
                            .to_owned(),
                    });
                }
                *p = *p + d * travel;
            }
            sections.push(ring.clone());
        }

        MakeLoft::new(sections).build(store)
    }
}

fn section_centroid(pts: &[Point3]) -> Point3 {
    let mut sum = Vec3::ZERO;
    for &p in pts {
        sum = sum + (p - Point3::ORIGIN);
    }
    Point3::ORIGIN + sum / pts.len() as f64
}

fn polygon_newell(pts: &[Point3]) -> Vec3 {
    let n = pts.len();
    let mut out = Vec3::ZERO;
    for i in 0..n {
        let a = pts[i];
        let b = pts[(i + 1) % n];
        out = out
            + Vec3::new(
                (a.y - b.y) * (a.z + b.z),
                (a.z - b.z) * (a.x + b.x),
                (a.x - b.x) * (a.y + b.y),
            );
    }
    out
}

fn add_planar_face(
    store: &mut BRepStore,
    pts: &[Point3],
    normal: Dir3,
    outer_wire: occt_topo::WireId,
    tol: f64,
) -> KernelResult<Oriented<Face>> {
    let frame = Ax3::from_origin_and_z(pts[0], normal);
    let (mut u0, mut u1) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut v0, mut v1) = (f64::INFINITY, f64::NEG_INFINITY);
    for &p in pts {
        let (u, v, _) = frame.to_local_coords(p);
        u0 = u0.min(u);
        u1 = u1.max(u);
        v0 = v0.min(v);
        v1 = v1.max(v);
    }
    let uv = UvRange::new(
        ParamRange::try_new(u0, u1.max(u0 + 1e-9))?,
        ParamRange::try_new(v0, v1.max(v0 + 1e-9))?,
    );
    let fid = store.add_face(Face {
        surface: Arc::new(Plane::new(frame, uv)),
        outer_wire,
        inner_wires: Vec::new(),
        orientation: Orientation::Forward,
        tolerance: tol,
    });
    Ok(Oriented::forward(fid))
}
