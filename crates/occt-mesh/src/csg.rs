//! Pure-Rust BSP-tree Constructive Solid Geometry (CSG) boolean engine on `TriangleMesh`
//! (`Fuse` / Union, `Cut` / Difference, `Common` / Intersection).

use occt_core::{KernelError, KernelResult, TriangleMesh};
use occt_math::{Dir3, Point3, Vec3};

const PLANE_EPS: f64 = 1e-6;
const DUP_SQ_EPS: f64 = 1e-18;
const AREA2_EPS: f64 = 1e-12;
const PIVOT_SAMPLE: usize = 16;

/// Boolean set operation matching OCCT `BOPAlgo_Operation`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum BooleanOp {
    Fuse,
    Cut,
    Common,
}

#[derive(Debug, Clone, Copy)]
struct CsgPlane {
    normal: Vec3,
    w: f64,
}

impl CsgPlane {
    fn from_points(a: Point3, b: Point3, c: Point3) -> Option<Self> {
        let dir = Dir3::try_from_vec((b - a).cross(c - a))?;
        let normal = dir.as_vec();
        let w = normal.dot(a - Point3::ORIGIN);
        Some(Self { normal, w })
    }

    fn flip(&mut self) {
        self.normal = -self.normal;
        self.w = -self.w;
    }

    fn signed_dist(&self, p: Point3) -> f64 {
        self.normal.dot(p - Point3::ORIGIN) - self.w
    }

    fn split_polygon(
        &self,
        poly: CsgPolygon,
        coplanar_same: Option<&mut Vec<CsgPolygon>>,
        front: &mut Vec<CsgPolygon>,
        back: &mut Vec<CsgPolygon>,
    ) {
        const COPLANAR: u8 = 0;
        const FRONT: u8 = 1;
        const BACK: u8 = 2;
        const SPANNING: u8 = 3;

        let mut poly_type = COPLANAR;
        let mut types = Vec::with_capacity(poly.verts.len());
        for &v in &poly.verts {
            let t = self.signed_dist(v);
            let cls = if t < -PLANE_EPS {
                BACK
            } else if t > PLANE_EPS {
                FRONT
            } else {
                COPLANAR
            };
            poly_type |= cls;
            types.push(cls);
        }

        match poly_type {
            COPLANAR => {
                if let Some(coplanar) = coplanar_same {
                    coplanar.push(poly);
                } else if self.normal.dot(poly.plane.normal) > 0.0 {
                    front.push(poly);
                } else {
                    back.push(poly);
                }
            }
            FRONT => front.push(poly),
            BACK => back.push(poly),
            SPANNING => {
                let mut f_verts = Vec::new();
                let mut b_verts = Vec::new();
                let n = poly.verts.len();
                for i in 0..n {
                    let j = (i + 1) % n;
                    let (ti, tj) = (types[i], types[j]);
                    let (vi, vj) = (poly.verts[i], poly.verts[j]);
                    if ti != BACK {
                        push_dedup(&mut f_verts, vi);
                    }
                    if ti != FRONT {
                        push_dedup(&mut b_verts, vi);
                    }
                    if (ti | tj) == SPANNING {
                        let denom = self.normal.dot(vj - vi);
                        if denom.abs() > 1e-15 {
                            let alpha = ((self.w - self.normal.dot(vi - Point3::ORIGIN)) / denom)
                                .clamp(0.0, 1.0);
                            let mid = vi + (vj - vi) * alpha;
                            push_dedup(&mut f_verts, mid);
                            push_dedup(&mut b_verts, mid);
                        }
                    }
                }
                clean_ring(&mut f_verts);
                clean_ring(&mut b_verts);
                if f_verts.len() >= 3 {
                    front.push(CsgPolygon {
                        verts: f_verts,
                        plane: poly.plane,
                    });
                }
                if b_verts.len() >= 3 {
                    back.push(CsgPolygon {
                        verts: b_verts,
                        plane: poly.plane,
                    });
                }
            }
            _ => {}
        }
    }
}

#[derive(Debug, Clone)]
struct CsgPolygon {
    verts: Vec<Point3>,
    plane: CsgPlane,
}

impl CsgPolygon {
    fn flip(&mut self) {
        self.verts.reverse();
        self.plane.flip();
    }
}

#[derive(Debug, Clone)]
struct BspNode {
    plane: Option<CsgPlane>,
    front: Option<Box<BspNode>>,
    back: Option<Box<BspNode>>,
    polygons: Vec<CsgPolygon>,
}

impl BspNode {
    fn empty() -> Self {
        Self {
            plane: None,
            front: None,
            back: None,
            polygons: Vec::new(),
        }
    }

    fn invert(&mut self) {
        let mut stack = vec![self];
        while let Some(node) = stack.pop() {
            for poly in &mut node.polygons {
                poly.flip();
            }
            if let Some(p) = &mut node.plane {
                p.flip();
            }
            std::mem::swap(&mut node.front, &mut node.back);
            if let Some(f) = node.front.as_deref_mut() {
                stack.push(f);
            }
            if let Some(b) = node.back.as_deref_mut() {
                stack.push(b);
            }
        }
    }

    fn build(&mut self, polygons: Vec<CsgPolygon>) {
        if polygons.is_empty() {
            return;
        }
        let mut work = vec![(self, polygons)];
        while let Some((node, mut polys)) = work.pop() {
            if polys.is_empty() {
                continue;
            }
            let plane = if let Some(p) = node.plane {
                p
            } else {
                let pivot = choose_pivot(&polys);
                let p = polys[pivot].plane;
                polys.swap(0, pivot);
                node.plane = Some(p);
                p
            };

            let mut front = Vec::new();
            let mut back = Vec::new();
            for poly in polys {
                plane.split_polygon(poly, Some(&mut node.polygons), &mut front, &mut back);
            }
            if !front.is_empty() {
                let f = node.front.get_or_insert_with(|| Box::new(Self::empty()));
                work.push((f.as_mut(), front));
            }
            if !back.is_empty() {
                let b = node.back.get_or_insert_with(|| Box::new(Self::empty()));
                work.push((b.as_mut(), back));
            }
        }
    }

    fn clip_polygons(&self, polygons: Vec<CsgPolygon>) -> Vec<CsgPolygon> {
        if self.plane.is_none() {
            return polygons;
        }
        let mut result = Vec::new();
        let mut stack = vec![(self, polygons)];
        while let Some((node, polys)) = stack.pop() {
            let Some(p) = node.plane else {
                result.extend(polys);
                continue;
            };
            let mut front = Vec::new();
            let mut back = Vec::new();
            for poly in polys {
                p.split_polygon(poly, None, &mut front, &mut back);
            }
            if !front.is_empty() {
                if let Some(f) = node.front.as_deref() {
                    stack.push((f, front));
                } else {
                    result.extend(front);
                }
            }
            if !back.is_empty()
                && let Some(b) = node.back.as_deref()
            {
                stack.push((b, back));
            }
        }
        result
    }

    fn clip_to(&mut self, other: &BspNode) {
        let mut stack = vec![self];
        while let Some(node) = stack.pop() {
            let cur = std::mem::take(&mut node.polygons);
            node.polygons = other.clip_polygons(cur);
            if let Some(f) = node.front.as_deref_mut() {
                stack.push(f);
            }
            if let Some(b) = node.back.as_deref_mut() {
                stack.push(b);
            }
        }
    }

    fn all_polygons(&self) -> Vec<CsgPolygon> {
        let mut out = Vec::new();
        let mut stack = vec![self];
        while let Some(node) = stack.pop() {
            out.extend(node.polygons.iter().cloned());
            if let Some(f) = node.front.as_deref() {
                stack.push(f);
            }
            if let Some(b) = node.back.as_deref() {
                stack.push(b);
            }
        }
        out
    }
}

/// Applies a CSG boolean operation (`Fuse`, `Cut`, or `Common`) to two closed triangle meshes.
pub fn boolean_mesh(
    mesh_a: &TriangleMesh,
    mesh_b: &TriangleMesh,
    op: BooleanOp,
) -> KernelResult<TriangleMesh> {
    let polys_a = mesh_to_polygons(mesh_a)?;
    let polys_b = mesh_to_polygons(mesh_b)?;
    if polys_a.is_empty() && polys_b.is_empty() {
        return Err(KernelError::DegenerateGeometry {
            context: "boolean_mesh(empty operands)",
        });
    }
    let mut a = BspNode::empty();
    let mut b = BspNode::empty();
    a.build(polys_a);
    b.build(polys_b);

    match op {
        BooleanOp::Fuse => {
            a.clip_to(&b);
            b.clip_to(&a);
            b.invert();
            b.clip_to(&a);
            b.invert();
            a.build(b.all_polygons());
        }
        BooleanOp::Cut => {
            a.invert();
            a.clip_to(&b);
            b.clip_to(&a);
            b.invert();
            b.clip_to(&a);
            b.invert();
            a.build(b.all_polygons());
            a.invert();
        }
        BooleanOp::Common => {
            a.invert();
            b.clip_to(&a);
            b.invert();
            a.clip_to(&b);
            b.clip_to(&a);
            a.build(b.all_polygons());
            a.invert();
        }
    }

    Ok(polygons_to_mesh(&a.all_polygons()))
}

fn mesh_to_polygons(mesh: &TriangleMesh) -> KernelResult<Vec<CsgPolygon>> {
    let mut out = Vec::with_capacity(mesh.indices.len());
    for &[ia, ib, ic] in &mesh.indices {
        let (Some(&p0), Some(&p1), Some(&p2)) = (
            mesh.positions.get(ia as usize),
            mesh.positions.get(ib as usize),
            mesh.positions.get(ic as usize),
        ) else {
            return Err(KernelError::InvalidParameter {
                context: "boolean_mesh",
                detail: "triangle index out of bounds".to_owned(),
            });
        };
        if (p1 - p0).cross(p2 - p0).norm() <= AREA2_EPS {
            continue;
        }
        if let Some(plane) = CsgPlane::from_points(p0, p1, p2) {
            out.push(CsgPolygon {
                verts: vec![p0, p1, p2],
                plane,
            });
        }
    }
    Ok(out)
}

fn polygons_to_mesh(polys: &[CsgPolygon]) -> TriangleMesh {
    let mut positions = Vec::new();
    let mut normals = Vec::new();
    let mut indices = Vec::new();
    for poly in polys {
        if poly.verts.len() < 3 {
            continue;
        }
        let n = poly.plane.normal;
        for k in 1..(poly.verts.len() - 1) {
            let (p0, p1, p2) = (poly.verts[0], poly.verts[k], poly.verts[k + 1]);
            if (p1 - p0).cross(p2 - p0).norm() <= AREA2_EPS {
                continue;
            }
            let base = positions.len() as u32;
            positions.extend_from_slice(&[p0, p1, p2]);
            normals.extend_from_slice(&[n, n, n]);
            indices.push([base, base + 1, base + 2]);
        }
    }
    TriangleMesh {
        positions,
        normals,
        indices,
    }
}

fn choose_pivot(polys: &[CsgPolygon]) -> usize {
    if polys.len() <= 4 {
        return 0;
    }
    let step = (polys.len() / PIVOT_SAMPLE).max(1);
    let mut best_idx = 0usize;
    let mut best_score = usize::MAX;
    for i in (0..polys.len()).step_by(step).take(PIVOT_SAMPLE) {
        let p = polys[i].plane;
        let mut front = 0usize;
        let mut back = 0usize;
        let mut splits = 0usize;
        for q in polys.iter().step_by(step).take(PIVOT_SAMPLE) {
            let mut has_f = false;
            let mut has_b = false;
            for &v in &q.verts {
                let d = p.signed_dist(v);
                if d > PLANE_EPS {
                    has_f = true;
                } else if d < -PLANE_EPS {
                    has_b = true;
                }
            }
            if has_f && has_b {
                splits += 1;
            } else if has_f {
                front += 1;
            } else if has_b {
                back += 1;
            }
        }
        let score = splits * 4 + front.abs_diff(back);
        if score < best_score {
            best_score = score;
            best_idx = i;
        }
    }
    best_idx
}

fn push_dedup(verts: &mut Vec<Point3>, p: Point3) {
    if verts
        .last()
        .is_none_or(|prev| prev.distance_squared(p) > DUP_SQ_EPS)
    {
        verts.push(p);
    }
}

fn clean_ring(verts: &mut Vec<Point3>) {
    while verts.len() >= 2 && verts[0].distance_squared(verts[verts.len() - 1]) <= DUP_SQ_EPS {
        verts.pop();
    }
}
