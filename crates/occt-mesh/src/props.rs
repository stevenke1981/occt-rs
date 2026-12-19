//! Mesh-based mass properties (`BRepGProp`) and point-in-solid classification (`BRepClass3d`).

use occt_core::{KernelError, KernelResult, TriangleMesh};
use occt_math::{Point3, Tolerance, Vec3};

/// Exact signed-tetrahedron integral mass properties (unit density `rho = 1.0`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MassProperties {
    pub volume: f64,
    pub surface_area: f64,
    pub centroid: Point3,
    /// Symmetric 3x3 inertia tensor about `centroid` for unit density.
    pub inertia: [[f64; 3]; 3],
}

/// Spatial classification of a query point relative to a closed solid mesh.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum PointClassification {
    Inside,
    Outside,
    OnBoundary,
}

/// Computes exact volume, surface area, centroid, and inertia tensor about the centroid
/// for a closed, consistently outward-oriented `TriangleMesh` (unit density).
pub fn compute_mass_properties(mesh: &TriangleMesh) -> KernelResult<MassProperties> {
    if mesh.indices.is_empty() {
        return Err(KernelError::DegenerateGeometry {
            context: "compute_mass_properties(empty mesh)",
        });
    }
    let mut vol_acc = 0.0;
    let mut area_acc = 0.0;
    let mut c_acc = Vec3::ZERO;
    let mut cov = [[0.0_f64; 3]; 3];

    for &[ia, ib, ic] in &mesh.indices {
        let (Some(&p0), Some(&p1), Some(&p2)) = (
            mesh.positions.get(ia as usize),
            mesh.positions.get(ib as usize),
            mesh.positions.get(ic as usize),
        ) else {
            return Err(KernelError::InvalidParameter {
                context: "compute_mass_properties",
                detail: "triangle index out of bounds".to_owned(),
            });
        };
        let a = Vec3::new(p0.x, p0.y, p0.z);
        let b = Vec3::new(p1.x, p1.y, p1.z);
        let c = Vec3::new(p2.x, p2.y, p2.z);

        area_acc += 0.5 * (b - a).cross(c - a).norm();
        let dv = a.dot(b.cross(c)) / 6.0;
        vol_acc += dv;
        c_acc = c_acc + (a + b + c) * (dv * 0.25);

        let aa = a.to_array();
        let bb = b.to_array();
        let cc = c.to_array();
        let w = dv / 20.0;
        for (i, cov_row) in cov.iter_mut().enumerate() {
            for (j, cell) in cov_row.iter_mut().enumerate() {
                *cell += w
                    * (2.0 * (aa[i] * aa[j] + bb[i] * bb[j] + cc[i] * cc[j])
                        + aa[i] * bb[j]
                        + aa[j] * bb[i]
                        + bb[i] * cc[j]
                        + bb[j] * cc[i]
                        + cc[i] * aa[j]
                        + cc[j] * aa[i]);
            }
        }
    }

    if vol_acc.abs() <= 1e-15 || !vol_acc.is_finite() {
        return Err(KernelError::DegenerateGeometry {
            context: "compute_mass_properties(zero volume)",
        });
    }

    let cv = c_acc / vol_acc;
    let centroid = Point3::new(cv.x, cv.y, cv.z);
    let c_arr = cv.to_array();
    let mut cs = [[0.0_f64; 3]; 3];
    for (i, (cs_row, cov_row)) in cs.iter_mut().zip(&cov).enumerate() {
        for (j, (dst, &src)) in cs_row.iter_mut().zip(cov_row).enumerate() {
            *dst = src - vol_acc * c_arr[i] * c_arr[j];
        }
    }

    let inertia = [
        [cs[1][1] + cs[2][2], -cs[0][1], -cs[0][2]],
        [-cs[1][0], cs[0][0] + cs[2][2], -cs[1][2]],
        [-cs[2][0], -cs[2][1], cs[0][0] + cs[1][1]],
    ];

    Ok(MassProperties {
        volume: vol_acc,
        surface_area: area_acc,
        centroid,
        inertia,
    })
}

/// Classifies `point` relative to a closed `TriangleMesh` using exact triangle-distance
/// boundary checks and 3-ray Möller-Trumbore parity voting.
#[must_use]
pub fn classify_point_in_mesh(
    mesh: &TriangleMesh,
    point: Point3,
    tol: Tolerance,
) -> PointClassification {
    let eps = tol.confusion.max(1e-12);
    let eps_sq = eps * eps;
    for &[ia, ib, ic] in &mesh.indices {
        let (Some(&a), Some(&b), Some(&c)) = (
            mesh.positions.get(ia as usize),
            mesh.positions.get(ib as usize),
            mesh.positions.get(ic as usize),
        ) else {
            continue;
        };
        if point_triangle_dist_sq(point, a, b, c) <= eps_sq {
            return PointClassification::OnBoundary;
        }
    }

    // Three mutually skew unit directions for robust odd/even parity majority voting.
    let raw_dirs = [
        Vec3::new(0.891_341, 0.341_912, 0.297_641),
        Vec3::new(-0.317_283, 0.879_411, 0.354_920),
        Vec3::new(0.241_517, -0.371_889, 0.896_312),
    ];
    let mut inside_votes = 0u8;
    for raw in raw_dirs {
        let inv = 1.0 / raw.norm();
        let dir = raw * inv;
        let mut hits = 0usize;
        for &[ia, ib, ic] in &mesh.indices {
            let (Some(&a), Some(&b), Some(&c)) = (
                mesh.positions.get(ia as usize),
                mesh.positions.get(ib as usize),
                mesh.positions.get(ic as usize),
            ) else {
                continue;
            };
            if ray_intersects_triangle(point, dir, a, b, c) {
                hits += 1;
            }
        }
        if hits % 2 == 1 {
            inside_votes += 1;
        }
    }

    if inside_votes >= 2 {
        PointClassification::Inside
    } else {
        PointClassification::Outside
    }
}

fn ray_intersects_triangle(orig: Point3, dir: Vec3, v0: Point3, v1: Point3, v2: Point3) -> bool {
    let eps = 1e-12;
    let e1 = v1 - v0;
    let e2 = v2 - v0;
    let h = dir.cross(e2);
    let a = e1.dot(h);
    if a.abs() <= eps {
        return false;
    }
    let f = 1.0 / a;
    let s = orig - v0;
    let u = f * s.dot(h);
    if !(0.0..=1.0).contains(&u) {
        return false;
    }
    let q = s.cross(e1);
    let v = f * dir.dot(q);
    if v < 0.0 || u + v > 1.0 {
        return false;
    }
    let t = f * e2.dot(q);
    t > eps
}

/// Closest squared distance from point `p` to triangle `(a, b, c)` (Ericson, RTCD).
fn point_triangle_dist_sq(p: Point3, a: Point3, b: Point3, c: Point3) -> f64 {
    let ab = b - a;
    let ac = c - a;
    let ap = p - a;
    let d1 = ab.dot(ap);
    let d2 = ac.dot(ap);
    if d1 <= 0.0 && d2 <= 0.0 {
        return ap.norm_squared();
    }
    let bp = p - b;
    let d3 = ab.dot(bp);
    let d4 = ac.dot(bp);
    if d3 >= 0.0 && d4 <= d3 {
        return bp.norm_squared();
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        let v = d1 / (d1 - d3);
        return (a + ab * v - p).norm_squared();
    }
    let cp = p - c;
    let d5 = ab.dot(cp);
    let d6 = ac.dot(cp);
    if d6 >= 0.0 && d5 <= d6 {
        return cp.norm_squared();
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        let w = d2 / (d2 - d6);
        return (a + ac * w - p).norm_squared();
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return (b + (c - b) * w - p).norm_squared();
    }
    let denom = 1.0 / (va + vb + vc);
    let v = vb * denom;
    let w = vc * denom;
    (a + ab * v + ac * w - p).norm_squared()
}
