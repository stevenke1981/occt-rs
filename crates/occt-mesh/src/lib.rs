#![forbid(unsafe_code)]

//! Adaptive surface tessellation, planar polygon ear-clipping triangulation,
//! and watertight/manifold mesh quality diagnostics (`BRepMesh_IncrementalMesh` equivalent).

use std::collections::HashMap;

use occt_core::{KernelError, KernelResult, Surface, TessellationParams, TriangleMesh, UvRange};
use occt_math::{Dir3, Point3, Tolerance, Vec3};

const DEGENERATE_AREA_TWICE_SQ_EPS: f64 = 1e-24;
const DUPLICATE_POINT_SQ_EPS: f64 = 1e-24;
const PLANAR_EPS: f64 = 1e-12;

/// Summary metrics for evaluating a triangle mesh's topology and quality.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MeshQualityReport {
    pub vertex_count: usize,
    pub triangle_count: usize,
    pub degenerate_triangles: usize,
    pub boundary_edges: usize,
    pub non_manifold_edges: usize,
    pub is_watertight: bool,
    pub signed_volume: f64,
}

/// Pure-Rust adaptive surface tessellator and planar polygon triangulator.
#[derive(Debug, Default, Clone, Copy)]
pub struct SurfaceTessellator;

impl SurfaceTessellator {
    /// Adaptively tessellates a parametric surface over its UV domain into a `TriangleMesh`.
    pub fn tessellate_surface(
        surface: &dyn Surface,
        flip_orientation: bool,
        params: TessellationParams,
    ) -> KernelResult<TriangleMesh> {
        validate_params(params)?;
        let domain = surface.domain();
        let u_len = domain.u.length();
        let v_len = domain.v.length();
        if !u_len.is_finite() || !v_len.is_finite() || u_len <= 0.0 || v_len <= 0.0 {
            return Err(KernelError::DegenerateGeometry {
                context: "SurfaceTessellator::tessellate_surface",
            });
        }

        let (nu, nv) = estimate_subdivisions(surface, domain, params);
        let stride = nu + 1;
        let vert_count = (nu + 1) * (nv + 1);
        let mut positions = Vec::with_capacity(vert_count);
        let mut normals = Vec::with_capacity(vert_count);
        let mut valid_normal = Vec::with_capacity(vert_count);

        for j in 0..=nv {
            let v = domain.v.lerp(j as f64 / nv as f64);
            for i in 0..=nu {
                let u = domain.u.lerp(i as f64 / nu as f64);
                let p = surface.point(u, v);
                if !p.is_finite() {
                    return Err(KernelError::DegenerateGeometry {
                        context: "SurfaceTessellator::tessellate_surface(non-finite point)",
                    });
                }
                let mut n_opt = eval_unit_normal(surface, u, v);
                if flip_orientation {
                    n_opt = n_opt.map(|n| -n);
                }
                positions.push(p);
                match n_opt {
                    Some(n) => {
                        normals.push(n);
                        valid_normal.push(true);
                    }
                    None => {
                        normals.push(Vec3::ZERO);
                        valid_normal.push(false);
                    }
                }
            }
        }

        let mut indices = Vec::with_capacity(nu * nv * 2);
        for j in 0..nv {
            for i in 0..nu {
                let i00 = j * stride + i;
                let i10 = i00 + 1;
                let i01 = i00 + stride;
                let i11 = i01 + 1;

                let (t1, t2) = if flip_orientation {
                    ([i00, i11, i10], [i00, i01, i11])
                } else {
                    ([i00, i10, i11], [i00, i11, i01])
                };
                push_if_non_degenerate(t1, &positions, &mut normals, &mut valid_normal, &mut indices);
                push_if_non_degenerate(t2, &positions, &mut normals, &mut valid_normal, &mut indices);
            }
        }

        Ok(TriangleMesh {
            positions,
            normals,
            indices,
        })
    }

    /// Ear-clipping triangulation for a simple 3D planar polygon aligned with `normal`.
    pub fn tessellate_planar_polygon(points: &[Point3], normal: Dir3) -> KernelResult<TriangleMesh> {
        if points.len() < 3 {
            return Err(KernelError::InvalidParameter {
                context: "SurfaceTessellator::tessellate_planar_polygon",
                detail: "polygon requires at least 3 points".to_owned(),
            });
        }
        if points.iter().any(|p| !p.is_finite()) {
            return Err(KernelError::InvalidParameter {
                context: "SurfaceTessellator::tessellate_planar_polygon",
                detail: "polygon contains non-finite vertex".to_owned(),
            });
        }

        let n = normal.as_vec();
        let mut cleaned: Vec<Point3> = Vec::with_capacity(points.len());
        for &p in points {
            let is_dup = cleaned
                .last()
                .is_some_and(|prev| prev.distance_squared(p) <= DUPLICATE_POINT_SQ_EPS);
            if !is_dup {
                cleaned.push(p);
            }
        }
        while cleaned.len() >= 2
            && cleaned[0].distance_squared(cleaned[cleaned.len() - 1]) <= DUPLICATE_POINT_SQ_EPS
        {
            cleaned.pop();
        }
        if cleaned.len() < 3 {
            return Err(KernelError::DegenerateGeometry {
                context: "SurfaceTessellator::tessellate_planar_polygon",
            });
        }

        let origin = cleaned[0];
        let u_axis = normal.any_orthogonal().as_vec();
        let v_axis = n.cross(u_axis);
        let proj: Vec<[f64; 2]> = cleaned
            .iter()
            .map(|&p| {
                let d = p - origin;
                [d.dot(u_axis), d.dot(v_axis)]
            })
            .collect();

        let area2 = signed_polygon_area_twice(&proj);
        if area2.abs() <= PLANAR_EPS {
            return Err(KernelError::DegenerateGeometry {
                context: "SurfaceTessellator::tessellate_planar_polygon(zero area)",
            });
        }

        let mut remaining: Vec<usize> = (0..cleaned.len()).collect();
        if area2 < 0.0 {
            remaining.reverse();
        }

        let mut indices: Vec<[u32; 3]> = Vec::with_capacity(cleaned.len() - 2);
        let max_iters = cleaned.len() * cleaned.len() + 16;
        let mut iter = 0usize;

        while remaining.len() > 3 {
            iter += 1;
            if iter > max_iters {
                return Err(KernelError::DegenerateGeometry {
                    context: "SurfaceTessellator::tessellate_planar_polygon(stalled)",
                });
            }
            let count = remaining.len();
            let mut clipped = false;
            for i in 0..count {
                let i_prev = remaining[(i + count - 1) % count];
                let i_curr = remaining[i];
                let i_next = remaining[(i + 1) % count];
                let (a, b, c) = (proj[i_prev], proj[i_curr], proj[i_next]);
                if cross2d(a, b, c) <= PLANAR_EPS {
                    continue;
                }
                let contains_other = remaining.iter().any(|&idx| {
                    idx != i_prev
                        && idx != i_curr
                        && idx != i_next
                        && point_in_triangle_2d(proj[idx], a, b, c)
                });
                if !contains_other {
                    indices.push([i_prev as u32, i_curr as u32, i_next as u32]);
                    remaining.remove(i);
                    clipped = true;
                    break;
                }
            }
            if !clipped {
                let mut removed_collinear = false;
                for i in 0..count {
                    let i_prev = remaining[(i + count - 1) % count];
                    let i_curr = remaining[i];
                    let i_next = remaining[(i + 1) % count];
                    if cross2d(proj[i_prev], proj[i_curr], proj[i_next]).abs() <= PLANAR_EPS {
                        remaining.remove(i);
                        removed_collinear = true;
                        break;
                    }
                }
                if !removed_collinear {
                    return Err(KernelError::DegenerateGeometry {
                        context: "SurfaceTessellator::tessellate_planar_polygon(self-intersecting)",
                    });
                }
            }
        }

        if remaining.len() == 3 {
            let (a, b, c) = (remaining[0], remaining[1], remaining[2]);
            if cross2d(proj[a], proj[b], proj[c]).abs() > PLANAR_EPS {
                indices.push([a as u32, b as u32, c as u32]);
            }
        }

        Ok(TriangleMesh {
            positions: cleaned.clone(),
            normals: vec![n; cleaned.len()],
            indices,
        })
    }
}

/// Analyzes watertightness, manifold edge pairing, degeneracy, and signed volume.
#[must_use]
pub fn analyze_mesh_quality(mesh: &TriangleMesh, tol: Tolerance) -> MeshQualityReport {
    let cell = if tol.confusion > 0.0 && tol.confusion.is_finite() {
        tol.confusion
    } else {
        1e-7
    };
    let deg_eps = cell * cell;

    let mut weld_map: HashMap<[i64; 3], usize> = HashMap::with_capacity(mesh.positions.len());
    let mut welded_idx: Vec<usize> = Vec::with_capacity(mesh.positions.len());
    let mut next_id = 0usize;

    for p in &mesh.positions {
        let key = if p.is_finite() {
            [
                (p.x / cell).round() as i64,
                (p.y / cell).round() as i64,
                (p.z / cell).round() as i64,
            ]
        } else {
            [i64::MIN, i64::MIN, i64::MIN]
        };
        let id = *weld_map.entry(key).or_insert_with(|| {
            let cur = next_id;
            next_id += 1;
            cur
        });
        welded_idx.push(id);
    }

    let mut directed_edges: HashMap<(usize, usize), usize> = HashMap::new();
    let mut undirected_edges: HashMap<(usize, usize), usize> = HashMap::new();
    let mut degenerate_triangles = 0usize;
    let mut signed_volume = 0.0;

    for &[ia, ib, ic] in &mesh.indices {
        let (a_i, b_i, c_i) = (ia as usize, ib as usize, ic as usize);
        if a_i >= mesh.positions.len() || b_i >= mesh.positions.len() || c_i >= mesh.positions.len() {
            degenerate_triangles += 1;
            continue;
        }
        let (pa, pb, pc) = (mesh.positions[a_i], mesh.positions[b_i], mesh.positions[c_i]);
        let area2 = (pb - pa).cross(pc - pa).norm();
        let (wa, wb, wc) = (welded_idx[a_i], welded_idx[b_i], welded_idx[c_i]);

        if !area2.is_finite() || area2 <= deg_eps || wa == wb || wb == wc || wc == wa {
            degenerate_triangles += 1;
            continue;
        }
        let va = Vec3::new(pa.x, pa.y, pa.z);
        let vb = Vec3::new(pb.x, pb.y, pb.z);
        let vc = Vec3::new(pc.x, pc.y, pc.z);
        signed_volume += va.dot(vb.cross(vc)) / 6.0;

        for (u, v) in [(wa, wb), (wb, wc), (wc, wa)] {
            *directed_edges.entry((u, v)).or_insert(0) += 1;
            let key = if u < v { (u, v) } else { (v, u) };
            *undirected_edges.entry(key).or_insert(0) += 1;
        }
    }

    let mut boundary_edges = 0usize;
    let mut non_manifold_edges = 0usize;
    for (&(u, v), &count) in &undirected_edges {
        if count == 1 {
            boundary_edges += 1;
        } else if count > 2 {
            non_manifold_edges += 1;
        } else {
            let fwd = directed_edges.get(&(u, v)).copied().unwrap_or(0);
            let rev = directed_edges.get(&(v, u)).copied().unwrap_or(0);
            if fwd != 1 || rev != 1 {
                non_manifold_edges += 1;
            }
        }
    }

    let is_watertight = !mesh.indices.is_empty()
        && degenerate_triangles == 0
        && boundary_edges == 0
        && non_manifold_edges == 0;

    MeshQualityReport {
        vertex_count: mesh.vertex_count(),
        triangle_count: mesh.triangle_count(),
        degenerate_triangles,
        boundary_edges,
        non_manifold_edges,
        is_watertight,
        signed_volume,
    }
}

fn validate_params(params: TessellationParams) -> KernelResult<()> {
    if !params.linear_deflection.is_finite() || params.linear_deflection <= 0.0 {
        return Err(KernelError::InvalidParameter {
            context: "TessellationParams::linear_deflection",
            detail: "must be finite and > 0".to_owned(),
        });
    }
    if !params.angular_deflection.is_finite() || params.angular_deflection <= 0.0 {
        return Err(KernelError::InvalidParameter {
            context: "TessellationParams::angular_deflection",
            detail: "must be finite and > 0".to_owned(),
        });
    }
    if params.min_subdivisions == 0 || params.max_subdivisions < params.min_subdivisions {
        return Err(KernelError::InvalidParameter {
            context: "TessellationParams::subdivisions",
            detail: "require 1 <= min_subdivisions <= max_subdivisions".to_owned(),
        });
    }
    Ok(())
}

fn estimate_subdivisions(
    surface: &dyn Surface,
    domain: UvRange,
    params: TessellationParams,
) -> (usize, usize) {
    let min_sub = params.min_subdivisions;
    let max_sub = params.max_subdivisions;
    let mut nu = if surface.is_u_periodic() {
        min_sub.max(4).min(max_sub)
    } else {
        min_sub
    };
    let mut nv = if surface.is_v_periodic() {
        min_sub.max(4).min(max_sub)
    } else {
        min_sub
    };

    loop {
        let mut refine_u = false;
        let mut refine_v = false;
        let stride = nu + 1;
        let mut pts = Vec::with_capacity((nu + 1) * (nv + 1));
        let mut nrms = Vec::with_capacity((nu + 1) * (nv + 1));

        for j in 0..=nv {
            let v = domain.v.lerp(j as f64 / nv as f64);
            for i in 0..=nu {
                let u = domain.u.lerp(i as f64 / nu as f64);
                pts.push(surface.point(u, v));
                nrms.push(eval_unit_normal(surface, u, v));
            }
        }

        for j in 0..nv {
            let v0 = domain.v.lerp(j as f64 / nv as f64);
            let v1 = domain.v.lerp((j + 1) as f64 / nv as f64);
            let v_mid = 0.5 * (v0 + v1);
            for i in 0..nu {
                let u0 = domain.u.lerp(i as f64 / nu as f64);
                let u1 = domain.u.lerp((i + 1) as f64 / nu as f64);
                let u_mid = 0.5 * (u0 + u1);

                let i00 = j * stride + i;
                let i10 = i00 + 1;
                let i01 = i00 + stride;
                let i11 = i01 + 1;

                let (p00, p10, p01, p11) = (pts[i00], pts[i10], pts[i01], pts[i11]);
                let p_mid = surface.point(u_mid, v_mid);
                let p_bilin = Point3::new(
                    0.25 * (p00.x + p10.x + p01.x + p11.x),
                    0.25 * (p00.y + p10.y + p01.y + p11.y),
                    0.25 * (p00.z + p10.z + p01.z + p11.z),
                );
                let center_err = p_mid.distance(p_bilin);
                let u_err = surface
                    .point(u_mid, v0)
                    .distance(p00.midpoint(p10))
                    .max(surface.point(u_mid, v1).distance(p01.midpoint(p11)));
                let v_err = surface
                    .point(u0, v_mid)
                    .distance(p00.midpoint(p01))
                    .max(surface.point(u1, v_mid).distance(p10.midpoint(p11)));

                let u_ang = normal_angle(nrms[i00], nrms[i10]).max(normal_angle(nrms[i01], nrms[i11]));
                let v_ang = normal_angle(nrms[i00], nrms[i01]).max(normal_angle(nrms[i10], nrms[i11]));

                if u_err > params.linear_deflection || u_ang > params.angular_deflection {
                    refine_u = true;
                }
                if v_err > params.linear_deflection || v_ang > params.angular_deflection {
                    refine_v = true;
                }
                if center_err > params.linear_deflection && !refine_u && !refine_v {
                    refine_u = true;
                    refine_v = true;
                }
            }
        }

        let (prev_nu, prev_nv) = (nu, nv);
        if refine_u && nu < max_sub {
            nu = (nu * 2).min(max_sub);
        }
        if refine_v && nv < max_sub {
            nv = (nv * 2).min(max_sub);
        }
        if nu == prev_nu && nv == prev_nv {
            break;
        }
    }
    (nu.clamp(min_sub, max_sub), nv.clamp(min_sub, max_sub))
}

fn eval_unit_normal(surface: &dyn Surface, u: f64, v: f64) -> Option<Vec3> {
    if let Some(dir) = surface.normal(u, v) {
        return Some(dir.as_vec());
    }
    let (du, dv) = surface.d1(u, v);
    Dir3::try_from_vec(du.cross(dv)).map(Dir3::as_vec)
}

fn push_if_non_degenerate(
    tri: [usize; 3],
    positions: &[Point3],
    normals: &mut [Vec3],
    valid_normal: &mut [bool],
    indices: &mut Vec<[u32; 3]>,
) {
    let (p0, p1, p2) = (positions[tri[0]], positions[tri[1]], positions[tri[2]]);
    if p0.distance_squared(p1) <= DUPLICATE_POINT_SQ_EPS
        || p1.distance_squared(p2) <= DUPLICATE_POINT_SQ_EPS
        || p2.distance_squared(p0) <= DUPLICATE_POINT_SQ_EPS
    {
        return;
    }
    let face_n = (p1 - p0).cross(p2 - p0);
    let area2_sq = face_n.norm_squared();
    if !area2_sq.is_finite() || area2_sq <= DEGENERATE_AREA_TWICE_SQ_EPS {
        return;
    }
    if let Some(unit_n) = Dir3::try_from_vec(face_n).map(Dir3::as_vec) {
        for &vi in &tri {
            if !valid_normal[vi] {
                normals[vi] = unit_n;
                valid_normal[vi] = true;
            }
        }
    }
    indices.push([tri[0] as u32, tri[1] as u32, tri[2] as u32]);
}

fn normal_angle(a: Option<Vec3>, b: Option<Vec3>) -> f64 {
    match (a, b) {
        (Some(na), Some(nb)) => na.dot(nb).clamp(-1.0, 1.0).acos(),
        _ => 0.0,
    }
}

fn signed_polygon_area_twice(pts: &[[f64; 2]]) -> f64 {
    let n = pts.len();
    (0..n)
        .map(|i| {
            let a = pts[i];
            let b = pts[(i + 1) % n];
            a[0] * b[1] - b[0] * a[1]
        })
        .sum()
}

fn cross2d(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

fn point_in_triangle_2d(p: [f64; 2], a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> bool {
    cross2d(a, b, p) >= -PLANAR_EPS
        && cross2d(b, c, p) >= -PLANAR_EPS
        && cross2d(c, a, p) >= -PLANAR_EPS
}

#[cfg(test)]
mod tests {
    use super::*;
    use occt_core::ParamRange;
    use std::f64::consts::{FRAC_PI_2, TAU};

    #[derive(Debug)]
    struct UnitSphere;
    impl Surface for UnitSphere {
        fn domain(&self) -> UvRange {
            UvRange::new(
                ParamRange::try_new(0.0, TAU).expect("u"),
                ParamRange::try_new(-FRAC_PI_2, FRAC_PI_2).expect("v"),
            )
        }
        fn point(&self, u: f64, v: f64) -> Point3 {
            let (su, cu) = u.sin_cos();
            let (sv, cv) = v.sin_cos();
            Point3::new(cv * cu, cv * su, sv)
        }
        fn d1(&self, u: f64, v: f64) -> (Vec3, Vec3) {
            let (su, cu) = u.sin_cos();
            let (sv, cv) = v.sin_cos();
            (
                Vec3::new(-cv * su, cv * cu, 0.0),
                Vec3::new(-sv * cu, -sv * su, cv),
            )
        }
        fn normal(&self, u: f64, v: f64) -> Option<Dir3> {
            let (su, cu) = u.sin_cos();
            let (sv, cv) = v.sin_cos();
            Dir3::try_new(cv * cu, cv * su, sv)
        }
        fn is_u_periodic(&self) -> bool {
            true
        }
    }

    #[test]
    fn adaptive_sphere_tessellation_is_watertight() {
        let mesh = SurfaceTessellator::tessellate_surface(
            &UnitSphere,
            false,
            TessellationParams::default(),
        )
        .expect("sphere mesh");
        let report = analyze_mesh_quality(&mesh, Tolerance::STANDARD.with_confusion(1e-5));
        assert!(report.triangle_count > 32);
        assert_eq!(report.degenerate_triangles, 0);
        assert!(report.is_watertight);
        let expected_vol = 4.0 / 3.0 * std::f64::consts::PI;
        assert!((report.signed_volume - expected_vol).abs() < 0.2);
    }

    #[test]
    fn ear_clipping_concave_l_shape() {
        let pts = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(2.0, 1.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(1.0, 2.0, 0.0),
            Point3::new(0.0, 2.0, 0.0),
        ];
        let mesh = SurfaceTessellator::tessellate_planar_polygon(&pts, Dir3::Z).expect("L-shape");
        assert_eq!(mesh.triangle_count(), 4);
    }
}
