#![forbid(unsafe_code)]

//! Adaptive surface tessellation, planar polygon-with-holes ear-clipping triangulation,
//! watertight/manifold mesh quality diagnostics, mass properties, and point classification.

pub mod analyze;
pub mod bvh;
pub mod csg;
pub mod polygon;
pub mod props;
pub mod repair;
pub mod section;
pub mod subdivide;

pub use analyze::{
    DraftReport, analyze_draft_angles, mesh_deviation, meshes_intersect, smooth_mesh_taubin,
};
pub use bvh::{MeshBvh, RayHit};
pub use csg::{BooleanOp, boolean_mesh};
pub use props::{
    MassProperties, PointClassification, classify_point_in_mesh, compute_mass_properties,
};
pub use repair::{
    fix_consistent_winding, recompute_vertex_normals, resolve_t_junctions, weld_mesh_vertices,
};
pub use section::{
    contour_area_2d, contour_perimeter, min_distance_between_meshes,
    min_distance_between_meshes_with_limit, section_mesh_by_plane,
};
pub use subdivide::subdivide_mesh_midpoint;

use std::collections::HashMap;

use occt_core::{KernelError, KernelResult, Surface, TessellationParams, TriangleMesh, UvRange};
use occt_math::{Dir3, Point3, Tolerance, Vec3};

const DEGENERATE_AREA_TWICE_SQ_EPS: f64 = 1e-24;
const DUPLICATE_POINT_SQ_EPS: f64 = 1e-24;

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
    /// Estimates adaptive `(nu, nv)` subdivisions for `surface` under `params`.
    pub fn estimate_surface_subdivisions(
        surface: &dyn Surface,
        params: TessellationParams,
    ) -> KernelResult<(usize, usize)> {
        validate_params(params)?;
        let domain = surface.domain();
        let u_len = domain.u.length();
        let v_len = domain.v.length();
        if !u_len.is_finite() || !v_len.is_finite() || u_len <= 0.0 || v_len <= 0.0 {
            return Err(KernelError::DegenerateGeometry {
                context: "SurfaceTessellator::estimate_surface_subdivisions",
            });
        }
        Ok(estimate_subdivisions(surface, domain, params))
    }

    /// Adaptively tessellates a parametric surface over its UV domain into a `TriangleMesh`.
    pub fn tessellate_surface(
        surface: &dyn Surface,
        flip_orientation: bool,
        params: TessellationParams,
    ) -> KernelResult<TriangleMesh> {
        let (nu, nv) = Self::estimate_surface_subdivisions(surface, params)?;
        Self::tessellate_surface_with_subdivisions(surface, flip_orientation, nu, nv)
    }

    /// Tessellates a parametric surface using explicit `(nu, nv)` grid subdivisions.
    pub fn tessellate_surface_with_subdivisions(
        surface: &dyn Surface,
        flip_orientation: bool,
        nu: usize,
        nv: usize,
    ) -> KernelResult<TriangleMesh> {
        if nu == 0 || nv == 0 {
            return Err(KernelError::InvalidParameter {
                context: "SurfaceTessellator::tessellate_surface_with_subdivisions",
                detail: "nu and nv must be >= 1".to_owned(),
            });
        }
        let domain = surface.domain();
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
                push_if_non_degenerate(
                    t1,
                    &positions,
                    &mut normals,
                    &mut valid_normal,
                    &mut indices,
                );
                push_if_non_degenerate(
                    t2,
                    &positions,
                    &mut normals,
                    &mut valid_normal,
                    &mut indices,
                );
            }
        }

        Ok(TriangleMesh {
            positions,
            normals,
            indices,
        })
    }

    /// Ear-clipping triangulation for a simple 3D planar polygon aligned with `normal`.
    pub fn tessellate_planar_polygon(
        points: &[Point3],
        normal: Dir3,
    ) -> KernelResult<TriangleMesh> {
        polygon::tessellate_planar_polygon(points, normal)
    }

    /// Ear-clipping triangulation for a 3D planar polygon with inner hole loops.
    pub fn tessellate_planar_polygon_with_holes(
        outer: &[Point3],
        holes: &[Vec<Point3>],
        normal: Dir3,
    ) -> KernelResult<TriangleMesh> {
        polygon::tessellate_planar_polygon_with_holes(outer, holes, normal)
    }
}

/// Analyzes watertightness, manifold edge pairing, degeneracy, and signed volume
/// using 27-neighbor vertex welding (avoiding rounding-boundary splits).
#[must_use]
pub fn analyze_mesh_quality(mesh: &TriangleMesh, tol: Tolerance) -> MeshQualityReport {
    let cell = if tol.confusion > 0.0 && tol.confusion.is_finite() {
        tol.confusion
    } else {
        1e-7
    };
    let deg_eps = cell * cell;
    let welded = weld_mesh_vertices(mesh, tol);
    let mut directed_edges: HashMap<(u32, u32), usize> = HashMap::new();
    let mut undirected_edges: HashMap<(u32, u32), usize> = HashMap::new();
    let mut degenerate_triangles = 0usize;
    let mut signed_volume = 0.0;

    for &[ia, ib, ic] in &mesh.indices {
        let (a_i, b_i, c_i) = (ia as usize, ib as usize, ic as usize);
        if a_i >= mesh.positions.len() || b_i >= mesh.positions.len() || c_i >= mesh.positions.len()
        {
            degenerate_triangles += 1;
            continue;
        }
        let (pa, pb, pc) = (
            mesh.positions[a_i],
            mesh.positions[b_i],
            mesh.positions[c_i],
        );
        let area2 = (pb - pa).cross(pc - pa).norm();
        if !area2.is_finite() || area2 <= deg_eps {
            degenerate_triangles += 1;
        }
    }

    for &[wa, wb, wc] in &welded.indices {
        let (pa, pb, pc) = (
            welded.positions[wa as usize],
            welded.positions[wb as usize],
            welded.positions[wc as usize],
        );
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
    let degenerate_triangles = degenerate_triangles.max(mesh.indices.len() - welded.indices.len());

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

                let u_ang =
                    normal_angle(nrms[i00], nrms[i10]).max(normal_angle(nrms[i01], nrms[i11]));
                let v_ang =
                    normal_angle(nrms[i00], nrms[i01]).max(normal_angle(nrms[i10], nrms[i11]));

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
