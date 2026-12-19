#![forbid(unsafe_code)]

//! Adaptive surface tessellation, planar polygon-with-holes ear-clipping triangulation,
//! watertight/manifold mesh quality diagnostics, mass properties, and point classification.

pub mod bvh;
pub mod csg;
pub mod polygon;
pub mod props;
pub mod repair;
pub mod section;

pub use bvh::MeshBvh;
pub use csg::{BooleanOp, boolean_mesh};
pub use props::{
    MassProperties, PointClassification, classify_point_in_mesh, compute_mass_properties,
};
pub use repair::{
    fix_consistent_winding, recompute_vertex_normals, resolve_t_junctions, weld_mesh_vertices,
};
pub use section::{
    contour_area_2d, contour_perimeter, min_distance_between_meshes, section_mesh_by_plane,
};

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

    #[test]
    fn ear_clipping_square_with_hole_exact_area() {
        let outer = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(4.0, 0.0, 0.0),
            Point3::new(4.0, 4.0, 0.0),
            Point3::new(0.0, 4.0, 0.0),
        ];
        let hole = vec![
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(3.0, 1.0, 0.0),
            Point3::new(3.0, 3.0, 0.0),
            Point3::new(1.0, 3.0, 0.0),
        ];
        let mesh =
            SurfaceTessellator::tessellate_planar_polygon_with_holes(&outer, &[hole], Dir3::Z)
                .expect("holed square");
        let area: f64 = mesh
            .indices
            .iter()
            .map(|&[a, b, c]| {
                let pa = mesh.positions[a as usize];
                let pb = mesh.positions[b as usize];
                let pc = mesh.positions[c as usize];
                0.5 * (pb - pa).cross(pc - pa).dot(Dir3::Z.as_vec())
            })
            .sum();
        assert!((area - 12.0).abs() < 1e-9);
    }

    #[test]
    fn mass_properties_and_point_classification_for_box() {
        let (a, b, c) = (2.0, 3.0, 4.0);
        let mesh = TriangleMesh {
            positions: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(a, 0.0, 0.0),
                Point3::new(a, b, 0.0),
                Point3::new(0.0, b, 0.0),
                Point3::new(0.0, 0.0, c),
                Point3::new(a, 0.0, c),
                Point3::new(a, b, c),
                Point3::new(0.0, b, c),
            ],
            normals: vec![Vec3::Z; 8],
            indices: vec![
                [0, 2, 1],
                [0, 3, 2],
                [4, 5, 6],
                [4, 6, 7],
                [0, 1, 5],
                [0, 5, 4],
                [2, 3, 7],
                [2, 7, 6],
                [1, 2, 6],
                [1, 6, 5],
                [3, 0, 4],
                [3, 4, 7],
            ],
        };
        let props = compute_mass_properties(&mesh).expect("props");
        assert!((props.volume - 24.0).abs() < 1e-10);
        assert!((props.surface_area - 52.0).abs() < 1e-10);
        assert!(props.centroid.distance(Point3::new(1.0, 1.5, 2.0)) < 1e-10);
        let expected_ixx = 24.0 / 12.0 * (b * b + c * c);
        assert!((props.inertia[0][0] - expected_ixx).abs() < 1e-10);

        let tol = Tolerance::STANDARD;
        assert_eq!(
            classify_point_in_mesh(&mesh, Point3::new(1.0, 1.5, 2.0), tol),
            PointClassification::Inside
        );
        assert_eq!(
            classify_point_in_mesh(&mesh, Point3::new(5.0, 1.5, 2.0), tol),
            PointClassification::Outside
        );
        assert_eq!(
            classify_point_in_mesh(&mesh, Point3::new(1.0, 0.0, 2.0), tol),
            PointClassification::OnBoundary
        );
    }

    #[test]
    fn csg_boolean_fuse_cut_common_exact_volumes() {
        let box_mesh = |x0: f64, y0: f64, z0: f64, x1: f64, y1: f64, z1: f64| TriangleMesh {
            positions: vec![
                Point3::new(x0, y0, z0),
                Point3::new(x1, y0, z0),
                Point3::new(x1, y1, z0),
                Point3::new(x0, y1, z0),
                Point3::new(x0, y0, z1),
                Point3::new(x1, y0, z1),
                Point3::new(x1, y1, z1),
                Point3::new(x0, y1, z1),
            ],
            normals: vec![Vec3::Z; 8],
            indices: vec![
                [0, 2, 1],
                [0, 3, 2],
                [4, 5, 6],
                [4, 6, 7],
                [0, 1, 5],
                [0, 5, 4],
                [2, 3, 7],
                [2, 7, 6],
                [1, 2, 6],
                [1, 6, 5],
                [3, 0, 4],
                [3, 4, 7],
            ],
        };
        let a = box_mesh(0.0, 0.0, 0.0, 2.0, 2.0, 2.0);
        let b = box_mesh(1.0, 0.0, 0.0, 3.0, 2.0, 2.0);

        let fused = boolean_mesh(&a, &b, BooleanOp::Fuse).expect("fuse");
        assert!((fused.signed_volume() - 12.0).abs() < 1e-6);

        let cut = boolean_mesh(&a, &b, BooleanOp::Cut).expect("cut");
        assert!((cut.signed_volume() - 4.0).abs() < 1e-6);

        let common = boolean_mesh(&a, &b, BooleanOp::Common).expect("common");
        assert!((common.signed_volume() - 4.0).abs() < 1e-6);

        let inner = box_mesh(0.5, 0.5, 0.5, 1.5, 1.5, 1.5);
        let hollow = boolean_mesh(&a, &inner, BooleanOp::Cut).expect("hollow");
        assert!((hollow.signed_volume() - 7.0).abs() < 1e-6);

        let far = box_mesh(10.0, 0.0, 0.0, 12.0, 2.0, 2.0);
        let disj = boolean_mesh(&a, &far, BooleanOp::Fuse).expect("disjoint fuse");
        assert!((disj.signed_volume() - 16.0).abs() < 1e-6);
    }

    #[test]
    fn bvh_and_winding_repair_recover_inverted_box() {
        let mut inverted = TriangleMesh {
            positions: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(2.0, 0.0, 0.0),
                Point3::new(2.0, 2.0, 0.0),
                Point3::new(0.0, 2.0, 0.0),
                Point3::new(0.0, 0.0, 2.0),
                Point3::new(2.0, 0.0, 2.0),
                Point3::new(2.0, 2.0, 2.0),
                Point3::new(0.0, 2.0, 2.0),
            ],
            normals: vec![Vec3::Z; 8],
            indices: vec![
                [0, 1, 2],
                [0, 3, 2],
                [4, 6, 5],
                [4, 7, 6],
                [0, 5, 1],
                [0, 4, 5],
                [2, 7, 3],
                [2, 6, 7],
                [1, 6, 2],
                [1, 5, 6],
                [3, 4, 0],
                [3, 7, 4],
            ],
        };
        inverted.indices[1].swap(1, 2);
        let fixed = fix_consistent_winding(&inverted, Tolerance::STANDARD);
        let qa = analyze_mesh_quality(&fixed, Tolerance::STANDARD);
        assert!(qa.is_watertight);
        assert!((qa.signed_volume - 8.0).abs() < 1e-9);

        let bvh = MeshBvh::build(&fixed);
        assert!((bvh.min_distance_squared(Point3::new(3.0, 1.0, 1.0)) - 1.0).abs() < 1e-12);
        assert_eq!(
            classify_point_in_mesh(&fixed, Point3::new(1.0, 1.0, 1.0), Tolerance::STANDARD),
            PointClassification::Inside
        );
    }

    #[test]
    fn section_plane_and_min_distance_between_meshes() {
        let make_box = |x0: f64, y0: f64, z0: f64, x1: f64, y1: f64, z1: f64| TriangleMesh {
            positions: vec![
                Point3::new(x0, y0, z0),
                Point3::new(x1, y0, z0),
                Point3::new(x1, y1, z0),
                Point3::new(x0, y1, z0),
                Point3::new(x0, y0, z1),
                Point3::new(x1, y0, z1),
                Point3::new(x1, y1, z1),
                Point3::new(x0, y1, z1),
            ],
            normals: vec![Vec3::Z; 8],
            indices: vec![
                [0, 2, 1],
                [0, 3, 2],
                [4, 5, 6],
                [4, 6, 7],
                [0, 1, 5],
                [0, 5, 4],
                [2, 3, 7],
                [2, 7, 6],
                [1, 2, 6],
                [1, 6, 5],
                [3, 0, 4],
                [3, 4, 7],
            ],
        };
        let box_a = make_box(0.0, 0.0, 0.0, 4.0, 3.0, 2.0);
        let loops = section_mesh_by_plane(
            &box_a,
            Point3::new(0.0, 0.0, 1.0),
            Dir3::Z,
            Tolerance::STANDARD,
        );
        assert_eq!(loops.len(), 1);
        let area = contour_area_2d(&loops[0], Dir3::Z);
        let perim = contour_perimeter(&loops[0], true);
        assert!((area - 12.0).abs() < 1e-9, "area={area}");
        assert!((perim - 14.0).abs() < 1e-9, "perim={perim}");

        let sphere = SurfaceTessellator::tessellate_surface(
            &UnitSphere,
            false,
            TessellationParams::default(),
        )
        .expect("sphere");
        let s_loops = section_mesh_by_plane(&sphere, Point3::ORIGIN, Dir3::Z, Tolerance::STANDARD);
        assert_eq!(s_loops.len(), 1);
        let s_area = contour_area_2d(&s_loops[0], Dir3::Z);
        assert!(
            (s_area - std::f64::consts::PI).abs() < 0.08,
            "s_area={s_area}"
        );

        let box_b = make_box(7.0, 0.0, 0.0, 9.0, 3.0, 2.0);
        let (pa, pb, dist) = min_distance_between_meshes(&box_a, &box_b).expect("distance");
        assert!((dist - 3.0).abs() < 1e-9, "dist={dist}");
        assert!((pa.x - 4.0).abs() < 1e-9 && (pb.x - 7.0).abs() < 1e-9);
    }
}
