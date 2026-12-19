#![forbid(unsafe_code)]

//! `occt-rs`: Pure-Rust native CAD B-Rep kernel replacing Open CASCADE Technology (OCCT).
//!
//! Re-exports all kernel layers (`math`, `core`, `geom`, `topo`, `prim`, `mesh`, `io`)
//! and provides end-to-end B-Rep solid tessellation, mass properties, point classification,
//! transformation, and CAD export helpers.

pub use occt_bo as bo;
pub use occt_core as core;
pub use occt_geom as geom;
pub use occt_io as io;
pub use occt_math as math;
pub use occt_mesh as mesh;
pub use occt_prim as prim;
pub use occt_topo as topo;

use std::collections::HashMap;
use std::f64::consts::TAU;

use occt_core::{KernelResult, SurfaceDescriptor, TessellationParams, TriangleMesh};
use occt_math::{Dir3, Point3, Tolerance};
use occt_mesh::{
    MassProperties, PointClassification, SurfaceTessellator, classify_point_in_mesh,
    compute_mass_properties, min_distance_between_meshes, section_mesh_by_plane,
};
use occt_topo::{BRepStore, EdgeId, Orientation, SolidId, WireId};

pub use occt_bo::BooleanOp;
pub use occt_topo::transform_solid;

/// Slices a B-Rep solid with a plane `(origin, normal)`, returning stitched contour polylines.
pub fn slice_solid_by_plane(
    store: &BRepStore,
    solid_id: SolidId,
    origin: Point3,
    normal: Dir3,
    params: TessellationParams,
    tol: Tolerance,
) -> KernelResult<Vec<Vec<Point3>>> {
    let mesh = tessellate_solid(store, solid_id, params)?;
    Ok(section_mesh_by_plane(&mesh, origin, normal, tol))
}

/// Computes the minimum Euclidean distance and closest point pair `(p_a, p_b, dist)` between two solids.
pub fn solid_distance(
    store: &BRepStore,
    solid_a: SolidId,
    solid_b: SolidId,
    params: TessellationParams,
) -> KernelResult<(Point3, Point3, f64)> {
    let mesh_a = tessellate_solid(store, solid_a, params)?;
    let mesh_b = tessellate_solid(store, solid_b, params)?;
    min_distance_between_meshes(&mesh_a, &mesh_b)
}

/// Executes a boolean operation (`Fuse`, `Cut`, `Common`) on two B-Rep solids and returns
/// the resulting reconstructed B-Rep `SolidId`.
pub fn boolean_solids(
    store: &mut BRepStore,
    solid_a: SolidId,
    solid_b: SolidId,
    op: BooleanOp,
    params: TessellationParams,
    tol: Tolerance,
) -> KernelResult<SolidId> {
    let mesh_a = tessellate_solid(store, solid_a, params)?;
    let mesh_b = tessellate_solid(store, solid_b, params)?;
    occt_bo::boolean_meshes_to_solid(store, &mesh_a, &mesh_b, op, tol)
}

/// Tessellates every face of a B-Rep solid (outer and inner cavity shells) into a `TriangleMesh`.
///
/// Matches curve segment counts across shared closed circular seams between curved lateral faces
/// (cylinders, cones, revolved profiles) and planar caps/annuli so closed solids remain watertight
/// at any radius and deflection. Planar faces with `inner_wires` are triangulated with hole bridging.
pub fn tessellate_solid(
    store: &BRepStore,
    solid_id: SolidId,
    params: TessellationParams,
) -> KernelResult<TriangleMesh> {
    let faces = store.solid_faces(solid_id)?;
    let fallback_segments = ((TAU / params.angular_deflection.max(1e-3)).ceil() as usize)
        .next_power_of_two()
        .clamp(params.min_subdivisions.max(8), params.max_subdivisions);

    // Pass 1: estimate curved surface subdivisions and propagate U counts to shared closed seam edges.
    let mut face_subdivs: Vec<Option<(usize, usize)>> = Vec::with_capacity(faces.len());
    let mut edge_segments: HashMap<EdgeId, usize> = HashMap::new();

    for oriented_face in &faces {
        let face = store.face(oriented_face.id)?;
        let surf = face.surface.as_ref();
        let is_planar_like = matches!(surf.descriptor(), Some(SurfaceDescriptor::Plane { .. }))
            || (!surf.is_u_periodic() && !surf.is_v_periodic());
        if is_planar_like {
            face_subdivs.push(None);
            continue;
        }
        let (nu, nv) = SurfaceTessellator::estimate_surface_subdivisions(surf, params)?;
        record_closed_wire_segments(store, face.outer_wire, nu, &mut edge_segments)?;
        for &iw in &face.inner_wires {
            record_closed_wire_segments(store, iw, nu, &mut edge_segments)?;
        }
        face_subdivs.push(Some((nu, nv)));
    }

    // Pass 2: tessellate each face using matched seam subdivisions.
    let mut combined = TriangleMesh::new();
    for (idx, oriented_face) in faces.into_iter().enumerate() {
        let face = store.face(oriented_face.id)?;
        let effective_orient = oriented_face.orientation.compose(face.orientation);
        let flip = effective_orient == Orientation::Reversed;
        let surf = face.surface.as_ref();

        let face_mesh = if let Some((base_nu, nv)) = face_subdivs[idx] {
            let mut nu = base_nu;
            for oe in &store.wire(face.outer_wire)?.edges {
                if let Some(&s) = edge_segments.get(&oe.id) {
                    nu = nu.max(s);
                }
            }
            SurfaceTessellator::tessellate_surface_with_subdivisions(surf, flip, nu, nv)?
        } else {
            tessellate_planar_face(
                store,
                face,
                surf,
                flip,
                fallback_segments,
                &edge_segments,
                params,
            )?
        };
        combined.append(&face_mesh)?;
    }

    Ok(combined)
}

/// Computes mesh-integrated mass properties (volume, area, centroid, inertia) of a B-Rep solid.
pub fn solid_mass_properties(
    store: &BRepStore,
    solid_id: SolidId,
    params: TessellationParams,
) -> KernelResult<MassProperties> {
    let mesh = tessellate_solid(store, solid_id, params)?;
    compute_mass_properties(&mesh)
}

/// Classifies a 3D point as `Inside`, `Outside`, or `OnBoundary` relative to a B-Rep solid.
pub fn classify_point_in_solid(
    store: &BRepStore,
    solid_id: SolidId,
    point: Point3,
    params: TessellationParams,
    tol: Tolerance,
) -> KernelResult<PointClassification> {
    let mesh = tessellate_solid(store, solid_id, params)?;
    Ok(classify_point_in_mesh(&mesh, point, tol))
}

fn record_closed_wire_segments(
    store: &BRepStore,
    wire_id: WireId,
    nu: usize,
    edge_segments: &mut HashMap<EdgeId, usize>,
) -> KernelResult<()> {
    let wire = store.wire(wire_id)?;
    for oe in &wire.edges {
        let edge = store.edge(oe.id)?;
        if !edge.is_degenerated && edge.curve.is_some() {
            edge_segments
                .entry(oe.id)
                .and_modify(|cur| *cur = (*cur).max(nu))
                .or_insert(nu);
        }
    }
    Ok(())
}

fn sample_wire_loop(
    store: &BRepStore,
    wire_id: WireId,
    fallback_segments: usize,
    edge_segments: &HashMap<EdgeId, usize>,
) -> KernelResult<Vec<Point3>> {
    let wire = store.wire(wire_id)?;
    let mut pts = Vec::new();
    for oe in &wire.edges {
        let edge = store.edge(oe.id)?;
        if edge.is_degenerated {
            continue;
        }
        if let Some(curve) = &edge.curve
            && !matches!(
                curve.descriptor(),
                Some(occt_core::CurveDescriptor::Line { .. })
            )
        {
            let segs = edge_segments
                .get(&oe.id)
                .copied()
                .unwrap_or(fallback_segments);
            for k in 0..segs {
                let frac = k as f64 / segs as f64;
                let alpha = match oe.orientation {
                    Orientation::Forward => frac,
                    Orientation::Reversed => 1.0 - frac,
                };
                pts.push(curve.point(edge.range.lerp(alpha)));
            }
        } else {
            let vid = edge.oriented_start(oe.orientation);
            pts.push(store.vertex(vid)?.point);
        }
    }
    Ok(pts)
}

fn tessellate_planar_face(
    store: &BRepStore,
    face: &occt_topo::Face,
    surf: &dyn occt_core::Surface,
    flip: bool,
    fallback_segments: usize,
    edge_segments: &HashMap<EdgeId, usize>,
    params: TessellationParams,
) -> KernelResult<TriangleMesh> {
    let dom = surf.domain();
    let n_opt = surf
        .normal(dom.u.lerp(0.5), dom.v.lerp(0.5))
        .map(|n| if flip { -n } else { n });
    let outer_pts = sample_wire_loop(store, face.outer_wire, fallback_segments, edge_segments)?;
    let mut inner_loops = Vec::with_capacity(face.inner_wires.len());
    for &iw in &face.inner_wires {
        inner_loops.push(sample_wire_loop(
            store,
            iw,
            fallback_segments,
            edge_segments,
        )?);
    }

    if let (Some(n), true) = (n_opt, outer_pts.len() >= 3) {
        let origin = outer_pts[0];
        let plane_tol = Tolerance::STANDARD.confusion * 100.0;
        let outer_coplanar = outer_pts
            .iter()
            .all(|&p| (p - origin).dot(n.as_vec()).abs() <= plane_tol);
        let inners_coplanar = inner_loops.iter().all(|lp| {
            lp.len() >= 3
                && lp
                    .iter()
                    .all(|&p| (p - origin).dot(n.as_vec()).abs() <= plane_tol)
        });
        if outer_coplanar && inners_coplanar {
            return SurfaceTessellator::tessellate_planar_polygon_with_holes(
                &outer_pts,
                &inner_loops,
                n,
            );
        }
    }
    SurfaceTessellator::tessellate_surface(surf, flip, params)
}

#[cfg(test)]
mod tests {
    use super::*;
    use occt_io::{
        extract_cartesian_points, parse_step, read_obj, read_step_faceted_mesh, read_stl_ascii,
        read_stl_binary, write_obj, write_step_from_mesh, write_step_solid, write_stl_ascii,
        write_stl_binary,
    };
    use occt_math::{Ax1, Ax3, Dir3, Point3, Trsf, Vec3};
    use occt_mesh::analyze_mesh_quality;
    use occt_prim::{MakeBox, MakeCone, MakeCylinder, MakePrism, MakeRevol, MakeSphere, MakeTorus};
    use occt_topo::{validate_solid, validate_solid_geometry};
    use std::f64::consts::{FRAC_PI_2, PI};

    #[test]
    fn e2e_box_transform_props_classify_and_step_brep() {
        let mut store = BRepStore::new();
        let solid = MakeBox::new(Point3::ORIGIN, 2.0, 3.0, 4.0)
            .build(&mut store)
            .expect("box");
        let topo_report = validate_solid(&store, solid).expect("topo");
        assert!(topo_report.is_closed_manifold);
        assert_eq!(topo_report.euler_characteristic, 2);
        validate_solid_geometry(&store, solid, Tolerance::STANDARD).expect("geom");

        let params = TessellationParams::default();
        let mesh = tessellate_solid(&store, solid, params).expect("mesh");
        assert_eq!(mesh.triangle_count(), 12);
        let qa = analyze_mesh_quality(&mesh, Tolerance::STANDARD.with_confusion(1e-5));
        assert!(qa.is_watertight);
        assert!((qa.signed_volume - 24.0).abs() < 1e-6);

        let props = solid_mass_properties(&store, solid, params).expect("props");
        assert!((props.volume - 24.0).abs() < 1e-9);
        assert!((props.surface_area - 52.0).abs() < 1e-9);
        assert!(props.centroid.distance(Point3::new(1.0, 1.5, 2.0)) < 1e-9);
        assert_eq!(
            classify_point_in_solid(
                &store,
                solid,
                Point3::new(1.0, 1.5, 2.0),
                params,
                Tolerance::STANDARD
            )
            .expect("cls"),
            PointClassification::Inside
        );

        let mirrored = transform_solid(
            &mut store,
            solid,
            &Trsf::mirror_plane(Point3::ORIGIN, Dir3::Z),
        )
        .expect("mirror");
        let m_props = solid_mass_properties(&store, mirrored, params).expect("m props");
        assert!((m_props.volume - 24.0).abs() < 1e-9);
        assert!(m_props.centroid.z < -1.9);

        let rotated = transform_solid(
            &mut store,
            solid,
            &Trsf::translation(Vec3::new(1.0, 2.0, 3.0))
                .compose(&Trsf::rotation(Ax1::OZ, FRAC_PI_2)),
        )
        .expect("rotated");
        let step_brep = write_step_solid(&store, rotated, "box'demo").expect("step brep");
        assert!(step_brep.contains("MANIFOLD_SOLID_BREP('box''demo'"));
        assert!(step_brep.contains("ADVANCED_FACE"));
        assert!(step_brep.contains("PLANE"));
        assert!(parse_step(&step_brep).is_ok());

        let bin = write_stl_binary(&mesh, "occt-rs box").expect("bin stl");
        assert_eq!(
            read_stl_binary(&bin).expect("read bin").triangle_count(),
            12
        );
        let ascii = write_stl_ascii(&mesh, "box").expect("ascii stl");
        assert_eq!(
            read_stl_ascii(&ascii).expect("read ascii").triangle_count(),
            12
        );
        let obj = write_obj(&mesh, "box").expect("obj");
        assert_eq!(read_obj(&obj).expect("read obj").triangle_count(), 12);

        let step = write_step_from_mesh(&mesh, "box").expect("step");
        let doc = parse_step(&step).expect("parse step");
        assert_eq!(extract_cartesian_points(&doc).len(), mesh.vertex_count());
        let roundtrip = read_step_faceted_mesh(&step).expect("faceted read");
        assert_eq!(roundtrip.triangle_count(), 12);
        assert!((roundtrip.signed_volume() - 24.0).abs() < 1e-5);
    }

    #[test]
    fn e2e_large_cylinder_cone_torus_watertight_and_step() {
        let mut store = BRepStore::new();
        let params = TessellationParams::default();

        // Large radius drives linear_deflection subdivision higher than angular_deflection!
        let cyl = MakeCylinder::new(Ax3::STANDARD, 25.0, 10.0)
            .build(&mut store)
            .expect("cyl");
        let cmesh = tessellate_solid(&store, cyl, params).expect("cmesh");
        let cqa = analyze_mesh_quality(&cmesh, Tolerance::STANDARD.with_confusion(1e-4));
        assert!(
            cqa.is_watertight,
            "cylinder boundary_edges={}",
            cqa.boundary_edges
        );
        let expected_cyl = PI * 25.0 * 25.0 * 10.0;
        assert!((cqa.signed_volume - expected_cyl).abs() / expected_cyl < 0.01);
        let cstep = write_step_solid(&store, cyl, "cyl").expect("cyl step");
        assert!(cstep.contains("CYLINDRICAL_SURFACE"));

        let frustum = MakeCone::new(Ax3::STANDARD, 6.0, 3.0, 5.0)
            .build(&mut store)
            .expect("frustum");
        let fmesh = tessellate_solid(&store, frustum, params).expect("fmesh");
        let fqa = analyze_mesh_quality(&fmesh, Tolerance::STANDARD.with_confusion(1e-4));
        assert!(
            fqa.is_watertight,
            "frustum boundary_edges={}",
            fqa.boundary_edges
        );
        let expected_fru = PI * 5.0 / 3.0 * (36.0 + 18.0 + 9.0);
        assert!((fqa.signed_volume - expected_fru).abs() / expected_fru < 0.02);
        let fstep = write_step_solid(&store, frustum, "cone").expect("cone step");
        assert!(fstep.contains("CONICAL_SURFACE"));

        let apex = MakeCone::new(Ax3::STANDARD, 4.0, 0.0, 6.0)
            .build(&mut store)
            .expect("apex");
        let amesh = tessellate_solid(&store, apex, params).expect("amesh");
        let aqa = analyze_mesh_quality(&amesh, Tolerance::STANDARD.with_confusion(1e-4));
        assert!(
            aqa.is_watertight,
            "apex cone boundary_edges={}",
            aqa.boundary_edges
        );

        let torus = MakeTorus::new(Ax3::STANDARD, 5.0, 1.5)
            .build(&mut store)
            .expect("torus");
        let tmesh = tessellate_solid(&store, torus, params).expect("tmesh");
        let tqa = analyze_mesh_quality(&tmesh, Tolerance::STANDARD.with_confusion(1e-4));
        assert!(
            tqa.is_watertight,
            "torus boundary_edges={}",
            tqa.boundary_edges
        );
        let expected_tor = 2.0 * PI * PI * 5.0 * 1.5 * 1.5;
        assert!((tqa.signed_volume - expected_tor).abs() / expected_tor < 0.03);
        let tstep = write_step_solid(&store, torus, "torus").expect("torus step");
        assert!(tstep.contains("TOROIDAL_SURFACE"));

        let sphere = MakeSphere::new(Point3::ORIGIN, 2.0)
            .build(&mut store)
            .expect("sphere");
        let smesh = tessellate_solid(&store, sphere, params).expect("smesh");
        let sqa = analyze_mesh_quality(&smesh, Tolerance::STANDARD.with_confusion(1e-5));
        assert!(sqa.is_watertight);
        let sstep = write_step_solid(&store, sphere, "sphere").expect("sphere step");
        assert!(sstep.contains("SPHERICAL_SURFACE"));
    }

    #[test]
    fn e2e_hollow_prism_and_revol_stepped_shaft() {
        let mut store = BRepStore::new();
        let params = TessellationParams::default();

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
        let hollow =
            MakePrism::extrude_polygon_with_holes(&outer, &[hole], Vec3::new(0.0, 0.0, 2.0))
                .build(&mut store)
                .expect("hollow");
        let hmesh = tessellate_solid(&store, hollow, params).expect("hmesh");
        let hqa = analyze_mesh_quality(&hmesh, Tolerance::STANDARD.with_confusion(1e-5));
        assert!(
            hqa.is_watertight,
            "hollow boundary_edges={}",
            hqa.boundary_edges
        );
        assert!((hqa.signed_volume - 24.0).abs() < 1e-6);
        assert_eq!(
            classify_point_in_solid(
                &store,
                hollow,
                Point3::new(2.0, 2.0, 1.0),
                params,
                Tolerance::STANDARD
            )
            .expect("cls hole"),
            PointClassification::Outside
        );
        assert_eq!(
            classify_point_in_solid(
                &store,
                hollow,
                Point3::new(0.5, 2.0, 1.0),
                params,
                Tolerance::STANDARD
            )
            .expect("cls wall"),
            PointClassification::Inside
        );
        let hstep = write_step_solid(&store, hollow, "hollow_prism").expect("hstep");
        assert!(hstep.contains("FACE_BOUND"));

        // Stepped bushing revolved 360° around Z: outer r=3 (z=0..2), taper 3->2 (z=2..4), bore r=1 (z=0..4)
        let profile = [[1.0, 0.0], [3.0, 0.0], [3.0, 2.0], [2.0, 4.0], [1.0, 4.0]];
        let revol = MakeRevol::new(Ax3::STANDARD, &profile)
            .build(&mut store)
            .expect("revol");
        let rmesh = tessellate_solid(&store, revol, params).expect("rmesh");
        let rqa = analyze_mesh_quality(&rmesh, Tolerance::STANDARD.with_confusion(1e-4));
        assert!(
            rqa.is_watertight,
            "revol boundary_edges={}, non_manifold={}",
            rqa.boundary_edges, rqa.non_manifold_edges
        );
        let v_cyl = PI * 9.0 * 2.0;
        let v_fru = PI * 2.0 / 3.0 * (9.0 + 6.0 + 4.0);
        let v_bore = PI * 1.0 * 4.0;
        let expected_revol = v_cyl + v_fru - v_bore;
        assert!((rqa.signed_volume - expected_revol).abs() / expected_revol < 0.03);
    }

    #[test]
    fn e2e_step_ap214_analytic_round_trip_all_primitives() {
        use occt_io::read_step_solid;

        let params = TessellationParams::default();
        let mut src = BRepStore::new();
        let box_s = MakeBox::new(Point3::new(1.0, -2.0, 0.5), 3.0, 4.0, 5.0)
            .build(&mut src)
            .expect("box");
        let cyl_s = MakeCylinder::new(Ax3::STANDARD, 3.0, 7.0)
            .build(&mut src)
            .expect("cyl");
        let fru_s = MakeCone::new(Ax3::STANDARD, 5.0, 2.0, 4.0)
            .build(&mut src)
            .expect("frustum");
        let sph_s = MakeSphere::new(Point3::new(0.0, 0.0, 2.0), 2.5)
            .build(&mut src)
            .expect("sphere");
        let tor_s = MakeTorus::new(Ax3::STANDARD, 4.0, 1.0)
            .build(&mut src)
            .expect("torus");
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
        let hollow_s =
            MakePrism::extrude_polygon_with_holes(&outer, &[hole], Vec3::new(0.0, 0.0, 2.0))
                .build(&mut src)
                .expect("hollow");
        let rev_s = MakeRevol::new(
            Ax3::STANDARD,
            &[[1.0, 0.0], [3.0, 0.0], [3.0, 2.0], [2.0, 4.0], [1.0, 4.0]],
        )
        .build(&mut src)
        .expect("revol");

        for (label, sid) in [
            ("box", box_s),
            ("cyl", cyl_s),
            ("frustum", fru_s),
            ("sphere", sph_s),
            ("torus", tor_s),
            ("hollow", hollow_s),
            ("revol", rev_s),
        ] {
            let expected_vol = solid_mass_properties(&src, sid, params)
                .expect("src props")
                .volume;
            let step = write_step_solid(&src, sid, label).expect("write step");
            let mut dst = BRepStore::new();
            let loaded = read_step_solid(&step, &mut dst).expect("read step");
            let rep = validate_solid(&dst, loaded).expect("validate loaded");
            assert!(rep.is_closed_manifold, "{label} not closed manifold");
            let mesh = tessellate_solid(&dst, loaded, params).expect("tess loaded");
            let qa = analyze_mesh_quality(&mesh, Tolerance::STANDARD.with_confusion(1e-4));
            assert!(
                qa.is_watertight,
                "{label} not watertight: boundary={}",
                qa.boundary_edges
            );
            assert!(
                (qa.signed_volume - expected_vol).abs() / expected_vol < 1e-4,
                "{label} volume mismatch: got {} expected {}",
                qa.signed_volume,
                expected_vol
            );
        }
    }

    #[test]
    fn e2e_nurbs_curve_and_surface_step_round_trip() {
        use occt_core::{Curve3d, Surface};
        use occt_geom::{BSplineCurve3d, BSplineSurface};
        use occt_io::{
            read_step_nurbs_curves, read_step_nurbs_surfaces, write_step_nurbs_curve,
            write_step_nurbs_surface,
        };
        use std::f64::consts::FRAC_1_SQRT_2;

        // Rational NURBS full circle
        let w = FRAC_1_SQRT_2;
        let curve = BSplineCurve3d::new(
            2,
            vec![
                0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
            ],
            vec![
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
                Point3::new(-1.0, 1.0, 0.0),
                Point3::new(-1.0, 0.0, 0.0),
                Point3::new(-1.0, -1.0, 0.0),
                Point3::new(0.0, -1.0, 0.0),
                Point3::new(1.0, -1.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
            ],
            vec![1.0, w, 1.0, w, 1.0, w, 1.0, w, 1.0],
        )
        .expect("nurbs circle");
        let c_data = curve.nurbs_curve_data().expect("curve data");
        let c_step = write_step_nurbs_curve(&c_data, "nurbs_circle").expect("write c step");
        assert!(c_step.contains("RATIONAL_B_SPLINE_CURVE"));
        let loaded_c = read_step_nurbs_curves(&c_step).expect("read c step");
        assert_eq!(loaded_c.len(), 1);
        for i in 0..=20 {
            let t = i as f64 / 20.0;
            assert!(loaded_c[0].point(t).distance(curve.point(t)) < 1e-8);
        }

        // Rational NURBS surface patch
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let surf = BSplineSurface::new(
            2,
            2,
            knots.clone(),
            knots,
            vec![
                vec![
                    Point3::new(0.0, 0.0, 0.0),
                    Point3::new(0.0, 1.0, 0.5),
                    Point3::new(0.0, 2.0, 0.0),
                ],
                vec![
                    Point3::new(1.0, 0.0, 0.3),
                    Point3::new(1.0, 1.0, 1.2),
                    Point3::new(1.0, 2.0, 0.2),
                ],
                vec![
                    Point3::new(2.0, 0.0, 0.0),
                    Point3::new(2.0, 1.0, 0.4),
                    Point3::new(2.0, 2.0, -0.2),
                ],
            ],
            vec![
                vec![1.0, 1.2, 1.0],
                vec![1.0, 2.0, 1.0],
                vec![1.0, 1.1, 1.0],
            ],
        )
        .expect("nurbs surf");
        let s_data = surf.nurbs_surface_data().expect("surf data");
        let s_step = write_step_nurbs_surface(&s_data, "nurbs_patch").expect("write s step");
        assert!(s_step.contains("RATIONAL_B_SPLINE_SURFACE"));
        let loaded_s = read_step_nurbs_surfaces(&s_step).expect("read s step");
        assert_eq!(loaded_s.len(), 1);
        for j in 0..=5 {
            for i in 0..=5 {
                let (u, v) = (i as f64 / 5.0, j as f64 / 5.0);
                assert!(loaded_s[0].point(u, v).distance(surf.point(u, v)) < 1e-8);
            }
        }
    }

    #[test]
    fn e2e_fillet_chamfer_hollow_wedge_pipe_and_chained_booleans() {
        use occt_io::read_step_solid;
        use occt_prim::{MakeChamferBox, MakeFilletBox, MakeHollowBox, MakePipe, MakeWedge};

        let params = TessellationParams::default();
        let mut store = BRepStore::new();

        // 1. Hollow box (BREP_WITH_VOIDS) STEP round-trip + exact volume (4^3 - 3^3 = 37.0)
        let hollow = MakeHollowBox::new(Point3::ORIGIN, 4.0, 4.0, 4.0, 0.5)
            .build(&mut store)
            .expect("hollow");
        let h_step = write_step_solid(&store, hollow, "hollow_box").expect("h step");
        assert!(h_step.contains("BREP_WITH_VOIDS"));
        assert!(h_step.contains("ORIENTED_CLOSED_SHELL"));
        let mut h_dst = BRepStore::new();
        let h_loaded = read_step_solid(&h_step, &mut h_dst).expect("read hollow");
        let h_rep = validate_solid(&h_dst, h_loaded).expect("h rep");
        assert!(h_rep.is_closed_manifold);
        assert_eq!(h_rep.euler_characteristic, 4);
        let h_props = solid_mass_properties(&h_dst, h_loaded, params).expect("h props");
        assert!((h_props.volume - 37.0).abs() < 1e-6);

        // 2. Chamfer box exact volume & watertightness & STEP round-trip
        let (dx, dy, dz, c) = (4.0, 5.0, 6.0, 0.5);
        let chamfer = MakeChamferBox::new(Point3::ORIGIN, dx, dy, dz, c)
            .build(&mut store)
            .expect("chamfer");
        let c_mesh = tessellate_solid(&store, chamfer, params).expect("c mesh");
        let c_qa = analyze_mesh_quality(&c_mesh, Tolerance::STANDARD.with_confusion(1e-5));
        assert!(
            c_qa.is_watertight,
            "chamfer boundary={}",
            c_qa.boundary_edges
        );
        let expected_chamfer =
            dx * dy * dz - 2.0 * c * c * (dx + dy + dz - 6.0 * c) - 8.0 * (5.0 / 6.0) * c * c * c;
        assert!(
            (c_qa.signed_volume - expected_chamfer).abs() < 1e-6,
            "chamfer vol={} expected={}",
            c_qa.signed_volume,
            expected_chamfer
        );
        let c_step = write_step_solid(&store, chamfer, "chamfer").expect("c step");
        let mut c_dst = BRepStore::new();
        let c_loaded = read_step_solid(&c_step, &mut c_dst).expect("read chamfer");
        assert!(
            validate_solid(&c_dst, c_loaded)
                .expect("c rep")
                .is_closed_manifold
        );

        // 3. Fillet box STEP entity counts (6 planes, 12 cylinders, 8 spheres)
        let fillet = MakeFilletBox::new(Point3::ORIGIN, 4.0, 5.0, 6.0, 0.5)
            .build(&mut store)
            .expect("fillet");
        let f_step = write_step_solid(&store, fillet, "fillet").expect("f step");
        assert_eq!(f_step.matches("= PLANE(").count(), 6);
        assert_eq!(f_step.matches("= CYLINDRICAL_SURFACE(").count(), 12);
        assert_eq!(f_step.matches("= SPHERICAL_SURFACE(").count(), 8);

        // 4. Wedge exact volume & Pipe watertightness
        let wedge = MakeWedge::new(Point3::ORIGIN, 4.0, 3.0, 2.0, 1.0)
            .build(&mut store)
            .expect("wedge");
        let w_props = solid_mass_properties(&store, wedge, params).expect("w props");
        let expected_wedge = 3.0 * 2.0 * (4.0 + 1.0) * 0.5;
        assert!((w_props.volume - expected_wedge).abs() < 1e-6);

        let prof = [[-0.5, -0.5], [0.5, -0.5], [0.5, 0.5], [-0.5, 0.5]];
        let spine = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.0, 0.0, 3.0),
            Point3::new(2.0, 0.0, 5.0),
        ];
        let pipe = MakePipe::new(&prof, &spine)
            .build(&mut store)
            .expect("pipe");
        let p_mesh = tessellate_solid(&store, pipe, params).expect("p mesh");
        let p_qa = analyze_mesh_quality(&p_mesh, Tolerance::STANDARD.with_confusion(1e-5));
        assert!(p_qa.is_watertight);
        assert!(p_qa.signed_volume > 4.0);

        // 5. Chained B-Rep booleans: (A U B) - C
        let a = MakeBox::new(Point3::new(0.0, 0.0, 0.0), 2.0, 2.0, 2.0)
            .build(&mut store)
            .expect("a");
        let b = MakeBox::new(Point3::new(1.0, 0.0, 0.0), 2.0, 2.0, 2.0)
            .build(&mut store)
            .expect("b");
        let c_cut = MakeBox::new(Point3::new(0.0, 0.0, 1.0), 3.0, 2.0, 1.0)
            .build(&mut store)
            .expect("c");
        let fused = boolean_solids(
            &mut store,
            a,
            b,
            BooleanOp::Fuse,
            params,
            Tolerance::STANDARD,
        )
        .expect("fuse");
        let final_s = boolean_solids(
            &mut store,
            fused,
            c_cut,
            BooleanOp::Cut,
            params,
            Tolerance::STANDARD,
        )
        .expect("cut");
        let f_props = solid_mass_properties(&store, final_s, params).expect("final props");
        assert!((f_props.volume - 6.0).abs() < 1e-4);

        // 6. Negative/error guards
        assert!(
            MakeBox::new(Point3::ORIGIN, 0.0, 1.0, 1.0)
                .build(&mut store)
                .is_err()
        );
        assert!(
            MakeFilletBox::new(Point3::ORIGIN, 2.0, 2.0, 2.0, 1.0)
                .build(&mut store)
                .is_err()
        );
        assert!(
            MakeHollowBox::new(Point3::ORIGIN, 2.0, 2.0, 2.0, 1.0)
                .build(&mut store)
                .is_err()
        );
        assert!(read_step_solid("INVALID", &mut store).is_err());
    }
}
