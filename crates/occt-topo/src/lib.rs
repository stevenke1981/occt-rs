#![forbid(unsafe_code)]

//! Pure-Rust B-Rep topology data structures, generational arena storage,
//! transforms, and Euler/manifold validation replacing Open CASCADE `TKBRep` and `BRepCheck_*`.

pub mod assembly;
pub mod boundary;
mod convex;
mod copy;
mod curve_match;
pub mod explore;
mod face_uv;
pub mod fix;
pub mod heal;
pub mod pattern;
mod repair_faces;
pub mod sewing;
pub mod store;
pub mod tolerance;
pub mod transform;
pub mod types;
pub mod validate;

pub use assembly::{Assembly, AssemblyInstance, AssemblyNode, ColorRgb};
pub use boundary::{FreeBoundary, free_boundaries};
pub use convex::sew_convex_solid;
pub use copy::clone_solid;
pub use explore::{TopExp, make_planar_face, make_polygon_wire, solid_optimal_bbox};
pub use fix::{FixOptions, FixResult, FixedShell, fix_shape, solid_from_shell};
pub use heal::{HealOptions, HealShellResult, HealSolidResult, heal_shell, heal_solid};
pub use pattern::{circular_pattern, linear_pattern, mirror_solid};
pub use sewing::{SewOptions, SewResult, sew_faces, sew_faces_with};
pub use store::BRepStore;
pub use tolerance::{ToleranceStats, analyze_solid_tolerance, limit_solid_tolerance};
pub use transform::{reverse_shell_orientation, transform_solid};
pub use types::{
    Compound, CompoundId, Edge, EdgeId, Face, FaceId, GeometryTag, Orientation, Oriented, Shell,
    ShellId, Solid, SolidId, Vertex, VertexId, Wire, WireId,
};
pub use validate::{TopologyReport, validate_solid, validate_solid_geometry};

#[cfg(test)]
mod tests {
    use super::*;
    use occt_core::{Curve3d, ParamRange, Surface, UvRange};
    use occt_math::{Dir3, Point3, Tolerance, Trsf, Vec3};
    use std::sync::Arc;

    #[derive(Debug)]
    struct DummyPlane;
    impl Surface for DummyPlane {
        fn domain(&self) -> UvRange {
            UvRange::new(
                ParamRange::try_new(0.0, 1.0).expect("u"),
                ParamRange::try_new(0.0, 1.0).expect("v"),
            )
        }
        fn point(&self, u: f64, v: f64) -> Point3 {
            Point3::new(u, v, 0.0)
        }
        fn d1(&self, _u: f64, _v: f64) -> (Vec3, Vec3) {
            (Vec3::X, Vec3::Y)
        }
    }

    #[derive(Debug)]
    struct BadCurve;
    impl Curve3d for BadCurve {
        fn domain(&self) -> ParamRange {
            ParamRange::try_new(0.0, 1.0).expect("r")
        }
        fn point(&self, _t: f64) -> Point3 {
            Point3::new(99.0, 0.0, 0.0)
        }
        fn d1(&self, _t: f64) -> Vec3 {
            Vec3::X
        }
        fn d2(&self, _t: f64) -> Vec3 {
            Vec3::ZERO
        }
    }

    fn make_tetra(store: &mut BRepStore, offset: Vec3) -> SolidId {
        let pts = [
            Point3::ORIGIN + offset,
            Point3::new(1.0, 0.0, 0.0) + offset,
            Point3::new(0.0, 1.0, 0.0) + offset,
            Point3::new(0.0, 0.0, 1.0) + offset,
        ];
        let v: Vec<_> = pts.iter().map(|&p| store.add_vertex(p, 1e-7)).collect();
        let range = ParamRange::try_new(0.0, 1.0).expect("range");
        let mut mk_e = |a, b| {
            store.add_edge(Edge {
                start: a,
                end: b,
                curve: None,
                range,
                tolerance: 1e-7,
                is_degenerated: false,
            })
        };
        let e01 = mk_e(v[0], v[1]);
        let e12 = mk_e(v[1], v[2]);
        let e20 = mk_e(v[2], v[0]);
        let e03 = mk_e(v[0], v[3]);
        let e13 = mk_e(v[1], v[3]);
        let e23 = mk_e(v[2], v[3]);

        let mut mk_f = |edges: [Oriented<Edge>; 3]| {
            let w = store.add_wire(Wire::new(edges.to_vec(), true));
            Oriented::forward(store.add_face(Face {
                surface: Arc::new(DummyPlane),
                outer_wire: w,
                inner_wires: Vec::new(),
                orientation: Orientation::Forward,
                tolerance: 1e-7,
            }))
        };
        let f0 = mk_f([
            Oriented::reversed(e20),
            Oriented::reversed(e12),
            Oriented::reversed(e01),
        ]);
        let f1 = mk_f([
            Oriented::forward(e01),
            Oriented::forward(e13),
            Oriented::reversed(e03),
        ]);
        let f2 = mk_f([
            Oriented::forward(e12),
            Oriented::forward(e23),
            Oriented::reversed(e13),
        ]);
        let f3 = mk_f([
            Oriented::forward(e20),
            Oriented::forward(e03),
            Oriented::reversed(e23),
        ]);
        let shell = store.add_shell(Shell::new(vec![f0, f1, f2, f3], true));
        store.add_solid(Solid::new(shell, Vec::new()))
    }

    #[test]
    fn tetra_validation_inner_shell_and_transform() {
        let mut store = BRepStore::new();
        let outer = make_tetra(&mut store, Vec3::ZERO);
        let report = validate_solid(&store, outer).expect("validate");
        assert!(report.is_closed_manifold);
        assert_eq!(report.euler_characteristic, 2);

        let cavity = make_tetra(&mut store, Vec3::new(10.0, 0.0, 0.0));
        let inner_shell = store.solid(cavity).expect("cavity").outer_shell;
        let outer_shell = store.solid(outer).expect("outer").outer_shell;
        let hollow = store.add_solid(Solid::new(outer_shell, vec![inner_shell]));
        let h_report = validate_solid(&store, hollow).expect("hollow");
        assert!(h_report.is_closed_manifold);
        assert_eq!(h_report.euler_characteristic, 4);

        let mirrored = transform_solid(
            &mut store,
            outer,
            &Trsf::mirror_plane(Point3::ORIGIN, Dir3::Z),
        )
        .expect("mirror");
        let m_report = validate_solid(&store, mirrored).expect("mirror report");
        assert!(m_report.is_closed_manifold);
        let first_face = store.solid_faces(mirrored).expect("faces")[0];
        assert_eq!(
            store.face(first_face.id).expect("f").orientation,
            Orientation::Reversed
        );
        assert!(
            transform_solid(&mut store, outer, &Trsf::non_uniform_scale(1.0, 0.0, 1.0)).is_err()
        );

        let v0 = store.solid_vertices(outer).expect("verts")[0];
        assert_eq!(store.vertex_edges(outer, v0).expect("ve").len(), 3);
        let e0 = store.solid_edges(outer).expect("edges")[0];
        assert_eq!(store.edge_faces(outer, e0).expect("ef").len(), 2);
    }

    #[test]
    fn validate_detects_open_shell_and_curve_mismatch() {
        let mut store = BRepStore::new();
        let v0 = store.add_vertex(Point3::ORIGIN, 1e-7);
        let v1 = store.add_vertex(Point3::new(1.0, 0.0, 0.0), 1e-7);
        let v2 = store.add_vertex(Point3::new(0.0, 1.0, 0.0), 1e-7);
        let range = ParamRange::try_new(0.0, 1.0).expect("r");
        let e0 = store.add_edge(Edge {
            start: v0,
            end: v1,
            curve: Some(Arc::new(BadCurve)),
            range,
            tolerance: 1e-7,
            is_degenerated: false,
        });
        let e1 = store.add_edge(Edge {
            start: v1,
            end: v2,
            curve: None,
            range,
            tolerance: 1e-7,
            is_degenerated: false,
        });
        let e2 = store.add_edge(Edge {
            start: v2,
            end: v0,
            curve: None,
            range,
            tolerance: 1e-7,
            is_degenerated: false,
        });
        let w = store.add_wire(Wire::new(
            vec![
                Oriented::forward(e0),
                Oriented::forward(e1),
                Oriented::forward(e2),
            ],
            true,
        ));
        let f = store.add_face(Face {
            surface: Arc::new(DummyPlane),
            outer_wire: w,
            inner_wires: Vec::new(),
            orientation: Orientation::Forward,
            tolerance: 1e-7,
        });
        let sh = store.add_shell(Shell::new(vec![Oriented::forward(f)], false));
        let solid = store.add_solid(Solid::new(sh, Vec::new()));
        let rep = validate_solid(&store, solid).expect("report");
        assert!(!rep.is_closed_manifold);
        assert_eq!(rep.open_edges, 3);
        assert!(validate_solid_geometry(&store, solid, Tolerance::STANDARD).is_err());
    }

    #[test]
    fn validate_checks_closed_wire_wraparound_and_counts_open_wire_endpoints() {
        let mut store = BRepStore::new();
        let wire = make_polygon_wire(
            &mut store,
            &[
                Point3::ORIGIN,
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
            ],
        )
        .expect("triangle");
        let face_id = make_planar_face(&mut store, wire, Vec::new()).expect("face");
        let edges = store.wire(wire).expect("wire").edges[..2].to_vec();

        for is_closed in [true, false] {
            let mut face = store.face(face_id).expect("face").clone();
            face.outer_wire = store.add_wire(Wire::new(edges.clone(), is_closed));
            let face = store.add_face(face);
            let shell = store.add_shell(Shell::new(vec![Oriented::forward(face)], false));
            let solid = store.add_solid(Solid::new(shell, Vec::new()));
            let result = validate_solid(&store, solid);
            if is_closed {
                assert!(matches!(
                    result,
                    Err(occt_core::KernelError::InvalidTopology { detail })
                        if detail == "wire is not closed between edge index 1 and 0"
                ));
            } else {
                let report = result.expect("open wire");
                assert_eq!(report.vertex_count, 3);
                assert_eq!(report.edge_count, 2);
                assert_eq!(report.open_edges, 2);
            }
        }
    }

    #[test]
    fn top_exp_make_face_and_optimal_bbox() {
        let mut store = BRepStore::new();
        let outer = make_polygon_wire(
            &mut store,
            &[
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(4.0, 0.0, 0.0),
                Point3::new(4.0, 4.0, 0.0),
                Point3::new(0.0, 4.0, 0.0),
            ],
        )
        .expect("outer");
        let hole = make_polygon_wire(
            &mut store,
            &[
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(3.0, 1.0, 0.0),
                Point3::new(3.0, 3.0, 0.0),
                Point3::new(1.0, 3.0, 0.0),
            ],
        )
        .expect("hole");
        let fid = make_planar_face(&mut store, outer, vec![hole]).expect("face");
        let sh = store.add_shell(Shell::new(vec![Oriented::forward(fid)], false));
        let sol = store.add_solid(Solid::new(sh, Vec::new()));
        let exp = TopExp::from_solid(&store, sol).expect("exp");
        assert_eq!(exp.faces.len(), 1);
        assert_eq!(exp.wires.len(), 2);
        assert_eq!(exp.edges.len(), 8);
        assert_eq!(exp.vertices.len(), 8);
        let bb = solid_optimal_bbox(&store, sol).expect("bbox");
        assert_eq!(bb.max, Point3::new(4.0, 4.0, 0.0));
    }

    #[test]
    fn sewing_welds_radius_boundary_across_zero() {
        let radius = 2.0_f64.powi(-20);
        let tol = Tolerance::STANDARD.with_confusion(radius);
        for (gap, merges) in [(radius, 1), (radius * 1.01, 0)] {
            let mut store = BRepStore::new();
            let mut faces = Vec::new();
            for (left, right) in [(-2.0, -gap * 0.5), (gap * 0.5, 2.0)] {
                let wire = make_polygon_wire(
                    &mut store,
                    &[
                        Point3::new(left, 0.0, 0.0),
                        Point3::new(right, 0.0, 0.0),
                        Point3::new(right, 2.0, 0.0),
                        Point3::new(left, 2.0, 0.0),
                    ],
                )
                .expect("wire");
                faces.push(make_planar_face(&mut store, wire, Vec::new()).expect("face"));
            }
            let sewn = sew_faces(&mut store, &faces, tol).expect("sew");
            assert_eq!(sewn.merged_edges, merges);
            assert_eq!(sewn.welded_vertices, 2 * merges);
            assert_eq!(sewn.free_edges, 8 - 2 * merges);
            let solid = store.add_solid(Solid::new(sewn.shell, Vec::new()));
            let report = validate_solid(&store, solid).expect("validate sewn patch");
            assert_eq!(report.open_edges, sewn.free_edges);
        }
    }

    #[test]
    fn sew_six_loose_box_faces_and_clone_solid() {
        let mut store = BRepStore::new();
        let p = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(2.0, 2.0, 0.0),
            Point3::new(0.0, 2.0, 0.0),
            Point3::new(0.0, 0.0, 2.0),
            Point3::new(2.0, 0.0, 2.0),
            Point3::new(2.0, 2.0, 2.0),
            Point3::new(0.0, 2.0, 2.0),
        ];
        let quads = [
            [p[0], p[3], p[2], p[1]], // -Z
            [p[4], p[5], p[6], p[7]], // +Z
            [p[0], p[1], p[5], p[4]], // -Y
            [p[2], p[3], p[7], p[6]], // +Y
            [p[1], p[2], p[6], p[5]], // +X
            [p[3], p[0], p[4], p[7]], // -X
        ];
        let mut loose_faces = Vec::with_capacity(6);
        for q in quads {
            let w = make_polygon_wire(&mut store, &q).expect("quad wire");
            loose_faces.push(make_planar_face(&mut store, w, Vec::new()).expect("quad face"));
        }
        let sewn = sew_faces(&mut store, &loose_faces, Tolerance::STANDARD).expect("sew");
        assert!(sewn.is_closed_manifold);
        assert_eq!(sewn.welded_vertices, 16);
        assert_eq!(sewn.merged_edges, 12);
        assert_eq!(sewn.free_edges, 0);

        let solid = store.add_solid(Solid::new(sewn.shell, Vec::new()));
        let rep = validate_solid(&store, solid).expect("validate sewn");
        assert!(rep.is_closed_manifold);
        assert_eq!(rep.euler_characteristic, 2);

        let copy = clone_solid(&mut store, solid).expect("clone");
        assert_ne!(copy, solid);
        let c_rep = validate_solid(&store, copy).expect("validate copy");
        assert!(c_rep.is_closed_manifold);
        assert_eq!(c_rep.face_count, 6);
        assert_eq!(c_rep.edge_count, 12);
        assert_eq!(c_rep.vertex_count, 8);
    }
}
