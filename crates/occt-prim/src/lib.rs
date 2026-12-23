#![forbid(unsafe_code)]

//! Pure-Rust analytic B-Rep primitive builders (`BRepPrimAPI_*` equivalent):
//! `MakeBox`, `MakeCylinder`, `MakeCone`, `MakeSphere`, `MakeTorus`, `MakePrism`, and `MakeRevol`.

pub mod box_prism;
pub mod curved;
pub mod fasteners;
pub mod fillet;
pub mod fillet2d;
mod freeform;
pub mod mech;
pub mod plate;
pub mod profile;
pub mod revol;
mod sewn_prism;
pub mod skin;
pub mod sweep;

pub use box_prism::{MakeBox, MakePrism};
pub use curved::{MakeCone, MakeCylinder, MakeSphere, MakeTorus};
pub use fasteners::{MakeFlange, MakeHexNut, MakeHexPrism};
pub use fillet::{MakeChamferBox, MakeFilletBox, MakeHollowBox};
pub use fillet2d::{MakeChamferPrism, MakeFilletPrism};
pub use freeform::sew_nurbs_solid;
pub use mech::{MakeHelixSweep, MakeHollowCylinder};
pub use plate::{AxialHole, MakePlateWithHoles, MakeRoundedRectPrism};
pub use profile::{MakeAngleBracket, MakeCounterboreWasher, MakeSlotPlate};
pub use revol::MakeRevol;
pub use sewn_prism::{PolygonFace, sew_polygon_prism};
pub use skin::{
    FrameLaw, MakeExtrusion, MakePipeShell, MakeRevolved, MakeThread, MakeThruSections,
    MakeTwistedSweep, Profile, ProfileEdge, Rail, RailSegment, SweptSolid,
};
pub use sweep::{MakeLoft, MakePipe, MakeWedge};

use std::sync::Arc;

use occt_core::{Curve3d, KernelResult};
use occt_geom::Line3d;
use occt_topo::{BRepStore, Edge, EdgeId, VertexId};

pub(crate) fn make_linear_edge(
    store: &mut BRepStore,
    start: VertexId,
    end: VertexId,
    tol: f64,
) -> KernelResult<EdgeId> {
    let pa = store.vertex(start)?.point;
    let pb = store.vertex(end)?.point;
    let curve = Line3d::from_points(pa, pb)?;
    let range = curve.domain();
    Ok(store.add_edge(Edge {
        start,
        end,
        curve: Some(Arc::new(curve)),
        range,
        tolerance: tol,
        is_degenerated: false,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use occt_math::{Ax3, Point3, Tolerance, Vec3};
    use occt_topo::{validate_solid, validate_solid_geometry};

    #[test]
    fn box_topology_euler_and_bbox() {
        let mut store = BRepStore::new();
        let solid = MakeBox::new(Point3::new(1.0, 2.0, 3.0), 4.0, 5.0, 6.0)
            .build(&mut store)
            .expect("valid box");
        let report = validate_solid(&store, solid).expect("valid topology");
        assert_eq!(report.vertex_count, 8);
        assert_eq!(report.edge_count, 12);
        assert_eq!(report.face_count, 6);
        assert_eq!(report.euler_characteristic, 2);
        assert!(report.is_closed_manifold);
        validate_solid_geometry(&store, solid, Tolerance::STANDARD).expect("geom ok");

        let bbox = store.solid_bbox(solid).expect("bbox");
        assert_eq!(bbox.min, Point3::new(1.0, 2.0, 3.0));
        assert_eq!(bbox.max, Point3::new(5.0, 7.0, 9.0));
    }

    #[test]
    fn cylinder_cone_sphere_and_torus_topology() {
        let mut store = BRepStore::new();
        let cyl = MakeCylinder::new(Ax3::STANDARD, 2.0, 5.0)
            .build(&mut store)
            .expect("valid cyl");
        let r_cyl = validate_solid(&store, cyl).expect("cyl report");
        assert_eq!(r_cyl.euler_characteristic, 2);
        assert!(r_cyl.is_closed_manifold);
        validate_solid_geometry(&store, cyl, Tolerance::STANDARD).expect("cyl geom");

        let frustum = MakeCone::new(Ax3::STANDARD, 3.0, 1.5, 4.0)
            .build(&mut store)
            .expect("frustum");
        let r_fru = validate_solid(&store, frustum).expect("frustum report");
        assert_eq!(r_fru.euler_characteristic, 2);
        assert!(r_fru.is_closed_manifold);
        validate_solid_geometry(&store, frustum, Tolerance::STANDARD).expect("frustum geom");

        let apex_cone = MakeCone::new(Ax3::STANDARD, 2.0, 0.0, 5.0)
            .build(&mut store)
            .expect("apex cone");
        let r_cone = validate_solid(&store, apex_cone).expect("apex report");
        assert_eq!(r_cone.vertex_count, 2);
        assert_eq!(r_cone.edge_count, 2);
        assert_eq!(r_cone.face_count, 2);
        assert_eq!(r_cone.euler_characteristic, 2);
        assert!(r_cone.is_closed_manifold);

        let sph = MakeSphere::new(Point3::ORIGIN, 3.0)
            .build(&mut store)
            .expect("valid sphere");
        let r_sph = validate_solid(&store, sph).expect("sph report");
        assert_eq!(r_sph.euler_characteristic, 2);
        assert!(r_sph.is_closed_manifold);
        validate_solid_geometry(&store, sph, Tolerance::STANDARD).expect("sph geom");

        let torus = MakeTorus::new(Ax3::STANDARD, 4.0, 1.0)
            .build(&mut store)
            .expect("torus");
        let r_tor = validate_solid(&store, torus).expect("torus report");
        assert_eq!(r_tor.vertex_count, 1);
        assert_eq!(r_tor.edge_count, 2);
        assert_eq!(r_tor.face_count, 1);
        assert_eq!(r_tor.euler_characteristic, 0);
        assert!(r_tor.is_closed_manifold);
        validate_solid_geometry(&store, torus, Tolerance::STANDARD).expect("torus geom");
    }

    #[test]
    fn prism_with_hole_and_revol_topology() {
        let mut store = BRepStore::new();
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
                .expect("hollow prism");
        let r_hol = validate_solid(&store, hollow).expect("hollow report");
        assert!(r_hol.is_closed_manifold);
        assert_eq!(r_hol.vertex_count, 16);
        assert_eq!(r_hol.edge_count, 24);
        assert_eq!(r_hol.face_count, 10);

        // Stepped shaft profile with inner bore (hollow revolved solid, genus 1)
        let profile = [[1.0, 0.0], [3.0, 0.0], [3.0, 2.0], [2.0, 4.0], [1.0, 4.0]];
        let revol = MakeRevol::new(Ax3::STANDARD, &profile)
            .build(&mut store)
            .expect("revol");
        let r_rev = validate_solid(&store, revol).expect("revol report");
        assert!(r_rev.is_closed_manifold);
        assert_eq!(r_rev.vertex_count, 5);
        assert_eq!(r_rev.edge_count, 8);
        assert_eq!(r_rev.face_count, 5);
        validate_solid_geometry(&store, revol, Tolerance::STANDARD).expect("revol geom");
    }

    #[test]
    fn wedge_loft_and_pipe_topology() {
        let mut store = BRepStore::new();
        let wedge = MakeWedge::new(Point3::ORIGIN, 4.0, 3.0, 2.0, 1.0)
            .build(&mut store)
            .expect("wedge");
        let r_w = validate_solid(&store, wedge).expect("wedge report");
        assert!(r_w.is_closed_manifold);
        assert_eq!(r_w.euler_characteristic, 2);
        validate_solid_geometry(&store, wedge, Tolerance::STANDARD).expect("wedge geom");

        let tri_wedge = MakeWedge::new(Point3::ORIGIN, 4.0, 3.0, 2.0, 0.0)
            .build(&mut store)
            .expect("tri wedge");
        let r_tw = validate_solid(&store, tri_wedge).expect("tri wedge report");
        assert!(r_tw.is_closed_manifold);
        assert_eq!(r_tw.face_count, 5);

        let prof = [[-0.5, -0.5], [0.5, -0.5], [0.5, 0.5], [-0.5, 0.5]];
        let spine = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.0, 0.0, 3.0),
            Point3::new(2.0, 0.0, 5.0),
        ];
        let pipe = MakePipe::new(&prof, &spine)
            .build(&mut store)
            .expect("pipe");
        let r_p = validate_solid(&store, pipe).expect("pipe report");
        assert!(r_p.is_closed_manifold);
        assert_eq!(r_p.euler_characteristic, 2);
        validate_solid_geometry(&store, pipe, Tolerance::STANDARD).expect("pipe geom");
    }

    #[test]
    fn fillet_chamfer_and_hollow_box_topology() {
        let mut store = BRepStore::new();
        let fillet = MakeFilletBox::new(Point3::ORIGIN, 4.0, 5.0, 6.0, 0.5)
            .build(&mut store)
            .expect("fillet box");
        let r_f = validate_solid(&store, fillet).expect("fillet report");
        assert!(
            r_f.is_closed_manifold,
            "fillet open={} non_m={}",
            r_f.open_edges, r_f.non_manifold_edges
        );
        assert_eq!(r_f.vertex_count, 24);
        assert_eq!(r_f.edge_count, 48);
        assert_eq!(r_f.face_count, 26);
        assert_eq!(r_f.euler_characteristic, 2);
        validate_solid_geometry(&store, fillet, Tolerance::STANDARD).expect("fillet geom");

        let chamfer = MakeChamferBox::new(Point3::ORIGIN, 4.0, 5.0, 6.0, 0.5)
            .build(&mut store)
            .expect("chamfer box");
        let r_c = validate_solid(&store, chamfer).expect("chamfer report");
        assert!(
            r_c.is_closed_manifold,
            "chamfer open={} non_m={}",
            r_c.open_edges, r_c.non_manifold_edges
        );
        assert_eq!(r_c.vertex_count, 24);
        assert_eq!(r_c.edge_count, 48);
        assert_eq!(r_c.face_count, 26);
        assert_eq!(r_c.euler_characteristic, 2);
        validate_solid_geometry(&store, chamfer, Tolerance::STANDARD).expect("chamfer geom");

        let hollow = MakeHollowBox::new(Point3::ORIGIN, 4.0, 4.0, 4.0, 0.5)
            .build(&mut store)
            .expect("hollow box");
        let r_h = validate_solid(&store, hollow).expect("hollow report");
        assert!(r_h.is_closed_manifold);
        assert_eq!(r_h.euler_characteristic, 4);
        validate_solid_geometry(&store, hollow, Tolerance::STANDARD).expect("hollow geom");
    }

    #[test]
    fn bolt_plate_and_rounded_rect_prism_topology() {
        let mut store = BRepStore::new();
        let plate = MakePlateWithHoles::bolt_plate(10.0, 8.0, 1.5, 1.5, 0.5)
            .build(&mut store)
            .expect("bolt plate");
        let r_p = validate_solid(&store, plate).expect("plate rep");
        assert!(
            r_p.is_closed_manifold,
            "open={} nm={}",
            r_p.open_edges, r_p.non_manifold_edges
        );
        assert_eq!(r_p.face_count, 10); // 6 outer planes + 4 cylinder bores
        validate_solid_geometry(&store, plate, Tolerance::STANDARD).expect("plate geom");

        let rrect = MakeRoundedRectPrism::new(Point3::ORIGIN, 6.0, 4.0, 2.0, 0.8, true)
            .build(&mut store)
            .expect("rrect");
        let r_r = validate_solid(&store, rrect).expect("rrect rep");
        assert!(r_r.is_closed_manifold);
        assert_eq!(r_r.euler_characteristic, 2);
        validate_solid_geometry(&store, rrect, Tolerance::STANDARD).expect("rrect geom");
    }

    #[test]
    fn chamfer_and_fillet_l_shape_prism_topology() {
        let mut store = BRepStore::new();
        let l_shape = [
            [0.0, 0.0],
            [6.0, 0.0],
            [6.0, 2.0],
            [2.0, 2.0],
            [2.0, 6.0],
            [0.0, 6.0],
        ];
        let chamfer = MakeChamferPrism::new(&l_shape, 3.0, 0.3)
            .build(&mut store)
            .expect("chamfer prism");
        let r_c = validate_solid(&store, chamfer).expect("chamfer rep");
        assert!(r_c.is_closed_manifold);
        assert_eq!(r_c.euler_characteristic, 2);
        validate_solid_geometry(&store, chamfer, Tolerance::STANDARD).expect("chamfer geom");

        let fillet = MakeFilletPrism::new(&l_shape, 3.0, 0.4)
            .build(&mut store)
            .expect("fillet prism");
        let r_f = validate_solid(&store, fillet).expect("fillet rep");
        assert!(
            r_f.is_closed_manifold,
            "open={} nm={}",
            r_f.open_edges, r_f.non_manifold_edges
        );
        assert_eq!(r_f.face_count, 14); // 6 cylinder corners (5 convex + 1 concave) + 6 walls + 2 caps
        assert_eq!(r_f.euler_characteristic, 2);
        validate_solid_geometry(&store, fillet, Tolerance::STANDARD).expect("fillet geom");
    }

    #[test]
    fn hollow_cylinder_and_helix_sweep_topology() {
        let mut store = BRepStore::new();
        let tube = MakeHollowCylinder::new(Ax3::STANDARD, 3.0, 1.5, 5.0)
            .build(&mut store)
            .expect("hollow cyl");
        let rt = validate_solid(&store, tube).expect("tube rep");
        assert!(rt.is_closed_manifold);
        assert_eq!(rt.face_count, 4);
        validate_solid_geometry(&store, tube, Tolerance::STANDARD).expect("tube geom");

        assert!(
            MakeHollowCylinder::new(Ax3::STANDARD, 1.0, 2.0, 5.0)
                .build(&mut store)
                .is_err()
        );

        let spring = MakeHelixSweep::new(3.0, 0.35, 1.2, 2.0)
            .with_resolution(6, 10)
            .build(&mut store)
            .expect("helix");
        let rs = validate_solid(&store, spring).expect("spring rep");
        assert!(rs.is_closed_manifold);
        assert_eq!(rs.euler_characteristic, 2);
    }

    #[test]
    fn hex_prism_hex_nut_and_flange_topology() {
        let mut store = BRepStore::new();
        let hex = MakeHexPrism::new(Point3::ORIGIN, 2.0, 1.5)
            .build(&mut store)
            .expect("hex");
        let rh = validate_solid(&store, hex).expect("hex rep");
        assert!(rh.is_closed_manifold);
        assert_eq!(rh.euler_characteristic, 2);

        let nut = MakeHexNut::new(Point3::ORIGIN, 2.0, 1.0, 0.5)
            .build(&mut store)
            .expect("nut");
        let rn = validate_solid(&store, nut).expect("nut rep");
        assert!(rn.is_closed_manifold);
        assert_eq!(rn.face_count, 9); // 6 hex walls + 1 bore + 2 caps
        validate_solid_geometry(&store, nut, Tolerance::STANDARD).expect("nut geom");

        let flange = MakeFlange::new(6.0, 2.0, 1.0, 4.0, 6, 0.5)
            .build(&mut store)
            .expect("flange");
        let rf = validate_solid(&store, flange).expect("flange rep");
        assert!(rf.is_closed_manifold);
        assert_eq!(rf.face_count, 10); // 1 outer + 1 bore + 6 bolt holes + 2 caps
        validate_solid_geometry(&store, flange, Tolerance::STANDARD).expect("flange geom");
    }

    #[test]
    fn slot_plate_angle_bracket_and_cbore_washer_topology() {
        let mut store = BRepStore::new();
        let slot = MakeSlotPlate::new(10.0, 6.0, 1.5, 5.0, 2.0)
            .build(&mut store)
            .expect("slot plate");
        let rs = validate_solid(&store, slot).expect("slot rep");
        assert!(rs.is_closed_manifold);
        assert_eq!(rs.face_count, 10);
        validate_solid_geometry(&store, slot, Tolerance::STANDARD).expect("slot geom");

        let bracket = MakeAngleBracket::new(5.0, 4.0, 3.0, 0.5)
            .build(&mut store)
            .expect("bracket");
        let rb = validate_solid(&store, bracket).expect("bracket rep");
        assert!(rb.is_closed_manifold);
        assert_eq!(rb.euler_characteristic, 2);

        let cbore = MakeCounterboreWasher::new(Ax3::STANDARD, 4.0, 1.0, 2.0, 3.0, 1.0)
            .build(&mut store)
            .expect("cbore");
        let rc = validate_solid(&store, cbore).expect("cbore rep");
        assert!(rc.is_closed_manifold);
        assert_eq!(rc.face_count, 6);
        validate_solid_geometry(&store, cbore, Tolerance::STANDARD).expect("cbore geom");
    }
}
