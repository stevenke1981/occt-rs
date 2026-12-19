#![forbid(unsafe_code)]

//! `occt-rs`: Pure-Rust native CAD B-Rep kernel replacing Open CASCADE Technology (OCCT).
//!
//! Re-exports all kernel layers (`math`, `core`, `geom`, `topo`, `prim`, `mesh`, `io`)
//! and provides end-to-end B-Rep solid tessellation & CAD export helpers.

pub use occt_core as core;
pub use occt_geom as geom;
pub use occt_io as io;
pub use occt_math as math;
pub use occt_mesh as mesh;
pub use occt_prim as prim;
pub use occt_topo as topo;

use occt_core::{KernelResult, TessellationParams, TriangleMesh};
use occt_math::{Point3, Tolerance};
use occt_mesh::SurfaceTessellator;
use occt_topo::{BRepStore, Orientation, SolidId};

/// Tessellates every face of a B-Rep solid's outer shell into a unified `TriangleMesh`.
///
/// For planar faces bounded by a simple polygonal wire (`>= 3` distinct vertices,
/// non-periodic surface), uses exact ear-clipping on the outer wire vertices so
/// arbitrary extruded prisms and boxes match their exact boundary polygon.
/// For curved surfaces (cylinders, spheres, NURBS), uses adaptive surface tessellation.
pub fn tessellate_solid(
    store: &BRepStore,
    solid_id: SolidId,
    params: TessellationParams,
) -> KernelResult<TriangleMesh> {
    let faces = store.solid_faces(solid_id)?;
    let mut combined = TriangleMesh::new();

    for oriented_face in faces {
        let face = store.face(oriented_face.id)?;
        let effective_orient = oriented_face.orientation.compose(face.orientation);
        let flip = effective_orient == Orientation::Reversed;
        let surf = face.surface.as_ref();

        let face_mesh = if !surf.is_u_periodic() && !surf.is_v_periodic() {
            // Check if the face is planar and bounded by >= 3 distinct wire vertices.
            let dom = surf.domain();
            let u_mid = dom.u.lerp(0.5);
            let v_mid = dom.v.lerp(0.5);
            let n_opt = surf.normal(u_mid, v_mid).map(|n| if flip { -n } else { n });

            let wire = store.wire(face.outer_wire)?;
            let mut loop_pts: Vec<Point3> = Vec::with_capacity(wire.edges.len());
            for oe in &wire.edges {
                let edge = store.edge(oe.id)?;
                if edge.is_degenerated {
                    continue;
                }
                let vid = edge.oriented_start(oe.orientation);
                loop_pts.push(store.vertex(vid)?.point);
            }

            if let (Some(n), true) = (n_opt, loop_pts.len() >= 3) {
                // Verify all wire vertices are coplanar before using exact planar ear-clipping.
                let origin = loop_pts[0];
                let coplanar = loop_pts
                    .iter()
                    .all(|&p| (p - origin).dot(n.as_vec()).abs() <= Tolerance::STANDARD.confusion * 100.0);
                if coplanar {
                    SurfaceTessellator::tessellate_planar_polygon(&loop_pts, n)?
                } else {
                    SurfaceTessellator::tessellate_surface(surf, flip, params)?
                }
            } else {
                SurfaceTessellator::tessellate_surface(surf, flip, params)?
            }
        } else {
            SurfaceTessellator::tessellate_surface(surf, flip, params)?
        };

        combined.append(&face_mesh)?;
    }

    Ok(combined)
}

#[cfg(test)]
mod tests {
    use super::*;
    use occt_io::{
        extract_cartesian_points, parse_step, read_obj, read_stl_ascii, read_stl_binary, write_obj,
        write_step_from_mesh, write_stl_ascii, write_stl_binary,
    };
    use occt_math::{Point3, Vec3};
    use occt_mesh::analyze_mesh_quality;
    use occt_prim::{MakeBox, MakePrism, MakeSphere};
    use occt_topo::validate_solid;

    #[test]
    fn e2e_box_brep_tessellate_and_export() {
        let mut store = BRepStore::new();
        let solid = MakeBox::new(Point3::ORIGIN, 2.0, 3.0, 4.0)
            .build(&mut store)
            .expect("box");
        let topo_report = validate_solid(&store, solid).expect("topo");
        assert!(topo_report.is_closed_manifold);
        assert_eq!(topo_report.euler_characteristic, 2);

        let mesh = tessellate_solid(&store, solid, TessellationParams::default()).expect("mesh");
        assert_eq!(mesh.triangle_count(), 12);
        let qa = analyze_mesh_quality(&mesh, Tolerance::STANDARD.with_confusion(1e-5));
        assert!(qa.is_watertight);
        assert!((qa.signed_volume - 24.0).abs() < 1e-6);

        let bin = write_stl_binary(&mesh, "occt-rs box").expect("bin stl");
        assert_eq!(read_stl_binary(&bin).expect("read bin").triangle_count(), 12);

        let ascii = write_stl_ascii(&mesh, "box").expect("ascii stl");
        assert_eq!(read_stl_ascii(&ascii).expect("read ascii").triangle_count(), 12);

        let obj = write_obj(&mesh, "box").expect("obj");
        assert_eq!(read_obj(&obj).expect("read obj").triangle_count(), 12);

        let step = write_step_from_mesh(&mesh, "box").expect("step");
        let doc = parse_step(&step).expect("parse step");
        assert_eq!(extract_cartesian_points(&doc).len(), mesh.vertex_count());
    }

    #[test]
    fn e2e_prism_and_sphere_tessellation() {
        let mut store = BRepStore::new();
        let tri = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(3.0, 0.0, 0.0),
            Point3::new(0.0, 4.0, 0.0),
        ];
        let prism = MakePrism::extrude_polygon(&tri, Vec3::new(0.0, 0.0, 5.0))
            .build(&mut store)
            .expect("prism");
        let mesh = tessellate_solid(&store, prism, TessellationParams::default()).expect("mesh");
        let qa = analyze_mesh_quality(&mesh, Tolerance::STANDARD.with_confusion(1e-5));
        assert!(qa.is_watertight);
        // Area of 3-4-5 right triangle is 6; volume = 6 * 5 = 30.
        assert!((qa.signed_volume - 30.0).abs() < 1e-6);

        let sphere = MakeSphere::new(Point3::ORIGIN, 2.0)
            .build(&mut store)
            .expect("sphere");
        let smesh = tessellate_solid(&store, sphere, TessellationParams::default()).expect("smesh");
        let sqa = analyze_mesh_quality(&smesh, Tolerance::STANDARD.with_confusion(1e-5));
        assert!(sqa.is_watertight);
    }
}
