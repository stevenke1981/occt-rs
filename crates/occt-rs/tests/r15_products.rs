//! Product structure of the faceted and NURBS-only STEP writers.

use std::collections::HashMap;

use occt_rs::core::{KernelResult, NurbsCurveData, NurbsSurfaceData, TriangleMesh};
use occt_rs::exchange;
use occt_rs::io::{
    StepProtocol, parse_step, read_step_faceted_mesh, read_step_nurbs_curves,
    read_step_nurbs_surfaces, write_step_from_mesh_with_protocol,
    write_step_nurbs_curve_with_protocol, write_step_nurbs_surface_with_protocol,
};
use occt_rs::math::{Point3, Vec3};

const PROTOCOLS: [StepProtocol; 3] = [
    StepProtocol::Ap203,
    StepProtocol::Ap214,
    StepProtocol::Ap242,
];

/// A tetrahedron of volume 4 and one triangle without area.
fn tetrahedron() -> TriangleMesh {
    let positions = vec![
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(3.0, 0.0, 0.0),
        Point3::new(1.0, 3.0, 0.0),
        Point3::new(1.0, 0.0, 4.0),
    ];
    let normals = vec![Vec3::Z; 4];
    TriangleMesh {
        positions,
        normals,
        indices: vec![[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]],
    }
}

/// A rational half circle of radius 2 in two quadratic spans.
fn half_circle() -> NurbsCurveData {
    let w = std::f64::consts::FRAC_1_SQRT_2;
    NurbsCurveData {
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0],
        control_points: [[2., 0.], [2., 2.], [0., 2.], [-2., 2.], [-2., 0.]]
            .map(|[x, y]| Point3::new(x, y, 1.0))
            .to_vec(),
        weights: vec![1.0, w, 1.0, w, 1.0],
    }
}

fn saddle() -> NurbsSurfaceData {
    let grid: Vec<Vec<Point3>> = (0..3)
        .map(|i| {
            (0..3)
                .map(|j| {
                    let z = f64::from((i - 1) * (j - 1));
                    Point3::new(f64::from(i) * 2.0, f64::from(j) * 3.0, z)
                })
                .collect()
        })
        .collect();
    NurbsSurfaceData {
        degree_u: 2,
        degree_v: 2,
        knots_u: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        control_grid: grid,
        weights: vec![vec![1.0; 3]; 3],
    }
}

fn entity_counts(text: &str) -> KernelResult<HashMap<String, usize>> {
    let mut out = HashMap::new();
    for entity in parse_step(text)?.entities {
        *out.entry(entity.entity_type).or_insert(0) += 1;
    }
    Ok(out)
}

fn assert_one_product(text: &str, representation: &str) -> KernelResult<()> {
    let counts = entity_counts(text)?;
    for kind in [
        "PRODUCT",
        "PRODUCT_DEFINITION",
        "PRODUCT_DEFINITION_SHAPE",
        "SHAPE_DEFINITION_REPRESENTATION",
        representation,
    ] {
        assert_eq!(counts.get(kind), Some(&1), "{kind}");
    }
    assert!(text.contains("'it''s a part'"));
    Ok(())
}

#[test]
fn faceted_meshes_have_a_product_and_planar_faces() -> KernelResult<()> {
    for protocol in PROTOCOLS {
        let mut mesh = tetrahedron();
        let text = write_step_from_mesh_with_protocol(&mesh, "it's a part", protocol)?;
        assert_one_product(&text, "FACETED_BREP_SHAPE_REPRESENTATION")?;
        assert_eq!(entity_counts(&text)?.get("FACE_SURFACE"), Some(&4));
        let read = read_step_faceted_mesh(&text)?;
        assert_eq!(read.triangle_count(), 4);
        // A triangle without area has no plane, so it is written bare.
        mesh.indices.push([0, 1, 1]);
        let text = write_step_from_mesh_with_protocol(&mesh, "it's a part", protocol)?;
        assert_eq!(entity_counts(&text)?.get("FACE"), Some(&1));
        assert_eq!(read_step_faceted_mesh(&text)?.triangle_count(), 5);
    }
    Ok(())
}

#[test]
fn nurbs_curves_have_a_product_and_load_as_a_wire() -> KernelResult<()> {
    for protocol in PROTOCOLS {
        let data = half_circle();
        let text = write_step_nurbs_curve_with_protocol(&data, "it's a part", protocol)?;
        assert_one_product(
            &text,
            "GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION",
        )?;
        assert_eq!(read_step_nurbs_curves(&text)?.len(), 1);
        let set = exchange::load_bytes(text.as_bytes(), None)?;
        assert_eq!(set.wires.len(), 1);
        let edge = set.store.edge(set.store.wire(set.wires[0])?.edges[0].id)?;
        let Some(curve) = edge.curve.as_ref() else {
            panic!("no curve");
        };
        for i in 0..=8 {
            let p = curve.point(edge.range.lerp(f64::from(i) / 8.0));
            assert!((p.x.hypot(p.y) - 2.0).abs() < 1e-12 && (p.z - 1.0).abs() < 1e-12);
        }
    }
    Ok(())
}

#[test]
fn nurbs_surfaces_have_a_product() -> KernelResult<()> {
    for protocol in PROTOCOLS {
        let text = write_step_nurbs_surface_with_protocol(&saddle(), "it's a part", protocol)?;
        assert_one_product(&text, "GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION")?;
        assert_eq!(read_step_nurbs_surfaces(&text)?.len(), 1);
    }
    Ok(())
}

/// Files for `scripts/oracle_step_products.py`.
#[test]
#[ignore = "writes target/oracle_step_products for the oracle script"]
fn write_products_for_the_oracle() -> KernelResult<()> {
    let folder =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../target/oracle_step_products");
    let failed = |e: std::io::Error| occt_rs::core::KernelError::IoFormatError {
        format: "STEP",
        detail: e.to_string(),
    };
    std::fs::create_dir_all(&folder).map_err(failed)?;
    for protocol in PROTOCOLS {
        let label = protocol.label().to_ascii_lowercase();
        let files = [
            (
                "faceted",
                write_step_from_mesh_with_protocol(&tetrahedron(), "it's a part", protocol)?,
            ),
            (
                "curve",
                write_step_nurbs_curve_with_protocol(&half_circle(), "it's a part", protocol)?,
            ),
            (
                "surface",
                write_step_nurbs_surface_with_protocol(&saddle(), "it's a part", protocol)?,
            ),
        ];
        for (kind, text) in files {
            std::fs::write(folder.join(format!("{kind}_{label}.step")), text).map_err(failed)?;
        }
    }
    Ok(())
}
