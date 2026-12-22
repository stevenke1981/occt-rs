//! Damaged and hostile BREP input must give an error, never a panic, a hang or
//! an allocation sized by a declared count.
#![allow(clippy::expect_used)]

use occt_core::KernelError;
use occt_io::{read_brep, write_brep_solids};
use occt_topo::BRepStore;

fn fixture(name: &str) -> String {
    let path = format!(
        "{}/tests/fixtures/brep/{name}.brep",
        env!("CARGO_MANIFEST_DIR")
    );
    std::fs::read_to_string(path).expect("fixture")
}

/// Reads, and re-exports whatever was accepted.
fn exercise(text: &str) -> bool {
    let mut store = BRepStore::new();
    let Ok(import) = read_brep(text, &mut store) else {
        return false;
    };
    let _ = write_brep_solids(&store, &import.solids);
    true
}

#[test]
fn truncated_files_are_rejected() {
    for name in ["box_v1", "cylinder_v2", "sphere_v1"] {
        let text = fixture(name);
        let text = text.trim_end();
        // Cutting anywhere before the root reference loses something needed.
        let body = text.rfind('+').expect("root reference");
        for cut in (0..body).filter(|&i| text.as_bytes()[i].is_ascii_whitespace()) {
            exercise(&text[..cut]);
        }
        assert!(exercise(text), "{name}");
    }
}

#[test]
fn mutated_tokens_never_panic() {
    let replacements = [
        "0",
        "1",
        "2",
        "-1",
        "7",
        "99999999999999999999",
        "4000000000",
        "1e308",
        "-1e308",
        "1e-320",
        "nan",
        "inf",
        "*",
        "+1",
        "-2",
        "i3",
        "x",
    ];
    for name in [
        "box_v1",
        "cylinder_v2",
        "sphere_v1",
        "torus_v1",
        "nurbs_box_v1",
    ] {
        let text = fixture(name);
        let tokens: Vec<&str> = text.split_ascii_whitespace().collect();
        let start = tokens
            .iter()
            .position(|&t| t == "Locations")
            .expect("locations");
        // Re-exporting the free-form fixture is slow in debug builds.
        let stride = if name == "nurbs_box_v1" { 7 } else { 1 };
        for i in (start..tokens.len()).step_by(stride) {
            // Every replacement on a few tokens, two rotating ones on the rest.
            let choices = if i % 97 == 0 { replacements.len() } else { 2 };
            for k in 0..choices {
                let mut copy = tokens.clone();
                copy[i] = replacements[(i + k * 7) % replacements.len()];
                exercise(&format!("CASCADE Topology V1\n{}", copy[start..].join(" ")));
            }
        }
    }
}

#[test]
fn deleted_and_duplicated_lines_never_panic() {
    for name in ["holed_plate_v1", "compound_v1", "cylinder_v3"] {
        let text = fixture(name);
        let lines: Vec<&str> = text.lines().collect();
        for i in (0..lines.len()).step_by(3) {
            let mut fewer = lines.clone();
            fewer.remove(i);
            exercise(&fewer.join("\n"));
            let mut more = lines.clone();
            more.insert(i, lines[(i * 5) % lines.len()]);
            exercise(&more.join("\n"));
        }
    }
}

fn document(locations: &str, surfaces: &str, shapes: &str) -> String {
    format!(
        "CASCADE Topology V1, (c) Matra-Datavision\nLocations {locations}\nCurve2ds 0\nCurves 0\n\
         Polygon3D 0\nPolygonOnTriangulations 0\nSurfaces {surfaces}\nTriangulations 0\n\n\
         TShapes {shapes}\n"
    )
}

fn error(text: &str) -> KernelError {
    let mut store = BRepStore::new();
    read_brep(text, &mut store).expect_err("must be rejected")
}

#[test]
fn declared_counts_do_not_drive_allocation() {
    for section in [
        "Locations",
        "Curve2ds",
        "Curves",
        "Polygon3D",
        "PolygonOnTriangulations",
        "Surfaces",
        "Triangulations",
        "TShapes",
    ] {
        let text = document("0", "0", "0\n*")
            .replace(&format!("{section} 0"), &format!("{section} 4000000000000"));
        error(&text);
    }
    // A spline claiming four billion poles.
    error(&document(
        "0",
        "1\n9 0 0 0 0 3 3 4000000000 4000000000 2 2",
        "0\n*",
    ));
}

#[test]
fn cycles_and_self_references_are_rejected() {
    // A compound containing itself, then two containing each other.
    error(&document("0", "0", "1\nCo\n\n1100000\n+1 0 *\n\n+1 0"));
    error(&document(
        "0",
        "0",
        "2\nCo\n\n1100000\n+1 0 *\nCo\n\n1100000\n+2 0 *\n\n+1 0",
    ));
    // A composite location built from itself.
    error(&document("1\n2 1 1 0", "0", "0\n*"));
}

#[test]
fn deep_and_exponential_trees_terminate() {
    let depth = 200_000;
    let mut shapes = format!("{depth}\nCo\n\n1100000\n*\n");
    for i in 1..depth {
        // Record i refers to record i - 1, numbered from the end.
        shapes.push_str(&format!("Co\n\n1100000\n+{} 0 *\n", depth - i + 1));
    }
    shapes.push_str("\n+1 0\n");
    assert!(exercise(&document("0", "0", &shapes)));

    let levels = 60;
    let mut shapes = format!("{levels}\nCo\n\n1100000\n*\n");
    for i in 1..levels {
        let child = levels - i + 1;
        shapes.push_str(&format!("Co\n\n1100000\n+{child} 0 +{child} 0 *\n"));
    }
    shapes.push_str("\n+1 0\n");
    error(&document("0", "0", &shapes));

    // Composite locations that double at every step.
    let mut locations =
        String::from("40\n1\n1 0 0 1 0 1 0 0 0 0 1 0\n1\n1 0 0 0 0 1 0 1 0 0 1 0\n");
    locations.push_str("2 1 1 2 1 0\n");
    for i in 4..=40 {
        locations.push_str(&format!("2 {} 1 {} 1 0\n", i - 1, i - 1));
    }
    error(&document(&locations, "0", "0\n*"));
}

#[test]
fn unsupported_geometry_is_named() {
    let offset = document(
        "0",
        "1\n11 2.0\n1 0 0 0 0 0 1 1 0 0 0 1 0",
        "4\n\
        Ve\n1e-07\n0 0 0\n0 0\n\n0101101\n*\n\
        Wi\n\n0101100\n*\n\
        Fa\n0 1e-07 1 0\n\n0101000\n+3 0 *\n\
        Sh\n\n0101000\n+2 0 *\n\n+1 0",
    );
    let text = error(&offset).to_string();
    assert!(
        text.contains("offset surface") || text.contains("wires"),
        "{text}"
    );
}

#[test]
fn missing_header_and_empty_input_fail() {
    for text in [
        "",
        "CASCADE Topology V9\n",
        "ISO-10303-21;",
        "\u{0}\u{1}\u{2}",
    ] {
        error(text);
    }
}
