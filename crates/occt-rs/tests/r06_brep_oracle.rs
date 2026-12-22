//! Driver for `scripts/verify_brep_oracle.py`: reads every `*.brep` in
//! `OCCT_BREP_ORACLE`, reports our measurements and re-exports the solids.
#![allow(clippy::expect_used)]

use occt_core::TessellationParams;
use occt_topo::{BRepStore, validate_solid};

#[test]
#[ignore = "needs OCCT_BREP_ORACLE set by scripts/verify_brep_oracle.py"]
fn measure_and_reexport() {
    let Ok(dir) = std::env::var("OCCT_BREP_ORACLE") else {
        return;
    };
    let params = TessellationParams {
        linear_deflection: 1e-3,
        angular_deflection: 0.02,
        min_subdivisions: 8,
        max_subdivisions: 512,
    };
    let mut names: Vec<_> = std::fs::read_dir(&dir)
        .expect("oracle directory")
        .filter_map(|e| e.ok()?.file_name().into_string().ok())
        .filter(|n| n.ends_with(".brep") && !n.ends_with(".ours.brep"))
        .collect();
    names.sort();
    let mut report = String::new();
    for name in names {
        let text = std::fs::read_to_string(format!("{dir}/{name}")).expect("read input");
        let mut store = BRepStore::new();
        let import = match occt_io::read_brep(&text, &mut store) {
            Ok(import) => import,
            Err(error) => {
                report.push_str(&format!("{name}\tread\t{error}\n"));
                continue;
            }
        };
        let (mut volume, mut area, mut valid) = (0.0, 0.0, true);
        let mut mesh_error = None;
        for &solid in &import.solids {
            valid &= validate_solid(&store, solid).is_ok_and(|r| r.is_closed_manifold);
            match occt_rs::solid_mass_properties(&store, solid, params) {
                Ok(p) => {
                    volume += p.volume;
                    area += p.surface_area;
                }
                Err(error) => mesh_error = Some(error.to_string()),
            }
        }
        report.push_str(&format!(
            "{name}\tok\t{}\t{volume:?}\t{area:?}\t{valid}\t{}\t{}\n",
            import.solids.len(),
            import.unmeshable_faces.len(),
            mesh_error.unwrap_or_default(),
        ));
        match occt_io::write_brep_solids(&store, &import.solids) {
            Ok(out) => {
                let stem = name.trim_end_matches(".brep");
                std::fs::write(format!("{dir}/{stem}.ours.brep"), out).expect("write output");
            }
            Err(error) => report.push_str(&format!("{name}\twrite\t{error}\n")),
        }
    }
    std::fs::write(format!("{dir}/report.tsv"), report).expect("write report");
}
