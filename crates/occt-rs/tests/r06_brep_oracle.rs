//! Driver for `scripts/verify_brep_oracle.py`: reads every `*.brep` in
//! `OCCT_BREP_ORACLE`, reports our measurements and re-exports the solids.
#![allow(clippy::expect_used)]

use occt_core::TessellationParams;
use occt_math::Tolerance;
use occt_mesh::{analyze_mesh_quality, compute_mass_properties};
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
        let (mut exact, mut mesh) = ([0.0; 2], [0.0; 2]);
        let (mut valid, mut watertight) = (true, true);
        let mut errors = Vec::new();
        for &solid in &import.solids {
            valid &= validate_solid(&store, solid).is_ok_and(|r| r.is_closed_manifold);
            match occt_io::solid_properties(&store, solid) {
                Ok(p) => {
                    exact[0] += p.volume;
                    exact[1] += p.area;
                }
                Err(error) => errors.push(format!("properties: {error}")),
            }
            match occt_rs::tessellate_solid(&store, solid, params) {
                Ok(m) => {
                    watertight &= analyze_mesh_quality(&m, Tolerance::STANDARD).is_watertight;
                    match compute_mass_properties(&m) {
                        Ok(p) => {
                            mesh[0] += p.volume;
                            mesh[1] += p.surface_area;
                        }
                        Err(error) => errors.push(format!("mesh volume: {error}")),
                    }
                }
                Err(error) => errors.push(format!("mesh: {error}")),
            }
        }
        report.push_str(&format!(
            "{name}\tok\t{}\t{:?}\t{:?}\t{:?}\t{:?}\t{valid}\t{watertight}\t{}\n",
            import.solids.len(),
            exact[0],
            exact[1],
            mesh[0],
            mesh[1],
            errors.join("; "),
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
