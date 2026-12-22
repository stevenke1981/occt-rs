//! Meshes every AP214 file of the oracle corpus: watertight, and within 2 % of
//! the exact volume and area.

use occt_rs::core::TessellationParams;
use occt_rs::io::*;
use occt_rs::mesh::compute_mass_properties;
use occt_rs::tessellate_solid;
use occt_rs::topo::BRepStore;
use std::collections::HashMap;

#[test]
#[ignore = "needs the corpus from scripts/step_reader_oracle.py; run in release"]
fn mesh_corpus() {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../target/step_corpus");
    let manifest = std::fs::read_to_string(dir.join("manifest.tsv")).expect("manifest");
    let params = TessellationParams {
        linear_deflection: 0.01,
        angular_deflection: 0.1,
        ..TessellationParams::default()
    };
    let mut failed = 0;
    for line in manifest.lines().filter(|l| l.contains("ap214")) {
        let file = line.split('\t').next().expect("file");
        let text = std::fs::read_to_string(dir.join(file)).expect("file");
        let mut store = BRepStore::new();
        let shapes = read_step_shapes(&text, &mut store).expect("load");
        let start = std::time::Instant::now();
        let (mut dv, mut da, mut open, mut tris) = (0.0f64, 0.0f64, 0, 0);
        let mut failure = String::new();
        for solid in shapes.solids {
            let exact = solid_properties(&store, solid).expect("props");
            match tessellate_solid(&store, solid, params) {
                Ok(mesh) => {
                    let mut edges: HashMap<([i64; 3], [i64; 3]), i32> = HashMap::new();
                    let key = |i: u32| {
                        let p = mesh.positions[i as usize];
                        [p.x, p.y, p.z].map(|x| (x * 1e8).round() as i64)
                    };
                    for t in &mesh.indices {
                        for k in 0..3 {
                            let (a, b) = (key(t[k]), key(t[(k + 1) % 3]));
                            if a == b {
                                continue;
                            }
                            if a < b {
                                *edges.entry((a, b)).or_default() += 1;
                            } else {
                                *edges.entry((b, a)).or_default() -= 1;
                            }
                        }
                    }
                    open += edges.values().filter(|&&c| c != 0).count();
                    tris += mesh.indices.len();
                    let props = compute_mass_properties(&mesh);
                    match props {
                        Ok(p) => {
                            dv = dv.max((p.volume - exact.volume).abs() / exact.volume.abs());
                            da = da.max((p.surface_area - exact.area).abs() / exact.area);
                        }
                        Err(e) => failure = e.to_string(),
                    }
                }
                Err(e) => failure = e.to_string(),
            }
        }
        let ok = failure.is_empty() && open == 0 && dv < 0.02 && da < 0.02;
        failed += usize::from(!ok);
        println!(
            "{} {file}: dv {dv:.1e} da {da:.1e} open {open} tris {tris} {:?} {failure}",
            if ok { "PASS" } else { "FAIL" },
            start.elapsed()
        );
    }
    assert_eq!(failed, 0);
}
