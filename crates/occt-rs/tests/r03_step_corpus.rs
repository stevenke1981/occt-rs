//! Full comparison with the Open CASCADE oracle corpus:
//! `python scripts/step_reader_oracle.py target/step_corpus`, then run with `--ignored`.

use occt_rs::io::{read_step_shapes, shell_properties, solid_properties};
use occt_rs::topo::BRepStore;

fn relative(ours: f64, theirs: f64) -> f64 {
    (ours - theirs).abs() / theirs.abs().max(1.0)
}

#[test]
#[ignore = "needs scripts/step_reader_oracle.py output"]
fn oracle_corpus() {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../target/step_corpus");
    let manifest = std::fs::read_to_string(dir.join("manifest.tsv")).expect("manifest");
    let mut failed = Vec::new();
    for line in manifest.lines() {
        let fields: Vec<&str> = line.split('\t').collect();
        let file = fields[0];
        let number = |i: usize| fields[i].parse::<f64>().expect("number");
        let text = std::fs::read_to_string(dir.join(file)).expect("file");
        let mut store = BRepStore::new();
        let result = read_step_shapes(&text, &mut store).and_then(|shapes| {
            let (mut volume, mut area, mut shells, mut faces) = (0.0, 0.0, shapes.shells.len(), 0);
            let (mut edges, mut vertices) = (0, 0);
            for &solid in &shapes.solids {
                let props = solid_properties(&store, solid)?;
                volume += props.volume;
                area += props.area;
                shells += 1 + store.solid(solid)?.inner_shells.len();
                faces += store.solid_faces(solid)?.len();
                edges += store.solid_edges(solid)?.len();
                vertices += store.solid_vertices(solid)?.len();
            }
            for &shell in &shapes.shells {
                area += shell_properties(&store, shell)?.area;
                faces += store.shell(shell)?.faces.len();
            }
            Ok((
                volume,
                area,
                shapes.solids.len(),
                shells,
                faces,
                edges,
                vertices,
            ))
        });
        match result {
            Ok((volume, area, solids, shells, faces, edges, vertices)) => {
                // OCCT's two quadratures disagree on some faces; see the oracle script.
                let dv = relative(volume, number(3)).min(relative(volume, number(10)));
                let da = relative(area, number(4)).min(relative(area, number(11)));
                let topology = format!("{solids}/{shells}/{faces}/{edges}/{vertices}");
                let expected = format!(
                    "{}/{}/{}/{}/{}",
                    fields[5], fields[6], fields[7], fields[8], fields[9]
                );
                let ok = dv < 1e-6 && da < 1e-6 && solids == number(5) as usize;
                println!(
                    "{} {file}: V {volume:.6} ({dv:.1e}) A {area:.6} ({da:.1e}) {topology} occt {expected}",
                    if ok { "PASS" } else { "FAIL" }
                );
                if !ok {
                    failed.push(file.to_owned());
                }
            }
            Err(error) => {
                println!("FAIL {file}: {error}");
                failed.push(file.to_owned());
            }
        }
    }
    assert!(failed.is_empty(), "{} failed: {failed:?}", failed.len());
}
