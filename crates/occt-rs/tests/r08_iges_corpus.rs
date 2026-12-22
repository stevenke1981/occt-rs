//! Full corpus of `scripts/oracle_iges.py generate target/iges_corpus`.

use std::path::PathBuf;

use occt_rs::io::{
    IgesWriteMode, read_iges_shapes, shell_properties, solid_properties, write_iges_shapes,
};
use occt_rs::topo::BRepStore;

fn corpus() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../target/iges_corpus")
}

#[test]
#[ignore = "needs the corpus written by scripts/oracle_iges.py"]
fn iges_corpus_matches_open_cascade() {
    let manifest = std::fs::read_to_string(corpus().join("manifest.tsv")).expect("manifest");
    let mut failures = 0;
    std::fs::create_dir_all(corpus().join("ours")).expect("output folder");
    println!("file\tsolids\tshells\tvolume\tOCCT\trel\tarea rel");
    for line in manifest.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let (name, f_mode) = (f[0], f[1]);
        let solids: usize = f[2].parse().expect("solids");
        let volume: f64 = f[4].parse().expect("volume");
        let area: f64 = f[5].parse().expect("area");
        let file = format!("{name}.{f_mode}.igs");
        let text = std::fs::read_to_string(corpus().join(&file)).expect("file");
        let mut store = BRepStore::new();
        let shapes = match read_iges_shapes(&text, &mut store) {
            Ok(shapes) => shapes,
            Err(error) => {
                failures += 1;
                println!("{file}\t{error}  FAIL");
                continue;
            }
        };
        for (suffix, mode) in [
            ("faces", IgesWriteMode::TrimmedSurfaces),
            ("solid", IgesWriteMode::BrepSolid),
        ] {
            match write_iges_shapes(&store, &shapes.solids, &shapes.shells, mode) {
                Ok(text) => {
                    let out = corpus()
                        .join("ours")
                        .join(format!("{name}.{f_mode}-{suffix}.igs"));
                    std::fs::write(out, text).expect("write");
                }
                Err(error) => {
                    failures += 1;
                    println!("{file} -> {suffix}: {error}  FAIL");
                }
            }
        }
        let (mut v, mut a) = (0.0, 0.0);
        let mut problem = String::new();
        for &solid in &shapes.solids {
            match solid_properties(&store, solid) {
                Ok(p) => {
                    v += p.volume;
                    a += p.area;
                }
                Err(error) => problem = error.to_string(),
            }
        }
        for &shell in &shapes.shells {
            match shell_properties(&store, shell) {
                Ok(p) => a += p.area,
                Err(error) => problem = error.to_string(),
            }
        }
        let (dv, da) = ((v - volume).abs() / volume, (a - area).abs() / area);
        let ok = problem.is_empty() && shapes.solids.len() == solids && dv < 1e-6 && da < 1e-6;
        failures += usize::from(!ok);
        println!(
            "{file}\t{}/{solids}\t{}\t{v:.9}\t{volume:.9}\t{dv:.1e}\t{da:.1e} {problem}{}",
            shapes.solids.len(),
            shapes.shells.len(),
            if ok { "" } else { "  FAIL" }
        );
    }
    assert_eq!(failures, 0, "{failures} cases differ from Open CASCADE");
}
