//! Damaged, cyclic and oversized input is reported as an error.

mod r08_support;

use std::panic::{AssertUnwindSafe, catch_unwind};

use occt_rs::core::{KernelError, KernelResult};
use occt_rs::io::{read_iges_curves, read_iges_shapes, read_iges_surfaces};
use occt_rs::topo::BRepStore;
use r08_support::Igs;

const FIXTURES: [&str; 6] = [
    include_str!("fixtures/r08/box.1.igs"),
    include_str!("fixtures/r08/cylinder.0.igs"),
    include_str!("fixtures/r08/sphere.1.igs"),
    include_str!("fixtures/r08/torus.0.igs"),
    include_str!("fixtures/r08/boolean.1.igs"),
    include_str!("fixtures/r08/nurbs.0.igs"),
];

fn read(text: &str) -> KernelResult<()> {
    read_iges_shapes(text, &mut BRepStore::new()).map(|_| ())
}

/// Every reader must return rather than panic.
fn survives(text: &str, what: &str) {
    let done = catch_unwind(AssertUnwindSafe(|| {
        let _ = read(text);
        let _ = read_iges_curves(text);
        let _ = read_iges_surfaces(text);
    }));
    assert!(done.is_ok(), "panic on {what}");
}

#[test]
fn truncated_files_are_errors() {
    for fixture in FIXTURES {
        let lines: Vec<&str> = fixture.lines().collect();
        for keep in 0..lines.len() {
            assert!(read(&lines[..keep].join("\n")).is_err(), "{keep} lines");
        }
        for cut in (0..fixture.len() - 81).step_by(197) {
            assert!(read(&fixture[..cut]).is_err(), "{cut} bytes");
        }
    }
}

#[test]
fn mutated_files_never_panic() {
    let mut state = 0x9E37_79B9_7F4A_7C15_u64;
    let mut random = move |below: usize| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state % below as u64) as usize
    };
    let alphabet = b"0123456789-.,;HE ";
    for (f, fixture) in FIXTURES.iter().enumerate() {
        for round in 0..25 {
            let mut bytes = fixture.as_bytes().to_vec();
            for _ in 0..1 + random(4) {
                let at = random(bytes.len());
                // Keep the record layout so the damage reaches the entities.
                let column = at
                    - bytes[..at]
                        .iter()
                        .rposition(|&b| b == b'\n')
                        .map_or(0, |i| i + 1);
                if bytes[at] != b'\n' && bytes[at] != b'\r' && column < 72 {
                    bytes[at] = alphabet[random(alphabet.len())];
                }
            }
            let text = String::from_utf8_lossy(&bytes);
            survives(&text, &format!("fixture {f} round {round}"));
        }
    }
}

fn assert_error(igs: &Igs, what: &str) {
    let text = igs.text();
    survives(&text, what);
    assert!(read(&text).is_err(), "{what} was accepted");
}

#[test]
fn cyclic_references_are_errors() {
    // Matrix placing itself.
    let mut igs = Igs::new();
    let rim = igs.child(100, 0, "0,0,0,1,0,1,0");
    let matrix = igs.child(124, 0, "1,0,0,0,0,1,0,0,0,0,1,0");
    igs.place(matrix, matrix);
    let face = igs.add(108, 1, format!("0,0,1,0,{rim},0,0,0,0"));
    igs.place(face, matrix);
    assert_error(&igs, "cyclic matrix");

    // Composite curve holding itself.
    let mut igs = Igs::new();
    let composite = igs.child(102, 0, "2,1,1");
    igs.add(108, 1, format!("0,0,1,0,{composite},0,0,0,0"));
    assert_error(&igs, "cyclic composite");

    // Offset of itself, under a trimmed face and on its own.
    let mut igs = Igs::new();
    let offset = igs.child(140, 0, "0,0,1,1,1");
    igs.add(144, 0, format!("{offset},0,0,0"));
    assert_error(&igs, "cyclic offset");

    // Surface of revolution whose profile is itself.
    let mut igs = Igs::new();
    igs.add(120, 0, "1,1,0,6.28");
    assert_error(&igs, "cyclic revolution");

    // A subfigure that instances itself.
    let mut igs = Igs::new();
    let definition = igs.add(308, 0, "0,1Ha,1,3");
    igs.add(408, 0, format!("{definition},0,0,0,1"));
    igs.add(408, 0, format!("{definition},0,0,0,1"));
    assert_error(&igs, "cyclic subfigure");
}

#[test]
fn exponential_subfigures_are_bounded() {
    let mut igs = Igs::new();
    let mut member = igs.add(116, 0, "0,0,0,0");
    // Each level holds two instances of the one below: 2^40 points in all.
    for _ in 0..40 {
        let definition = igs.add(308, 0, format!("0,1Ha,1,{member}"));
        let a = igs.add(408, 0, format!("{definition},0,0,0,1"));
        let b = igs.add(408, 0, format!("{definition},1,0,0,1"));
        let pair = igs.add(308, 0, format!("0,1Hb,2,{a},{b}"));
        member = igs.add(408, 0, format!("{pair},0,0,0,1"));
    }
    assert_error(&igs, "exponential subfigures");
}

#[test]
fn impossible_counts_are_errors() {
    let huge = "2147483647";
    let cases: [(u32, i32, String); 10] = [
        (126, 0, format!("{huge},3,0,0,0,0,0,1")),
        (126, 0, format!("3,{huge},0,0,0,0,0,1")),
        (128, 0, format!("{huge},{huge},3,3,0,0,0,0,0,1")),
        (102, 0, huge.to_owned()),
        (106, 12, format!("2,{huge},0,0,0")),
        (112, 0, format!("3,2,3,{huge},0,1")),
        (114, 0, format!("3,1,{huge},{huge},0,1")),
        (144, 0, format!("1,1,{huge},1")),
        (186, 0, format!("1,1,{huge},1,1")),
        (514, 1, format!("{huge},1,1")),
    ];
    for (etype, form, params) in cases {
        let mut igs = Igs::new();
        if etype == 102 || etype == 106 {
            // Curves are only read as parts of a face.
            let curve = igs.child(etype, form, params.clone());
            igs.add(108, 1, format!("0,0,1,0,{curve},0,0,0,0"));
        } else {
            igs.add(etype, form, params.clone());
        }
        assert_error(&igs, &format!("type {etype} {params}"));
    }
    let mut igs = Igs::new();
    igs.add(502, 1, format!("{huge},0,0,0"));
    let edges = igs.add(504, 1, format!("{huge},1,1,1,1,1"));
    let wire = igs.add(508, 1, format!("{huge},0,{edges},1,1,0"));
    let surface = igs.add(128, 0, "0");
    let face = igs.add(510, 1, format!("{surface},{huge},1,{wire}"));
    let shell = igs.add(514, 1, format!("1,{face},1"));
    igs.add(186, 0, format!("{shell},1,0"));
    assert_error(&igs, "oversized solid");
}

#[test]
fn unsupported_entities_name_their_type_and_entry() {
    // A CSG block on its own, and an offset curve inside a boundary.
    let mut block = Igs::new();
    block.add(150, 0, "1,1,1,0,0,0,1,0,0,0,0,1");
    let mut boundary = Igs::new();
    let curve = boundary.child(130, 0, "1");
    boundary.add(108, 1, format!("0,0,1,0,{curve},0,0,0,0"));
    for (igs, etype) in [(block, "type 150"), (boundary, "type 130")] {
        match read(&igs.text()) {
            Err(KernelError::UnsupportedOperation { detail }) => {
                assert!(
                    detail.contains(etype) && detail.contains("DE 1"),
                    "{detail}"
                );
            }
            other => panic!("{etype}: {other:?}"),
        }
    }
}
