//! Malformed STEP must return `Err`: no panic, hang or stack overflow.

mod r03_support;

use occt_rs::core::TessellationParams;
use occt_rs::io::{read_step_shapes, read_step_solids, solid_properties};
use occt_rs::tessellate_solid;
use occt_rs::topo::BRepStore;
use r03_support::*;

const FIXTURES: [&str; 5] = [
    include_str!("fixtures/r03/sphere.ap214.stp"),
    include_str!("fixtures/r03/sphere_drilled.ap242.stp"),
    include_str!("fixtures/r03/filleted_cylinder.ap214.stp"),
    include_str!("fixtures/r03/nurbs_cylinder.ap214.stp"),
    include_str!("fixtures/r03/revolved_spline.ap242.stp"),
];

/// Runs the whole import pipeline; any outcome but a panic is acceptable.
fn exercise(text: &str) -> bool {
    let mut store = BRepStore::new();
    let Ok(shapes) = read_step_shapes(text, &mut store) else {
        return false;
    };
    let params = TessellationParams {
        linear_deflection: 1.0,
        angular_deflection: 1.0,
        max_subdivisions: 16,
        ..TessellationParams::default()
    };
    for solid in shapes.solids {
        let _ = solid_properties(&store, solid);
        let _ = tessellate_solid(&store, solid, params);
    }
    true
}

fn fails(text: &str) -> bool {
    read_step_solids(text, &mut BRepStore::new()).is_err()
}

#[test]
fn every_truncation_is_an_error() {
    for text in FIXTURES {
        let end = text.rfind("END-ISO-10303-21;").unwrap_or(0) + 16;
        for cut in (0..end).step_by(97).chain(end - 40..end) {
            if text.is_char_boundary(cut) {
                assert!(fails(&text[..cut]), "prefix of {cut} bytes loaded");
            }
        }
    }
}

#[test]
fn mutated_bytes_never_panic() {
    mutate_bytes(8);
}

#[test]
fn retargeted_references_never_panic() {
    retarget_references(8);
}

#[test]
#[ignore = "long soak; run in release"]
fn mutation_soak() {
    mutate_bytes(300);
    retarget_references(300);
}

fn mutate_bytes(rounds: usize) {
    const BYTES: &[u8] = b"#(),.;'*$=/\\0123456789-+E TFXABZ_\n";
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut next = |bound: usize| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state % bound as u64) as usize
    };
    for text in FIXTURES {
        let data = text.find("DATA;").unwrap_or(0);
        for _ in 0..rounds {
            let mut bytes = text.as_bytes().to_vec();
            for _ in 0..1 + next(3) {
                let at = data + next(bytes.len() - data);
                match next(4) {
                    0 => {
                        bytes.remove(at);
                    }
                    1 => bytes.insert(at, BYTES[next(BYTES.len())]),
                    _ => bytes[at] = BYTES[next(BYTES.len())],
                }
            }
            exercise(&String::from_utf8_lossy(&bytes));
        }
    }
}

fn retarget_references(rounds: usize) {
    let mut state = 0x2545_f491_4f6c_dd1d_u64;
    let mut next = |bound: usize| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state % bound as u64) as usize
    };
    for text in FIXTURES {
        let count = text.matches("\n#").count();
        let data = text.find("DATA;").unwrap_or(0);
        let refs: Vec<usize> = text
            .match_indices('#')
            .map(|(i, _)| i)
            .filter(|&i| i > data && !text[..i].ends_with('\n'))
            .collect();
        for _ in 0..rounds {
            let at = refs[next(refs.len())] + 1;
            let digits = text[at..].bytes().take_while(u8::is_ascii_digit).count();
            let target = 1 + next(count);
            exercise(&format!("{}{target}{}", &text[..at], &text[at + digits..]));
        }
    }
}

#[test]
fn cyclic_references_are_errors() {
    // Each case replaces the cube's first curve, surface or face by a self-reference.
    let cube = Cube::default().file();
    let replace = |kind: &str, body: &dyn Fn(&str) -> String| {
        let line = cube
            .lines()
            .find(|line| line.contains(&format!("= {kind}(")))
            .unwrap_or_default();
        let id = line.split(' ').next().unwrap_or_default();
        assert!(!id.is_empty(), "no {kind}");
        cube.replace(line, &format!("{id} = {};", body(id)))
    };
    type Body = fn(&str) -> String;
    let cases: [(&str, Body); 10] = [
        ("LINE", |id| {
            format!("TRIMMED_CURVE('',{id},({id}),({id}),.T.,.PARAMETER.)")
        }),
        ("LINE", |id| format!("OFFSET_CURVE_3D('',{id},1.,.F.,{id})")),
        ("LINE", |id| format!("COMPOSITE_CURVE('',({id}),.F.)")),
        ("LINE", |id| {
            format!("SURFACE_CURVE('',{id},(),.PCURVE_S1.)")
        }),
        ("PLANE", |id| format!("OFFSET_SURFACE('',{id},1.,.F.)")),
        ("PLANE", |id| {
            format!("RECTANGULAR_TRIMMED_SURFACE('',{id},0.,1.,0.,1.,.T.,.T.)")
        }),
        ("PLANE", |id| format!("SURFACE_OF_REVOLUTION('',{id},{id})")),
        ("ADVANCED_FACE", |id| {
            format!("ORIENTED_FACE('',*,{id},.T.)")
        }),
        ("ORIENTED_EDGE", |id| {
            format!("ORIENTED_EDGE('',*,*,{id},.T.)")
        }),
        ("CLOSED_SHELL", |id| {
            format!("ORIENTED_CLOSED_SHELL('',*,{id},.T.)")
        }),
    ];
    for (kind, body) in cases {
        let text = replace(kind, &body);
        assert!(fails(&text), "{kind}: {}", body("#self"));
    }
}

#[test]
fn mapped_item_cycles_are_errors() {
    let text = file(|data| {
        let origin = data.axis([0., 0., 0.], [0., 0., 1.], [1., 0., 0.]);
        // Ids are consecutive: the representation, its map, then the item.
        let (part, map, item) = (origin + 4, origin + 5, origin + 6);
        data.add(&format!("SHAPE_REPRESENTATION('',(#{origin},#{item}),$)"));
        data.add(&format!("REPRESENTATION_MAP(#{origin},#{part})"));
        data.add(&format!("MAPPED_ITEM('',#{map},#{origin})"));
    });
    assert!(fails(&text));
}

#[test]
fn hostile_sizes_and_nesting_are_errors() {
    let cube = Cube::default().file();
    for extra in [
        format!("#900 = X({}{});", "(".repeat(200_000), ")".repeat(200_000)),
        "#1 = )(;".to_owned(),
        "#900 = ((((;".to_owned(),
        "#900 = X('unterminated);".to_owned(),
        "/* unterminated".to_owned(),
    ] {
        let text = cube.replace("ENDSEC;\nEND-ISO", &format!("{extra}\nENDSEC;\nEND-ISO"));
        exercise(&text);
    }
    for curve in [
        "B_SPLINE_CURVE_WITH_KNOTS('',1,(#1,#2),.U.,.F.,.F.,(2000000000,2),(0.,1.),.U.)",
        "B_SPLINE_CURVE_WITH_KNOTS('',999999999,(#1,#2),.U.,.F.,.F.,(2,2),(0.,1.),.U.)",
        "BEZIER_CURVE('',0,(#1,#2),.U.,.F.,.F.)",
        "POLYLINE('',())",
        "LINE('',#999999,#999999)",
    ] {
        let line = cube
            .lines()
            .find(|line| line.contains("= LINE("))
            .unwrap_or_default();
        let id = line.split(' ').next().unwrap_or_default();
        let text = cube.replace(line, &format!("{id} = {curve};"));
        assert!(fails(&text), "{curve}");
    }
}
