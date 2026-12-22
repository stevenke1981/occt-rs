//! Entities that Open CASCADE does not write, checked against closed forms.

mod r08_support;

use std::f64::consts::PI;

use occt_rs::core::KernelResult;
use occt_rs::io::{
    IgesWriteMode, read_iges_shapes, shell_properties, solid_properties, write_iges_shapes,
};
use occt_rs::topo::BRepStore;
use r08_support::Igs;

/// Total area and volume of everything in the file.
fn measure(text: &str) -> KernelResult<(f64, f64)> {
    let mut store = BRepStore::new();
    let shapes = read_iges_shapes(text, &mut store)?;
    let (mut area, mut volume) = (0.0, 0.0);
    for shell in shapes.shells {
        area += shell_properties(&store, shell)?.area;
    }
    for solid in shapes.solids {
        let found = solid_properties(&store, solid)?;
        area += found.area;
        volume += found.volume;
    }
    Ok((area, volume))
}

fn assert_area(igs: &Igs, expected: f64) -> KernelResult<()> {
    let (area, _) = measure(&igs.text())?;
    assert!(
        (area - expected).abs() <= 1e-6 * expected,
        "area {area} != {expected}"
    );
    // The same faces written out and read again.
    let mut store = BRepStore::new();
    let shapes = read_iges_shapes(&igs.text(), &mut store)?;
    for mode in [IgesWriteMode::BrepSolid, IgesWriteMode::TrimmedSurfaces] {
        match write_iges_shapes(&store, &shapes.solids, &shapes.shells, mode) {
            Ok(written) => {
                let (again, _) = measure(&written)?;
                assert!(
                    (again - expected).abs() <= 1e-6 * expected,
                    "{mode:?} area {again} != {expected}"
                );
            }
            Err(error) => println!("not written: {error}"),
        }
    }
    Ok(())
}

/// A circle in the plane `z`, counterclockwise from `+x`.
fn circle(igs: &mut Igs, x: f64, y: f64, z: f64, r: f64) -> usize {
    let start = x + r;
    igs.child(100, 0, format!("{z},{x},{y},{start},{y},{start},{y}"))
}

/// A bounded plane at height `z` (type 108 form 1).
fn bounded_plane(igs: &mut Igs, z: f64, boundary: usize) -> usize {
    igs.add(108, 1, format!("0,0,1,{z},{boundary},0,0,0,0"))
}

#[test]
fn bounded_surface_with_a_hole() -> KernelResult<()> {
    let mut igs = Igs::new();
    let plane = igs.child(190, 0, "3,5");
    igs.child(116, 0, "0,0,0,0");
    igs.child(123, 0, "0,0,1");
    let corners = [(0, 0), (10, 0), (10, 20), (0, 20)];
    let mut outer = String::from("0,1,1,4");
    for i in 0..4 {
        let (a, b) = (corners[i], corners[(i + 1) % 4]);
        let line = igs.child(110, 0, format!("{},{},0,{},{},0", a.0, a.1, b.0, b.1));
        outer.push_str(&format!(",{line},1,0"));
    }
    let outer = igs.child(
        141,
        0,
        outer.replacen("0,1,1,4", &format!("0,1,{plane},4"), 1),
    );
    let hole = circle(&mut igs, 5.0, 10.0, 0.0, 3.0);
    let hole = igs.child(141, 0, format!("0,1,{plane},1,{hole},1,0"));
    igs.add(143, 0, format!("0,{plane},2,{outer},{hole}"));
    assert_area(&igs, 200.0 - 9.0 * PI)
}

#[test]
fn bounded_planes_with_conic_copious_and_spline_boundaries() -> KernelResult<()> {
    let mut ellipse = Igs::new();
    let curve = ellipse.child(104, 1, "0.0625,0,0.25,0,0,-1,0,4,0,4,0");
    bounded_plane(&mut ellipse, 0.0, curve);
    assert_area(&ellipse, 8.0 * PI)?;

    let mut copious = Igs::new();
    let curve = copious.child(106, 63, "1,5,2,0,0,6,0,6,7,0,7,0,0");
    bounded_plane(&mut copious, 2.0, curve);
    assert_area(&copious, 42.0)?;

    // y = x (10 - x) / 5 over one segment, closed by the chord.
    let mut spline = Igs::new();
    let coefficients = "0,1,0,0,0,2,-0.2,0,0,0,0,0";
    let arc = spline.child(
        112,
        0,
        format!("3,2,2,1,0,10,{coefficients},10,1,0,0,0,0,0,0,0,0,0,0"),
    );
    let chord = spline.child(110, 0, "10,0,0,0,0,0");
    let loop_ = spline.child(102, 0, format!("2,{arc},{chord}"));
    bounded_plane(&mut spline, 0.0, loop_);
    assert_area(&spline, 100.0 / 3.0)
}

#[test]
fn parametric_ruled_and_tabulated_surfaces() -> KernelResult<()> {
    // One bicubic patch: x = 10 s + 5 s t, y = 20 t.
    let mut patch = Igs::new();
    let mut block = [0.0; 48];
    (block[1], block[5], block[16 + 4]) = (10.0, 5.0, 20.0);
    let block: Vec<String> = block.iter().map(ToString::to_string).collect();
    let zero = vec!["0"; 48].join(",");
    patch.add(
        114,
        0,
        format!("3,1,1,1,0,1,0,1,{},{zero},{zero},{zero}", block.join(",")),
    );
    assert_area(&patch, 250.0)?;

    let mut ruled = Igs::new();
    let low = circle(&mut ruled, 0.0, 0.0, 0.0, 5.0);
    let high = circle(&mut ruled, 0.0, 0.0, 10.0, 5.0);
    ruled.add(118, 1, format!("{low},{high},0,0"));
    assert_area(&ruled, 100.0 * PI)?;

    let mut tabulated = Igs::new();
    let directrix = circle(&mut tabulated, 0.0, 0.0, 0.0, 3.0);
    tabulated.add(122, 0, format!("{directrix},3,0,7"));
    assert_area(&tabulated, 42.0 * PI)
}

#[test]
fn offset_surface_under_a_trimmed_face() -> KernelResult<()> {
    let mut igs = Igs::new();
    let plane = igs.child(190, 0, "3,5");
    igs.child(116, 0, "0,0,0,0");
    igs.child(123, 0, "0,0,1");
    let offset = igs.child(140, 0, format!("0,0,1,5,{plane}"));
    let rim = circle(&mut igs, 0.0, 0.0, 5.0, 4.0);
    let on_surface = igs.child(142, 0, format!("0,{offset},0,{rim},2"));
    igs.add(144, 0, format!("{offset},1,0,{on_surface}"));
    assert_area(&igs, 16.0 * PI)
}

#[test]
fn subfigures_place_and_scale_their_members() -> KernelResult<()> {
    let mut igs = Igs::new();
    let rim = circle(&mut igs, 0.0, 0.0, 0.0, 4.0);
    let face = bounded_plane(&mut igs, 0.0, rim);
    let definition = igs.add(308, 0, format!("0,4Hdisc,1,{face}"));
    igs.add(408, 0, format!("{definition},100,0,0,2"));
    igs.add(408, 0, format!("{definition},0,100,0,"));
    assert_area(&igs, 64.0 * PI + 16.0 * PI)
}

#[test]
fn units_delimiters_strings_and_defaults() -> KernelResult<()> {
    // Inches.
    let mut igs = Igs::with_unit(1);
    let rim = circle(&mut igs, 0.0, 0.0, 0.0, 1.0);
    bounded_plane(&mut igs, 0.0, rim);
    assert_area(&igs, 645.16 * PI)?;

    // `/` and `#` delimiters, strings holding the usual ones, a unit given by
    // name (centimetres) and defaulted coordinates.
    let global = "1H//1H#/8Ha,b;c/#d/1Ha/1Ha/1Ha/32/38/6/308/15/1Ha/1./3/2HCM/1/0.01/1Ha/1E-7#";
    let mut igs = Igs::with_global(global, '/', '#');
    let mut lines = Vec::new();
    for params in ["//0/2//0", "2///2/3/", "2/3///3/", "/3////"] {
        lines.push(igs.child(110, 0, params).to_string());
    }
    let boundary = igs.child(102, 0, format!("4/{}", lines.join("/")));
    igs.add(108, 1, format!("//1//{boundary}////"));
    assert_area(&igs, 600.0)
}

#[test]
fn nested_and_mirrored_matrices() -> KernelResult<()> {
    // A uniform scale of 2 inside a rotation scaled by 3: the face and, through
    // it, its boundary grow sixfold.
    let mut igs = Igs::new();
    let rim = circle(&mut igs, 0.0, 0.0, 0.0, 1.0);
    let face = bounded_plane(&mut igs, 0.0, rim);
    let inner = igs.child(124, 0, "2,0,0,5,0,2,0,0,0,0,2,0");
    let outer = igs.child(124, 0, "0,-3,0,0,3,0,0,0,0,0,3,9");
    igs.place(inner, outer);
    igs.place(face, inner);
    assert_area(&igs, 36.0 * PI)
}

/// Appends a matrix entity to a fixture and places entity type 186 with it.
fn placed_solid(fixture: &str, matrix: &str) -> String {
    let lines: Vec<&str> = fixture.lines().collect();
    let of = |section: char| {
        lines
            .iter()
            .filter(|l| l.as_bytes()[72] == section as u8)
            .count()
    };
    let (d, p) = (of('D'), of('P'));
    let de = d + 1;
    let mut directory = Vec::new();
    let mut out = String::new();
    for line in &lines {
        let section = line.as_bytes()[72];
        if section == b'D' && line.starts_with("     186") && &line[8..16] != "       0" {
            directory.push(format!("{}{de:>8}{}", &line[..48], &line[56..]));
        } else if section == b'D' {
            directory.push((*line).to_owned());
        }
    }
    let status = "00000000";
    directory.push(format!("{:>8}{:>8}{:48}{status}D{de:>7}", 124, p + 1, ""));
    directory.push(format!(
        "{:>8}{:16}{:>8}{:40}D{:>7}",
        124,
        "",
        1,
        "",
        de + 1
    ));
    for &section in b"SG" {
        for line in lines.iter().filter(|l| l.as_bytes()[72] == section) {
            out.push_str(line);
            out.push('\n');
        }
    }
    for line in &directory {
        out.push_str(line);
        out.push('\n');
    }
    for line in lines.iter().filter(|l| l.as_bytes()[72] == b'P') {
        out.push_str(line);
        out.push('\n');
    }
    out.push_str(&format!(
        "{:<64}{de:>8}P{:>7}\n",
        format!("124,{matrix};"),
        p + 1
    ));
    out.push_str(lines[lines.len() - 1]);
    out.push('\n');
    out
}

#[test]
fn mirrored_solids_stay_outward() -> KernelResult<()> {
    let fixtures = [
        (
            include_str!("fixtures/r08/boolean.1.igs"),
            1846.856922060736,
        ),
        (include_str!("fixtures/r08/box.1.igs"), 6000.0),
    ];
    for (fixture, expected) in fixtures {
        let text = placed_solid(fixture, "-1,0,0,3,0,1,0,0,0,0,1,0");
        let (_, volume) = measure(&text)?;
        assert!(
            (volume - expected).abs() <= 1e-6 * expected,
            "{volume} != {expected}"
        );
    }
    Ok(())
}
