//! Every swept family goes out through the STEP, IGES and BREP writers.
//!
//! `scripts/oracle_sweeps.py` sets `R11_EXPORT` to collect the STEP files and
//! the measures below, then compares them with Open CASCADE.

use std::f64::consts::{FRAC_PI_2, PI};

use occt_rs::bo::{BooleanOp, boolean_solids_exact, exact_solid_measure};
use occt_rs::core::KernelResult;
use occt_rs::geom::BSplineCurve3d;
use occt_rs::io::{
    IgesWriteMode, solid_properties, write_brep_solids, write_iges_shapes, write_step_solid,
};
use occt_rs::math::{Ax1, Ax3, Dir3, Point3, Tolerance, Vec3};
use occt_rs::prim::{
    FrameLaw, MakeCylinder, MakeExtrusion, MakePipeShell, MakeRevolved, MakeSphere, MakeThread,
    MakeThruSections, MakeTwistedSweep, Profile, ProfileEdge, Rail, RailSegment, SweptSolid,
};
use occt_rs::topo::{BRepStore, SolidId, validate_solid};

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn square(z: f64, side: f64) -> KernelResult<Profile> {
    let h = side / 2.0;
    Profile::polygon(&[p(-h, -h, z), p(h, -h, z), p(h, h, z), p(-h, h, z)])
}

fn circle(z: f64, r: f64) -> KernelResult<Profile> {
    Profile::circle(p(0.0, 0.0, z), Dir3::Z, r)
}

fn hexagon(z: f64, r: f64) -> KernelResult<Profile> {
    let corners: Vec<Point3> = (0..6)
        .map(|i| {
            let (s, c) = (PI * f64::from(i) / 3.0).sin_cos();
            p(r * c, r * s, z)
        })
        .collect();
    Profile::polygon(&corners)
}

/// A half section with a line, an arc and a spline, clear of the Z axis.
fn vase() -> KernelResult<Profile> {
    let spline = BSplineCurve3d::clamped_uniform(
        3,
        vec![
            p(3.0, 0.0, 2.0),
            p(2.0, 0.0, 3.0),
            p(1.5, 0.0, 2.0),
            p(1.0, 0.0, 2.0),
        ],
    )?;
    let line = |start, end| ProfileEdge::Line { start, end };
    Profile::new(vec![
        line(p(1.0, 0.0, 0.0), p(3.0, 0.0, 0.0)),
        ProfileEdge::arc_through(p(3.0, 0.0, 0.0), p(3.5, 0.0, 1.0), p(3.0, 0.0, 2.0))?,
        ProfileEdge::Spline(spline),
        line(p(1.0, 0.0, 2.0), p(1.0, 0.0, 0.0)),
    ])
}

fn z_axis() -> Ax1 {
    Ax1 {
        origin: Point3::ORIGIN,
        direction: Dir3::Z,
    }
}

fn spline_rail() -> KernelResult<Rail> {
    let poles = vec![
        p(0.0, 0.0, 0.0),
        p(10.0, 0.0, 0.0),
        p(10.0, 10.0, 0.0),
        p(20.0, 10.0, 5.0),
        p(25.0, 0.0, 10.0),
    ];
    Ok(Rail::Spline(BSplineCurve3d::clamped_uniform(3, poles)?))
}

fn corners() -> KernelResult<Rail> {
    Rail::polyline(&[
        p(0.0, 0.0, 0.0),
        p(10.0, 0.0, 0.0),
        p(10.0, 10.0, 0.0),
        p(10.0, 10.0, 10.0),
    ])
}

fn arcs() -> Rail {
    Rail::Path {
        start: Point3::ORIGIN,
        segments: vec![
            RailSegment::Line {
                end: p(5.0, 0.0, 0.0),
            },
            RailSegment::Arc {
                center: p(5.0, 3.0, 0.0),
                axis: Dir3::Z,
                angle: FRAC_PI_2,
            },
            RailSegment::Line {
                end: p(8.0, 8.0, 0.0),
            },
        ],
    }
}

fn rectangle() -> KernelResult<Profile> {
    Profile::polygon(&[
        p(-1.0, -0.5, 0.0),
        p(1.0, -0.5, 0.0),
        p(1.0, 0.5, 0.0),
        p(-1.0, 0.5, 0.0),
    ])
}

fn triangle() -> KernelResult<Profile> {
    Profile::polygon(&[p(-1.0, -1.0, 0.0), p(1.0, -1.0, 0.0), p(0.0, 1.5, 0.0)])
}

/// Sweeps a section drawn about the origin in the XY plane, placed on the rail
/// the way `cad.pipe` places it.
fn pipe(
    store: &mut BRepStore,
    section: Profile,
    rail: Rail,
    law: FrameLaw,
) -> KernelResult<SweptSolid> {
    let placed = section.transformed(&rail.placement(Point3::ORIGIN, 0.0)?)?;
    MakePipeShell::new(placed, rail).frame(law).build(store)
}

fn thread(
    store: &mut BRepStore,
    z: f64,
    turns: f64,
    crest: [f64; 3],
    face_turns: f64,
) -> KernelResult<SweptSolid> {
    let [radius, half, flat] = crest;
    let profile = Profile::polygon(&[
        p(1.16, 0.0, z - half),
        p(radius, 0.0, z - flat),
        p(radius, 0.0, z + flat),
        p(1.16, 0.0, z + half),
    ])?;
    MakeThread::new(profile, z_axis(), 0.5, turns)
        .face_turns(face_turns)
        .build(store)
}

const EXTERNAL: [f64; 3] = [1.48, 0.19, 0.042];
const INTERNAL: [f64; 3] = [1.57, 0.233, 0.095];

fn cylinder(store: &mut BRepStore, z: f64, r: f64, h: f64) -> KernelResult<SolidId> {
    let frame = Ax3 {
        origin: p(0.0, 0.0, z),
        x_dir: Dir3::X,
        y_dir: Dir3::Y,
        z_dir: Dir3::Z,
    };
    MakeCylinder::new(frame, r, h).build(store)
}

fn boolean(
    store: &mut BRepStore,
    a: SolidId,
    b: SolidId,
    op: BooleanOp,
) -> KernelResult<SweptSolid> {
    let out = boolean_solids_exact(store, a, b, op, Tolerance::STANDARD)?;
    assert_eq!(out.len(), 1);
    Ok(SweptSolid {
        solid: out[0],
        deviation: 0.0,
    })
}

/// Forma's screw: threaded shaft, head and hexagonal socket.
fn screw(store: &mut BRepStore) -> KernelResult<SweptSolid> {
    let ridge = thread(store, -2.95, 4.5, EXTERNAL, 1.0)?.solid;
    let shaft = cylinder(store, -3.2, 1.23, 3.2)?;
    let body = boolean(store, shaft, ridge, BooleanOp::Fuse)?.solid;
    let head = cylinder(store, 0.0, 2.38, 1.05)?;
    let body = boolean(store, body, head, BooleanOp::Fuse)?.solid;
    let key = MakeExtrusion::new(hexagon(0.35, 1.18)?, Vec3::new(0.0, 0.0, 1.0))
        .build(store)?
        .solid;
    boolean(store, body, key, BooleanOp::Cut)
}

/// Forma's post: a tube with an internal thread cut into its bore.
fn post(store: &mut BRepStore) -> KernelResult<SweptSolid> {
    let outer = cylinder(store, -4.0, 2.52, 3.2)?;
    let bore = cylinder(store, -4.2, 1.31, 4.0)?;
    let tube = boolean(store, outer, bore, BooleanOp::Cut)?.solid;
    let groove = thread(store, -3.45, 6.0, INTERNAL, 1.0)?.solid;
    boolean(store, tube, groove, BooleanOp::Cut)
}

type Build = fn(&mut BRepStore) -> KernelResult<SweptSolid>;

fn loft(store: &mut BRepStore, sections: Vec<Profile>, ruled: bool) -> KernelResult<SweptSolid> {
    MakeThruSections::new(sections).ruled(ruled).build(store)
}

fn revolved(store: &mut BRepStore, profile: Profile, angle: f64) -> KernelResult<SweptSolid> {
    MakeRevolved::new(profile, z_axis(), angle).build(store)
}

fn twisted(store: &mut BRepStore, rail: Rail, degrees: f64) -> KernelResult<SweptSolid> {
    let twist = degrees.to_radians();
    MakeTwistedSweep::new(rectangle()?, Point3::ORIGIN, rail, 0.0, twist).build(store)
}

/// Cases without booleans; the names are those of the oracle script.
const SWEEPS: &[(&str, Build)] = &[
    ("loft_square_circle", |s| {
        loft(s, vec![square(0.0, 2.0)?, circle(3.0, 1.0)?], false)
    }),
    ("loft_square_hexagon", |s| {
        loft(s, vec![square(0.0, 2.0)?, hexagon(3.0, 1.0)?], false)
    }),
    ("loft_offset_circles", |s| {
        let top = Profile::circle(p(0.5, 0.0, 3.0), Dir3::Z, 1.0)?;
        loft(s, vec![circle(0.0, 2.0)?, top], false)
    }),
    ("loft_three_circles", |s| {
        let sections = vec![circle(0.0, 1.0)?, circle(2.0, 2.0)?, circle(5.0, 1.0)?];
        loft(s, sections, false)
    }),
    ("loft_ruled_squares", |s| {
        let sections = vec![square(0.0, 2.0)?, square(2.0, 4.0)?, square(5.0, 1.0)?];
        loft(s, sections, true)
    }),
    ("loft_five_squares", |s| {
        let sizes = [(0.0, 2.0), (1.0, 3.0), (2.0, 4.0), (5.0, 1.0), (7.0, 2.0)];
        let sections = sizes
            .iter()
            .map(|&(z, side)| square(z, side))
            .collect::<KernelResult<_>>()?;
        loft(s, sections, false)
    }),
    ("revolve_circle_quarter", |s| {
        let profile = Profile::circle(p(3.0, 0.0, 0.0), Dir3::Y, 1.0)?;
        revolved(s, profile, FRAC_PI_2)
    }),
    ("revolve_triangle_on_axis", |s| {
        let profile = Profile::polygon(&[p(0.0, 0.0, 0.0), p(2.0, 0.0, 0.0), p(0.0, 0.0, 3.0)])?;
        revolved(s, profile, 2.0)
    }),
    ("revolve_line_arc_spline", |s| revolved(s, vase()?, 3.5)),
    ("revolve_offset_circle", |s| {
        let profile = Profile::circle(p(3.0, 0.0, 2.0), Dir3::Z, 1.0)?;
        let axis = Ax1 {
            origin: Point3::ORIGIN,
            direction: Dir3::Y,
        };
        MakeRevolved::new(profile, axis, 2.0).build(s)
    }),
    ("prism_circle_oblique", |s| {
        MakeExtrusion::new(circle(0.0, 1.0)?, Vec3::new(2.0, 1.0, 3.0)).build(s)
    }),
    ("prism_line_arc_spline", |s| {
        MakeExtrusion::new(vase()?, Vec3::new(0.5, 2.0, 0.25)).build(s)
    }),
    ("pipe_corners_rectangle", |s| {
        pipe(s, rectangle()?, corners()?, FrameLaw::default())
    }),
    ("pipe_corners_circle", |s| {
        pipe(s, circle(0.0, 1.0)?, corners()?, FrameLaw::default())
    }),
    ("pipe_arc_rail_circle", |s| {
        pipe(s, circle(0.0, 1.0)?, arcs(), FrameLaw::default())
    }),
    ("pipe_spline_circle", |s| {
        pipe(s, circle(0.0, 1.0)?, spline_rail()?, FrameLaw::default())
    }),
    ("pipe_spline_triangle", |s| {
        pipe(s, triangle()?, spline_rail()?, FrameLaw::default())
    }),
    ("pipe_spline_frenet", |s| {
        pipe(s, triangle()?, spline_rail()?, FrameLaw::Frenet)
    }),
    ("twist_spline_90", |s| twisted(s, spline_rail()?, 90.0)),
    ("twist_line_360", |s| {
        let rail = Rail::polyline(&[Point3::ORIGIN, p(0.0, 0.0, 10.0)])?;
        twisted(s, rail, 360.0)
    }),
    // One face per flank, as Open CASCADE builds it.
    ("thread_external", |s| thread(s, -2.95, 4.5, EXTERNAL, 64.0)),
    ("thread_internal", |s| thread(s, -3.45, 6.0, INTERNAL, 64.0)),
];

const BOOLEANS: &[(&str, Build)] = &[("screw", screw), ("post", post)];

fn run(cases: &[(&str, Build)]) -> KernelResult<()> {
    let directory = std::env::var_os("R11_EXPORT").map(std::path::PathBuf::from);
    for (name, build) in cases {
        let mut store = BRepStore::new();
        let out = build(&mut store)?;
        let report = validate_solid(&store, out.solid)?;
        assert!(report.is_closed_manifold, "{name}");
        let step = write_step_solid(&store, out.solid, name)?;
        write_iges_shapes(&store, &[out.solid], &[], IgesWriteMode::BrepSolid)?;
        write_brep_solids(&store, &[out.solid])?;
        if let Some(directory) = &directory {
            // The boolean engine cannot load a partial cone at its apex, and
            // its integrator is 4e-4 low in area on the five-section loft.
            let [volume, area] = match exact_solid_measure(&store, out.solid) {
                Ok(found) if *name != "loft_five_squares" => found,
                _ => {
                    let found = solid_properties(&store, out.solid)?;
                    [found.volume, found.area]
                }
            };
            std::fs::write(directory.join(format!("{name}.step")), step)
                .and_then(|()| {
                    let row = format!(
                        "{volume:.12} {area:.12} {} {:.3e}",
                        report.face_count, out.deviation
                    );
                    std::fs::write(directory.join(format!("{name}.txt")), row)
                })
                .unwrap_or_else(|error| panic!("{name}: {error}"));
        }
    }
    Ok(())
}

/// A ball cut out of a corner of each kind of face the sweeps produce.
#[test]
fn sweeps_take_part_in_booleans() -> KernelResult<()> {
    let names = [
        "loft_square_circle",
        "revolve_line_arc_spline",
        "prism_line_arc_spline",
        "pipe_corners_circle",
    ];
    for (name, build) in SWEEPS.iter().filter(|case| names.contains(&case.0)) {
        let mut store = BRepStore::new();
        let out = build(&mut store)?;
        let face = store.solid_faces(out.solid)?[0];
        let wire = store.face(face.id)?.outer_wire;
        let edge = store.wire(wire)?.edges[0].id;
        let start = store.edge(edge)?.start;
        let centre = store.vertex(start)?.point + Vec3::new(0.013, 0.021, 0.017);
        let ball = MakeSphere::new(centre, 0.3).build(&mut store)?;
        let cut = boolean(&mut store, out.solid, ball, BooleanOp::Cut)?;
        assert!(
            validate_solid(&store, cut.solid)?.is_closed_manifold,
            "{name}"
        );
    }
    Ok(())
}

#[test]
fn every_sweep_family_serialises() -> KernelResult<()> {
    run(SWEEPS)
}

#[test]
#[ignore = "exact booleans on the threads; run in release"]
fn forma_hardware_serialises() -> KernelResult<()> {
    run(BOOLEANS)
}
