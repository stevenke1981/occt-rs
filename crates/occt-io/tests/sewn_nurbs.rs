use occt_core::{NurbsCurveData, NurbsSurfaceData};
use occt_io::{StepNurbsFace, read_step_solids, sew_trimmed_nurbs_solid};
use occt_math::{Point3, Tolerance};
use occt_topo::{BRepStore, validate_solid};

const UNIT_SQUARE: [[f64; 2]; 4] = [[0., 0.], [1., 0.], [1., 1.], [0., 1.]];
const HOLE: [[f64; 2]; 4] = [[0.25, 0.25], [0.25, 0.75], [0.75, 0.75], [0.75, 0.25]];

fn segments(ring: &[[f64; 2]; 4]) -> impl Iterator<Item = ([f64; 2], [f64; 2])> + '_ {
    ring.iter()
        .copied()
        .zip(ring.iter().copied().cycle().skip(1))
}

fn uv_ring(points: &[[f64; 2]; 4]) -> Vec<NurbsCurveData> {
    segments(points)
        .map(|(a, b)| NurbsCurveData {
            degree: 1,
            knots: vec![0., 0., 1., 1.],
            control_points: [a, b].map(|[u, v]| Point3::new(u, v, 0.)).to_vec(),
            weights: vec![1.; 2],
        })
        .collect()
}

fn quadratic_surface(ctrl: [[Point3; 2]; 3]) -> NurbsSurfaceData {
    NurbsSurfaceData {
        degree_u: 2,
        degree_v: 1,
        knots_u: vec![0., 0., 0., 1., 1., 1.],
        knots_v: vec![0., 0., 1., 1.],
        control_grid: ctrl.map(Vec::from).to_vec(),
        weights: vec![vec![1.; 2]; 3],
    }
}

fn curved_annulus() -> Vec<StepNurbsFace> {
    // The caps are z = x²/32 and z = 2+x²/32, with extruded side walls.
    let mut faces = [0., 2.]
        .into_iter()
        .map(|offset| StepNurbsFace {
            surface: quadratic_surface([(0., 0.), (2., 0.), (4., 0.5)].map(|(x, h)| {
                [
                    Point3::new(x, 0., h + offset),
                    Point3::new(x, 4., h + offset),
                ]
            })),
            outer: uv_ring(&UNIT_SQUARE),
            holes: vec![uv_ring(&HOLE)],
            forward: true,
        })
        .collect::<Vec<_>>();
    faces.extend(
        segments(&UNIT_SQUARE)
            .chain(segments(&HOLE))
            .map(|([u, v], [s, t])| {
                let (x, y, x2, y2) = (4. * u, 4. * v, 4. * s, 4. * t);
                let ctrl = [
                    (x, y, x * x / 32.),
                    (x.midpoint(x2), y.midpoint(y2), x * x2 / 32.),
                    (x2, y2, x2 * x2 / 32.),
                ]
                .map(|(x, y, z)| [Point3::new(x, y, z), Point3::new(x, y, z + 2.)]);
                StepNurbsFace {
                    surface: quadratic_surface(ctrl),
                    outer: uv_ring(&UNIT_SQUARE),
                    holes: Vec::new(),
                    forward: true,
                }
            }),
    );
    faces
}

#[test]
fn sews_and_round_trips_a_curved_solid_with_a_hole() {
    let faces = curved_annulus();
    let solid = sew_trimmed_nurbs_solid(&faces, Tolerance::STANDARD).expect("matched trim seams");
    assert!((solid.volume() - 24.).abs() < 1e-9);
    let step = solid.write_step("Curved annulus").expect("serialize solid");
    assert_eq!(step.matches("MANIFOLD_SOLID_BREP(").count(), 1);
    assert_eq!(step.matches("SURFACE_CURVE(").count(), 24);
    assert_eq!(step.matches("PCURVE(").count(), 48);

    let mut store = BRepStore::new();
    let solids = read_step_solids(&step, &mut store).expect("read solid");
    assert_eq!(solids.len(), 1);
    let report = validate_solid(&store, solids[0]).expect("inspect solid");
    assert!(report.is_closed_manifold);
    assert_eq!(
        (report.face_count, report.edge_count, report.vertex_count),
        (10, 24, 16)
    );
}

#[test]
fn rejects_open_or_mismatched_seams() {
    let mut faces = curved_annulus();
    assert!(sew_trimmed_nurbs_solid(&faces[..9], Tolerance::STANDARD).is_err());
    // Preserve seam endpoints and displace the quadratic handles.
    faces[2].surface.control_grid[1][0].z += 0.1;
    faces[2].surface.control_grid[1][1].z += 0.1;
    assert!(sew_trimmed_nurbs_solid(&faces, Tolerance::STANDARD).is_err());
}
