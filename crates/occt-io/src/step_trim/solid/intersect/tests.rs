use super::*;
use occt_core::NurbsSurfaceData;
use occt_math::Point3;

fn rectangle_curves(u_max: f64) -> [NurbsCurveData; 4] {
    let ring = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(u_max, 0.0, 0.0),
        Point3::new(u_max, 1.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
    ];
    std::array::from_fn(|i| NurbsCurveData {
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![ring[i], ring[(i + 1) % ring.len()]],
        weights: vec![1.0; 2],
    })
}

fn rectangle_edges(curves: &[NurbsCurveData; 4]) -> Vec<TrimEdgeRef<'_>> {
    (0..4)
        .zip(curves)
        .map(|(i, uv)| TrimEdgeRef {
            edge: EdgeId::new(i, 0),
            start: VertexId::new(i, 0),
            end: VertexId::new((i + 1) % 4, 0),
            uv,
        })
        .collect()
}

#[test]
fn rejects_overlapping_strip_with_small_uv_knot_spans() -> KernelResult<()> {
    let strip = |path: &[(f64, f64)], end: f64| -> KernelResult<SurfaceBezierGrid> {
        let knots: Vec<_> = (0..path.len() - 1)
            .map(|i| i as f64 * 1e-10)
            .chain(std::iter::once(end))
            .collect();
        SurfaceBezierGrid::from_nurbs(&NurbsSurfaceData {
            degree_u: 1,
            degree_v: 1,
            knots_u: [vec![0.0], knots.clone(), vec![knots[path.len() - 1]]].concat(),
            knots_v: vec![0.0, 0.0, 1.0, 1.0],
            control_grid: path
                .iter()
                .map(|&(x, y)| vec![Point3::new(x, y, 0.0), Point3::new(x * 2.0, y * 2.0, 0.0)])
                .collect(),
            weights: vec![vec![1.0; 2]; path.len()],
        })
    };
    let path = [
        (1.0, 0.0),
        (0.0, 1.0),
        (-1.0, 0.0),
        (0.0, -1.0),
        (1.0, 0.0),
        (0.0, 1.0),
    ];
    let valid = strip(&path[..4], 3e-10)?;
    let curves = rectangle_curves(valid.u_domain()[1]);
    validate(
        &[valid],
        &[rectangle_edges(&curves)],
        &[HashSet::new()],
        1e-9,
    )?;

    let clipped_curves = rectangle_curves(2.5e-10);
    for end in [5e-10, 1.0] {
        let overlapping_strip = strip(&path, end)?;
        validate(
            std::slice::from_ref(&overlapping_strip),
            &[rectangle_edges(&clipped_curves)],
            &[HashSet::new()],
            1e-9,
        )?;
        let curves = rectangle_curves(end);
        assert!(check_whole_surface_normals(&overlapping_strip).is_ok());
        assert!(matches!(
            validate(&[overlapping_strip], &[rectangle_edges(&curves)], &[HashSet::new()], 1e-9),
            Err(KernelError::InvalidTopology { detail }) if detail.contains("self-intersect")
        ));
    }
    Ok(())
}

#[test]
fn rejects_fold_between_normal_samples_in_small_knot_span() -> KernelResult<()> {
    let [start, end] = [0.0, 0.01];
    let map_surface = |delta: f64| -> KernelResult<SurfaceBezierGrid> {
        // In the first span, dx/dt is proportional to (t - 0.3)^2 + delta.
        // A negative delta folds twice between the old t = 0.25 and 0.375 samples.
        let derivative_constant = 0.09 + delta;
        let scale = (end - start) / (1.0 / 3.0 - 0.3 + derivative_constant);
        let xs = [
            start,
            start + scale * derivative_constant / 3.0,
            start + scale * (2.0 * derivative_constant - 0.3) / 3.0,
            end,
            end + (1.0 - end) / 3.0,
            end + 2.0 * (1.0 - end) / 3.0,
            1.0,
        ];
        SurfaceBezierGrid::from_nurbs(&NurbsSurfaceData {
            degree_u: 3,
            degree_v: 1,
            knots_u: vec![
                start, start, start, start, end, end, end, 1.0, 1.0, 1.0, 1.0,
            ],
            knots_v: vec![0.0, 0.0, 1.0, 1.0],
            control_grid: xs
                .iter()
                .map(|&x| vec![Point3::new(x, 0.0, 0.0), Point3::new(x, 1.0, 0.0)])
                .collect(),
            weights: vec![vec![1.0; 2]; xs.len()],
        })
    };
    let curves = rectangle_curves(1.0);
    let edges = rectangle_edges(&curves);
    let vertices = [HashSet::new()];
    let valid = map_surface(0.000_1)?;
    assert!(validate(&[valid], std::slice::from_ref(&edges), &vertices, 1e-9).is_ok());

    let folded = map_surface(-0.000_1)?;
    assert!(check_whole_surface_normals(&folded).is_ok());
    let (_, du, dv) = folded.point_and_d1(0.003, 0.5);
    assert!(du.cross(dv).z < 0.0);
    let result = validate(&[folded], &[edges], &vertices, 1e-9);
    assert!(matches!(
        result,
        Err(KernelError::InvalidTopology { detail }) if detail.contains("fold")
    ));
    Ok(())
}

const CORNERS: [(bool, bool); 4] = [(false, false), (true, false), (false, true), (true, true)];

fn weighted_patch(degree_u: usize, degree_v: usize) -> KernelResult<BezierPatch> {
    let clamped_knots = |degree, lo, hi| [vec![lo; degree + 1], vec![hi; degree + 1]].concat();
    let surface = SurfaceBezierGrid::from_nurbs(&NurbsSurfaceData {
        degree_u,
        degree_v,
        knots_u: clamped_knots(degree_u, 0.1, 0.9),
        knots_v: clamped_knots(degree_v, 0.3, 0.3001),
        control_grid: (0..=degree_u)
            .map(|i| {
                (0..=degree_v)
                    .map(|j| Point3::new(i as f64, j as f64, (1 + i * j) as f64 * 0.1))
                    .collect()
            })
            .collect(),
        weights: (0..=degree_u)
            .map(|i| {
                (0..=degree_v)
                    .map(|j| 1.0 + (i + 2 * j) as f64 * 0.2)
                    .collect()
            })
            .collect(),
    })?;
    surface
        .patches
        .into_iter()
        .next()
        .ok_or_else(|| invalid("missing test patch"))
}

#[test]
fn rational_corner_derivatives_match_the_full_bernstein_evaluation() -> KernelResult<()> {
    for (degree_u, degree_v) in [(1, 1), (3, 5), (18, 18)] {
        for patch in weighted_patch(degree_u, degree_v)?.split_quad() {
            for (u, v) in CORNERS {
                let (_, du, dv) =
                    patch.eval_point_and_d1(patch.u[usize::from(u)], patch.v[usize::from(v)]);
                let (fast_du, fast_dv) = patch.corner_d1(u, v);
                assert!((fast_du - du).norm() <= 1e-12 * du.norm());
                assert!((fast_dv - dv).norm() <= 1e-12 * dv.norm());
            }
        }
    }
    Ok(())
}

#[test]
#[ignore = "local release timing"]
fn bench_rational_patch_corners() -> KernelResult<()> {
    use std::{hint::black_box, time::Instant};

    let patches = weighted_patch(18, 18)?.split_quad();
    const BATCH: usize = 4_000;
    let time = |specialized: bool| {
        let start = Instant::now();
        for _ in 0..BATCH {
            for patch in black_box(&patches) {
                for (u, v) in CORNERS {
                    let (du, dv) = if specialized {
                        patch.corner_d1(u, v)
                    } else {
                        let (_, du, dv) = patch
                            .eval_point_and_d1(patch.u[usize::from(u)], patch.v[usize::from(v)]);
                        (du, dv)
                    };
                    black_box(du.cross(dv));
                }
            }
        }
        start.elapsed().as_secs_f64() * 1e9 / (BATCH * patches.len() * CORNERS.len()) as f64
    };
    let mut full = Vec::new();
    let mut corner = Vec::new();
    for i in 0..9 {
        if i % 2 == 0 {
            full.push(time(false));
            corner.push(time(true));
        } else {
            corner.push(time(true));
            full.push(time(false));
        }
    }
    full.sort_by(f64::total_cmp);
    corner.sort_by(f64::total_cmp);
    println!(
        "degree-18 rational normal (ns/corner), full {:.2} {full:?}, corner {:.2} {corner:?}",
        full[4], corner[4]
    );
    Ok(())
}
