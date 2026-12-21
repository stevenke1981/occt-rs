use super::*;
use occt_core::{NurbsSurfaceData, RawNurbsSurface};
use occt_math::Point3;

fn rational_multispan_cap(z_offset: f64, tilt_z: f64) -> NurbsSurfaceData {
    let knots_u = vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
    let knots_v = vec![0.0, 0.0, 0.0, 0.0, 0.45, 1.0, 1.0, 1.0, 1.0];
    let gu = [0.0, 0.5 / 3.0, 0.5, 2.5 / 3.0, 1.0];
    let gv = [0.0, 0.45 / 3.0, 1.45 / 3.0, 2.45 / 3.0, 1.0];
    let wu = [1.0, 1.25, 1.45, 1.2, 1.0];
    let wv = [1.0, 1.15, 1.35, 1.1, 1.0];
    let hz = [0.0, 0.35, 0.85, 0.30, -0.05];
    let hy = [0.0, 0.12, 0.28, 0.14, 0.0];
    let control_grid = (0..5)
        .map(|i| {
            (0..5)
                .map(|j| {
                    let u = gu[i];
                    let v = gv[j];
                    let x = 8.0 * u - 4.0;
                    let y = 6.0 * v - 3.0;
                    let z = z_offset + hz[i] + hy[j] + tilt_z * (0.2 * u + 0.15 * v);
                    Point3::new(x, y, z)
                })
                .collect()
        })
        .collect();
    let weights = (0..5)
        .map(|i| (0..5).map(|j| wu[i] * wv[j]).collect())
        .collect();
    NurbsSurfaceData {
        degree_u: 3,
        degree_v: 3,
        knots_u,
        knots_v,
        control_grid,
        weights,
    }
}

fn uv_curve(pts: &[(f64, f64, f64)]) -> NurbsCurveData {
    let deg = pts.len() - 1;
    let knots = [0.0, 1.0]
        .into_iter()
        .flat_map(|t| std::iter::repeat_n(t, deg + 1))
        .collect();
    NurbsCurveData {
        degree: deg,
        knots,
        control_points: pts
            .iter()
            .map(|&(u, v, _)| Point3::new(u, v, 0.0))
            .collect(),
        weights: pts.iter().map(|&(_, _, w)| w).collect(),
    }
}

fn insert_curve_knot(curve: &NurbsCurveData, t: f64) -> KernelResult<NurbsCurveData> {
    let p = curve.degree;
    let n = curve.control_points.len();
    let mut k = p;
    while k + 1 < n && curve.knots[k + 1] <= t {
        k += 1;
    }
    let mut mult = 0;
    let mut idx = k;
    loop {
        if (curve.knots[idx] - t).abs() <= KNOT_TOL {
            mult += 1;
        } else {
            break;
        }
        if idx == 0 {
            break;
        }
        idx -= 1;
    }
    if mult >= p {
        return Err(invalid("knot already at max multiplicity"));
    }
    let to_h = |pt: Point3, w: f64| (Vec3::new(pt.x * w, pt.y * w, pt.z * w), w);
    let mut out_h = Vec::with_capacity(n + 1);
    for i in 0..=n {
        if i <= k - p {
            out_h.push(to_h(curve.control_points[i], curve.weights[i]));
        } else if i > k - mult {
            out_h.push(to_h(curve.control_points[i - 1], curve.weights[i - 1]));
        } else {
            let alpha = (t - curve.knots[i]) / (curve.knots[i + p] - curve.knots[i]);
            let (av, aw) = to_h(curve.control_points[i - 1], curve.weights[i - 1]);
            let (bv, bw) = to_h(curve.control_points[i], curve.weights[i]);
            out_h.push((
                av * (1.0 - alpha) + bv * alpha,
                aw * (1.0 - alpha) + bw * alpha,
            ));
        }
    }
    let mut knots = curve.knots.clone();
    knots.insert(k + 1, t);
    let (control_points, weights): (Vec<_>, Vec<_>) = out_h
        .into_iter()
        .map(|(v, w)| (Point3::new(v.x / w, v.y / w, v.z / w), w))
        .unzip();
    Ok(NurbsCurveData {
        degree: p,
        knots,
        control_points,
        weights,
    })
}

fn dome_rings() -> (Vec<NurbsCurveData>, Vec<NurbsCurveData>) {
    let outer = vec![
        uv_curve(&[
            (0.08, 0.12, 1.0),
            (0.36, 0.05, 1.15),
            (0.64, 0.05, 1.08),
            (0.92, 0.12, 1.0),
        ]),
        uv_curve(&[
            (0.92, 0.12, 1.0),
            (0.96, 0.37, 1.12),
            (0.96, 0.63, 1.05),
            (0.92, 0.88, 1.0),
        ]),
        uv_curve(&[
            (0.92, 0.88, 1.0),
            (0.64, 0.95, 1.1),
            (0.36, 0.95, 1.18),
            (0.08, 0.88, 1.0),
        ]),
        uv_curve(&[
            (0.08, 0.88, 1.0),
            (0.04, 0.63, 1.06),
            (0.04, 0.37, 1.14),
            (0.08, 0.12, 1.0),
        ]),
    ];
    // Clockwise hole crossing both u = 0.5 and v = 0.45.
    let hole = vec![
        uv_curve(&[
            (0.32, 0.36, 1.0),
            (0.27, 0.45, 1.12),
            (0.27, 0.55, 1.08),
            (0.32, 0.64, 1.0),
        ]),
        uv_curve(&[
            (0.32, 0.64, 1.0),
            (0.44, 0.71, 1.15),
            (0.56, 0.71, 1.09),
            (0.68, 0.64, 1.0),
        ]),
        uv_curve(&[
            (0.68, 0.64, 1.0),
            (0.73, 0.55, 1.05),
            (0.73, 0.45, 1.14),
            (0.68, 0.36, 1.0),
        ]),
        uv_curve(&[
            (0.68, 0.36, 1.0),
            (0.56, 0.29, 1.16),
            (0.44, 0.29, 1.07),
            (0.32, 0.36, 1.0),
        ]),
    ];
    (outer, hole)
}

fn ruled_wall_face(
    bot: &NurbsCurveData,
    top: &NurbsCurveData,
    extra_knot: Option<f64>,
) -> KernelResult<StepNurbsFace> {
    let mut b = bot.clone();
    let mut t = top.clone();
    if let Some(k) = extra_knot {
        b = insert_curve_knot(&b, k)?;
        t = insert_curve_knot(&t, k)?;
    }
    let control_grid = b
        .control_points
        .iter()
        .zip(&t.control_points)
        .map(|(&p, &q)| vec![p, q])
        .collect();
    let weights = b
        .weights
        .iter()
        .zip(&t.weights)
        .map(|(&wp, &wq)| vec![wp, wq])
        .collect();
    let surface = NurbsSurfaceData {
        degree_u: b.degree,
        degree_v: 1,
        knots_u: b.knots,
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_grid,
        weights,
    };
    let outer = vec![
        uv_curve(&[(0.0, 0.0, 1.0), (1.0, 0.0, 1.0)]),
        uv_curve(&[(1.0, 0.0, 1.0), (1.0, 1.0, 1.0)]),
        uv_curve(&[(1.0, 1.0, 1.0), (0.0, 1.0, 1.0)]),
        uv_curve(&[(0.0, 1.0, 1.0), (0.0, 0.0, 1.0)]),
    ];
    Ok(StepNurbsFace {
        surface,
        outer,
        holes: Vec::new(),
        forward: true,
    })
}

fn build_degree18_dome_faces() -> KernelResult<Vec<StepNurbsFace>> {
    let bot_data = rational_multispan_cap(0.0, 0.0);
    let top_data = rational_multispan_cap(2.0, 1.0);
    let bot_grid = SurfaceBezierGrid::from_nurbs(&bot_data)?;
    let top_grid = SurfaceBezierGrid::from_nurbs(&top_data)?;
    let (outer, hole) = dome_rings();
    let mut faces = vec![
        StepNurbsFace {
            surface: bot_data.clone(),
            outer: outer.clone(),
            holes: vec![hole.clone()],
            forward: true,
        },
        StepNurbsFace {
            surface: top_data.clone(),
            outer: outer.clone(),
            holes: vec![hole.clone()],
            forward: true,
        },
    ];
    for (i, seg) in outer.iter().chain(&hole).enumerate() {
        let bot_3d = lift::exact_multispan(&bot_grid, &bot_data, seg, 1e-6)?;
        let top_3d = lift::exact_multispan(&top_grid, &top_data, seg, 1e-6)?;
        assert_eq!(bot_3d.degree, 18);
        // Refine wall knot vectors on alternate walls to prove mismatched knot sewing.
        let extra = (i % 2 == 0).then_some(0.25);
        faces.push(ruled_wall_face(&bot_3d, &top_3d, extra)?);
    }
    Ok(faces)
}

fn unit_rect_uv() -> Vec<NurbsCurveData> {
    vec![
        uv_curve(&[(0.0, 0.0, 1.0), (1.0, 0.0, 1.0)]),
        uv_curve(&[(1.0, 0.0, 1.0), (1.0, 1.0, 1.0)]),
        uv_curve(&[(1.0, 1.0, 1.0), (0.0, 1.0, 1.0)]),
        uv_curve(&[(0.0, 1.0, 1.0), (0.0, 0.0, 1.0)]),
    ]
}

fn box_face(poles: [[Point3; 4]; 4], outer: Vec<NurbsCurveData>) -> StepNurbsFace {
    StepNurbsFace {
        surface: NurbsSurfaceData {
            degree_u: 3,
            degree_v: 3,
            knots_u: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            knots_v: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            control_grid: poles.into_iter().map(Vec::from).collect(),
            weights: vec![vec![1.0; 4]; 4],
        },
        outer,
        holes: Vec::new(),
        forward: true,
    }
}

#[test]
fn lifts_along_tangent_and_endpoint_knots_exactly() -> KernelResult<()> {
    let data = rational_multispan_cap(0.0, 1.0);
    let grid = SurfaceBezierGrid::from_nurbs(&data)?;
    let surface = RawNurbsSurface::try_new(data.clone())?;
    let cases = [
        // Lies exactly along internal knot u = 0.5.
        uv_curve(&[(0.5, 0.1, 1.0), (0.5, 0.9, 1.3)]),
        // Starts right on internal knot u = 0.5.
        uv_curve(&[(0.5, 0.2, 1.0), (0.7, 0.5, 1.2), (0.9, 0.8, 1.0)]),
        // Quadratic tangent to u = 0.5 at t = 0.5 with interior pole dipping below 0.5.
        uv_curve(&[(0.6, 0.1, 1.0), (0.4, 0.5, 1.0), (0.6, 0.9, 1.0)]),
        // Rational cubic crossing both u = 0.5 and v = 0.45.
        uv_curve(&[
            (0.2, 0.2, 1.0),
            (0.65, 0.25, 1.4),
            (0.35, 0.75, 0.8),
            (0.85, 0.8, 1.2),
        ]),
    ];
    for uv_data in cases {
        let uv = RawNurbsCurve3d::try_new(normalized(&uv_data, false))?;
        let lifted_data = lift::exact_multispan(&grid, &data, &uv_data, 1e-6)?;
        let lifted = RawNurbsCurve3d::try_new(lifted_data)?;
        for s in 0..=200 {
            let t = f64::from(s) / 200.0;
            let q = uv.point(t);
            let err = lifted.point(t).distance(surface.point(q.x, q.y));
            assert!(err < 1e-11, "t={t}, err={err}");
        }
    }
    Ok(())
}

#[test]
fn compatible_matches_mismatched_knot_partitions_and_rejects_deviations() -> KernelResult<()> {
    let knots = vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
    let base = NurbsCurveData {
        degree: 3,
        knots,
        control_points: vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.8, 0.2),
            Point3::new(2.0, 1.2, -0.3),
            Point3::new(3.0, 0.5, 0.4),
            Point3::new(4.0, 0.0, 0.0),
        ],
        weights: vec![1.0, 1.3, 0.9, 1.4, 1.0],
    };
    let refined = insert_curve_knot(&base, 0.3)?;
    let refined_rev = normalized(&refined, true);
    assert!(compatible(&base, &refined, false, 1e-9));
    assert!(compatible(&base, &refined_rev, true, 1e-9));
    let mut altered = refined;
    altered.control_points[2].y += 1e-4;
    assert!(!compatible(&base, &altered, false, 1e-6));
    Ok(())
}

#[test]
fn multispan_degree18_rational_dome_with_hole_sews_and_checks_volume() -> KernelResult<()> {
    let faces = build_degree18_dome_faces()?;
    let solid = sew_trimmed_nurbs_solid(&faces, Tolerance::STANDARD.with_confusion(1e-6))?;
    assert!(solid.adjacent_intersections_checked());
    assert!(
        solid.volume() > 50.0 && solid.volume() < 100.0,
        "{}",
        solid.volume()
    );
    let step = solid.write_step("Degree18Dome")?;
    assert_eq!(step.matches("MANIFOLD_SOLID_BREP(").count(), 1);
    assert_eq!(step.matches("CLOSED_SHELL(").count(), 1);
    assert_eq!(step.matches("ADVANCED_FACE(").count(), 10);
    assert_eq!(step.matches("EDGE_CURVE(").count(), 24);
    assert_eq!(step.matches("PCURVE(").count(), 48);
    Ok(())
}

#[test]
fn nonadjacent_coarse_box_overlap_passes_when_trimmed_patches_are_disjoint() -> KernelResult<()> {
    let grid_plane = |z: f64| -> [[Point3; 4]; 4] {
        std::array::from_fn(|i| {
            std::array::from_fn(|j| Point3::new(i as f64 / 3.0 * 4.0, j as f64 / 3.0 * 4.0, z))
        })
    };
    // Bottom cap spans [0, 4] x [0, 4] trimmed to [1, 3] x [1, 3] (UV [0.25, 0.75]^2).
    // Push its trimmed-away corner pole (0, 0) up to z = 5.0 so coarse AABBs overlap the top cap.
    let mut bot = grid_plane(0.0);
    bot[0][0].z = 5.0;
    let trim = vec![
        uv_curve(&[(0.25, 0.25, 1.0), (0.75, 0.25, 1.0)]),
        uv_curve(&[(0.75, 0.25, 1.0), (0.75, 0.75, 1.0)]),
        uv_curve(&[(0.75, 0.75, 1.0), (0.25, 0.75, 1.0)]),
        uv_curve(&[(0.25, 0.75, 1.0), (0.25, 0.25, 1.0)]),
    ];
    let bot_face = box_face(bot, trim.clone());
    let top_face = box_face(grid_plane(2.0), trim);
    let wall = |a: [f64; 2], b: [f64; 2]| -> [[Point3; 4]; 4] {
        std::array::from_fn(|i| {
            let u = i as f64 / 3.0;
            std::array::from_fn(|j| {
                let v = j as f64 / 3.0;
                Point3::new(a[0] + (b[0] - a[0]) * u, a[1] + (b[1] - a[1]) * u, 2.0 * v)
            })
        })
    };
    // Multi-span surface with knot 0.24 so trimmed-away corner pole (0, 0) at z = 5.0
    // overlaps the top cap's coarse AABB while having zero support on [0.25, 0.75]^2.
    let bot_multi = NurbsSurfaceData {
        degree_u: 3,
        degree_v: 3,
        knots_u: vec![0.0, 0.0, 0.0, 0.0, 0.24, 1.0, 1.0, 1.0, 1.0],
        knots_v: vec![0.0, 0.0, 0.0, 0.0, 0.24, 1.0, 1.0, 1.0, 1.0],
        control_grid: (0..5)
            .map(|i| {
                let gu = [
                    0.0,
                    0.08,
                    0.413_333_333_333_333_3,
                    0.746_666_666_666_666_7,
                    1.0,
                ][i];
                (0..5)
                    .map(|j| {
                        let gv = [
                            0.0,
                            0.08,
                            0.413_333_333_333_333_3,
                            0.746_666_666_666_666_7,
                            1.0,
                        ][j];
                        Point3::new(4.0 * gu, 4.0 * gv, if i == 0 && j == 0 { 5.0 } else { 0.0 })
                    })
                    .collect()
            })
            .collect(),
        weights: vec![vec![1.0; 5]; 5],
    };
    let faces = vec![
        StepNurbsFace {
            surface: bot_multi,
            outer: bot_face.outer,
            holes: Vec::new(),
            forward: true,
        },
        top_face,
        box_face(wall([1.0, 1.0], [3.0, 1.0]), unit_rect_uv()),
        box_face(wall([3.0, 1.0], [3.0, 3.0]), unit_rect_uv()),
        box_face(wall([3.0, 3.0], [1.0, 3.0]), unit_rect_uv()),
        box_face(wall([1.0, 3.0], [1.0, 1.0]), unit_rect_uv()),
    ];
    let solid = sew_trimmed_nurbs_solid(&faces, Tolerance::STANDARD.with_confusion(1e-6))?;
    assert!((solid.volume() - 8.0).abs() < 1e-8, "{}", solid.volume());
    Ok(())
}

#[test]
fn adjacent_crossing_without_fold_is_rejected() {
    check_crossing(3.0, 0.75);
    // Second intersection at 1 - 1 / 1.04 of the span, inside the first 1/16 leaf.
    check_crossing(1.04, 0.52);
    // Second intersection at ~0.0099, inside the old 2% seam collar on both faces.
    check_crossing(1.01, 0.505);
    // A near-tangent seam with a second crossing at less than half a percent.
    check_crossing(1.005, 0.5025);
    check_crossing(1.0005, 0.50025);
    check_crossing(1.0001, 0.50005);
    check_crossing(0.9999, 0.49995); // narrow but valid opening
}

fn check_crossing(drop_z: f64, drop_x: f64) {
    check_opening(drop_z, drop_x, 0.5, 0.0);
}

#[test]
fn opening_between_probes_and_separated_control() {
    check_opening(1.0001, 0.50005, 16.5 / 32.0, 0.0);
    check_opening(0.9999, 0.49995, 16.5 / 32.0, 0.0);
    check_opening(1.0001, 0.50005, 0.5, 5e-7);
}

fn check_opening(drop_z: f64, drop_x: f64, q: f64, gap: f64) {
    let bot: [[Point3; 4]; 4] = std::array::from_fn(|i| {
        std::array::from_fn(|j| Point3::new(i as f64 / 3.0 * 2.0, j as f64 / 3.0 * 3.0, 0.0))
    });
    let mut top: [[Point3; 4]; 4] = std::array::from_fn(|i| {
        std::array::from_fn(|j| Point3::new(i as f64 / 3.0 * 2.0, j as f64 / 3.0 * 3.0, 4.0))
    });
    let mut east: [[Point3; 4]; 4] = std::array::from_fn(|i| {
        std::array::from_fn(|j| Point3::new(2.0, i as f64 / 3.0 * 3.0, j as f64 / 3.0 * 4.0))
    });
    // Shift the peak along the edge to q while preserving its height.
    let b = (4.0 * q - 3.0 * q * q - 1.0) / (2.0 * q - 3.0 * q * q);
    let peak = 3.0 * q * (1.0 - q) * (1.0 - q + b * q);
    let coeff = |y: f64| {
        if y < 1.5 {
            4.0 / (3.0 * peak)
        } else {
            4.0 * b / (3.0 * peak)
        }
    };
    for pt in top.iter_mut().flatten() {
        pt.z += gap;
    }
    for row in top.iter_mut().take(3).skip(1) {
        for pt in row.iter_mut().take(3).skip(1) {
            pt.z -= drop_z * coeff(pt.y);
        }
    }
    for row in east.iter_mut().take(3).skip(1) {
        for pt in row.iter_mut().take(3).skip(1) {
            pt.x -= drop_x * coeff(pt.y);
        }
    }
    let wall = |a: [f64; 2], b: [f64; 2]| -> [[Point3; 4]; 4] {
        std::array::from_fn(|i| {
            let u = i as f64 / 3.0;
            std::array::from_fn(|j| {
                let v = j as f64 / 3.0;
                Point3::new(a[0] + (b[0] - a[0]) * u, a[1] + (b[1] - a[1]) * u, 4.0 * v)
            })
        })
    };
    let faces = vec![
        box_face(bot, unit_rect_uv()),
        box_face(top, unit_rect_uv()),
        box_face(wall([0.0, 0.0], [2.0, 0.0]), unit_rect_uv()),
        box_face(east, unit_rect_uv()),
        box_face(wall([2.0, 3.0], [0.0, 3.0]), unit_rect_uv()),
        box_face(wall([0.0, 3.0], [0.0, 0.0]), unit_rect_uv()),
    ];
    let err = sew_trimmed_nurbs_solid(&faces, Tolerance::STANDARD.with_confusion(1e-6))
        .err()
        .map(|e| e.to_string())
        .unwrap_or_default();
    if drop_z < 1.0 || gap > 0.0 {
        assert!(err.is_empty(), "{err}");
    } else {
        assert!(err.contains("adjacent"), "{err}");
    }
}

#[test]
#[ignore = "local release timing"]
fn bench_sew_multispan_dome() -> KernelResult<()> {
    use std::hint::black_box;
    use std::time::Instant;
    let faces = build_degree18_dome_faces()?;
    let tol = Tolerance::STANDARD.with_confusion(1e-6);
    let mut timings = Vec::new();
    for _ in 0..9 {
        let start = Instant::now();
        for _ in 0..10 {
            let _ = black_box(sew_trimmed_nurbs_solid(black_box(&faces), tol)?);
        }
        timings.push(start.elapsed().as_secs_f64() * 100.0);
    }
    timings.sort_by(f64::total_cmp);
    println!(
        "sew degree-18 multi-span dome (ms/solid), median {:.3}, {:?}",
        timings[4], timings
    );
    Ok(())
}
