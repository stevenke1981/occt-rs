//! Exact B-spline constructions: conic arcs, sub-curves, swept and ruled surfaces.

use std::f64::consts::{FRAC_PI_2, TAU};

use occt_core::{
    KernelResult, NurbsCurveData, NurbsSurfaceData, find_knot_span, validate_nurbs_knots,
};
use occt_math::{Point3, Vec3};

use super::curve::Geo;
use super::parse::bad;

/// Homogeneous pole `(w x, w y, w z, w)`.
type Pole = [f64; 4];

fn homogeneous(p: Point3, w: f64) -> Pole {
    [p.x * w, p.y * w, p.z * w, w]
}

fn cartesian(p: Pole) -> (Point3, f64) {
    (Point3::new(p[0] / p[3], p[1] / p[3], p[2] / p[3]), p[3])
}

fn blend(a: Pole, b: Pole, t: f64) -> Pole {
    std::array::from_fn(|i| a[i] + (b[i] - a[i]) * t)
}

/// Boehm insertion of one knot.
fn insert_knot(knots: &mut Vec<f64>, poles: &mut Vec<Pole>, degree: usize, u: f64) {
    let span = find_knot_span(poles.len(), degree, u, knots);
    let mut new: Vec<Pole> = Vec::with_capacity(poles.len() + 1);
    new.extend_from_slice(&poles[..=span - degree]);
    for i in span - degree + 1..=span {
        let width = knots[i + degree] - knots[i];
        let t = if width > 0.0 {
            (u - knots[i]) / width
        } else {
            0.0
        };
        new.push(blend(poles[i - 1], poles[i], t));
    }
    new.extend_from_slice(&poles[span..]);
    *poles = new;
    knots.insert(span + 1, u);
}

/// The piece of a B-spline curve over `[t0, t1]`, with clamped ends.
fn segment(data: &NurbsCurveData, t0: f64, t1: f64) -> KernelResult<NurbsCurveData> {
    let p = data.degree;
    let n = data.control_points.len();
    validate_nurbs_knots(&data.knots, n, p, "IGES B-spline segment")?;
    let clamped = |k: &[f64]| k[0] == k[p] && k[n] == k[n + p];
    if clamped(&data.knots) && t0 <= data.knots[p] && t1 >= data.knots[n] {
        return Ok(data.clone());
    }
    if n > 4096 {
        return Err(bad("B-spline too large to trim"));
    }
    let mut knots = data.knots.clone();
    let mut poles: Vec<Pole> = data
        .control_points
        .iter()
        .zip(&data.weights)
        .map(|(&q, &w)| homogeneous(q, w))
        .collect();
    let snap = 1e-12 * (knots[n] - knots[p]);
    for t in [t0, t1] {
        let mut have = knots.iter().filter(|&&k| (k - t).abs() <= snap).count();
        for k in &mut knots {
            if (*k - t).abs() <= snap {
                *k = t;
            }
        }
        while have < p {
            insert_knot(&mut knots, &mut poles, p, t);
            have += 1;
        }
    }
    let first = knots
        .iter()
        .rposition(|&k| k <= t0)
        .and_then(|i| i.checked_sub(p))
        .ok_or_else(|| bad("invalid B-spline trim"))?;
    let last = knots
        .iter()
        .position(|&k| k >= t1)
        .ok_or_else(|| bad("invalid B-spline trim"))?;
    let kept = poles
        .get(first..last)
        .filter(|k| k.len() > p)
        .ok_or_else(|| bad("invalid B-spline trim"))?;
    let mut new_knots = vec![t0; p + 1];
    new_knots.extend(knots.iter().copied().filter(|&k| k > t0 && k < t1));
    new_knots.extend(vec![t1; p + 1]);
    let (control_points, weights) = kept.iter().map(|&h| cartesian(h)).unzip();
    Ok(NurbsCurveData {
        degree: p,
        knots: new_knots,
        control_points,
        weights,
    })
}

/// Knots of `arcs` rational quadratic arcs joined with double knots.
fn arc_knots(arcs: usize) -> Vec<f64> {
    let mut knots = vec![0.0; 3];
    for i in 1..arcs {
        knots.extend([i as f64; 2]);
    }
    knots.extend([arcs as f64; 3]);
    knots
}

fn arc_count(sweep: f64) -> usize {
    ((sweep / FRAC_PI_2 - 1e-9).ceil() as usize).clamp(1, 4)
}

/// The same geometry as a clamped B-spline running in the same direction.
pub(crate) fn curve_data(geo: &Geo) -> KernelResult<NurbsCurveData> {
    Ok(match geo {
        Geo::Line { a, b } => NurbsCurveData {
            degree: 1,
            knots: vec![0.0, 0.0, 1.0, 1.0],
            control_points: vec![*a, *b],
            weights: vec![1.0; 2],
        },
        &Geo::Conic {
            frame,
            rx,
            ry,
            t0,
            t1,
        } => {
            let sweep = (t1 - t0).min(TAU);
            let arcs = arc_count(sweep);
            let step = sweep / arcs as f64;
            let middle = (0.5 * step).cos();
            let at = |t: f64, w: f64| {
                let (s, c) = t.sin_cos();
                frame.to_world_point(rx * c / w, ry * s / w, 0.0)
            };
            let mut control_points = vec![at(t0, 1.0)];
            let mut weights = vec![1.0];
            for i in 0..arcs {
                let from = t0 + step * i as f64;
                control_points.push(at(from + 0.5 * step, middle));
                control_points.push(at(from + step, 1.0));
                weights.extend([middle, 1.0]);
            }
            NurbsCurveData {
                degree: 2,
                knots: arc_knots(arcs),
                control_points,
                weights,
            }
        }
        Geo::Spline { data, t0, t1 } => segment(data, *t0, *t1)?,
    })
}

/// `profile` turned from angle `from` to `to` about the axis; `u` follows the
/// profile and `v` the angle.
pub(crate) fn revolve(
    profile: &NurbsCurveData,
    origin: Point3,
    axis: Vec3,
    (from, to): (f64, f64),
) -> NurbsSurfaceData {
    let sweep = (to - from).min(TAU);
    let arcs = arc_count(sweep);
    let step = sweep / arcs as f64;
    let middle = (0.5 * step).cos();
    let mut control_grid = Vec::with_capacity(profile.control_points.len());
    let mut weights = Vec::with_capacity(profile.control_points.len());
    for (&p, &w) in profile.control_points.iter().zip(&profile.weights) {
        let center = origin + axis * (p - origin).dot(axis);
        let radial = p - center;
        let side = axis.cross(radial);
        let at = |angle: f64, weight: f64| {
            let (s, c) = angle.sin_cos();
            center + (radial * c + side * s) * (1.0 / weight)
        };
        let mut row = vec![at(from, 1.0)];
        let mut row_weights = vec![w];
        for i in 0..arcs {
            let start = from + step * i as f64;
            row.push(at(start + 0.5 * step, middle));
            row.push(at(start + step, 1.0));
            row_weights.extend([w * middle, w]);
        }
        control_grid.push(row);
        weights.push(row_weights);
    }
    NurbsSurfaceData {
        degree_u: profile.degree,
        degree_v: 2,
        knots_u: profile.knots.clone(),
        knots_v: arc_knots(arcs),
        control_grid,
        weights,
    }
}

/// `(1 - v) a(u) + v b(u)` as one B-spline surface, when both curves share their
/// basis. `None` if they do not.
pub(super) fn ruled(a: &NurbsCurveData, b: &NurbsCurveData) -> Option<NurbsSurfaceData> {
    let unit = |k: &[f64]| -> Vec<f64> {
        let (lo, hi) = (k[0], k[k.len() - 1]);
        k.iter().map(|x| (x - lo) / (hi - lo)).collect()
    };
    let (ka, kb) = (unit(&a.knots), unit(&b.knots));
    let same_basis = a.degree == b.degree
        && ka.len() == kb.len()
        && ka.iter().zip(&kb).all(|(x, y)| (x - y).abs() <= 1e-12)
        && a.weights
            .iter()
            .zip(&b.weights)
            .all(|(x, y)| (x - y).abs() <= 1e-12);
    same_basis.then(|| NurbsSurfaceData {
        degree_u: a.degree,
        degree_v: 1,
        knots_u: ka,
        knots_v: vec![0.0, 0.0, 1.0, 1.0],
        control_grid: a
            .control_points
            .iter()
            .zip(&b.control_points)
            .map(|(&p, &q)| vec![p, q])
            .collect(),
        weights: a.weights.iter().map(|&w| vec![w, w]).collect(),
    })
}

/// The isoparametric curve of `s` at `at`; `along_u` keeps `v` fixed.
pub(super) fn iso_curve(s: &NurbsSurfaceData, along_u: bool, at: f64) -> NurbsCurveData {
    let (knots, degree) = if along_u {
        (&s.knots_v, s.degree_v)
    } else {
        (&s.knots_u, s.degree_u)
    };
    let (nu, nv) = (s.control_grid.len(), s.control_grid[0].len());
    let across = if along_u { nv } else { nu };
    let span = find_knot_span(across, degree, at, knots);
    let basis = occt_core::eval_basis_ders(span, at, degree, 0, knots);
    let count = if along_u { nu } else { nv };
    let (control_points, weights) = (0..count)
        .map(|i| {
            let mut sum = [0.0; 4];
            for (k, &b) in basis[0].iter().enumerate() {
                let j = span - degree + k;
                let (p, w) = if along_u {
                    (s.control_grid[i][j], s.weights[i][j])
                } else {
                    (s.control_grid[j][i], s.weights[j][i])
                };
                let h = homogeneous(p, w);
                for c in 0..4 {
                    sum[c] += b * h[c];
                }
            }
            cartesian(sum)
        })
        .unzip();
    let (knots, degree) = if along_u {
        (&s.knots_u, s.degree_u)
    } else {
        (&s.knots_v, s.degree_v)
    };
    NurbsCurveData {
        degree,
        knots: knots.clone(),
        control_points,
        weights,
    }
}

/// Bicubic patches in power form, `coefficients[i][j][axis][4 q + p]` of `s^p t^q`,
/// as one B-spline with triple interior knots.
pub(super) fn patches(
    tu: &[f64],
    tv: &[f64],
    patch: impl Fn(usize, usize, usize, usize) -> f64,
) -> NurbsSurfaceData {
    let (m, n) = (tu.len() - 1, tv.len() - 1);
    // Power to Bezier conversion on [0, h].
    let bezier = |h: f64| -> [[f64; 4]; 4] {
        [
            [1.0, 0.0, 0.0, 0.0],
            [1.0, h / 3.0, 0.0, 0.0],
            [1.0, 2.0 * h / 3.0, h * h / 3.0, 0.0],
            [1.0, h, h * h, h * h * h],
        ]
    };
    let mut control_grid = vec![vec![Point3::ORIGIN; 3 * n + 1]; 3 * m + 1];
    for i in 0..m {
        let bu = bezier(tu[i + 1] - tu[i]);
        for j in 0..n {
            let bv = bezier(tv[j + 1] - tv[j]);
            for a in 0..4 {
                for b in 0..4 {
                    let value: [f64; 3] = std::array::from_fn(|axis| {
                        let mut sum = 0.0;
                        for (p, &u) in bu[a].iter().enumerate() {
                            for (q, &v) in bv[b].iter().enumerate() {
                                sum += u * v * patch(i, j, axis, 4 * q + p);
                            }
                        }
                        sum
                    });
                    control_grid[3 * i + a][3 * j + b] = Point3::new(value[0], value[1], value[2]);
                }
            }
        }
    }
    let knots = |breaks: &[f64]| {
        let mut k = vec![breaks[0]];
        for &x in breaks {
            k.extend([x; 3]);
        }
        k.extend(breaks.last().copied());
        k
    };
    let weights = vec![vec![1.0; 3 * n + 1]; 3 * m + 1];
    NurbsSurfaceData {
        degree_u: 3,
        degree_v: 3,
        knots_u: knots(tu),
        knots_v: knots(tv),
        control_grid,
        weights,
    }
}
