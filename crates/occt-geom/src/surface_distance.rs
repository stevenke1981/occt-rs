//! Bounded closest-point search on two rectangular, untrimmed NURBS parameter domains.

mod bounded;

pub use bounded::{
    BezierFace, BezierTrim, BoundedSurfaceClosestPair, closest_bezier_faces,
    closest_trimmed_bezier_surfaces,
};

use crate::BSplineSurface;
use occt_core::{KernelError, KernelResult, ParamRange, Surface};
use occt_math::{Point3, Vec3};

const STARTS: usize = 12;
const ITERATIONS: usize = 48;
const BACKTRACKS: usize = 16;

type Parameters = [f64; 4];

/// A pair of points evaluated on the original NURBS surfaces, with native-domain UVs.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SurfaceClosestPair {
    pub a: Point3,
    pub b: Point3,
    pub uv_a: [f64; 2],
    pub uv_b: [f64; 2],
    pub distance: f64,
}

#[derive(Clone, Copy)]
struct Seed {
    uv: Parameters,
    squared: f64,
}

struct Domain<'a> {
    surface: &'a BSplineSurface,
    ranges: [ParamRange; 2],
}

impl<'a> Domain<'a> {
    fn new(surface: &'a BSplineSurface) -> Self {
        let domain = surface.domain();
        Self {
            surface,
            ranges: [domain.u, domain.v],
        }
    }

    fn uv(&self, [u, v]: [f64; 2]) -> [f64; 2] {
        let values = [u, v];
        std::array::from_fn(|i| {
            let t = values[i];
            let range = self.ranges[i];
            if t == 1.0 {
                range.end
            } else {
                range.clamp(range.start + t * range.length())
            }
        })
    }

    fn point(&self, uv: [f64; 2]) -> Point3 {
        let [u, v] = self.uv(uv);
        self.surface.point(u, v)
    }

    fn jet(&self, uv: [f64; 2]) -> (Point3, [Vec3; 5]) {
        let [u, v] = self.uv(uv);
        let (p, derivatives) = self.surface.point_and_partials::<3>(u, v);
        let [du, dv] = self.ranges.map(|r| r.length());
        (
            p,
            [
                derivatives[0] * du,
                derivatives[1] * dv,
                derivatives[2] * du * du,
                derivatives[3] * du * dv,
                derivatives[4] * dv * dv,
            ],
        )
    }

    fn on_crease(&self, uv: [f64; 2]) -> [bool; 2] {
        let axes = [
            (self.surface.knots_u(), self.surface.degree_u()),
            (self.surface.knots_v(), self.surface.degree_v()),
        ];
        let knots = self.uv(uv);
        std::array::from_fn(|i| {
            if uv[i] == 0.0 || uv[i] == 1.0 {
                return false;
            }
            let (axis, degree) = axes[i];
            let knot = knots[i];
            let epsilon = 4.0 * f64::EPSILON * knot.abs().max(self.ranges[i].length());
            let first = axis.partition_point(|&value| value < knot - epsilon);
            axis.get(first + degree - 1)
                .is_some_and(|&value| value <= knot + epsilon)
        })
    }

    fn samples(&self) -> Vec<Sample> {
        let [u, v] = [
            sample_axis(self.ranges[0], self.surface.knots_u()),
            sample_axis(self.ranges[1], self.surface.knots_v()),
        ];
        let mut points = Vec::with_capacity(u.len() * v.len());
        for &u in &u {
            for &v in &v {
                let uv = [u, v];
                points.push(Sample {
                    uv,
                    point: self.point(uv),
                    cell: ((u * 4.0) as usize).min(3) * 4 + ((v * 4.0) as usize).min(3),
                });
            }
        }
        points
    }
}

struct Sample {
    uv: [f64; 2],
    point: Point3,
    cell: usize,
}

fn sample_axis(range: ParamRange, knots: &[f64]) -> Vec<f64> {
    const EXTRA_SPANS: usize = 6;
    let mut values = vec![0.0, 0.25, 0.5, 0.75, 1.0];
    let spans = knots
        .windows(2)
        .filter(|w| w[0] >= range.start && w[1] <= range.end && w[0] < w[1]);
    let stride = spans.clone().count().div_ceil(EXTRA_SPANS).max(1);
    for span in spans.step_by(stride) {
        let lo = (span[0] - range.start) / range.length();
        let hi = (span[1] - range.start) / range.length();
        values.extend([lo, (lo + hi) * 0.5, hi]);
    }
    values.sort_unstable_by(f64::total_cmp);
    values.dedup();
    values
}

/// Searches for a close pair of points on two untrimmed B-spline/NURBS patches.
///
/// The bounded search ranks knot-aware sample pairs, then refines candidates on the continuous
/// geometry with analytic derivatives. Closed parameter bounds include edge and corner witnesses.
/// The finite sampling and refinement budgets can miss narrow basins or unresolved knot creases.
/// This routine provides an upper bound on the true global distance; it does not certify global
/// optimality or disjointness. Trimming and topology are outside this patch-level API.
pub fn closest_bspline_surfaces(
    first: &BSplineSurface,
    second: &BSplineSurface,
) -> KernelResult<SurfaceClosestPair> {
    let [a, b] = [Domain::new(first), Domain::new(second)];
    let bad = || KernelError::InvalidParameter {
        context: "closest_bspline_surfaces",
        detail: "surface domains and an evaluated distance must be finite".into(),
    };
    if a.ranges
        .iter()
        .chain(&b.ranges)
        .any(|r| !r.length().is_finite())
    {
        return Err(bad());
    }

    let mut cells = [None::<Seed>; 256];
    let samples_b = b.samples();
    for s in a.samples() {
        for t in &samples_b {
            let squared = s.point.distance_squared(t.point);
            let cell = &mut cells[s.cell * 16 + t.cell];
            if squared.is_finite() && cell.is_none_or(|prev| squared < prev.squared) {
                let [u, v] = s.uv;
                let [r, q] = t.uv;
                *cell = Some(Seed {
                    uv: [u, v, r, q],
                    squared,
                });
            }
        }
    }
    let mut starts: Vec<_> = cells.into_iter().flatten().collect();
    starts.sort_unstable_by(|s, t| s.squared.total_cmp(&t.squared));
    let mut best = *starts.first().ok_or_else(bad)?;
    for start in starts.into_iter().take(STARTS) {
        if best.squared == 0.0 {
            break;
        }
        let [u, v, r, s] = start.uv;
        let [u_crease, v_crease] = a.on_crease([u, v]);
        let [r_crease, s_crease] = b.on_crease([r, s]);
        let fixed = [u_crease, v_crease, r_crease, s_crease];
        let start = if fixed.contains(&true) {
            // At a C0 knot the one-sided derivative may point uphill. First
            // improve the other coordinates along that crease, then release it.
            refine(&a, &b, start, fixed)
        } else {
            start
        };
        let result = refine(&a, &b, start, [false; 4]);
        if result.squared < best.squared {
            best = result;
        }
    }
    let [u, v, r, s] = best.uv;
    let (p, q) = (a.point([u, v]), b.point([r, s]));
    Ok(SurfaceClosestPair {
        a: p,
        b: q,
        uv_a: a.uv([u, v]),
        uv_b: b.uv([r, s]),
        distance: p.distance(q),
    })
}

fn refine(a: &Domain<'_>, b: &Domain<'_>, mut best: Seed, fixed: [bool; 4]) -> Seed {
    for _ in 0..ITERATIONS {
        let [u, v, r, s] = best.uv;
        let (p, [du, dv, duu, duv, dvv]) = a.jet([u, v]);
        let (q, [dr, ds, drr, drs, dss]) = b.jet([r, s]);
        let residual = p - q;
        let tangents = [du, dv, -dr, -ds];
        // Equilibrate the four parameter axes independently. In this basis the
        // damping on a long tangent does not suppress motion on a short tangent.
        let scales = tangents.map(|tangent| {
            let norm = tangent.norm();
            if norm.is_finite() && norm >= f64::MIN_POSITIVE {
                norm
            } else {
                1.0
            }
        });
        let partials: [Vec3; 4] = std::array::from_fn(|i| tangents[i] / scales[i]);
        let gradient = partials.map(|d| d.dot(residual));
        if gradient.iter().any(|g| !g.is_finite()) {
            break;
        }

        // A coordinate at an active boundary may move only in the feasible direction.
        let active: [bool; 4] = std::array::from_fn(|i| {
            fixed[i]
                || (best.uv[i] == 0.0 && gradient[i] >= 0.0)
                || (best.uv[i] == 1.0 && gradient[i] <= 0.0)
        });
        let normal = partials.map(|d| partials.map(|e| d.dot(e)));
        let mut hessian = normal;
        for (i, j, derivative) in [
            (0, 0, duu),
            (0, 1, duv),
            (1, 1, dvv),
            (2, 2, -drr),
            (2, 3, -drs),
            (3, 3, -dss),
        ] {
            hessian[i][j] += residual.dot(derivative / scales[i] / scales[j]);
            hessian[j][i] = hessian[i][j];
        }
        let direction = |matrix| {
            solve(matrix, gradient, active).map(|step| std::array::from_fn(|i| step[i] / scales[i]))
        };
        let gradient_step = std::array::from_fn(|i| {
            if active[i] {
                0.0
            } else {
                -gradient[i] / scales[i]
            }
        });
        let next = direction(hessian)
            .and_then(|step| line_search(a, b, best, step))
            .or_else(|| direction(normal).and_then(|step| line_search(a, b, best, step)))
            .or_else(|| line_search(a, b, best, gradient_step));
        let Some(next) = next else {
            break;
        };
        let motion = next
            .uv
            .iter()
            .zip(best.uv)
            .fold(0.0_f64, |max, (x, y)| max.max((x - y).abs()));
        best = next;
        if motion <= 1e-11 || best.squared == 0.0 {
            break;
        }
    }
    best
}

fn solve(matrix: [[f64; 4]; 4], gradient: Parameters, active: [bool; 4]) -> Option<Parameters> {
    // Cholesky with a small diagonal regularizer for coincident tangents and collapsed UVs.
    // A non-positive curvature pivot selects a Gauss-Newton or projected gradient step instead.
    let mut lower = [[0.0; 4]; 4];
    let mut rhs = [0.0; 4];
    for (i, (&fixed, row)) in active.iter().zip(matrix.iter()).enumerate() {
        if fixed {
            lower[i][i] = 1.0;
            continue;
        }
        for (j, &coefficient) in row.iter().enumerate().take(i + 1) {
            if active[j] {
                continue;
            }
            let product: f64 = lower[i][..j]
                .iter()
                .zip(&lower[j][..j])
                .map(|(a, b)| a * b)
                .sum();
            let remainder = coefficient - product;
            lower[i][j] = if i == j {
                let pivot = remainder + 1e-10;
                if !pivot.is_finite() || pivot <= 0.0 {
                    return None;
                }
                pivot.sqrt()
            } else {
                remainder / lower[j][j]
            };
        }
        rhs[i] = (-gradient[i]
            - lower[i][..i]
                .iter()
                .zip(&rhs[..i])
                .map(|(a, b)| a * b)
                .sum::<f64>())
            / lower[i][i];
    }

    let mut step = [0.0; 4];
    for (i, &target) in rhs.iter().enumerate().rev() {
        step[i] = (target
            - lower[i + 1..]
                .iter()
                .zip(&step[i + 1..])
                .map(|(row, t)| row[i] * t)
                .sum::<f64>())
            / lower[i][i];
    }
    Some(step)
}

fn line_search(a: &Domain<'_>, b: &Domain<'_>, best: Seed, step: Parameters) -> Option<Seed> {
    let magnitude = step.iter().fold(0.0_f64, |max, x| max.max(x.abs()));
    if !magnitude.is_finite() || magnitude <= 1e-13 {
        return None;
    }
    let mut factor = 0.5 / magnitude.max(0.5);
    for _ in 0..BACKTRACKS {
        let uv = std::array::from_fn(|i| (best.uv[i] + factor * step[i]).clamp(0.0, 1.0));
        if uv == best.uv {
            return None;
        }
        let [u, v, r, s] = uv;
        let squared = a.point([u, v]).distance_squared(b.point([r, s]));
        if squared < best.squared {
            return Some(Seed { uv, squared });
        }
        factor *= 0.5;
    }
    None
}
