//! Forma's spline surfaces: the rational bicubic Bezier patch with its
//! sub-domain and rectangular hole, and the any-degree NURBS net with polygon
//! or spline trim loops. Faces are written as trimmed STEP surfaces and read
//! back, so their edges carry the exact UV curves.

use std::ops::Range;

use occt_core::{Curve3d, NurbsCurveData, NurbsSurfaceData};
use occt_geom::BSplineCurve3d;
use occt_io::StepNurbsFace;
use occt_math::{Point3, Trsf};

use super::json::Value;
use super::{Refusal, require};
use crate::exchange::ShapeSet;

/// A control point times its weight, and the weight.
type Pole = [f64; 4];

const BAD_NET: &str = "曲面節點無效";
const BAD_HOLE: &str = "無效的修剪邊界";

fn mix(a: Pole, b: Pole, t: f64) -> Pole {
    std::array::from_fn(|k| a[k] * (1.0 - t) + b[k] * t)
}

fn weighted(p: Point3, w: f64) -> Result<Pole, Refusal> {
    require(
        w.is_finite() && w > 0.0 && p.x.is_finite() && p.y.is_finite() && p.z.is_finite(),
        "曲面控制網無效",
    )?;
    Ok([p.x * w, p.y * w, p.z * w, w])
}

fn split_pole(q: Pole) -> (Point3, f64) {
    (Point3::new(q[0] / q[3], q[1] / q[3], q[2] / q[3]), q[3])
}

/// Inserts knots until the start of the domain has multiplicity `degree`, then
/// drops what lies before it.
fn clamp_start(poles: &mut Vec<Pole>, knots: &mut Vec<f64>, degree: usize) {
    let a = knots[degree];
    let mut multiplicity = knots.iter().filter(|&&k| k == a).count();
    while multiplicity < degree {
        let span = knots.iter().rposition(|&k| k <= a).unwrap_or(degree);
        let mut next = Vec::with_capacity(poles.len() + 1);
        for i in 0..=poles.len() {
            next.push(if i + degree <= span {
                poles[i]
            } else if i + multiplicity <= span {
                let alpha = (a - knots[i]) / (knots[i + degree] - knots[i]);
                mix(poles[i - 1], poles[i], alpha)
            } else {
                poles[i - 1]
            });
        }
        *poles = next;
        knots.insert(span + 1, a);
        multiplicity += 1;
    }
    let last = knots.iter().rposition(|&k| k <= a).unwrap_or(degree);
    let drop = last - degree;
    poles.drain(..drop);
    knots.drain(..drop);
    knots[0] = a;
}

/// An equivalent spline whose end knots have multiplicity `degree + 1`.
fn clamp(poles: &mut Vec<Pole>, knots: &mut Vec<f64>, degree: usize) {
    for _ in 0..2 {
        clamp_start(poles, knots, degree);
        poles.reverse();
        knots.reverse();
        knots.iter_mut().for_each(|k| *k = -*k);
    }
}

/// The checks Open CASCADE makes on a knot vector written with repetitions.
fn check_axis(knots: &[f64], degree: usize, poles: usize, most: usize) -> Result<(), Refusal> {
    require(
        (1..=25).contains(&degree)
            && poles > degree
            && poles <= most
            && knots.len() == poles + degree + 1
            && knots.iter().all(|k| k.is_finite())
            && knots.windows(2).all(|w| w[0] <= w[1])
            && knots[degree] < knots[poles],
        BAD_NET,
    )?;
    let mut run = 1;
    for i in 1..knots.len() {
        run = if knots[i] == knots[i - 1] { run + 1 } else { 1 };
        let interior = knots[i] > knots[0] && knots[i] < knots[knots.len() - 1];
        require(run <= degree + usize::from(!interior), BAD_NET)?;
    }
    Ok(())
}

/// A rational spline surface with clamped knots; `grid[i]` runs along V.
struct Surface {
    degree: [usize; 2],
    knots: [Vec<f64>; 2],
    grid: Vec<Vec<Pole>>,
}

fn transposed(grid: &[Vec<Pole>]) -> Vec<Vec<Pole>> {
    let columns = grid.first().map_or(0, Vec::len);
    (0..columns)
        .map(|j| grid.iter().map(|row| row[j]).collect())
        .collect()
}

impl Surface {
    fn clamped(mut self) -> Self {
        // Each pass clamps along the second index, then swaps the indices.
        for axis in [1, 0] {
            let mut knots = self.knots[axis].clone();
            for row in &mut self.grid {
                knots.clone_from(&self.knots[axis]);
                clamp(row, &mut knots, self.degree[axis]);
            }
            self.knots[axis] = knots;
            self.grid = transposed(&self.grid);
        }
        self
    }

    fn domain(&self) -> [[f64; 2]; 2] {
        [0, 1].map(|a| {
            let k = &self.knots[a];
            [k[0], k[k.len() - 1]]
        })
    }

    fn data(&self) -> NurbsSurfaceData {
        let split: Vec<Vec<(Point3, f64)>> = self
            .grid
            .iter()
            .map(|row| row.iter().copied().map(split_pole).collect())
            .collect();
        NurbsSurfaceData {
            degree_u: self.degree[0],
            degree_v: self.degree[1],
            knots_u: self.knots[0].clone(),
            knots_v: self.knots[1].clone(),
            control_grid: split
                .iter()
                .map(|r| r.iter().map(|p| p.0).collect())
                .collect(),
            weights: split
                .iter()
                .map(|r| r.iter().map(|p| p.1).collect())
                .collect(),
        }
    }
}

fn line(a: [f64; 2], b: [f64; 2]) -> NurbsCurveData {
    NurbsCurveData {
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        control_points: vec![Point3::new(a[0], a[1], 0.0), Point3::new(b[0], b[1], 0.0)],
        weights: vec![1.0, 1.0],
    }
}

fn polygon(ring: &[[f64; 2]]) -> Vec<NurbsCurveData> {
    (0..ring.len())
        .map(|i| line(ring[i], ring[(i + 1) % ring.len()]))
        .collect()
}

fn build(
    set: &mut ShapeSet,
    surface: &Surface,
    outer: Vec<NurbsCurveData>,
    holes: Vec<Vec<NurbsCurveData>>,
) -> Result<Range<usize>, Refusal> {
    let failed = "曲面邊線建立失敗";
    let face = StepNurbsFace {
        surface: surface.data(),
        outer,
        holes,
        forward: true,
    };
    let text = occt_io::write_step_trimmed_nurbs(std::slice::from_ref(&face), "")
        .map_err(|e| Refusal::kernel(failed, &e))?;
    set.append_bytes(text.as_bytes(), Some(std::path::Path::new("input.step")))
        .map_err(|e| Refusal::kernel(failed, &e))
}

/// The values of a cubic Bezier's blossom at `args`.
fn blossom(points: [Pole; 4], args: [f64; 3]) -> Pole {
    let mut level = points;
    for (step, &t) in args.iter().enumerate() {
        for i in 0..3 - step {
            level[i] = mix(level[i], level[i + 1], t);
        }
    }
    level[0]
}

/// The part of a cubic Bezier between `a` and `b`, as `Segment` computes it.
fn segment(points: [Pole; 4], a: f64, b: f64) -> [Pole; 4] {
    [[a, a, a], [a, a, b], [a, b, b], [b, b, b]].map(|args| blossom(points, args))
}

/// The patch of `{"poles", "domain", "hole"}`. Forma's display faces follow
/// dv x du, so pole `k` is row `k / 4`, column `k % 4` of the surface.
pub(super) fn patch(
    set: &mut ShapeSet,
    data: &Value,
    trsf: &Trsf,
) -> Result<Range<usize>, Refusal> {
    let poles = data.field("poles")?.arr()?;
    require(poles.len() == 16, "曲面片需要 16 個控制點")?;
    let mut flat = Vec::with_capacity(16);
    for pole in poles {
        let [x, y, z, w] = pole.tuple()?;
        flat.push(weighted(trsf.apply_point(Point3::new(x, y, z)), w)?);
    }
    let mut grid: Vec<Vec<Pole>> = flat.chunks(4).map(<[Pole]>::to_vec).collect();
    // The domain is Forma's [u0, v0, u1, v1]; the surface's U is Forma's v.
    let [u0, v0, u1, v1] = data.field("domain")?.tuple()?;
    if [u0, v0, u1, v1] != [0.0, 0.0, 1.0, 1.0] {
        require(
            0.0 <= u0 && u0 < u1 && u1 <= 1.0 && 0.0 <= v0 && v0 < v1 && v1 <= 1.0,
            "無效的曲面參數範圍",
        )?;
        for (a, b) in [(u0, u1), (v0, v1)] {
            for row in &mut grid {
                let quad = std::array::from_fn(|k| row[k]);
                *row = segment(quad, a, b).to_vec();
            }
            grid = transposed(&grid);
        }
    }
    let surface = Surface {
        degree: [3, 3],
        knots: [[v0, v1], [u0, u1]].map(|[a, b]| vec![a, a, a, a, b, b, b, b]),
        grid,
    };
    let outer = polygon(&[[v0, u0], [v1, u0], [v1, u1], [v0, u1]]);
    let mut holes = Vec::new();
    let hole = data.field("hole")?;
    if hole.truthy() {
        let [a, b, c, d] = hole.tuple()?;
        require(
            u0 < a && a < c && c < u1 && v0 < b && b < d && d < v1,
            BAD_HOLE,
        )?;
        holes.push(polygon(&[[b, a], [b, c], [d, c], [d, a]]));
    }
    build(set, &surface, outer, holes)
}

fn net_surface(data: &Value) -> Result<Surface, Refusal> {
    let [degree_u, degree_v] = data.field("degree")?.tuple()?;
    let degree = [degree_u as usize, degree_v as usize];
    let knots = data.field("knots")?.arr()?;
    require(knots.len() == 2, BAD_NET)?;
    let knots = [knots[0].nums()?, knots[1].nums()?];
    let mut grid = Vec::new();
    for row in data.field("rows")?.arr()? {
        let mut out = Vec::new();
        for pole in row.arr()? {
            let [x, y, z, w] = pole.tuple()?;
            out.push(weighted(Point3::new(x, y, z), w)?);
        }
        grid.push(out);
    }
    let columns = grid.first().map_or(0, Vec::len);
    require(grid.iter().all(|r| r.len() == columns), "曲面控制網無效")?;
    check_axis(&knots[0], degree[0], grid.len(), 256)?;
    check_axis(&knots[1], degree[1], columns, 256)?;
    Ok(Surface {
        degree,
        knots,
        grid,
    }
    .clamped())
}

/// Moves a UV point that rounding left outside the domain back onto it.
fn inside(p: [f64; 2], domain: [[f64; 2]; 2]) -> Result<[f64; 2], Refusal> {
    let mut out = p;
    for (value, [a, b]) in out.iter_mut().zip(domain) {
        let slack = 1e-8 * (b - a).max(1.0);
        require(
            *value >= a - slack && *value <= b + slack,
            "修剪邊界超出曲面範圍",
        )?;
        *value = value.clamp(a, b);
    }
    Ok(out)
}

fn polygon_ring(
    value: &Value,
    outer: bool,
    domain: [[f64; 2]; 2],
) -> Result<Vec<NurbsCurveData>, Refusal> {
    let mut ring = Vec::new();
    for p in value.arr()? {
        ring.push(inside(p.tuple()?, domain)?);
    }
    require(ring.len() >= 3, "修剪邊界不連續")?;
    require(
        (0..ring.len()).all(|i| ring[i] != ring[(i + 1) % ring.len()]),
        "修剪邊界不連續",
    )?;
    let area: f64 = (0..ring.len())
        .map(|i| {
            let (a, b) = (ring[i], ring[(i + 1) % ring.len()]);
            a[0] * b[1] - a[1] * b[0]
        })
        .sum();
    require(area.abs() > 1e-12, "UV 邊界面積為零")?;
    if (area < 0.0) == outer {
        ring.reverse();
    }
    Ok(polygon(&ring))
}

/// A clamped spline through `[x, y, z, weight]` control points and `knots`.
pub(super) struct Spline {
    pub degree: usize,
    pub knots: Vec<f64>,
    pub points: Vec<Point3>,
    pub weights: Vec<f64>,
}

impl Spline {
    /// Reads `{"degree", "poles", "knots"}`; a pole is its coordinates and
    /// weight, two coordinates for a UV curve.
    pub fn read(value: &Value) -> Result<Self, Refusal> {
        let degree = value.field("degree")?.num()? as usize;
        let mut knots = value.field("knots")?.nums()?;
        let mut poles = Vec::new();
        for pole in value.field("poles")?.arr()? {
            let n = pole.nums()?;
            let (point, w) = match n[..] {
                [x, y, w] => (Point3::new(x, y, 0.0), w),
                [x, y, z, w] => (Point3::new(x, y, z), w),
                _ => return Err(Refusal::new(BAD_NET)),
            };
            poles.push(weighted(point, w)?);
        }
        check_axis(&knots, degree, poles.len(), 512)?;
        clamp(&mut poles, &mut knots, degree);
        let (points, weights) = poles.into_iter().map(split_pole).unzip();
        Ok(Self {
            degree,
            knots,
            points,
            weights,
        })
    }

    pub fn curve(&self) -> Result<BSplineCurve3d, Refusal> {
        BSplineCurve3d::new(
            self.degree,
            self.knots.clone(),
            self.points.clone(),
            self.weights.clone(),
        )
        .map_err(|e| Refusal::kernel(BAD_NET, &e))
    }

    fn reverse(&mut self) {
        let sum = self.knots[0] + self.knots[self.knots.len() - 1];
        self.knots.reverse();
        self.knots.iter_mut().for_each(|k| *k = sum - *k);
        self.points.reverse();
        self.weights.reverse();
    }
}

fn spline_ring(
    value: &Value,
    outer: bool,
    domain: [[f64; 2]; 2],
) -> Result<Vec<NurbsCurveData>, Refusal> {
    let mut spline = Spline::read(value)?;
    let n = spline.points.len();
    require(
        spline.points[0].distance(spline.points[n - 1]) <= 1e-7,
        "修剪線需封閉",
    )?;
    spline.points[n - 1] = spline.points[0];
    for p in &mut spline.points {
        let [u, v] = inside([p.x, p.y], domain)?;
        *p = Point3::new(u, v, 0.0);
    }
    let curve = spline.curve()?;
    let span = curve.domain();
    let samples: Vec<Point3> = (0..=128)
        .map(|k| curve.point(span.lerp(f64::from(k) / 128.0)))
        .collect();
    let area: f64 = samples
        .windows(2)
        .map(|w| w[0].x * w[1].y - w[0].y * w[1].x)
        .sum();
    require(area.abs() > 1e-12, "修剪環面積過小")?;
    if (area < 0.0) == outer {
        spline.reverse();
    }
    Ok(vec![NurbsCurveData {
        degree: spline.degree,
        knots: spline.knots,
        control_points: spline.points,
        weights: spline.weights,
    }])
}

/// The face of a `net`: spline loops replace polygon loops, as in the worker.
pub(super) fn net(set: &mut ShapeSet, data: &Value) -> Result<Range<usize>, Refusal> {
    let surface = net_surface(data)?;
    let domain = surface.domain();
    let list = |key: &str| data.get(key).map_or(Ok(&[][..]), Value::arr);
    let splines = list("splines")?;
    let trim = list("trim")?;
    let mut rings = Vec::new();
    if !splines.is_empty() {
        for (i, loop_) in splines.iter().enumerate() {
            rings.push(spline_ring(loop_, i == 0, domain)?);
        }
    } else {
        for (i, ring) in trim.iter().enumerate() {
            rings.push(polygon_ring(ring, i == 0, domain)?);
        }
    }
    if rings.is_empty() {
        let [[a, b], [c, d]] = domain;
        rings.push(polygon(&[[a, c], [b, c], [b, d], [a, d]]));
    }
    let outer = rings.remove(0);
    build(set, &surface, outer, rings)
}
