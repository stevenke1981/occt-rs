//! Homogeneous Bezier pieces of NURBS curves and surfaces. Positive weights
//! make the projected control points a convex hull of each piece.

use occt_core::{KernelError, KernelResult, NurbsCurveData, NurbsSurfaceData};
use occt_math::Point3;

/// Homogeneous control point `(w x, w y, w z, w)`.
pub(super) type H = [f64; 4];

pub(super) fn project(p: H) -> Point3 {
    Point3::new(p[0] / p[3], p[1] / p[3], p[2] / p[3])
}

fn homogeneous(p: Point3, w: f64) -> H {
    [p.x * w, p.y * w, p.z * w, w]
}

fn lerp(a: H, b: H, t: f64) -> H {
    std::array::from_fn(|i| a[i] + (b[i] - a[i]) * t)
}

/// De Casteljau split at `t` of `[0, 1]`.
pub(super) fn split(points: &[H], t: f64) -> (Vec<H>, Vec<H>) {
    let mut work = points.to_vec();
    let n = work.len();
    let mut left = Vec::with_capacity(n);
    let mut right = vec![[0.0; 4]; n];
    for level in 0..n {
        left.push(work[0]);
        right[n - 1 - level] = work[n - 1 - level];
        for i in 0..n - 1 - level {
            work[i] = lerp(work[i], work[i + 1], t);
        }
    }
    (left, right)
}

/// The part of a piece over `[a, b]` of `[0, 1]`.
fn part(points: &[H], a: f64, b: f64) -> Vec<H> {
    let mut out = points.to_vec();
    if b < 1.0 {
        out = split(&out, b).0;
    }
    if a > 0.0 && b > 0.0 {
        out = split(&out, a / b).1;
    }
    out
}

/// A curve piece and its parameter interval.
#[derive(Clone, Debug)]
pub(super) struct BezierCurve {
    pub points: Vec<H>,
    pub range: [f64; 2],
}

/// Bezier control points (`rows` along u, `cols` along v) and their UV box.
#[derive(Clone, Debug)]
pub(super) struct BezierPatch {
    pub rows: usize,
    pub cols: usize,
    pub points: Vec<H>,
    pub u: [f64; 2],
    pub v: [f64; 2],
}

fn invalid(detail: &str) -> KernelError {
    KernelError::UnsupportedOperation {
        detail: format!("exact analysis: {detail}"),
    }
}

/// Control polygons of one Bezier piece over its parameter interval.
type Piece = ([f64; 2], Vec<Vec<H>>);

/// Splits a clamped or unclamped spline into Bezier pieces over its domain.
/// `lines` holds several control polygons sharing one knot vector.
fn decompose(degree: usize, knots: &[f64], lines: Vec<Vec<H>>) -> KernelResult<Vec<Piece>> {
    let count = lines.first().map_or(0, Vec::len);
    if degree == 0 || count <= degree || knots.len() != count + degree + 1 {
        return Err(invalid("malformed spline data"));
    }
    let mut knots = knots.to_vec();
    let mut lines = lines;
    let (start, end) = (knots[degree], knots[count]);
    if end <= start {
        return Err(invalid("empty spline domain"));
    }
    // Raise every break inside and at the ends of the domain to full
    // multiplicity by Boehm insertion.
    let mut breaks = vec![start];
    for &k in &knots {
        if k > start && k < end && breaks.last() != Some(&k) {
            breaks.push(k);
        }
    }
    breaks.push(end);
    for &value in &breaks {
        loop {
            let multiplicity = knots.iter().filter(|&&k| k == value).count();
            if multiplicity >= degree {
                break;
            }
            // Span with knots[span] <= value < knots[span + 1], or the last
            // non-empty span for the end of the domain.
            let span = knots
                .iter()
                .rposition(|&k| k <= value)
                .filter(|&s| s < lines[0].len())
                .or_else(|| knots.iter().position(|&k| k >= value).map(|s| s - 1))
                .ok_or_else(|| invalid("knot span"))?;
            let n = lines[0].len();
            let span = span.min(n - 1 + usize::from(value >= knots[n]));
            for line in &mut lines {
                let mut next = Vec::with_capacity(line.len() + 1);
                for i in 0..=line.len() {
                    if i + degree <= span {
                        next.push(line[i]);
                    } else if i > span - multiplicity {
                        next.push(line[i - 1]);
                    } else {
                        let low = knots[i];
                        let high = knots[i + degree];
                        let t = if high > low {
                            (value - low) / (high - low)
                        } else {
                            0.0
                        };
                        next.push(lerp(line[i - 1], line[i], t));
                    }
                }
                *line = next;
            }
            knots.insert(span + 1, value);
        }
    }
    let mut out = Vec::new();
    for pair in breaks.windows(2) {
        // Index of the last knot equal to the left break.
        let last = knots
            .iter()
            .rposition(|&k| k <= pair[0])
            .ok_or_else(|| invalid("knot span"))?;
        let first = last
            .checked_sub(degree)
            .ok_or_else(|| invalid("knot span"))?;
        if lines.iter().any(|l| first + degree >= l.len()) {
            return Err(invalid("knot span"));
        }
        out.push((
            [pair[0], pair[1]],
            lines
                .iter()
                .map(|l| l[first..=first + degree].to_vec())
                .collect(),
        ));
    }
    Ok(out)
}

pub(super) fn curve_pieces(data: &NurbsCurveData) -> KernelResult<Vec<BezierCurve>> {
    if data.weights.len() != data.control_points.len()
        || data.weights.iter().any(|&w| !w.is_finite() || w <= 0.0)
    {
        return Err(invalid("spline weights must be positive"));
    }
    let line = data
        .control_points
        .iter()
        .zip(&data.weights)
        .map(|(&p, &w)| homogeneous(p, w))
        .collect();
    Ok(decompose(data.degree, &data.knots, vec![line])?
        .into_iter()
        .filter_map(|(range, mut lines)| lines.pop().map(|points| BezierCurve { points, range }))
        .collect())
}

/// The part of a curve piece over `[a, b]`, if they overlap.
pub(super) fn clip_curve(piece: &BezierCurve, a: f64, b: f64) -> Option<BezierCurve> {
    let [lo, hi] = piece.range;
    let (from, to) = (a.max(lo), b.min(hi));
    if to - from <= 1e-12 * (hi - lo) {
        return None;
    }
    let points = part(
        &piece.points,
        (from - lo) / (hi - lo),
        (to - lo) / (hi - lo),
    );
    Some(BezierCurve {
        points,
        range: [from, to],
    })
}

pub(super) fn surface_patches(data: &NurbsSurfaceData) -> KernelResult<Vec<BezierPatch>> {
    let rows = data.control_grid.len();
    let cols = data.control_grid.first().map_or(0, Vec::len);
    if rows == 0
        || cols == 0
        || data.weights.len() != rows
        || data.control_grid.iter().any(|r| r.len() != cols)
        || data.weights.iter().any(|r| r.len() != cols)
        || data
            .weights
            .iter()
            .flatten()
            .any(|&w| w.is_nan() || w <= 0.0)
    {
        return Err(invalid("malformed spline surface data"));
    }
    // Lines along u, one per v column.
    let along_u: Vec<Vec<H>> = (0..cols)
        .map(|j| {
            (0..rows)
                .map(|i| homogeneous(data.control_grid[i][j], data.weights[i][j]))
                .collect()
        })
        .collect();
    let mut out = Vec::new();
    for (u, columns) in decompose(data.degree_u, &data.knots_u, along_u)? {
        let along_v: Vec<Vec<H>> = (0..=data.degree_u)
            .map(|i| columns.iter().map(|c| c[i]).collect())
            .collect();
        for (v, lines) in decompose(data.degree_v, &data.knots_v, along_v)? {
            out.push(BezierPatch {
                rows: data.degree_u + 1,
                cols: data.degree_v + 1,
                points: lines.into_iter().flatten().collect(),
                u,
                v,
            });
        }
    }
    Ok(out)
}

impl BezierPatch {
    fn row(&self, i: usize) -> &[H] {
        &self.points[i * self.cols..(i + 1) * self.cols]
    }

    fn column(&self, j: usize) -> Vec<H> {
        (0..self.rows)
            .map(|i| self.points[i * self.cols + j])
            .collect()
    }

    fn map_rows(&self, f: impl Fn(&[H]) -> Vec<H>) -> Vec<H> {
        (0..self.rows).flat_map(|i| f(self.row(i))).collect()
    }

    /// Row-major points from columns.
    fn weave(&self, columns: &[Vec<H>]) -> Vec<H> {
        (0..self.rows)
            .flat_map(|i| columns.iter().map(move |c| c[i]))
            .collect()
    }

    /// Halves in `u` (`axis == 0`) or `v`.
    pub fn halves(&self, axis: usize) -> [Self; 2] {
        let mut low = self.clone();
        let mut high = self.clone();
        if axis == 0 {
            let columns: Vec<_> = (0..self.cols)
                .map(|j| split(&self.column(j), 0.5))
                .collect();
            let (a, b): (Vec<_>, Vec<_>) = columns.into_iter().unzip();
            low.points = self.weave(&a);
            high.points = self.weave(&b);
            let mid = 0.5 * (self.u[0] + self.u[1]);
            low.u[1] = mid;
            high.u[0] = mid;
        } else {
            low.points = self.map_rows(|r| split(r, 0.5).0);
            high.points = self.map_rows(|r| split(r, 0.5).1);
            let mid = 0.5 * (self.v[0] + self.v[1]);
            low.v[1] = mid;
            high.v[0] = mid;
        }
        [low, high]
    }

    /// The part inside the UV box, if they overlap.
    pub fn clip(&self, u: [f64; 2], v: [f64; 2]) -> Option<Self> {
        let cut = |own: [f64; 2], want: [f64; 2]| {
            let from = own[0].max(want[0]);
            let to = own[1].min(want[1]);
            if to - from > 1e-12 * (own[1] - own[0]) {
                Some([from, to])
            } else {
                None
            }
        };
        let (cu, cv) = (cut(self.u, u)?, cut(self.v, v)?);
        let unit = |own: [f64; 2], c: [f64; 2]| {
            let w = own[1] - own[0];
            ((c[0] - own[0]) / w, (c[1] - own[0]) / w)
        };
        let mut out = self.clone();
        let (a, b) = unit(self.v, cv);
        out.points = out.map_rows(|r| part(r, a, b));
        let (a, b) = unit(self.u, cu);
        let columns: Vec<_> = (0..out.cols).map(|j| part(&out.column(j), a, b)).collect();
        out.points = out.weave(&columns);
        out.u = cu;
        out.v = cv;
        Some(out)
    }
}
