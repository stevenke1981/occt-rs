//! The path of the centre of a ball rolling on two surfaces, and the blend
//! surface skinned through its cross sections.

use occt_core::KernelResult;
use occt_math::{Mat3, Point3, Vec3};

use super::carrier::Carrier;
use super::{too_large, unsupported};

/// Largest accepted distance of the spline blend from the true envelope.
pub(super) const TOLERANCE: f64 = 2e-7;
/// Integration steps along the whole path.
const STEPS: usize = 2048;

/// A position of the ball.
#[derive(Debug, Clone, Copy)]
pub(super) struct Section {
    pub centre: Point3,
    pub contact: [Point3; 2],
    hint: [[f64; 2]; 2],
    tangent: Vec3,
}

pub(super) struct Spine<'a> {
    carriers: &'a [Carrier; 2],
    /// Signed distance of the centre from both surfaces.
    offset: f64,
    nodes: Vec<Section>,
    step: f64,
    pub length: f64,
}

impl Spine<'_> {
    pub fn radius(&self) -> f64 {
        self.offset.abs()
    }

    /// Projects `guess` onto both offset surfaces, keeping it in the plane
    /// through `guess` with normal `across`, or by the shortest steps.
    fn correct(
        carriers: &[Carrier; 2],
        offset: f64,
        guess: Point3,
        across: Option<Vec3>,
        mut hint: [[f64; 2]; 2],
    ) -> KernelResult<Section> {
        let mut o = guess;
        for _ in 0..40 {
            let (d0, n0) = carriers[0].distance(o, &mut hint[0])?;
            let (d1, n1) = carriers[1].distance(o, &mut hint[1])?;
            let along = match across {
                Some(along) => along,
                None => n0
                    .cross(n1)
                    .try_normalize()
                    .ok_or_else(|| too_large("the ball touches both faces the same way"))?
                    .as_vec(),
            };
            let plane = across.map_or(0.0, |a| (o - guess).dot(a));
            let residual = Vec3::new(d0 - offset, d1 - offset, plane);
            if residual.norm() < 1e-12 * (1.0 + offset.abs()) {
                let tangent = n0
                    .cross(n1)
                    .try_normalize()
                    .ok_or_else(|| too_large("the ball touches both faces the same way"))?
                    .as_vec();
                let tangent = if across.is_some() && tangent.dot(along) < 0.0 {
                    -tangent
                } else {
                    tangent
                };
                return Ok(Section {
                    centre: o,
                    contact: [o - n0 * offset, o - n1 * offset],
                    hint,
                    tangent,
                });
            }
            let matrix = Mat3::new([n0.to_array(), n1.to_array(), along.to_array()]);
            let inverse = matrix
                .try_inverse()
                .ok_or_else(|| too_large("the ball touches both faces the same way"))?;
            let step = inverse.mul_vec(residual);
            if step.norm() > 4.0 * offset.abs() {
                return Err(too_large("no ball of this radius follows the edge"));
            }
            o = o - step;
        }
        Err(too_large("no ball of this radius follows the edge"))
    }

    /// One fourth-order step of length `h` from `from`.
    fn advance(
        carriers: &[Carrier; 2],
        offset: f64,
        from: &Section,
        h: f64,
    ) -> KernelResult<Section> {
        let slope = |at: Point3, hint: [[f64; 2]; 2]| -> KernelResult<Vec3> {
            let mut hint = hint;
            let (_, n0) = carriers[0].distance(at, &mut hint[0])?;
            let (_, n1) = carriers[1].distance(at, &mut hint[1])?;
            let t = n0
                .cross(n1)
                .try_normalize()
                .ok_or_else(|| too_large("the ball touches both faces the same way"))?
                .as_vec();
            Ok(if t.dot(from.tangent) < 0.0 { -t } else { t })
        };
        let k1 = from.tangent;
        let k2 = slope(from.centre + k1 * (0.5 * h), from.hint)?;
        let k3 = slope(from.centre + k2 * (0.5 * h), from.hint)?;
        let k4 = slope(from.centre + k3 * h, from.hint)?;
        let guess = from.centre + (k1 + k2 * 2.0 + k3 * 2.0 + k4) * (h / 6.0);
        let next = Self::correct(carriers, offset, guess, Some(k4), from.hint)?;
        if next.tangent.dot(from.tangent) < 0.9 {
            return Err(too_large("the path of the ball turns too sharply"));
        }
        Ok(next)
    }

    /// Follows the ball from beside `start`, heading along `forward`, until it
    /// returns. `around` is the length of the edge being blended.
    pub fn trace<'a>(
        carriers: &'a [Carrier; 2],
        offset: f64,
        start: Point3,
        forward: Vec3,
        around: f64,
    ) -> KernelResult<Spine<'a>> {
        // Grow the ball from a point on the edge, so that it stays the one
        // resting there.
        let mut first = Section {
            centre: start,
            contact: [start; 2],
            hint: [carriers[0].locate(start), carriers[1].locate(start)],
            tangent: forward,
        };
        const GROWTH: usize = 32;
        for k in 1..=GROWTH {
            let grown = offset * k as f64 / GROWTH as f64;
            let mut hint = first.hint;
            let (d0, n0) = carriers[0].distance(first.centre, &mut hint[0])?;
            let (d1, n1) = carriers[1].distance(first.centre, &mut hint[1])?;
            let c = n0.dot(n1);
            let det = 1.0 - c * c;
            if det < 1e-10 {
                return Err(unsupported("the faces at the edge are nearly tangent"));
            }
            let (a, b) = (grown - d0, grown - d1);
            let guess = first.centre + (n0 * (a - c * b) + n1 * (b - c * a)) / det;
            let mut next = Self::correct(carriers, grown, guess, None, hint)?;
            if next.tangent.dot(first.tangent) < 0.0 {
                next.tangent = -next.tangent;
            }
            first = next;
        }
        let h = around / STEPS as f64;
        let mut nodes = vec![first];
        let mut travelled = 0.0;
        for _ in 0..4 * STEPS {
            let last = nodes[nodes.len() - 1];
            let next = Self::advance(carriers, offset, &last, h)?;
            // Passing the starting plane again, close to the start.
            let behind = (last.centre - first.centre).dot(first.tangent);
            let ahead = (next.centre - first.centre).dot(first.tangent);
            if travelled > 4.0 * h
                && behind < 0.0
                && ahead >= 0.0
                && next.centre.distance(first.centre) < 2.0 * h
            {
                let mut rest = h * behind / (behind - ahead);
                for _ in 0..8 {
                    let at = Self::advance(carriers, offset, &last, rest)?;
                    let miss = (at.centre - first.centre).dot(first.tangent);
                    rest -= miss / at.tangent.dot(first.tangent);
                }
                let at = Self::advance(carriers, offset, &last, rest)?;
                if at.centre.distance(first.centre) > 1e-8 {
                    return Err(unsupported("the path of the ball does not close"));
                }
                return Ok(Spine {
                    carriers,
                    offset,
                    nodes,
                    step: h,
                    length: travelled + rest,
                });
            }
            travelled += h;
            nodes.push(next);
        }
        Err(unsupported("the path of the ball does not return"))
    }

    /// The ball after travelling `s` from the start.
    pub fn at(&self, s: f64) -> KernelResult<Section> {
        let s = s.rem_euclid(self.length);
        let k = ((s / self.step) as usize).min(self.nodes.len() - 1);
        let from = &self.nodes[k];
        let rest = s - k as f64 * self.step;
        if rest.abs() < 1e-13 {
            return Ok(*from);
        }
        Self::advance(self.carriers, self.offset, from, rest)
    }

    /// Travel at which contact `side` passes closest to `p`.
    pub fn nearest(&self, side: usize, p: Point3) -> f64 {
        let k = (0..self.nodes.len())
            .min_by(|&a, &b| {
                self.nodes[a].contact[side]
                    .distance(p)
                    .total_cmp(&self.nodes[b].contact[side].distance(p))
            })
            .unwrap_or(0);
        k as f64 * self.step
    }
}

/// Homogeneous control points of one cross section: three points of a rational
/// quadratic arc.
type Row = [[f64; 4]; 3];

fn section_row(section: &Section, radius: f64) -> KernelResult<Row> {
    let [p, q] = section.contact;
    let (a, b) = (p - section.centre, q - section.centre);
    let cosine = a.dot(b) / (radius * radius);
    if !(-0.999..0.999_999).contains(&cosine) {
        return Err(unsupported("the faces at the edge are nearly tangent"));
    }
    let middle = section.centre + (a + b) / (1.0 + cosine);
    let weight = (0.5 * (1.0 + cosine)).sqrt();
    let h = |p: Point3, w: f64| [p.x * w, p.y * w, p.z * w, w];
    Ok([h(p, 1.0), h(middle, weight), h(q, 1.0)])
}

/// Degree of the blend surface along the edge.
pub(super) const DEGREE: usize = 5;

/// The blend surface: quintic along the edge (periodic, C2), an exact arc
/// across.
pub(super) struct Skin {
    /// Homogeneous control rows along the edge, three per column.
    rows: Vec<Row>,
    pub knots: Vec<f64>,
    pub deviation: f64,
}

/// `a + s * b + t * c`.
fn mix(a: &Row, b: &Row, s: f64, c: &Row, t: f64) -> Row {
    let mut out = *a;
    for i in 0..3 {
        for j in 0..4 {
            out[i][j] += s * b[i][j] + t * c[i][j];
        }
    }
    out
}

impl Skin {
    pub fn new(spine: &Spine<'_>, start: f64) -> KernelResult<Self> {
        let radius = spine.radius();
        let row = |t: f64| section_row(&spine.at(start + spine.length * t)?, radius);
        let mut count = 16;
        loop {
            let h = 1.0 / count as f64;
            // Value, slope and curvature at each joint from a five point
            // stencil.
            let mut joints = Vec::with_capacity(count);
            for k in 0..count {
                let t = k as f64 * h;
                let d = 1e-3;
                let f = [
                    row(t - 2.0 * d)?,
                    row(t - d)?,
                    row(t)?,
                    row(t + d)?,
                    row(t + 2.0 * d)?,
                ];
                let mut slope = [[0.0; 4]; 3];
                let mut bend = [[0.0; 4]; 3];
                for i in 0..3 {
                    for j in 0..4 {
                        let at = |n: usize| f[n][i][j];
                        slope[i][j] = (at(0) - at(4) + 8.0 * (at(3) - at(1))) / (12.0 * d);
                        bend[i][j] = (16.0 * (at(1) + at(3)) - at(0) - at(4) - 30.0 * at(2))
                            / (12.0 * d * d);
                    }
                }
                joints.push((f[2], slope, bend));
            }
            // Bezier points of every span.
            let spans: Vec<[Row; 6]> = (0..count)
                .map(|k| {
                    let (p, v, a) = &joints[k];
                    let (q, w, b) = &joints[(k + 1) % count];
                    let c = h * h / 20.0;
                    [
                        *p,
                        mix(p, v, 0.2 * h, a, 0.0),
                        mix(p, v, 0.4 * h, a, c),
                        mix(q, w, -0.4 * h, b, c),
                        mix(q, w, -0.2 * h, b, 0.0),
                        *q,
                    ]
                })
                .collect();
            let deviation = measure(spine, start, &spans)?;
            if deviation <= TOLERANCE {
                // With triple knots the two points at each side of a joint
                // become one.
                let mut rows = vec![spans[0][0], spans[0][1]];
                for (k, span) in spans.iter().enumerate() {
                    if k > 0 {
                        let (p, _, a) = &joints[k];
                        rows.push(mix(p, a, -h * h / 20.0, a, 0.0));
                    }
                    rows.extend([span[2], span[3]]);
                }
                rows.extend([spans[count - 1][4], spans[count - 1][5]]);
                let mut knots = vec![0.0; DEGREE + 1];
                for k in 1..count {
                    knots.extend([k as f64 * h; 3]);
                }
                knots.extend([1.0; DEGREE + 1]);
                return Ok(Self {
                    rows,
                    knots,
                    deviation,
                });
            }
            if count >= 1024 {
                return Err(unsupported(format!(
                    "the blend surface only reaches a deviation of {deviation:.1e}"
                )));
            }
            count *= 2;
        }
    }

    /// Control points and weights of one of the three rows across.
    pub fn column(&self, i: usize) -> (Vec<Point3>, Vec<f64>) {
        self.rows
            .iter()
            .map(|row| {
                let h = row[i];
                (Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]), h[3])
            })
            .unzip()
    }
}

/// Distance of the Bezier spans from the rolling ball half way between the
/// joints.
fn measure(spine: &Spine<'_>, start: f64, spans: &[[Row; 6]]) -> KernelResult<f64> {
    let radius = spine.radius();
    let count = spans.len();
    let mut worst: f64 = 0.0;
    for (k, span) in spans.iter().enumerate() {
        let section = spine.at(start + spine.length * (k as f64 + 0.5) / count as f64)?;
        let mut hint = section.hint;
        let mut mid = [[0.0; 4]; 3];
        for (row, b) in span.iter().zip([1.0, 5.0, 10.0, 10.0, 5.0, 1.0]) {
            for i in 0..3 {
                for j in 0..4 {
                    mid[i][j] += b / 32.0 * row[i][j];
                }
            }
        }
        // Derivative along the edge at the same place, homogeneous.
        let mut rate = [[0.0; 4]; 3];
        for (pair, b) in span.windows(2).zip([1.0, 4.0, 6.0, 4.0, 1.0]) {
            for i in 0..3 {
                for j in 0..4 {
                    rate[i][j] += b / 16.0 * (pair[1][i][j] - pair[0][i][j]);
                }
            }
        }
        for v in [0.0, 0.25, 0.5, 0.75, 1.0] {
            let basis = [(1.0 - v) * (1.0 - v), 2.0 * v * (1.0 - v), v * v];
            let mut h = [0.0; 4];
            for i in 0..3 {
                for j in 0..4 {
                    h[j] += basis[i] * mid[i][j];
                }
            }
            let p = Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]);
            let mut dh = [0.0; 4];
            for i in 0..3 {
                for j in 0..4 {
                    dh[j] += basis[i] * rate[i][j];
                }
            }
            let along = Vec3::new(dh[0], dh[1], dh[2]) - (p - Point3::ORIGIN) * dh[3];
            if along.dot(section.tangent) <= 0.0 {
                return Err(too_large("the blend surface would fold over itself"));
            }
            // The span's midpoint lies slightly off the sampled section
            // plane, so the ball is measured across its own path.
            let r = p - section.centre;
            let across = r - section.tangent * r.dot(section.tangent);
            worst = worst.max((across.norm() - radius).abs());
            if v == 0.0 || v == 1.0 {
                let side = usize::from(v == 1.0);
                let (d, _) = spine.carriers[side].distance(p, &mut hint[side])?;
                worst = worst.max(d.abs());
            }
        }
    }
    Ok(worst)
}
