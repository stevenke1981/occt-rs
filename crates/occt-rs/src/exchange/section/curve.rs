//! Intersection curves as chains of cubic Bezier segments on both surfaces.

use occt_core::{KernelResult, Surface};
use occt_geom::ssi::{BranchKind, TracedBranch};
use occt_math::{Point3, Vec3};

use super::super::load::unsupported;
use super::super::region::{minimize, segment_distance};

pub(super) type Bezier = [Point3; 4];

#[derive(Debug, Clone)]
pub(super) struct Chain {
    pub segments: Vec<Bezier>,
}

pub(super) fn evaluate(b: &Bezier, t: f64) -> Point3 {
    let s = 1.0 - t;
    let (w0, w1, w2, w3) = (s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t);
    Point3::new(
        w0 * b[0].x + w1 * b[1].x + w2 * b[2].x + w3 * b[3].x,
        w0 * b[0].y + w1 * b[1].y + w2 * b[2].y + w3 * b[3].y,
        w0 * b[0].z + w1 * b[1].z + w2 * b[2].z + w3 * b[3].z,
    )
}

fn velocity(b: &Bezier, t: f64) -> Vec3 {
    let s = 1.0 - t;
    (b[1] - b[0]) * (3.0 * s * s) + (b[2] - b[1]) * (6.0 * s * t) + (b[3] - b[2]) * (3.0 * t * t)
}

fn speed(b: &Bezier, t: f64) -> f64 {
    velocity(b, t).norm()
}

/// De Casteljau split at `t`.
fn split(b: &Bezier, t: f64) -> (Bezier, Bezier) {
    let mix = |p: Point3, q: Point3| p + (q - p) * t;
    let (a, m, c) = (mix(b[0], b[1]), mix(b[1], b[2]), mix(b[2], b[3]));
    let (d, e) = (mix(a, m), mix(m, c));
    let f = mix(d, e);
    ([b[0], a, d, f], [f, e, c, b[3]])
}

impl Chain {
    pub fn point(&self, s: f64) -> Point3 {
        let last = self.segments.len() - 1;
        let i = (s.floor().max(0.0) as usize).min(last);
        evaluate(&self.segments[i], (s - i as f64).clamp(0.0, 1.0))
    }

    pub fn end(&self) -> f64 {
        self.segments.len() as f64
    }

    pub fn start_point(&self) -> Point3 {
        self.segments[0][0]
    }

    pub fn end_point(&self) -> Point3 {
        self.segments[self.segments.len() - 1][3]
    }

    pub fn length(&self) -> f64 {
        const NODES: [(f64, f64); 4] = [
            (0.183_434_642_495_649_8, 0.362_683_783_378_362),
            (0.525_532_409_916_329, 0.313_706_645_877_887_3),
            (0.796_666_477_413_626_7, 0.222_381_034_453_374_5),
            (0.960_289_856_497_536_2, 0.101_228_536_290_376_26),
        ];
        self.segments
            .iter()
            .map(|b| {
                NODES
                    .iter()
                    .map(|&(x, w)| 0.5 * w * (speed(b, 0.5 - 0.5 * x) + speed(b, 0.5 + 0.5 * x)))
                    .sum::<f64>()
            })
            .sum()
    }

    /// Parameter and distance of the closest point.
    pub fn closest(&self, p: Point3) -> (f64, f64) {
        let mut best = (0.0, self.start_point().distance(p));
        let mut near: Vec<(f64, usize)> = self
            .segments
            .iter()
            .enumerate()
            .map(|(i, b)| {
                // Lower bound from the control polygon.
                let chord = segment_distance(p, b[0], b[3]);
                let bulge =
                    segment_distance(b[1], b[0], b[3]).max(segment_distance(b[2], b[0], b[3]));
                ((chord - bulge).max(0.0), i)
            })
            .collect();
        near.sort_by(|a, b| a.0.total_cmp(&b.0));
        for &(bound, i) in &near {
            if bound > best.1 {
                break;
            }
            let b = &self.segments[i];
            let mut t = minimize(0.0, 1.0, |t| evaluate(b, t).distance_squared(p));
            // A search on the squared distance stops near the square root of the
            // rounding error; Gauss-Newton steps finish the job.
            for _ in 0..3 {
                let v = velocity(b, t);
                let next = (t - (evaluate(b, t) - p).dot(v) / v.dot(v)).clamp(0.0, 1.0);
                if evaluate(b, next).distance_squared(p) < evaluate(b, t).distance_squared(p) {
                    t = next;
                }
            }
            let d = evaluate(b, t).distance(p);
            if d < best.1 {
                best = (i as f64 + t, d);
            }
        }
        best
    }

    /// The part between parameters `a < b`.
    pub fn sub(&self, a: f64, b: f64) -> Self {
        let last = self.segments.len() - 1;
        let first = (a.floor().max(0.0) as usize).min(last);
        let until = ((b.ceil() - 1.0).max(0.0) as usize).clamp(first, last);
        let mut segments = Vec::with_capacity(until - first + 1);
        for i in first..=until {
            let lo = (a - i as f64).clamp(0.0, 1.0);
            let hi = (b - i as f64).clamp(0.0, 1.0);
            if hi - lo <= 1e-12 {
                continue;
            }
            let mut piece = self.segments[i];
            if hi < 1.0 {
                piece = split(&piece, hi).0;
            }
            if lo > 0.0 {
                piece = split(&piece, lo / hi).1;
            }
            segments.push(piece);
        }
        if segments.is_empty() {
            let p = self.point(a);
            segments.push([p, p, p, p]);
        }
        Self { segments }
    }

    pub fn join(&mut self, other: Self) {
        self.segments.extend(other.segments);
    }
}

#[derive(Clone, Copy)]
struct Node {
    p: Point3,
    t: Vec3,
    uv: [f64; 4],
}

/// Gaussian elimination with partial pivoting.
fn solve4(mut m: [[f64; 5]; 4]) -> Option<[f64; 4]> {
    for col in 0..4 {
        let pivot = (col..4).max_by(|&i, &j| m[i][col].abs().total_cmp(&m[j][col].abs()))?;
        if m[pivot][col].is_nan() || m[pivot][col].abs() <= 1e-12 {
            return None;
        }
        m.swap(col, pivot);
        for row in col + 1..4 {
            let f = m[row][col] / m[col][col];
            let above = m[col];
            for (value, pivot) in m[row].iter_mut().zip(above).skip(col) {
                *value -= f * pivot;
            }
        }
    }
    let mut x = [0.0; 4];
    for row in (0..4).rev() {
        let rest: f64 = (row + 1..4).map(|k| m[row][k] * x[k]).sum();
        x[row] = (m[row][4] - rest) / m[row][row];
    }
    Some(x)
}

struct Pair<'a> {
    a: &'a dyn Surface,
    b: &'a dyn Surface,
    size: f64,
}

impl Pair<'_> {
    /// The intersection point on the plane through `m` with normal `d`.
    fn newton(&self, mut uv: [f64; 4], m: Point3, d: Vec3) -> Option<(Point3, [f64; 4])> {
        let target = 1e-12 * self.size.max(1.0);
        let mut last = f64::INFINITY;
        for _ in 0..40 {
            let (p, q) = (self.a.point(uv[0], uv[1]), self.b.point(uv[2], uv[3]));
            let (au, av) = self.a.d1(uv[0], uv[1]);
            let (bu, bv) = self.b.d1(uv[2], uv[3]);
            let gap = p - q;
            let off = (p - m).dot(d);
            let error = gap.norm().max(off.abs());
            if error <= target || (error >= last && error <= 1e-8 * self.size.max(1.0)) {
                return Some((p + (q - p) * 0.5, uv));
            }
            last = error;
            let step = solve4([
                [au.x, av.x, -bu.x, -bv.x, -gap.x],
                [au.y, av.y, -bu.y, -bv.y, -gap.y],
                [au.z, av.z, -bu.z, -bv.z, -gap.z],
                [au.dot(d), av.dot(d), 0.0, 0.0, -off],
            ])?;
            for k in 0..4 {
                uv[k] += step[k];
            }
        }
        None
    }

    fn tangent(&self, uv: [f64; 4], along: Vec3) -> Vec3 {
        let normal = |s: &dyn Surface, u, v| {
            let (du, dv) = s.d1(u, v);
            let n = du.cross(dv);
            n * (1.0 / n.norm().max(f64::MIN_POSITIVE))
        };
        let t = normal(self.a, uv[0], uv[1]).cross(normal(self.b, uv[2], uv[3]));
        let length = t.norm();
        if length < 1e-7 {
            return along * (1.0 / along.norm().max(f64::MIN_POSITIVE));
        }
        let t = t * (1.0 / length);
        if t.dot(along) < 0.0 { -t } else { t }
    }

    fn node(&self, uv: [f64; 4], at: Point3, along: Vec3) -> Node {
        let along = along * (1.0 / along.norm().max(f64::MIN_POSITIVE));
        let (p, uv) = self.newton(uv, at, along).unwrap_or((at, uv));
        Node {
            p,
            t: self.tangent(uv, along),
            uv,
        }
    }
}

fn hermite(a: &Node, b: &Node) -> Bezier {
    let chord = a.p.distance(b.p);
    let turn = a.t.dot(b.t).clamp(-1.0, 1.0).acos().min(1.0);
    let third = chord * (1.0 + turn * turn / 24.0) / 3.0;
    [a.p, a.p + a.t * third, b.p + b.t * -third, b.p]
}

fn refine(pair: &Pair<'_>, a: Node, b: Node, depth: u8, out: &mut Vec<Bezier>) -> KernelResult<()> {
    let chord = b.p - a.p;
    let length = chord.norm();
    if length <= 1e-9 * pair.size {
        return Ok(());
    }
    let d = chord * (1.0 / length);
    let guess: [f64; 4] = std::array::from_fn(|k| 0.5 * (a.uv[k] + b.uv[k]));
    let middle = a.p + chord * 0.5;
    let curve = hermite(&a, &b);
    let Some((p, uv)) = pair.newton(guess, middle, d) else {
        return Err(unsupported(
            "an intersection curve could not be refined (tangent or singular surfaces)",
        ));
    };
    let estimate = evaluate(&curve, 0.5);
    let off = p - estimate;
    let t = pair.tangent(uv, d);
    let sideways = off + t * -off.dot(t);
    if sideways.norm() <= 2e-8 * pair.size && a.t.dot(b.t) > 0.96 {
        out.push(curve);
        return Ok(());
    }
    if depth >= 14 || out.len() > 20_000 {
        return Err(unsupported("an intersection curve could not be resolved"));
    }
    let m = Node { p, t, uv };
    refine(pair, a, m, depth + 1, out)?;
    refine(pair, m, b, depth + 1, out)
}

/// Fits an accurate Bezier chain to a traced branch.
pub(super) fn from_branch(
    branch: &TracedBranch,
    a: &dyn Surface,
    b: &dyn Surface,
    size: f64,
) -> KernelResult<Option<Chain>> {
    let pair = Pair { a, b, size };
    let samples = &branch.samples;
    let mut nodes = Vec::with_capacity(samples.len());
    for (i, s) in samples.iter().enumerate() {
        let next = samples.get(i + 1).map_or(s.point, |n| n.point);
        let prev = if i == 0 {
            s.point
        } else {
            samples[i - 1].point
        };
        let mut along = s.tangent;
        let chord = next - prev;
        if along.dot(chord) < 0.0 {
            along = -along;
        }
        if along.norm() < 0.5 {
            along = chord;
        }
        let uv = [s.uv1.x, s.uv1.y, s.uv2.x, s.uv2.y];
        nodes.push(pair.node(uv, s.point, along));
    }
    let mut segments = Vec::new();
    for w in nodes.windows(2) {
        if branch.kind == BranchKind::Tangent {
            // Newton is singular along a tangency; straight runs stay exact.
            let chord = w[1].p - w[0].p;
            if w[0].t.cross(chord).norm() > 1e-9 * chord.norm().max(1.0) {
                return Err(unsupported("a curved tangential contact is not supported"));
            }
            let third = chord * (1.0 / 3.0);
            if chord.norm() > 1e-9 * size {
                segments.push([w[0].p, w[0].p + third, w[1].p + -third, w[1].p]);
            }
        } else {
            refine(&pair, w[0], w[1], 0, &mut segments)?;
        }
    }
    Ok((!segments.is_empty()).then_some(Chain { segments }))
}
