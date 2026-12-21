//! Conservative enclosures of rational Bezier control hulls.

use occt_math::{Point3, Vec3};

#[derive(Clone, Copy, Debug)]
struct Interval {
    lo: f64,
    hi: f64,
}

// Adjacent binary64 values. Keep the workspace's Rust 1.85 minimum.
fn up(x: f64) -> f64 {
    if x == 0.0 {
        f64::from_bits(1)
    } else if x == f64::INFINITY || x.is_nan() {
        x
    } else if x > 0.0 {
        f64::from_bits(x.to_bits() + 1)
    } else {
        f64::from_bits(x.to_bits() - 1)
    }
}

fn down(x: f64) -> f64 {
    -up(-x)
}

impl Interval {
    const fn point(x: f64) -> Self {
        Self { lo: x, hi: x }
    }

    fn add(self, other: Self) -> Self {
        Self {
            lo: down(self.lo + other.lo),
            hi: up(self.hi + other.hi),
        }
    }

    fn sub(self, other: Self) -> Self {
        Self {
            lo: down(self.lo - other.hi),
            hi: up(self.hi - other.lo),
        }
    }

    fn neg(self) -> Self {
        Self {
            lo: -self.hi,
            hi: -self.lo,
        }
    }

    // Factors are known to be nonnegative.
    fn scale(self, factor: Self) -> Self {
        Self {
            lo: down(self.lo * if self.lo < 0.0 { factor.hi } else { factor.lo }),
            hi: up(self.hi * if self.hi > 0.0 { factor.hi } else { factor.lo }),
        }
    }

    fn div_positive(self, divisor: Self) -> Self {
        Self {
            lo: down(
                self.lo
                    / if self.lo < 0.0 {
                        divisor.lo
                    } else {
                        divisor.hi
                    },
            ),
            hi: up(self.hi
                / if self.hi > 0.0 {
                    divisor.lo
                } else {
                    divisor.hi
                }),
        }
    }

    fn unit(self) -> Self {
        Self {
            lo: self.lo.max(0.0),
            hi: self.hi.min(1.0),
        }
    }

    fn lerp(self, other: Self, t: Self, complement: Self) -> Self {
        if t.lo == 0.0 && t.hi == 0.0 {
            self
        } else if t.lo == 1.0 && t.hi == 1.0 {
            other
        } else {
            let weighted = self.scale(complement).add(other.scale(t));
            // The result must also lie in the convex hull of its two arguments.
            Self {
                lo: weighted.lo.max(self.lo.min(other.lo)),
                hi: weighted.hi.min(self.hi.max(other.hi)),
            }
        }
    }
}

pub(super) type Rect = [[f64; 2]; 2];
type Pole = [Interval; 4];

#[derive(Clone, Copy, Debug)]
pub(super) struct Hull([[Interval; 3]; 16]);

/// The represented coefficients define the projection exactly. Its norm is bounded
/// separately so rounding during normalization cannot increase a distance lower bound.
#[derive(Clone, Copy, Debug)]
pub(super) struct Direction {
    coefficients: [f64; 3],
    norm_upper: f64,
}

impl Direction {
    pub(super) fn new(vector: [f64; 3]) -> Option<Self> {
        let scale = vector.into_iter().map(f64::abs).fold(0.0, f64::max);
        if scale == 0.0 || !scale.is_finite() {
            return None;
        }
        let coefficients = vector.map(|x| x / scale);
        let norm_upper = norm(coefficients.map(f64::abs)).hi;
        Some(Self {
            coefficients,
            norm_upper,
        })
    }

    pub(super) fn gap(self, a: [f64; 2], b: [f64; 2]) -> f64 {
        let separation = axis_gap(a, b);
        down(separation / self.norm_upper).max(0.0)
    }
}

#[derive(Debug)]
pub(super) struct ControlNet([[Pole; 4]; 4]);

impl ControlNet {
    pub(super) fn new(mut source: impl FnMut(usize, usize) -> (Point3, f64)) -> Self {
        Self(std::array::from_fn(|u| {
            std::array::from_fn(|v| {
                let (p, w) = source(u, v);
                let [x, y, z] = p.to_array().map(Interval::point);
                let w = Interval::point(w);
                [x.scale(w), y.scale(w), z.scale(w), w]
            })
        }))
    }

    pub(super) fn hull(&self, rect: Rect) -> Option<Hull> {
        let mut net = self.0;
        for (axis, [lo, hi]) in rect.into_iter().enumerate() {
            if lo == 0.0 && hi == 1.0 {
                continue;
            }
            let start = Interval::point(lo);
            let end = if hi == 1.0 {
                Interval::point(1.0)
            } else {
                Interval::point(hi)
                    .sub(start)
                    .div_positive(Interval::point(1.0).sub(start))
                    .unit()
            };
            net = std::array::from_fn(|i| {
                let curve = std::array::from_fn(|j| if axis == 0 { net[j][i] } else { net[i][j] });
                let right = split(curve, start).1;
                split(right, end).0
            });
            if axis == 0 {
                net = std::array::from_fn(|u| std::array::from_fn(|v| net[v][u]));
            }
        }
        let mut points = [[Interval::point(0.0); 3]; 16];
        for (dst, [x, y, z, w]) in points.iter_mut().zip(net.into_iter().flatten()) {
            if w.lo <= 0.0 || !w.hi.is_finite() {
                return None;
            }
            *dst = [x, y, z].map(|p| p.div_positive(w));
            if dst.iter().any(|p| !p.lo.is_finite() || !p.hi.is_finite()) {
                return None;
            }
        }
        Some(Hull(points))
    }

    fn point(&self, uv: [f64; 2]) -> Option<[Interval; 3]> {
        let [u, v] = uv.map(Interval::point);
        let curve = self.0.map(|row| split(row, v).0[3]);
        let [x, y, z, w] = split(curve, u).0[3];
        if w.lo <= 0.0 || !w.hi.is_finite() {
            return None;
        }
        Some([x, y, z].map(|p| p.div_positive(w)))
    }

    pub(super) fn witness_upper(&self, a: [f64; 2], other: &Self, b: [f64; 2]) -> Option<f64> {
        let a = self.point(a)?;
        let b = other.point(b)?;
        let diff = std::array::from_fn(|i| a[i].sub(b[i]));
        let maxima = diff.map(|d| d.lo.abs().max(d.hi.abs()));
        let upper = norm(maxima).hi;
        upper.is_finite().then_some(upper)
    }
}

fn split([a, b, c, d]: [Pole; 4], t: Interval) -> ([Pole; 4], [Pole; 4]) {
    let complement = Interval::point(1.0).sub(t).unit();
    let blend = |x: Pole, y: Pole| std::array::from_fn(|i| x[i].lerp(y[i], t, complement));
    let ab = blend(a, b);
    let bc = blend(b, c);
    let cd = blend(c, d);
    let abc = blend(ab, bc);
    let bcd = blend(bc, cd);
    let mid = blend(abc, bcd);
    ([a, ab, abc, mid], [mid, bcd, cd, d])
}

impl Hull {
    pub(super) fn approximated_controls(&self) -> [Vec3; 16] {
        self.0.map(|point| {
            let [x, y, z] = point.map(|p| p.lo.midpoint(p.hi));
            Vec3::new(x, y, z)
        })
    }

    pub(super) fn bounds(self) -> [[f64; 2]; 3] {
        std::array::from_fn(|i| {
            self.0
                .iter()
                .fold([f64::INFINITY, f64::NEG_INFINITY], |[min, max], p| {
                    [min.min(p[i].lo), max.max(p[i].hi)]
                })
        })
    }

    pub(super) fn split_scores(&self) -> [f64; 2] {
        [4, 1].map(|step| {
            self.0
                .iter()
                .enumerate()
                .filter_map(|(i, p)| {
                    if (step == 4 && i < 12) || (step == 1 && i % 4 != 3) {
                        let q = self.0[i + step];
                        Some(p.iter().zip(q).fold(0.0_f64, |max, (a, b)| {
                            max.max((a.lo - b.hi).abs()).max((a.hi - b.lo).abs())
                        }))
                    } else {
                        None
                    }
                })
                .fold(0.0_f64, f64::max)
        })
    }

    pub(super) fn project(&self, direction: Direction) -> [f64; 2] {
        self.0
            .iter()
            .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], point| {
                let dot = point.iter().zip(direction.coefficients).fold(
                    Interval::point(0.0),
                    |sum, (&coordinate, coefficient)| {
                        let term = coordinate.scale(Interval::point(coefficient.abs()));
                        sum.add(if coefficient < 0.0 { term.neg() } else { term })
                    },
                );
                // Overflow may make the projection unusable, leaving the AABB
                // certificate for this region pair available.
                if !dot.lo.is_finite() || !dot.hi.is_finite() {
                    [f64::NEG_INFINITY, f64::INFINITY]
                } else {
                    [lo.min(dot.lo), hi.max(dot.hi)]
                }
            })
    }
}

fn norm(values: [f64; 3]) -> Interval {
    let scale = values.into_iter().fold(0.0_f64, f64::max);
    if scale == 0.0 || !scale.is_finite() {
        return Interval::point(scale);
    }
    let scale = Interval::point(scale);
    let sum = values.into_iter().fold(Interval::point(0.0), |sum, x| {
        let x = Interval::point(x).div_positive(scale).unit();
        sum.add(x.scale(x))
    });
    Interval {
        lo: down(sum.lo.max(0.0).sqrt()),
        hi: up(sum.hi.sqrt()),
    }
    .scale(scale)
}

fn axis_gap(a: [f64; 2], b: [f64; 2]) -> f64 {
    down((a[0] - b[1]).max(b[0] - a[1])).max(0.0)
}

pub(super) fn gap(a: [[f64; 2]; 3], b: [[f64; 2]; 3]) -> f64 {
    let axes = std::array::from_fn(|i| axis_gap(a[i], b[i]));
    norm(axes).lo.max(0.0)
}

pub(super) fn within_tolerance(lower: f64, upper: f64, tolerance: f64) -> bool {
    upper <= lower || up(upper - lower) <= tolerance
}
