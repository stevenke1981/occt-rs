//! Simple closed polygonal boundaries in unit-square surface parameter space.

use crate::{KernelError, KernelResult};

/// A simple outer ring and disjoint simple holes. Rings omit the repeated last vertex.
#[derive(Clone, Debug)]
pub struct UvPolygon {
    outer: Vec<[f64; 2]>,
    holes: Vec<Vec<[f64; 2]>>,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Position {
    Outside,
    Inside,
    Boundary,
    Uncertain,
}

fn fail(detail: &str) -> KernelError {
    KernelError::InvalidParameter {
        context: "UvPolygon::new",
        detail: detail.into(),
    }
}

fn edges(ring: &[[f64; 2]]) -> impl Iterator<Item = ([f64; 2], [f64; 2])> + '_ {
    ring.iter()
        .copied()
        .zip(ring.iter().copied().cycle().skip(1))
}

pub fn uv_signed_area_twice(ring: &[[f64; 2]]) -> f64 {
    edges(ring).map(|(a, b)| a[0] * b[1] - a[1] * b[0]).sum()
}

fn sign(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> i8 {
    // All operands lie in [0,1]. The rounded differences, two products, and
    // final subtraction together have absolute error below eight binary64 epsilons.
    let determinant = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    let slack = 8.0 * f64::EPSILON;
    if determinant > slack {
        1
    } else if determinant < -slack {
        -1
    } else {
        0
    }
}

fn bounds(a: [f64; 2], b: [f64; 2]) -> [[f64; 2]; 2] {
    std::array::from_fn(|i| [a[i].min(b[i]), a[i].max(b[i])])
}

fn overlap(a: [[f64; 2]; 2], b: [[f64; 2]; 2]) -> bool {
    (0..2).all(|i| a[i][0] <= b[i][1] && b[i][0] <= a[i][1])
}

fn possibly_intersect(a: [f64; 2], b: [f64; 2], c: [f64; 2], d: [f64; 2]) -> bool {
    overlap(bounds(a, b), bounds(c, d))
        && sign(a, b, c) * sign(a, b, d) <= 0
        && sign(c, d, a) * sign(c, d, b) <= 0
}

fn position(ring: &[[f64; 2]], p: [f64; 2]) -> Position {
    if ring.contains(&p) {
        return Position::Boundary;
    }
    let mut inside = false;
    for (a, b) in edges(ring) {
        let edge_box = bounds(a, b);
        if p == a || ((a[0] == b[0] || a[1] == b[1]) && overlap(edge_box, bounds(p, p))) {
            return Position::Boundary;
        }
        if (a[1] > p[1]) == (b[1] > p[1]) || p[0] > edge_box[0][1] {
            continue;
        }
        if p[0] < edge_box[0][0] {
            inside = !inside;
            continue;
        }
        let orientation = sign(a, b, p);
        if orientation == 0 {
            return Position::Uncertain;
        }
        if (orientation > 0) == (b[1] > a[1]) {
            inside = !inside;
        }
    }
    if inside {
        Position::Inside
    } else {
        Position::Outside
    }
}

impl UvPolygon {
    /// Rejects self-intersections, touching rings and numerically unresolved crossings.
    /// The outer ring is stored counterclockwise and hole rings clockwise.
    pub fn new(mut outer: Vec<[f64; 2]>, mut holes: Vec<Vec<[f64; 2]>>) -> KernelResult<Self> {
        if holes.len() > 32 || outer.len() + holes.iter().map(Vec::len).sum::<usize>() > 256 {
            return Err(fail("limit of 32 holes and 256 vertices exceeded"));
        }
        for (index, ring) in std::iter::once(&mut outer).chain(&mut holes).enumerate() {
            if ring.len() > 1 && ring.first() == ring.last() {
                ring.pop();
            }
            if ring.len() < 3 || ring.iter().flatten().any(|x| !(0.0..=1.0).contains(x)) {
                return Err(fail(
                    "each ring needs at least three finite points in the unit square",
                ));
            }
            let area = uv_signed_area_twice(ring);
            if area.abs() <= 1e-12 {
                return Err(fail("ring area is degenerate"));
            }
            for (i, (a, b)) in edges(ring).enumerate() {
                if a == b {
                    return Err(fail("duplicate consecutive vertices"));
                }
                let c = ring[(i + 2) % ring.len()];
                if sign(a, b, c) == 0
                    && (a[0] - b[0]) * (c[0] - b[0]) + (a[1] - b[1]) * (c[1] - b[1]) > 0.0
                {
                    return Err(fail("ring contains an overlapping adjacent edge"));
                }
                for (j, (c, d)) in edges(ring).enumerate().skip(i + 2) {
                    if !(i == 0 && j + 1 == ring.len()) && possibly_intersect(a, b, c, d) {
                        return Err(fail(
                            "ring self-intersects or has unresolved near-touching edges",
                        ));
                    }
                }
            }
            if (area > 0.0) != (index == 0) {
                ring.reverse();
            }
        }
        for (index, hole) in holes.iter().enumerate() {
            if position(&outer, hole[0]) != Position::Inside {
                return Err(fail("holes must lie strictly inside the outer ring"));
            }
            for other in std::iter::once(&outer).chain(&holes[..index]) {
                if edges(other)
                    .any(|(a, b)| edges(hole).any(|(c, d)| possibly_intersect(a, b, c, d)))
                {
                    return Err(fail(
                        "rings touch, cross or have unresolved near-touching edges",
                    ));
                }
            }
            for previous in &holes[..index] {
                if position(previous, hole[0]) != Position::Outside
                    || position(hole, previous[0]) != Position::Outside
                {
                    return Err(fail("holes must be disjoint and cannot be nested"));
                }
            }
        }
        Ok(Self { outer, holes })
    }

    pub fn outer(&self) -> &[[f64; 2]] {
        &self.outer
    }

    pub fn holes(&self) -> &[Vec<[f64; 2]>] {
        &self.holes
    }

    /// Outer and hole vertices are exact feasible witness parameters.
    pub fn vertices(&self) -> impl Iterator<Item = [f64; 2]> + '_ {
        self.outer
            .iter()
            .chain(self.holes.iter().flatten())
            .copied()
    }

    pub fn bounds(&self) -> [[f64; 2]; 2] {
        std::array::from_fn(|i| {
            self.outer.iter().fold([1.0_f64, 0.0_f64], |[lo, hi], p| {
                [lo.min(p[i]), hi.max(p[i])]
            })
        })
    }

    /// True certifies feasibility. Oblique boundary points ambiguous in binary64
    /// are withheld as witnesses, except for the original vertices.
    pub fn contains(&self, p: [f64; 2]) -> bool {
        if self.vertices().any(|vertex| vertex == p) {
            return true;
        }
        matches!(
            position(&self.outer, p),
            Position::Inside | Position::Boundary
        ) && self
            .holes
            .iter()
            .all(|hole| matches!(position(hole, p), Position::Outside | Position::Boundary))
    }

    /// Selects a feasible witness near a trial parameter. The nearest UV edge
    /// projection is nudged to the retained side before checking feasibility.
    pub fn witness_near(&self, p: [f64; 2]) -> Option<[f64; 2]> {
        if self.contains(p) {
            return Some(p);
        }
        let squared = |q: [f64; 2]| (q[0] - p[0]).powi(2) + (q[1] - p[1]).powi(2);
        self.rings()
            .flat_map(edges)
            .filter_map(|(a, b)| {
                let [u, v] = [b[0] - a[0], b[1] - a[1]];
                let length_squared = u * u + v * v;
                if length_squared <= f64::MIN_POSITIVE {
                    return None;
                }
                let t = (((p[0] - a[0]) * u + (p[1] - a[1]) * v) / length_squared).clamp(0.0, 1.0);
                let epsilon = 1e-10 / length_squared.sqrt();
                let q = [a[0] + t * u - epsilon * v, a[1] + t * v + epsilon * u];
                ((0.0..=1.0).contains(&q[0]) && (0.0..=1.0).contains(&q[1]) && self.contains(q))
                    .then_some(q)
            })
            .chain(self.vertices())
            .min_by(|&a, &b| squared(a).total_cmp(&squared(b)))
    }

    /// False certifies that a closed rectangle has no feasible point.
    pub fn may_intersect(&self, rect: [[f64; 2]; 2]) -> bool {
        // Without an overlapping boundary the entire rectangle is in one component.
        let [[u, r], [v, s]] = rect;
        let corners = [[u, v], [u, s], [r, v], [r, s]];
        if self.rings().any(|ring| {
            edges(ring).any(|(a, b)| {
                if !overlap(rect, bounds(a, b)) {
                    return false;
                }
                let signs = corners.map(|corner| sign(a, b, corner));
                !signs.iter().all(|&side| side > 0) && !signs.iter().all(|&side| side < 0)
            })
        }) {
            return true;
        }
        let center = rect.map(|[a, b]| a.midpoint(b));
        position(&self.outer, center) != Position::Outside
            && self
                .holes
                .iter()
                .all(|hole| position(hole, center) != Position::Inside)
    }

    pub fn rings(&self) -> impl Iterator<Item = &[[f64; 2]]> {
        std::iter::once(self.outer.as_slice()).chain(self.holes.iter().map(Vec::as_slice))
    }
}
