use super::BezierPatch;
use occt_math::{Point3, Vec3};

#[derive(Clone, Copy)]
struct Interval {
    lo: f64,
    hi: f64,
}

impl Interval {
    fn empty() -> Self {
        Self {
            lo: f64::INFINITY,
            hi: f64::NEG_INFINITY,
        }
    }

    fn include(&mut self, value: f64) {
        self.lo = self.lo.min(value);
        self.hi = self.hi.max(value);
    }

    fn mul(self, other: Self) -> Self {
        let mut result = Self::empty();
        for a in [self.lo, self.hi] {
            for b in [other.lo, other.hi] {
                result.include(a * b);
            }
        }
        result
    }

    fn sub(self, other: Self) -> Self {
        Self {
            lo: self.lo - other.hi,
            hi: self.hi - other.lo,
        }
    }
}

/// Bounds the two components of the projected rational derivative numerator
/// in a fixed plane. Normalizing the UV span and omitting the positive factors
/// degree / weight keeps the determinant sign while tightening the bounds.
fn derivative_bounds(patch: &BezierPatch, origin: Point3, axis: Vec3) -> [Interval; 2] {
    let mut position = Interval::empty();
    for pole in &patch.poles {
        position.include((pole.project_unchecked() - origin).dot(axis));
    }

    [false, true].map(|along_v| {
        let mut numerator = Interval::empty();
        let mut weight = Interval::empty();
        for i in 0..=(patch.deg_u - usize::from(!along_v)) {
            for j in 0..=(patch.deg_v - usize::from(along_v)) {
                let a = patch.pole(i, j);
                let b = patch.pole(i + usize::from(!along_v), j + usize::from(along_v));
                let dw = b.w - a.w;
                let delta = (b.project_unchecked() - a.project_unchecked()) * b.w
                    + (a.project_unchecked() - origin) * dw;
                numerator.include(delta.dot(axis));
                weight.include(dw);
            }
        }
        numerator.sub(position.mul(weight))
    })
}

/// A positive lower bound certifies every Jacobian in the projected patch.
/// An inconclusive bound requires subdivision because there may be a fold
/// between the sampled corners and center.
pub(super) fn positive_jacobian(patch: &BezierPatch, reference: Vec3) -> bool {
    let (origin, du, _) = patch.eval_point_and_d1(
        patch.u[0].midpoint(patch.u[1]),
        patch.v[0].midpoint(patch.v[1]),
    );
    let normal = reference * reference.norm().recip();
    let x = du - normal * du.dot(normal);
    let x = x * x.norm().recip();
    let y = normal.cross(x);
    if !x.is_finite() || !y.is_finite() {
        return false;
    }
    let [xu, xv] = derivative_bounds(patch, origin, x);
    let [yu, yv] = derivative_bounds(patch, origin, y);
    let bound = xu.mul(yv).sub(xv.mul(yu)).lo;
    let scale = [xu, xv, yu, yv]
        .iter()
        .map(|range| range.lo.abs().max(range.hi.abs()))
        .fold(0.0_f64, f64::max);
    bound.is_finite() && bound > 16.0 * f64::EPSILON * scale * scale
}
