//! Sections involving free-form surfaces: `intersect_surfaces_traced` finds
//! the branches, which are then sharpened by Newton on both parameter pairs and
//! interpolated to the accuracy of the analytic engine.

use std::sync::Arc;

use occt_core::{Curve3d, KernelResult};
use occt_geom::intersect_surfaces_traced;
use occt_geom::{BranchEnd, BranchKind, ContactKind, IntersectionStatus, TracedBranch};
use occt_math::{Point3, Tolerance, Vec3};

use super::curve::Bezier;
use super::ssi::{Branch, Patch, Section};
use super::surf::{Kind, Surf};
use super::unsupported;

#[derive(Clone, Copy)]
struct Sample {
    point: Point3,
    tangent: Vec3,
    uv: [f64; 4],
}

struct Pair<'a> {
    a: &'a Surf,
    b: &'a Surf,
    lo: [f64; 4],
    hi: [f64; 4],
}

fn domain(patch: &Patch) -> ([f64; 2], [f64; 2]) {
    match &patch.surf.kind {
        Kind::Nurbs(n) => (n.lo, n.hi),
        _ => (patch.lo, patch.hi),
    }
}

/// Gaussian elimination with partial pivoting; `n <= 4`.
fn solve_linear(mut m: [[f64; 5]; 4], n: usize) -> Option<[f64; 4]> {
    for col in 0..n {
        let pivot = (col..n).max_by(|&i, &j| m[i][col].abs().total_cmp(&m[j][col].abs()))?;
        if m[pivot][col].abs() < 1e-14 {
            return None;
        }
        m.swap(col, pivot);
        let lead = m[col];
        for row in m.iter_mut().take(n).skip(col + 1) {
            let f = row[col] / lead[col];
            for (value, x) in row.iter_mut().zip(lead).take(n + 1).skip(col) {
                *value -= f * x;
            }
        }
    }
    let mut x = [0.0; 4];
    for row in (0..n).rev() {
        let mut value = m[row][n];
        for k in row + 1..n {
            value -= m[row][k] * x[k];
        }
        x[row] = value / m[row][row];
    }
    Some(x)
}

impl Pair<'_> {
    fn points(&self, x: &[f64; 4]) -> (Point3, Point3) {
        (self.a.point(x[0], x[1]), self.b.point(x[2], x[3]))
    }

    /// Unit intersection direction agreeing with `like`.
    fn tangent(&self, x: &[f64; 4], like: Vec3) -> KernelResult<Vec3> {
        let t = self.a.normal(x[0], x[1]).cross(self.b.normal(x[2], x[3]));
        if t.norm() < 2e-3 {
            return Err(unsupported("surfaces meet at too shallow an angle"));
        }
        let t = t / t.norm();
        Ok(if t.dot(like) < 0.0 { -t } else { t })
    }

    /// Newton iteration onto both surfaces, either in the plane through `plane`
    /// or with parameter `fixed` held on its domain boundary.
    fn solve(
        &self,
        mut x: [f64; 4],
        plane: Option<(Point3, Vec3)>,
        fixed: Option<usize>,
    ) -> KernelResult<[f64; 4]> {
        for _ in 0..40 {
            let (p, q) = self.points(&x);
            let gap = p - q;
            let off = plane.map_or(0.0, |(m, t)| (p - m).dot(t));
            if gap.norm() < 1e-12 && off.abs() < 1e-10 {
                break;
            }
            let (au, av) = self.a.d1(x[0], x[1]);
            let (bu, bv) = self.b.d1(x[2], x[3]);
            let columns = [au, av, -bu, -bv];
            let free: Vec<usize> = (0..4).filter(|&k| Some(k) != fixed).collect();
            let n = free.len();
            let mut m = [[0.0; 5]; 4];
            for (c, &k) in free.iter().enumerate() {
                let d = columns[k].to_array();
                for row in 0..3 {
                    m[row][c] = d[row];
                }
                if let Some((_, t)) = plane {
                    if n == 4 && k < 2 {
                        m[3][c] = columns[k].dot(t);
                    }
                }
            }
            let rhs = gap.to_array();
            for row in 0..3 {
                m[row][n] = -rhs[row];
            }
            if n == 4 {
                m[3][n] = -off;
            }
            let Some(step) = solve_linear(m, n) else {
                return Err(unsupported("intersection point is singular"));
            };
            for (c, &k) in free.iter().enumerate() {
                x[k] += step[c];
            }
            if step.iter().all(|s| s.abs() < 1e-15) {
                break;
            }
        }
        let (p, q) = self.points(&x);
        if p.distance(q) > 1e-9 {
            return Err(unsupported("intersection point cannot be refined"));
        }
        Ok(x)
    }

    fn residual(&self, p: Point3, x: &[f64; 4]) -> f64 {
        let off = |s: &Surf, uv: [f64; 2]| {
            let q = s.invert_near(p, uv);
            s.point(q[0], q[1]).distance(p)
        };
        off(self.a, [x[0], x[1]]).max(off(self.b, [x[2], x[3]]))
    }

    /// Inserts samples until the Hermite spline follows both surfaces.
    fn refine(
        &self,
        from: Sample,
        to: Sample,
        depth: usize,
        out: &mut Vec<Sample>,
    ) -> KernelResult<()> {
        let chord = from.point.distance(to.point);
        let angle = from
            .tangent
            .cross(to.tangent)
            .norm()
            .atan2(from.tangent.dot(to.tangent));
        let h = chord * (1.0 + angle * angle / 24.0);
        let mid = from.point.midpoint(to.point) + (from.tangent - to.tangent) * (h / 8.0);
        let guess: [f64; 4] = std::array::from_fn(|k| 0.5 * (from.uv[k] + to.uv[k]));
        let quarter = from.point
            + (mid - from.point) * 0.5
            + (from.tangent * h - (mid - from.point) * 2.0) * 0.125;
        if chord < 1e-4
            || (self.residual(mid, &guess) <= 3e-10 && self.residual(quarter, &guess) <= 1e-9)
        {
            out.push(to);
            return Ok(());
        }
        if depth > 14 {
            return Err(unsupported(
                "intersection curve cannot be fitted accurately",
            ));
        }
        let direction = to.point - from.point;
        let x = self.solve(guess, Some((mid, direction / direction.norm())), None)?;
        let sample = Sample {
            point: self.points(&x).0,
            tangent: self.tangent(&x, from.tangent)?,
            uv: x,
        };
        self.refine(from, sample, depth + 1, out)?;
        self.refine(sample, to, depth + 1, out)
    }

    fn branch(&self, branch: &TracedBranch) -> KernelResult<Branch> {
        let count = branch.samples.len();
        let mut samples: Vec<Sample> = Vec::with_capacity(count);
        for (i, s) in branch.samples.iter().enumerate() {
            if samples
                .last()
                .is_some_and(|l| l.point.distance(s.point) < 1e-7)
                && i + 1 != count
            {
                continue;
            }
            let mut x = [s.uv1.x, s.uv1.y, s.uv2.x, s.uv2.y];
            let mut fixed = None;
            if !branch.closed && (i == 0 || i + 1 == count) {
                let surfs = [self.a, self.b];
                for k in 0..4 {
                    if surfs[k / 2].period(k % 2).is_some() {
                        continue;
                    }
                    let tol = 1e-5 * (self.hi[k] - self.lo[k]);
                    for bound in [self.lo[k], self.hi[k]] {
                        if (x[k] - bound).abs() < tol {
                            x[k] = bound;
                            fixed = Some(k);
                        }
                    }
                }
            }
            let plane = fixed.is_none().then_some((s.point, s.tangent));
            let x = self.solve(x, plane, fixed)?;
            let sample = Sample {
                point: self.points(&x).0,
                tangent: self.tangent(&x, s.tangent)?,
                uv: x,
            };
            if samples
                .last()
                .is_some_and(|l| l.point.distance(sample.point) < 1e-7)
            {
                samples.pop();
            }
            samples.push(sample);
        }
        if samples.len() < 2 {
            return Err(unsupported("intersection curve is too short"));
        }
        let mut fine = vec![samples[0]];
        for w in samples.windows(2) {
            self.refine(w[0], w[1], 0, &mut fine)?;
        }
        let mut nodes: Vec<(Point3, Vec3)> = fine.iter().map(|s| (s.point, s.tangent)).collect();
        if branch.closed {
            let first = nodes[0];
            if let Some(last) = nodes.last_mut() {
                *last = first;
            }
        }
        let spline = Bezier::hermite(&nodes)
            .ok_or_else(|| unsupported("intersection curve has too few points"))?;
        let range = spline.domain();
        Ok(Branch {
            curve: Arc::new(spline),
            a: range.start,
            b: range.end,
            closed: branch.closed,
        })
    }
}

pub(super) fn intersect(a: &Patch, b: &Patch, out: &mut Section) -> KernelResult<()> {
    let ((alo, ahi), (blo, bhi)) = (domain(a), domain(b));
    let first = a
        .surf
        .clone()
        .to_surface([alo[0], ahi[0]], [alo[1], ahi[1]])?;
    let second = b
        .surf
        .clone()
        .to_surface([blo[0], bhi[0]], [blo[1], bhi[1]])?;
    let found = intersect_surfaces_traced(first.as_ref(), second.as_ref(), Tolerance::STANDARD)?;
    match found.status() {
        IntersectionStatus::Overlapping => {
            return Err(unsupported("free-form faces partially coincide"));
        }
        IntersectionStatus::Incomplete => {
            return Err(unsupported("surface intersection is incomplete"));
        }
        _ => {}
    }
    if !found.complete {
        return Err(unsupported("surface intersection is incomplete"));
    }
    for contact in &found.contacts {
        if contact.kind != ContactKind::Touch {
            return Err(unsupported("intersection curves cross each other"));
        }
        out.tangencies.push(contact.sample.point);
    }
    let pair = Pair {
        a: &a.surf,
        b: &b.surf,
        lo: [alo[0], alo[1], blo[0], blo[1]],
        hi: [ahi[0], ahi[1], bhi[0], bhi[1]],
    };
    for branch in &found.branches {
        if branch.kind == BranchKind::Tangent {
            out.tangencies
                .extend(branch.samples.iter().map(|s| s.point));
            continue;
        }
        let broken = |e| matches!(e, BranchEnd::Singular | BranchEnd::Stalled);
        if broken(branch.start) || broken(branch.end) {
            return Err(unsupported("intersection curve ends at a singular point"));
        }
        out.curves.push(pair.branch(branch)?);
    }
    Ok(())
}
