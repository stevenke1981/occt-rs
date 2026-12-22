//! Turns seeds into branches, each traced once.

use occt_math::{Point2, Vec3};

use super::critical::{self, Critical, Hessian};
use super::march::{Sample, Singular, Walk, unwrap_near};
use super::seeds::{Seeds, project};
use super::surf::{Params, Surf, exceeds, uv1, uv2};
use super::{
    BranchEnd, BranchKind, ContactKind, ContactPoint, SurfaceSample, TracedBranch, Tracer,
};

impl Tracer<'_> {
    fn sample_at(&self, x: &Params, t: Vec3) -> Sample {
        Sample {
            x: *x,
            p: self.marcher.pair.mid(x),
            t,
        }
    }

    fn public(&self, s: &Sample) -> SurfaceSample {
        SurfaceSample {
            point: s.p,
            uv1: Point2::new(s.x[0], s.x[1]),
            uv2: Point2::new(s.x[2], s.x[3]),
            tangent: s.t,
        }
    }

    fn contact(&mut self, x: &Params, kind: ContactKind) {
        let sample = self.public(&self.sample_at(x, Vec3::ZERO));
        let near = 1e-4 * self.marcher.scale;
        if self
            .out
            .contacts
            .iter()
            .all(|c| c.sample.point.distance(sample.point) > near)
        {
            self.out.contacts.push(ContactPoint { sample, kind });
        }
    }

    /// Whether the intersection point `x` already lies on a traced branch.
    fn covered(&self, x: &Params) -> bool {
        let pair = self.marcher.pair;
        let tol = self.marcher.tol;
        let p = pair.mid(x);
        let same = (10.0 * tol).max(1e-7 * self.marcher.scale);
        for branch in &self.out.branches {
            for w in branch.samples.windows(2) {
                let seg = w[1].point - w[0].point;
                let len = seg.norm();
                let s = if len > 0.0 {
                    ((p - w[0].point).dot(seg) / (len * len)).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                let foot = w[0].point + seg * s;
                let reach = (4.0 * self.marcher.chord).max(0.25 * len) + same;
                let d = foot.distance(p);
                if d > reach {
                    continue;
                }
                if d <= same {
                    return true;
                }
                if len <= 0.0 {
                    continue;
                }
                let lerp = |a: f64, b: f64| a + s * (b - a);
                let mut m = [
                    lerp(w[0].uv1.x, w[1].uv1.x),
                    lerp(w[0].uv1.y, w[1].uv1.y),
                    lerp(w[0].uv2.x, w[1].uv2.x),
                    lerp(w[0].uv2.y, w[1].uv2.y),
                ];
                let n = seg / len;
                // Cut both curves with the plane through `p`.
                let gap = pair.solve(&mut m, [true; 4], Some((p, n)), self.marcher.target());
                if gap <= tol && pair.mid(&m).distance(p) <= same {
                    return true;
                }
            }
        }
        false
    }

    /// Whether `x` belongs to the tolerance zone of a tangential contact.
    fn in_contact_zone(&self, x: &Params) -> bool {
        let pair = self.marcher.pair;
        let (tol, scale) = (self.marcher.tol, self.marcher.scale);
        if pair.direction(x).is_some_and(|(_, sin)| sin > 0.05) {
            return false;
        }
        let Some(c) = critical::find(&pair, *x, scale, tol) else {
            return false;
        };
        if c.f.abs() > tol
            || self
                .singular
                .iter()
                .any(|s| s.p.distance(c.p) <= 1e-3 * scale)
        {
            return false;
        }
        let cx = unwrap_near(&pair, c.x, x);
        [0.25, 0.5, 0.75].iter().all(|&s| {
            let m: Params = std::array::from_fn(|k| cx[k] + s * (x[k] - cx[k]));
            project(&pair.b, pair.a.point(uv1(&m)), uv2(&m)).1 <= tol
        })
    }

    fn push_branch(&mut self, samples: &[Sample], kind: BranchKind, ends: [BranchEnd; 2]) -> bool {
        let pair = self.marcher.pair;
        let length: f64 = samples.windows(2).map(|w| w[0].p.distance(w[1].p)).sum();
        if samples.len() < 2 || length <= (10.0 * self.marcher.tol).max(1e-9 * self.marcher.scale) {
            return false;
        }
        let max_residual = samples.iter().map(|s| pair.gap(&s.x)).fold(0.0, f64::max);
        let samples = samples.iter().map(|s| self.public(s)).collect();
        if ends.contains(&BranchEnd::Stalled) {
            self.out.complete = false;
        }
        self.out.branches.push(TracedBranch {
            samples,
            closed: ends[0] == BranchEnd::Closed,
            kind,
            start: ends[0],
            end: ends[1],
            max_residual,
        });
        true
    }

    /// Joins the walks in both directions from one seed; `back` is reversed.
    fn join(forward: Walk, back: Walk) -> (Vec<Sample>, [BranchEnd; 2]) {
        let mut samples: Vec<Sample> = back
            .samples
            .iter()
            .skip(1)
            .rev()
            .map(|s| Sample { t: -s.t, ..*s })
            .collect();
        samples.extend(forward.samples);
        (samples, [back.end, forward.end])
    }

    fn trace_seed(&mut self, x: &Params) {
        let pair = self.marcher.pair;
        let (a, b) = (pair.a.canon(uv1(x)), pair.b.canon(uv2(x)));
        let x = [a[0], a[1], b[0], b[1]];
        let p = pair.mid(&x);
        let near = 2e-3 * self.marcher.scale;
        if self.singular.iter().any(|s| s.p.distance(p) <= near)
            || self.covered(&x)
            || self.in_contact_zone(&x)
        {
            return;
        }
        let Some((dir, _)) = pair.direction(&x) else {
            return;
        };
        let walk = |t: Vec3, sign: f64| {
            self.marcher.walk(
                vec![self.sample_at(&x, t)],
                sign,
                None,
                &self.singular,
                &self.poles,
            )
        };
        let forward = walk(dir, 1.0);
        let (samples, ends) = if forward.end == BranchEnd::Closed {
            (forward.samples, [BranchEnd::Closed; 2])
        } else {
            let back = walk(-dir, -1.0);
            if back.end == BranchEnd::Closed {
                let flipped = back.samples.iter().rev().map(|s| Sample { t: -s.t, ..*s });
                (flipped.collect(), [BranchEnd::Closed; 2])
            } else {
                Self::join(forward, back)
            }
        };
        // Safety net against a duplicate that slipped past the seed test.
        if samples.len() > 4 {
            let duplicate = [samples.len() / 3, 2 * samples.len() / 3]
                .iter()
                .all(|&i| self.covered(&samples[i].x));
            if duplicate {
                return;
            }
        }
        if !self.push_branch(&samples, BranchKind::Transversal, ends) {
            let apex = |surf: &Surf<'_>, uv: [f64; 2]| {
                let (_, du, dv) = surf.eval(uv);
                du.cross(dv).norm() <= 1e-6 * du.norm_squared().max(dv.norm_squared())
            };
            if ends == [BranchEnd::Boundary; 2] || apex(&pair.a, uv1(&x)) || apex(&pair.b, uv2(&x))
            {
                self.contact(&x, ContactKind::Touch);
            } else {
                self.out.complete = false;
            }
        }
    }

    /// Traces the four arms leaving a crossing point.
    fn trace_arms(&mut self, index: usize, h: &Hessian) {
        let pair = self.marcher.pair;
        let s = self.singular[index];
        let [(l1, v1), (l2, v2)] = h.eig;
        let (a, b) = (l2.abs().sqrt(), l1.abs().sqrt());
        let rho = 4e-3 * self.marcher.scale;
        for (i, j) in [(1.0, 1.0), (-1.0, -1.0), (1.0, -1.0), (-1.0, 1.0)] {
            let d2 = [i * a * v1[0] + j * b * v2[0], i * a * v1[1] + j * b * v2[1]];
            let dir = h.e1 * d2[0] + h.e2 * d2[1];
            let dir = dir / dir.norm();
            let target = s.p + dir * rho;
            let (ua, _) = project(&pair.a, target, uv1(&s.x));
            let (ub, _) = project(&pair.b, target, uv2(&s.x));
            let mut x = [ua[0], ua[1], ub[0], ub[1]];
            let gap = pair.solve(
                &mut x,
                [true; 4],
                Some((target, dir)),
                self.marcher.target(),
            );
            let x = unwrap_near(&pair, x, &s.x);
            if exceeds(gap, self.marcher.tol)
                || !pair.a.inside(uv1(&x), self.marcher.tol)
                || !pair.b.inside(uv2(&x), self.marcher.tol)
                || pair.mid(&x).distance(target) > 0.5 * rho
                || self.covered(&x)
            {
                continue;
            }
            let Some((t, _)) = pair.direction(&x) else {
                continue;
            };
            let sign = if t.dot(dir) >= 0.0 { 1.0 } else { -1.0 };
            let start = Sample {
                x: s.x,
                p: s.p,
                t: dir,
            };
            let arm = self.marcher.walk(
                vec![start, self.sample_at(&x, t * sign)],
                sign,
                Some(index),
                &self.singular,
                &self.poles,
            );
            let mut samples = arm.samples;
            let mut ends = [BranchEnd::Singular, arm.end];
            // Keep the `n1 x n2` orientation.
            if sign < 0.0 {
                samples.reverse();
                for sample in &mut samples {
                    sample.t = -sample.t;
                }
                ends.reverse();
            }
            self.push_branch(&samples, BranchKind::Transversal, ends);
        }
    }

    /// Traces the curve of tangency through `c`, if there is one.
    fn trace_tangent(&mut self, c: &Critical, along: Vec3) -> bool {
        let near = 1e-3 * self.marcher.scale;
        let known = self
            .out
            .branches
            .iter()
            .filter(|b| b.kind == BranchKind::Tangent)
            .any(|b| {
                b.samples.windows(2).any(|w| {
                    let seg = w[1].point - w[0].point;
                    let s = ((c.p - w[0].point).dot(seg) / seg.norm_squared()).clamp(0.0, 1.0);
                    (w[0].point + seg * s).distance(c.p) <= near
                })
            });
        if known {
            return true;
        }
        let start = self.sample_at(&c.x, along);
        let forward = self.marcher.walk_tangent(start, along);
        let (samples, ends) = if forward.end == BranchEnd::Closed {
            (forward.samples, [BranchEnd::Closed; 2])
        } else {
            let back = self.marcher.walk_tangent(start, -along);
            Self::join(forward, back)
        };
        let length: f64 = samples.windows(2).map(|w| w[0].p.distance(w[1].p)).sum();
        length > near && self.push_branch(&samples, BranchKind::Tangent, ends)
    }

    /// Whether a parameter point lies in (or within a patch of) a coincident
    /// region, where contacts and tangent curves carry no information.
    fn in_overlap(&self, x: &Params, leaf: f64) -> bool {
        let pair = self.marcher.pair;
        self.out.overlaps.iter().any(|o| {
            let inside = |surf: &Surf<'_>, uv: [f64; 2], lo: Point2, hi: Point2| {
                let c = surf.canon(uv);
                let pad = [surf.param_reach(uv, 0, leaf), surf.param_reach(uv, 1, leaf)];
                c[0] >= lo.x - pad[0]
                    && c[0] <= hi.x + pad[0]
                    && c[1] >= lo.y - pad[1]
                    && c[1] <= hi.y + pad[1]
            };
            inside(&pair.a, uv1(x), o.uv1_min, o.uv1_max)
                && inside(&pair.b, uv2(x), o.uv2_min, o.uv2_max)
        })
    }

    pub(super) fn trace(&mut self, seeds: Seeds, leaf: f64) {
        let pair = self.marcher.pair;
        let (tol, scale) = (self.marcher.tol, self.marcher.scale);
        // Tangency at a pole is invisible to Newton in parameter space.
        let mut found = seeds.critical;
        for pole in &self.poles {
            let mut x = [0.0; 4];
            let own = if pole.side == 0 { pair.a } else { pair.b };
            x[2 * pole.side] = own.lo[0];
            x[2 * pole.side + 1] = own.lo[1];
            x[2 * pole.side + pole.k] = pole.bound;
            x[2 - 2 * pole.side] = pole.other_uv[0];
            x[3 - 2 * pole.side] = pole.other_uv[1];
            let normals = pair.a.normal(uv1(&x)).zip(pair.b.normal(uv2(&x)));
            let Some((n, m)) = normals else {
                continue;
            };
            if n.cross(m).norm() <= 1e-6
                && found.iter().all(|c| c.p.distance(pole.p) > 1e-4 * scale)
            {
                let f = (pair.b.point(uv2(&x)) - pair.a.point(uv1(&x))).dot(n);
                found.push(Critical { x, p: pole.p, n, f });
            }
        }
        let critical: Vec<Critical> = found
            .into_iter()
            .filter(|c| c.f.abs() > tol || !self.in_overlap(&c.x, leaf))
            .collect();
        let mut near_seeds = Vec::new();
        let mut arms = Vec::new();
        let mut curves = Vec::new();
        for c in &critical {
            let h = critical::hessian(&pair, c, scale);
            if c.f.abs() > tol {
                critical::ray_seeds(&pair, c, &h, scale, &mut near_seeds);
                continue;
            }
            let [(l1, v1), (l2, v2)] = h.eig;
            let big = l1.abs().max(l2.abs());
            let (small, v) = if l1.abs() < l2.abs() {
                (l1.abs(), v1)
            } else {
                (l2.abs(), v2)
            };
            if big * scale <= 1e-5 {
                self.contact(&c.x, ContactKind::Degenerate);
            } else if small <= 2e-4 * big {
                curves.push((*c, h.e1 * v[0] + h.e2 * v[1], l1 * l2));
            } else if l1 * l2 < 0.0 {
                arms.push((self.singular.len(), h));
                self.singular.push(Singular { x: c.x, p: c.p });
            } else {
                self.contact(&c.x, ContactKind::Touch);
            }
        }
        for (c, along, _) in curves {
            if !self.trace_tangent(&c, along) {
                self.contact(&c.x, ContactKind::Degenerate);
            }
        }
        for (x, along) in &seeds.edges {
            let p = pair.mid(x);
            let Some(n) = pair.a.normal(uv1(x)) else {
                continue;
            };
            let c = Critical {
                x: *x,
                p,
                n,
                f: 0.0,
            };
            if !self.in_overlap(x, leaf) && !self.trace_tangent(&c, *along) {
                self.contact(x, ContactKind::Touch);
            }
        }
        for i in 0..self.singular.len() {
            let x = self.singular[i].x;
            self.contact(&x, ContactKind::Crossing);
        }
        for (index, h) in arms {
            self.trace_arms(index, &h);
        }
        let valid = |x: &Params| {
            pair.gap(x) <= tol && pair.a.inside(uv1(x), tol) && pair.b.inside(uv2(x), tol)
        };
        let near_seeds: Vec<Params> = near_seeds
            .into_iter()
            .filter_map(|mut x| {
                pair.solve(&mut x, [true; 4], None, self.marcher.target());
                valid(&x).then_some(x)
            })
            .collect();
        // Parameters are arbitrary at a pole, so seeds there go last (and are
        // then normally covered already).
        let at_pole = |x: &Params| {
            let p = pair.mid(x);
            self.poles
                .iter()
                .any(|pole| pole.p.distance(p) <= 4e-3 * scale)
        };
        let (late, early): (Vec<&Params>, Vec<&Params>) = seeds
            .boundary
            .iter()
            .chain(&near_seeds)
            .chain(&seeds.interior)
            .partition(|x| at_pole(x));
        for x in early.into_iter().chain(late) {
            self.trace_seed(x);
        }
        // A contact swallowed by a tangent curve is not an isolated point.
        let tangent: Vec<_> = self
            .out
            .branches
            .iter()
            .filter(|b| b.kind == BranchKind::Tangent)
            .flat_map(|b| b.samples.windows(2).map(|w| (w[0].point, w[1].point)))
            .collect();
        let mut contacts = std::mem::take(&mut self.out.contacts);
        contacts.retain(|c| {
            let s = &c.sample;
            let x = [s.uv1.x, s.uv1.y, s.uv2.x, s.uv2.y];
            c.kind == ContactKind::Crossing
                || !self.in_overlap(&x, leaf)
                    && tangent.iter().all(|&(a, b)| {
                        let seg = b - a;
                        let t = ((s.point - a).dot(seg) / seg.norm_squared()).clamp(0.0, 1.0);
                        (a + seg * t).distance(s.point) > 1e-3 * scale
                    })
        });
        self.out.contacts = contacts;
    }
}
