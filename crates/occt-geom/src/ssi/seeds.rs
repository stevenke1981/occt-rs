//! Seed discovery: subdivision, coincident regions, contacts along domain
//! edges and poles.

use std::collections::HashSet;

use occt_math::{Point2, Vec3};

use super::bounds::{Node, Tree, leaf_pairs};
use super::critical::{self, Critical};
use super::march::Pole;
use super::surf::{Params, Surf, exceeds, newton, uv1, uv2};
use super::{OverlapRegion, Tracer};

const LEAF_PAIR_BUDGET: usize = 60_000;

#[derive(Default)]
pub(super) struct Seeds {
    pub boundary: Vec<Params>,
    pub interior: Vec<Params>,
    pub critical: Vec<Critical>,
    /// Boundary points where the surfaces are tangent, with the edge direction.
    pub edges: Vec<(Params, Vec3)>,
}

/// Closest point of `surf` to `target`, starting at `start`.
pub(super) fn project(
    surf: &Surf<'_>,
    target: occt_math::Point3,
    start: [f64; 2],
) -> ([f64; 2], f64) {
    let mut x = [start[0], start[1], 0.0, 0.0];
    newton::<3>(
        &mut x,
        [true, true, false, false],
        [surf.range(0), surf.range(1), 1.0, 1.0],
        |x| {
            let d = surf.point(uv1(x)) - target;
            [d.x, d.y, d.z]
        },
        |x| {
            let (_, u, v) = surf.eval(uv1(x));
            [
                [u.x, v.x, 0.0, 0.0],
                [u.y, v.y, 0.0, 0.0],
                [u.z, v.z, 0.0, 0.0],
            ]
        },
        0.0,
        12,
    );
    let uv = surf.clamp_bounded(uv1(&x));
    (uv, surf.point(uv).distance(target))
}

/// Parameters matched on the other surface if the whole node lies on it.
fn coincident_cell(
    node: &Node,
    on: &Surf<'_>,
    other: &Surf<'_>,
    other_start: [f64; 2],
    tol: f64,
) -> Option<(Vec<[f64; 2]>, bool)> {
    let mut matched = Vec::with_capacity(16);
    let mut same = true;
    let mut start = other_start;
    for i in 0..4 {
        for j in 0..4 {
            let uv = [
                node.lo[0] + (node.hi[0] - node.lo[0]) * (i as f64 + 0.5) / 4.0,
                node.lo[1] + (node.hi[1] - node.lo[1]) * (j as f64 + 0.5) / 4.0,
            ];
            let (found, d) = project(other, on.point(uv), start);
            if exceeds(d, tol) {
                return None;
            }
            let dot = on.normal(uv)?.dot(other.normal(found)?);
            if 1.0 - dot.abs() > 5e-7 {
                return None;
            }
            same = dot > 0.0;
            matched.push(found);
            start = found;
        }
    }
    Some((matched, same))
}

/// Whether the node stays clearly on one side of the other surface. This
/// compares the surfaces with each other, so near-parallel offsets (concentric
/// spheres) are rejected without subdividing down to their separation.
fn stands_off(node: &Node, far: &Node, on: &Surf<'_>, other: &Surf<'_>, tol: f64) -> bool {
    let mut d = [[0.0; 3]; 3];
    let mut start = far.center();
    for (i, row) in d.iter_mut().enumerate() {
        for (j, v) in row.iter_mut().enumerate() {
            let uv = [
                node.lo[0] + (node.hi[0] - node.lo[0]) * i as f64 / 2.0,
                node.lo[1] + (node.hi[1] - node.lo[1]) * j as f64 / 2.0,
            ];
            let p = on.point(uv);
            let (found, dist) = project(other, p, start);
            let Some(n) = other.normal(found) else {
                return false;
            };
            *v = (p - other.point(found)).dot(n);
            // The foot must be a true perpendicular foot near the far node.
            let near = (0..2).all(|k| {
                let pad = 0.5 * (far.hi[k] - far.lo[k]) + 1e-12;
                found[k] >= far.lo[k] - pad && found[k] <= far.hi[k] + pad
            });
            if !near || dist - v.abs() > 1e-3 * dist {
                return false;
            }
            start = found;
        }
    }
    let second = |a: f64, b: f64, c: f64| (a - 2.0 * b + c).abs();
    let mut du = 0.0_f64;
    let mut dv = 0.0_f64;
    for (k, row) in d.iter().enumerate() {
        du = du.max(second(d[0][k], d[1][k], d[2][k]));
        dv = dv.max(second(row[0], row[1], row[2]));
    }
    let limit = 2.0 * (du + dv) + tol;
    let all = d.iter().flatten();
    all.clone().all(|&v| v > limit) || all.clone().all(|&v| v < -limit)
}

fn grow(min: &mut Point2, max: &mut Point2, uv: [f64; 2]) {
    *min = Point2::new(min.x.min(uv[0]), min.y.min(uv[1]));
    *max = Point2::new(max.x.max(uv[0]), max.y.max(uv[1]));
}

impl Tracer<'_> {
    /// Subdivides both surfaces and collects seeds from the surviving pairs.
    pub(super) fn search(&mut self, leaf: f64) -> Seeds {
        let pair = self.marcher.pair;
        let (tol, scale) = (self.marcher.tol, self.marcher.scale);
        let mut first = Tree::new(pair.a);
        let mut second = Tree::new(pair.b);
        let mut covered: HashSet<(usize, [u64; 4])> = HashSet::new();
        let mut overlap: Option<OverlapRegion> = None;
        let prune = |a: &Node, b: &Node| {
            if a.spread > 0.35 || b.spread > 0.35 || a.normal.dot(b.normal).abs() < 0.97 {
                return false;
            }
            let side = usize::from(b.diam < a.diam);
            let (node, other) = if side == 0 { (a, b) } else { (b, a) };
            let key = (
                side,
                [node.lo[0], node.lo[1], node.hi[0], node.hi[1]].map(f64::to_bits),
            );
            if covered.contains(&key) {
                return true;
            }
            if node.diam > 0.25 * scale || node.diam < 0.25 * leaf {
                return false;
            }
            let (on, to) = if side == 0 {
                (&pair.a, &pair.b)
            } else {
                (&pair.b, &pair.a)
            };
            let Some((matched, same)) = coincident_cell(node, on, to, other.center(), tol) else {
                return node.diam <= 8.0 * leaf && stands_off(node, other, on, to, tol);
            };
            covered.insert(key);
            let inf = Point2::new(f64::INFINITY, f64::INFINITY);
            let neg = Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
            let region = overlap.get_or_insert(OverlapRegion {
                uv1_min: inf,
                uv1_max: neg,
                uv2_min: inf,
                uv2_max: neg,
                same_orientation: same,
            });
            let own = [node.lo, node.hi];
            let (on1, on2): (&[[f64; 2]], &[[f64; 2]]) = if side == 0 {
                (&own, &matched)
            } else {
                (&matched, &own)
            };
            for &uv in on1 {
                grow(&mut region.uv1_min, &mut region.uv1_max, pair.a.canon(uv));
            }
            for &uv in on2 {
                grow(&mut region.uv2_min, &mut region.uv2_max, pair.b.canon(uv));
            }
            true
        };
        let (pairs, done) = leaf_pairs(&mut first, &mut second, leaf, tol, LEAF_PAIR_BUDGET, prune);
        self.out.overlaps.extend(overlap);
        self.out.complete &= done;

        let mut seeds = Seeds::default();
        let target = self.marcher.target();
        let surfs = [pair.a, pair.b];
        let degenerate: Vec<bool> = (0..8)
            .map(|i| surfs[i / 4].degenerate_edge((i / 2) % 2, i % 2 == 1, 1e-9 * scale))
            .collect();
        for (i, j) in pairs {
            let (a, b) = (&first.nodes[i], &second.nodes[j]);
            let (ca, cb) = (a.center(), b.center());
            let start = [ca[0], ca[1], cb[0], cb[1]];
            let valid = |x: &Params| {
                pair.a.inside(uv1(x), tol)
                    && pair.b.inside(uv2(x), tol)
                    && pair.direction(x).is_some_and(|(_, sin)| sin > 1e-6)
            };
            let mut x = start;
            if pair.solve(&mut x, [true; 4], None, target) <= tol && valid(&x) {
                seeds.interior.push(x);
            }
            let spread = (a.spread + b.spread + 0.25).min(1.5);
            if a.normal.dot(b.normal).abs() >= spread.cos() {
                if let Some(c) = critical::find(&pair, start, scale, tol) {
                    let new = seeds
                        .critical
                        .iter()
                        .all(|k| k.p.distance(c.p) > 1e-4 * scale);
                    if new {
                        seeds.critical.push(c);
                    }
                }
            }
            for (side, node) in [a, b].into_iter().enumerate() {
                let surf = surfs[side];
                for k in 0..2 {
                    for (upper, bound) in [surf.lo[k], surf.hi[k]].into_iter().enumerate() {
                        let edge = if upper == 0 { node.lo[k] } else { node.hi[k] };
                        if surf.periodic[k] || edge != bound || degenerate[4 * side + 2 * k + upper]
                        {
                            continue;
                        }
                        let mut x = start;
                        x[2 * side + k] = bound;
                        let mut free = [true; 4];
                        free[2 * side + k] = false;
                        if pair.solve(&mut x, free, None, target) > tol {
                            continue;
                        }
                        if valid(&x) {
                            seeds.boundary.push(x);
                        } else if pair.a.inside(uv1(&x), tol)
                            && pair.b.inside(uv2(&x), tol)
                            && seeds
                                .edges
                                .iter()
                                .all(|e| pair.mid(&e.0).distance(pair.mid(&x)) > 0.5 * leaf)
                        {
                            let uv = if side == 0 { uv1(&x) } else { uv2(&x) };
                            let (_, du, dv) = surf.eval(uv);
                            let along = if k == 0 { dv } else { du };
                            if along.norm() > 0.0 {
                                seeds.edges.push((x, along / along.norm()));
                            }
                        }
                    }
                }
            }
        }
        seeds
    }

    pub(super) fn find_poles(&mut self) {
        let pair = self.marcher.pair;
        let tol = self.marcher.tol.max(1e-9 * self.marcher.scale);
        for (side, (surf, other)) in [(pair.a, pair.b), (pair.b, pair.a)].into_iter().enumerate() {
            for k in 0..2 {
                for (upper, bound) in [surf.lo[k], surf.hi[k]].into_iter().enumerate() {
                    if !surf.degenerate_edge(k, upper == 1, 1e-9 * self.marcher.scale) {
                        continue;
                    }
                    let mut uv = [surf.lo[0], surf.lo[1]];
                    uv[k] = bound;
                    let p = surf.point(uv);
                    let best = (0..25)
                        .map(|i| {
                            let at = |d: usize, n: usize| {
                                other.lo[d] + other.range(d) * (n as f64 + 0.5) / 5.0
                            };
                            project(&other, p, [at(0, i / 5), at(1, i % 5)])
                        })
                        .min_by(|a, b| a.1.total_cmp(&b.1));
                    if let Some((other_uv, d)) = best {
                        if d <= tol {
                            self.poles.push(Pole {
                                side,
                                k,
                                bound,
                                p,
                                other_uv,
                            });
                        }
                    }
                }
            }
        }
    }
}
