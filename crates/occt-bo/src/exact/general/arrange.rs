//! Planar arrangement of a face's parameter-space curves into regions.

use std::f64::consts::{PI, TAU};

use occt_core::KernelResult;

use super::surf::Surf;
use super::unsupported;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Role {
    /// Original face boundary; only the direction bounding the face exists.
    Boundary,
    /// Periodic seam; each direction lives on its own side of the window.
    Seam,
    /// Intersection curve inside the face; both directions exist.
    Section,
    /// Pole or apex edge.
    Degenerate,
}

#[derive(Debug, Clone)]
pub(super) struct Half {
    pub edge: Option<usize>,
    /// Traversal equals the canonical edge direction.
    pub fwd: bool,
    pub role: Role,
    pub from: usize,
    pub to: usize,
    /// Samples in canonical parameter order (traversal order if degenerate).
    pub uv: Vec<[f64; 2]>,
    /// Outgoing parameter tangent at the start and at the end (pointing back).
    pub out_tangent: [f64; 2],
    pub back_tangent: [f64; 2],
}

impl Half {
    pub fn traversal(&self) -> impl Iterator<Item = [f64; 2]> + '_ {
        let reverse = self.edge.is_some() && !self.fwd;
        (0..self.uv.len()).map(move |i| {
            if reverse {
                self.uv[self.uv.len() - 1 - i]
            } else {
                self.uv[i]
            }
        })
    }

    fn start(&self) -> [f64; 2] {
        self.traversal().next().unwrap_or([0.0; 2])
    }

    fn end(&self) -> [f64; 2] {
        self.traversal().last().unwrap_or([0.0; 2])
    }
}

pub(super) struct Region {
    /// Outer loop first (counter-clockwise in parameters), then holes.
    pub loops: Vec<Vec<usize>>,
}

pub(super) fn area(points: &[[f64; 2]]) -> f64 {
    let n = points.len();
    if n < 3 {
        return 0.0;
    }
    let o = points[0];
    let mut sum = 0.0;
    for i in 1..n - 1 {
        let a = [points[i][0] - o[0], points[i][1] - o[1]];
        let b = [points[i + 1][0] - o[0], points[i + 1][1] - o[1]];
        sum += a[0] * b[1] - a[1] * b[0];
    }
    0.5 * sum
}

pub(super) fn contains(polygon: &[[f64; 2]], p: [f64; 2]) -> bool {
    let mut inside = false;
    let n = polygon.len();
    for i in 0..n {
        let (a, b) = (polygon[i], polygon[(i + 1) % n]);
        if (a[1] > p[1]) != (b[1] > p[1]) {
            let x = a[0] + (p[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0]);
            if x > p[0] {
                inside = !inside;
            }
        }
    }
    inside
}

pub(super) fn polygon(halves: &[Half], cycle: &[usize]) -> Vec<[f64; 2]> {
    let mut out = Vec::new();
    for &h in cycle {
        let skip = halves[h].uv.len().saturating_sub(1);
        out.extend(halves[h].traversal().take(skip));
    }
    out
}

fn find(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

/// Sample points from the start of `h`, or backwards from its end, in the
/// scaled parameter plane.
fn scaled(h: &Half, from_end: bool, s: [f64; 2]) -> Vec<[f64; 2]> {
    let mut points: Vec<[f64; 2]> = h.traversal().map(|q| [q[0] * s[0], q[1] * s[1]]).collect();
    if from_end {
        points.reverse();
    }
    points
}

/// Length of the first sample step.
fn first_step(h: &Half, from_end: bool, s: [f64; 2]) -> f64 {
    match scaled(h, from_end, s)[..] {
        [a, b, ..] => (b[0] - a[0]).hypot(b[1] - a[1]),
        _ => f64::INFINITY,
    }
}

/// Direction from the start to the point `reach` along the samples.
fn probe(h: &Half, from_end: bool, s: [f64; 2], reach: f64) -> f64 {
    let points = scaled(h, from_end, s);
    let Some(&start) = points.first() else {
        return 0.0;
    };
    let mut walked = 0.0;
    let mut at = start;
    for w in points.windows(2) {
        let step = (w[1][0] - w[0][0]).hypot(w[1][1] - w[0][1]);
        if walked + step >= reach && step > 0.0 {
            let f = (reach - walked) / step;
            at = [
                w[0][0] + (w[1][0] - w[0][0]) * f,
                w[0][1] + (w[1][1] - w[0][1]) * f,
            ];
            break;
        }
        walked += step;
        at = w[1];
    }
    (at[1] - start[1]).atan2(at[0] - start[0])
}

/// Traces all regions bounded by the half-edges.
pub(super) fn regions(surf: &Surf, halves: &[Half]) -> KernelResult<Vec<Region>> {
    let tol = 1e-4 / surf.size().max(1.0);
    let mut nodes: Vec<(usize, [f64; 2])> = Vec::new();
    let mut node = |vertex: usize, uv: [f64; 2]| {
        if let Some(i) = nodes.iter().position(|n| {
            n.0 == vertex && (n.1[0] - uv[0]).abs() < tol && (n.1[1] - uv[1]).abs() < tol
        }) {
            return i;
        }
        nodes.push((vertex, uv));
        nodes.len() - 1
    };
    let ends: Vec<(usize, usize)> = halves
        .iter()
        .map(|h| (node(h.from, h.start()), node(h.to, h.end())))
        .collect();
    let mut outgoing = vec![Vec::new(); nodes.len()];
    for (i, e) in ends.iter().enumerate() {
        outgoing[e.0].push(i);
    }
    let scale: Vec<[f64; 2]> = nodes
        .iter()
        .map(|n| {
            let (du, dv) = surf.d1(n.1[0], n.1[1]);
            [
                du.norm().max(0.05 * surf.size()),
                dv.norm().max(0.05 * surf.size()),
            ]
        })
        .collect();
    let mut next = vec![usize::MAX; halves.len()];
    let mut taken = vec![false; halves.len()];
    for (i, h) in halves.iter().enumerate() {
        let n = ends[i].1;
        let s = scale[n];
        let angle = |t: [f64; 2]| (t[1] * s[1]).atan2(t[0] * s[0]);
        // Turn clockwise from the direction leading back along `h`.
        let back = angle(h.back_tangent);
        // Curves leaving in the same direction are told apart by where they
        // are a short way along.
        let reach = outgoing[n]
            .iter()
            .map(|&j| first_step(&halves[j], false, s))
            .fold(first_step(h, true, s), f64::min);
        let turn = |j: usize| {
            let twin =
                halves[j].edge.is_some() && halves[j].edge == h.edge && halves[j].fwd != h.fwd;
            let d = (back - angle(halves[j].out_tangent)).rem_euclid(TAU);
            let probed = probe(h, true, s, reach) - probe(&halves[j], false, s, reach);
            // The same difference, unwrapped next to the tangent value.
            let fine = d + (probed - d + PI).rem_euclid(TAU) - PI;
            if twin {
                (TAU, TAU)
            } else if !(1e-7..=TAU - 1e-7).contains(&d) {
                let fine = fine.rem_euclid(TAU);
                (if fine < PI { 0.0 } else { TAU }, fine)
            } else {
                (d, fine)
            }
        };
        let mut best: Option<((f64, f64), usize)> = None;
        for &j in &outgoing[n] {
            let d = turn(j);
            match best {
                Some((b, k)) if (d.0 - b.0).abs() < 1e-7 => {
                    let twins = halves[j].edge == halves[k].edge;
                    if !twins && (d.1 - b.1).abs() < 1e-9 {
                        return Err(unsupported("edges meet tangentially inside a face"));
                    }
                    if d.1 < b.1 {
                        best = Some((d, j));
                    }
                }
                Some((b, _)) if d.0 > b.0 => {}
                _ => best = Some((d, j)),
            }
        }
        let Some((_, j)) = best else {
            return Err(unsupported("intersection curve ends inside a face"));
        };
        if taken[j] {
            return Err(unsupported("ambiguous face arrangement"));
        }
        taken[j] = true;
        next[i] = j;
    }
    let mut parent: Vec<usize> = (0..nodes.len()).collect();
    for e in &ends {
        let (a, b) = (find(&mut parent, e.0), find(&mut parent, e.1));
        parent[a] = b;
    }
    let mut seen = vec![false; halves.len()];
    let mut outers: Vec<Outer> = Vec::new();
    let mut holes: Vec<(usize, Vec<usize>, [f64; 2])> = Vec::new();
    for start in 0..halves.len() {
        if seen[start] {
            continue;
        }
        let mut cycle = Vec::new();
        let mut i = start;
        while !seen[i] {
            seen[i] = true;
            cycle.push(i);
            i = next[i];
        }
        if i != start {
            return Err(unsupported("ambiguous face arrangement"));
        }
        for &a in &cycle {
            if halves[a].role == Role::Section
                && cycle
                    .iter()
                    .any(|&b| b != a && halves[b].edge == halves[a].edge)
            {
                return Err(unsupported("intersection curve ends inside a face"));
            }
        }
        let component = find(&mut parent, ends[start].0);
        let poly = polygon(halves, &cycle);
        let value = area(&poly);
        if value > 0.0 {
            outers.push(Outer {
                area: value,
                component,
                cycle,
                poly,
            });
        } else {
            let first = &halves[cycle[0]];
            let mut it = first.traversal().skip(first.uv.len() / 2 - 1);
            let a = it.next().unwrap_or_else(|| first.start());
            let b = it.next().unwrap_or(a);
            holes.push((component, cycle, [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])]));
        }
    }
    let mut out: Vec<Region> = outers
        .iter()
        .map(|o| Region {
            loops: vec![o.cycle.clone()],
        })
        .collect();
    for (component, cycle, p) in holes {
        let owner = outers
            .iter()
            .enumerate()
            .filter(|(_, o)| o.component != component && contains(&o.poly, p))
            .min_by(|a, b| a.1.area.total_cmp(&b.1.area))
            .map(|(i, _)| i)
            .ok_or_else(|| unsupported("face loop has no enclosing region"))?;
        out[owner].loops.push(cycle);
    }
    Ok(out)
}

/// A counter-clockwise cycle bounding a region from outside.
struct Outer {
    area: f64,
    component: usize,
    cycle: Vec<usize>,
    poly: Vec<[f64; 2]>,
}

/// Parameter points well inside the region, the clearest first.
pub(super) fn interiors(
    surf: &Surf,
    halves: &[Half],
    region: &Region,
) -> KernelResult<Vec<[f64; 2]>> {
    let polys: Vec<Vec<[f64; 2]>> = region.loops.iter().map(|c| polygon(halves, c)).collect();
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for p in polys.iter().flatten() {
        lo = lo.min(p[1]);
        hi = hi.max(p[1]);
    }
    let mut found: Vec<(f64, [f64; 2])> = Vec::new();
    for k in [0.5137, 0.2719, 0.7311, 0.0931, 0.9077, 0.4013, 0.6121] {
        let v = lo + (hi - lo) * k;
        let mut xs: Vec<f64> = Vec::new();
        for poly in &polys {
            let n = poly.len();
            for i in 0..n {
                let (a, b) = (poly[i], poly[(i + 1) % n]);
                if (a[1] > v) != (b[1] > v) {
                    xs.push(a[0] + (v - a[1]) / (b[1] - a[1]) * (b[0] - a[0]));
                }
            }
        }
        xs.sort_by(f64::total_cmp);
        for pair in xs.chunks_exact(2) {
            for f in [0.5, 0.31, 0.69] {
                let q = [pair[0] + (pair[1] - pair[0]) * f, v];
                let (du, dv) = surf.d1(q[0], q[1]);
                let s = [du.norm().max(1e-6), dv.norm().max(1e-6)];
                let mut clear = f64::INFINITY;
                for poly in &polys {
                    let n = poly.len();
                    for i in 0..n {
                        let a = [(poly[i][0] - q[0]) * s[0], (poly[i][1] - q[1]) * s[1]];
                        let b = poly[(i + 1) % n];
                        let b = [(b[0] - q[0]) * s[0], (b[1] - q[1]) * s[1]];
                        let d = [b[0] - a[0], b[1] - a[1]];
                        let len = d[0] * d[0] + d[1] * d[1];
                        let t = if len > 0.0 {
                            (-(a[0] * d[0] + a[1] * d[1]) / len).clamp(0.0, 1.0)
                        } else {
                            0.0
                        };
                        clear = clear.min((a[0] + d[0] * t).hypot(a[1] + d[1] * t));
                    }
                }
                if clear > 2e-5 {
                    found.push((clear, q));
                }
            }
        }
    }
    if found.is_empty() {
        return Err(unsupported("face region is too thin to classify"));
    }
    found.sort_by(|a, b| b.0.total_cmp(&a.0));
    Ok(found.into_iter().map(|b| b.1).collect())
}
