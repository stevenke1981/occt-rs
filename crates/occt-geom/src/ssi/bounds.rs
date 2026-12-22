//! Lazy bounding-volume hierarchy over a surface and the dual-tree traversal
//! that yields the small patch pairs which may intersect. NURBS surfaces use
//! rational Bezier control hulls (rigorous); other surfaces use samples plus a
//! second-difference margin.

use occt_core::nurbs_data::NurbsSurfaceData;
use occt_math::{BBox3, Point3, Vec3};

use super::surf::Surf;
use crate::BSplineSurface;

/// Initial grid per direction for sampled (non-NURBS) surfaces.
const SAMPLED_GRID: usize = 8;
const MAX_DEPTH: u32 = 40;
/// Normal variation (radians) under which a patch counts as flat.
const FLAT_SPREAD: f64 = 0.6;

#[derive(Clone)]
struct Bezier {
    nu: usize,
    nv: usize,
    /// Homogeneous control points `(wx, wy, wz, w)`, `u` major.
    cp: Vec<[f64; 4]>,
}

impl Bezier {
    fn split(&self, dir: usize) -> (Self, Self) {
        let mut l = self.clone();
        let mut r = self.clone();
        let (count, len, step, stride) = if dir == 0 {
            (self.nv, self.nu, self.nv, 1)
        } else {
            (self.nu, self.nv, 1, self.nv)
        };
        for line in 0..count {
            let base = line * stride;
            let mut w: Vec<[f64; 4]> = (0..len).map(|i| self.cp[base + i * step]).collect();
            for k in 0..len {
                l.cp[base + k * step] = w[0];
                r.cp[base + (len - 1 - k) * step] = w[len - 1 - k];
                for i in 0..len - 1 - k {
                    w[i] = std::array::from_fn(|c| 0.5 * (w[i][c] + w[i + 1][c]));
                }
            }
        }
        (l, r)
    }

    fn points(&self) -> Vec<Point3> {
        self.cp
            .iter()
            .map(|h| Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]))
            .collect()
    }
}

#[derive(Clone)]
enum Geo {
    Group,
    Bezier(Bezier),
    Sampled,
}

pub(crate) struct Node {
    pub lo: [f64; 2],
    pub hi: [f64; 2],
    geo: Geo,
    pts: Vec<Point3>,
    margin: f64,
    pub bbox: BBox3,
    pub diam: f64,
    /// Mean unit normal (zero for group nodes).
    pub normal: Vec3,
    /// Largest angle between a sampled normal and the mean.
    pub spread: f64,
    children: Option<(usize, usize)>,
    depth: u32,
}

impl Node {
    pub fn center(&self) -> [f64; 2] {
        [
            0.5 * (self.lo[0] + self.hi[0]),
            0.5 * (self.lo[1] + self.hi[1]),
        ]
    }

    fn done(&self, leaf: f64) -> bool {
        !matches!(self.geo, Geo::Group)
            && ((self.diam <= leaf && self.spread <= FLAT_SPREAD) || self.depth >= MAX_DEPTH)
    }
}

pub(crate) struct Tree<'a> {
    surf: Surf<'a>,
    pub nodes: Vec<Node>,
    pub root: usize,
}

fn diag(b: &BBox3) -> f64 {
    b.size().norm()
}

impl<'a> Tree<'a> {
    pub fn new(surf: Surf<'a>) -> Self {
        let mut tree = Self {
            surf,
            nodes: Vec::new(),
            root: 0,
        };
        let grid = tree.bezier_grid().unwrap_or_else(|| {
            let at = |k: usize, i: usize| {
                if i == SAMPLED_GRID {
                    surf.hi[k]
                } else {
                    surf.lo[k] + surf.range(k) * i as f64 / SAMPLED_GRID as f64
                }
            };
            (0..SAMPLED_GRID)
                .map(|i| {
                    (0..SAMPLED_GRID)
                        .map(|j| {
                            tree.leaf_node(
                                [at(0, i), at(1, j)],
                                [at(0, i + 1), at(1, j + 1)],
                                Geo::Sampled,
                                0,
                            )
                        })
                        .collect()
                })
                .collect()
        });
        tree.root = tree.group(&grid, 0, grid.len(), 0, grid[0].len());
        tree
    }

    /// Splits a NURBS surface into Bezier spans, or `None` if not applicable.
    fn bezier_grid(&mut self) -> Option<Vec<Vec<usize>>> {
        let data: NurbsSurfaceData = self.surf.s.nurbs_surface_data()?;
        let (pu, pv) = (data.degree_u, data.degree_v);
        let clamped = |k: &[f64], p: usize| {
            k.len() > 2 * p + 1 && k[0] == k[p] && k[k.len() - 1] == k[k.len() - 1 - p]
        };
        if !clamped(&data.knots_u, pu) || !clamped(&data.knots_v, pv) {
            return None;
        }
        let dom = [
            (data.knots_u[0], data.knots_u[data.knots_u.len() - 1]),
            (data.knots_v[0], data.knots_v[data.knots_v.len() - 1]),
        ];
        if (0..2).any(|k| dom[k] != (self.surf.lo[k], self.surf.hi[k])) {
            return None;
        }
        let breaks = |knots: &[f64]| {
            let mut b: Vec<f64> = knots.to_vec();
            b.dedup();
            b
        };
        let (bu, bv) = (breaks(&data.knots_u), breaks(&data.knots_v));
        let mut s = BSplineSurface::new(
            pu,
            pv,
            data.knots_u.clone(),
            data.knots_v.clone(),
            data.control_grid.clone(),
            data.weights.clone(),
        )
        .ok()?;
        for &u in &bu[1..bu.len() - 1] {
            while s.knots_u().iter().filter(|&&k| k == u).count() < pu {
                s = s.insert_knot_u(u).ok()?;
            }
        }
        for &v in &bv[1..bv.len() - 1] {
            while s.knots_v().iter().filter(|&&k| k == v).count() < pv {
                s = s.insert_knot_v(v).ok()?;
            }
        }
        let (nu, nv) = (bu.len() - 1, bv.len() - 1);
        if s.control_grid().len() != nu * pu + 1 || s.control_grid()[0].len() != nv * pv + 1 {
            return None;
        }
        let mut grid = Vec::with_capacity(nu);
        for i in 0..nu {
            let mut row = Vec::with_capacity(nv);
            for j in 0..nv {
                let mut cp = Vec::with_capacity((pu + 1) * (pv + 1));
                for a in 0..=pu {
                    for b in 0..=pv {
                        let p = s.control_grid()[i * pu + a][j * pv + b];
                        let w = s.weights()[i * pu + a][j * pv + b];
                        cp.push([p.x * w, p.y * w, p.z * w, w]);
                    }
                }
                let bez = Bezier {
                    nu: pu + 1,
                    nv: pv + 1,
                    cp,
                };
                row.push(self.leaf_node(
                    [bu[i], bv[j]],
                    [bu[i + 1], bv[j + 1]],
                    Geo::Bezier(bez),
                    0,
                ));
            }
            grid.push(row);
        }
        Some(grid)
    }

    fn leaf_node(&mut self, lo: [f64; 2], hi: [f64; 2], geo: Geo, depth: u32) -> usize {
        let at = |i: usize, j: usize| {
            [
                lo[0] + (hi[0] - lo[0]) * i as f64 / 2.0,
                lo[1] + (hi[1] - lo[1]) * j as f64 / 2.0,
            ]
        };
        let mut samples = [[Point3::ORIGIN; 3]; 3];
        let mut normals = Vec::with_capacity(9);
        for (i, row) in samples.iter_mut().enumerate() {
            for (j, p) in row.iter_mut().enumerate() {
                let uv = at(i, j);
                *p = self.surf.s.point(uv[0], uv[1]);
                if let Some(n) = self.surf.normal(uv) {
                    normals.push(n);
                }
            }
        }
        let (pts, margin) = if let Geo::Bezier(b) = &geo {
            (b.points(), 0.0)
        } else {
            let second = |a: Point3, b: Point3, c: Point3| ((a - b) + (c - b)).norm();
            let mut du = 0.0_f64;
            let mut dv = 0.0_f64;
            for (k, row) in samples.iter().enumerate() {
                du = du.max(second(samples[0][k], samples[1][k], samples[2][k]));
                dv = dv.max(second(row[0], row[1], row[2]));
            }
            (samples.iter().flatten().copied().collect(), 0.5 * (du + dv))
        };
        let mut sum = Vec3::ZERO;
        for &n in &normals {
            sum = sum + n;
        }
        let len = sum.norm();
        let (normal, spread) = if len > 1e-9 {
            let m = sum / len;
            let spread = normals
                .iter()
                .map(|n| n.dot(m).clamp(-1.0, 1.0).acos())
                .fold(0.0_f64, f64::max);
            (m, spread)
        } else {
            (Vec3::ZERO, std::f64::consts::PI)
        };
        self.push(Node {
            lo,
            hi,
            geo,
            margin,
            bbox: BBox3::from_points(pts.iter().copied())
                .unwrap_or_else(|| BBox3::from_point(Point3::ORIGIN)),
            pts,
            diam: 0.0,
            normal,
            spread,
            children: None,
            depth,
        })
    }

    fn push(&mut self, mut node: Node) -> usize {
        node.diam = diag(&node.bbox);
        if node.margin > 0.0 {
            let m = Vec3::new(node.margin, node.margin, node.margin);
            let b = node.bbox;
            node.bbox.expand_point(b.center() - (b.size() * 0.5 + m));
            node.bbox.expand_point(b.center() + (b.size() * 0.5 + m));
        }
        self.nodes.push(node);
        self.nodes.len() - 1
    }

    fn group(&mut self, grid: &[Vec<usize>], i0: usize, i1: usize, j0: usize, j1: usize) -> usize {
        if i1 - i0 == 1 && j1 - j0 == 1 {
            return grid[i0][j0];
        }
        let (a, b) = if i1 - i0 >= j1 - j0 {
            let m = (i0 + i1) / 2;
            (
                self.group(grid, i0, m, j0, j1),
                self.group(grid, m, i1, j0, j1),
            )
        } else {
            let m = (j0 + j1) / 2;
            (
                self.group(grid, i0, i1, j0, m),
                self.group(grid, i0, i1, m, j1),
            )
        };
        let mut bbox = self.nodes[a].bbox;
        bbox.expand_box(self.nodes[b].bbox);
        let lo = self.nodes[a].lo;
        let hi = self.nodes[b].hi;
        let (l, h) = (
            bbox.center() - bbox.size() * 0.5,
            bbox.center() + bbox.size() * 0.5,
        );
        let pts = (0..8)
            .map(|c| {
                Point3::new(
                    if c & 1 == 0 { l.x } else { h.x },
                    if c & 2 == 0 { l.y } else { h.y },
                    if c & 4 == 0 { l.z } else { h.z },
                )
            })
            .collect();
        self.push(Node {
            lo,
            hi,
            geo: Geo::Group,
            pts,
            margin: 0.0,
            bbox,
            diam: 0.0,
            normal: Vec3::ZERO,
            spread: std::f64::consts::PI,
            children: Some((a, b)),
            depth: 0,
        })
    }

    fn children(&mut self, i: usize) -> (usize, usize) {
        if let Some(c) = self.nodes[i].children {
            return c;
        }
        let (lo, hi, depth) = (self.nodes[i].lo, self.nodes[i].hi, self.nodes[i].depth);
        let c = [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])];
        // Split the parameter direction that is longer in 3D.
        let p = |u: f64, v: f64| self.surf.s.point(u, v);
        let lu = p(lo[0], c[1]).distance(p(c[0], c[1])) + p(c[0], c[1]).distance(p(hi[0], c[1]));
        let lv = p(c[0], lo[1]).distance(p(c[0], c[1])) + p(c[0], c[1]).distance(p(c[0], hi[1]));
        let dir = usize::from(lv > lu);
        let (ga, gb) = match &self.nodes[i].geo {
            Geo::Bezier(b) => {
                let (l, r) = b.split(dir);
                (Geo::Bezier(l), Geo::Bezier(r))
            }
            _ => (Geo::Sampled, Geo::Sampled),
        };
        let mut mid_hi = hi;
        mid_hi[dir] = c[dir];
        let mut mid_lo = lo;
        mid_lo[dir] = c[dir];
        let a = self.leaf_node(lo, mid_hi, ga, depth + 1);
        let b = self.leaf_node(mid_lo, hi, gb, depth + 1);
        self.nodes[i].children = Some((a, b));
        (a, b)
    }
}

fn separated(a: &Node, b: &Node, tol: f64) -> bool {
    if !a.bbox.overlaps(&b.bbox, tol) {
        return true;
    }
    let pad = a.margin + b.margin + tol;
    let interval = |pts: &[Point3], axis: Vec3| {
        pts.iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |acc, &p| {
                let d = axis.dot(p - Point3::ORIGIN);
                (acc.0.min(d), acc.1.max(d))
            })
    };
    let cross = a.normal.cross(b.normal);
    [a.normal, b.normal, cross].into_iter().any(|axis| {
        let len = axis.norm();
        if len < 1e-6 {
            return false;
        }
        let axis = axis / len;
        let (a0, a1) = interval(&a.pts, axis);
        let (b0, b1) = interval(&b.pts, axis);
        a0 > b1 + pad || b0 > a1 + pad
    })
}

/// Dual-tree traversal. `prune` may claim a near-parallel pair (coincident
/// region) so that it is not subdivided further. Returns the surviving leaf
/// pairs and whether the traversal ran to completion within `budget`.
pub(crate) fn leaf_pairs(
    a: &mut Tree<'_>,
    b: &mut Tree<'_>,
    leaf: f64,
    tol: f64,
    budget: usize,
    mut prune: impl FnMut(&Node, &Node) -> bool,
) -> (Vec<(usize, usize)>, bool) {
    let mut out = Vec::new();
    let mut stack = vec![(a.root, b.root)];
    let mut visited = 0usize;
    while let Some((i, j)) = stack.pop() {
        visited += 1;
        if out.len() >= budget || visited >= budget.saturating_mul(40) {
            return (out, false);
        }
        if separated(&a.nodes[i], &b.nodes[j], tol) || prune(&a.nodes[i], &b.nodes[j]) {
            continue;
        }
        let (da, db) = (a.nodes[i].done(leaf), b.nodes[j].done(leaf));
        if da && db {
            out.push((i, j));
        } else if db || (!da && a.nodes[i].diam >= b.nodes[j].diam) {
            let (x, y) = a.children(i);
            stack.push((x, j));
            stack.push((y, j));
        } else {
            let (x, y) = b.children(j);
            stack.push((i, x));
            stack.push((i, y));
        }
    }
    (out, true)
}
