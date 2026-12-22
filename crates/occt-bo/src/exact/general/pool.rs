//! Shared vertex and edge pool: both operands end up referencing identical edges.

use std::collections::HashMap;
use std::sync::Arc;

use occt_core::{Curve3d, KernelResult};
use occt_math::{BBox3, Point3};

use super::curve;
use super::unsupported;

/// Points closer than this are one vertex.
pub(super) const MERGE: f64 = 1e-6;

#[derive(Default)]
pub(super) struct Verts {
    pub points: Vec<Point3>,
}

impl Verts {
    pub fn add(&mut self, p: Point3) -> KernelResult<usize> {
        let mut near = None;
        for (i, &q) in self.points.iter().enumerate() {
            let d = p.distance(q);
            if d <= MERGE {
                return Ok(i);
            }
            if d <= 20.0 * MERGE {
                near = Some(i);
            }
        }
        if near.is_some() {
            return Err(unsupported("nearly coincident intersection points"));
        }
        self.points.push(p);
        Ok(self.points.len() - 1)
    }
}

/// An unsplit curve with the vertices found on it.
pub(super) struct Chain {
    pub curve: Arc<dyn Curve3d>,
    pub a: f64,
    pub b: f64,
    pub v0: usize,
    pub v1: usize,
    pub speed: f64,
    pub bbox: BBox3,
    splits: Vec<(f64, usize)>,
    pieces: Vec<(usize, bool)>,
}

impl Chain {
    pub fn new(curve: Arc<dyn Curve3d>, a: f64, b: f64, v0: usize, v1: usize) -> Self {
        let speed = curve::speed(curve.as_ref(), a, b);
        let bbox = curve::bbox(curve.as_ref(), a, b);
        Self {
            curve,
            a,
            b,
            v0,
            v1,
            speed,
            bbox,
            splits: Vec::new(),
            pieces: Vec::new(),
        }
    }

    pub fn split(&mut self, t: f64, v: usize) {
        self.splits.push((t, v));
    }

    /// Canonical edges covering the chain, with `true` for equal direction.
    pub fn pieces(&self) -> &[(usize, bool)] {
        &self.pieces
    }
}

/// A canonical edge of the shared pool.
pub(super) struct PEdge {
    pub curve: Arc<dyn Curve3d>,
    pub a: f64,
    pub b: f64,
    pub v0: usize,
    pub v1: usize,
}

impl PEdge {
    pub fn point(&self, s: f64) -> Point3 {
        self.curve.point(self.a + (self.b - self.a) * s)
    }
}

#[derive(Default)]
pub(super) struct Pool {
    pub verts: Verts,
    pub chains: Vec<Chain>,
    pub edges: Vec<PEdge>,
    by_ends: HashMap<(usize, usize), Vec<usize>>,
}

impl Pool {
    pub fn add_chain(&mut self, chain: Chain) -> usize {
        self.chains.push(chain);
        self.chains.len() - 1
    }

    /// Splits every chain at every vertex lying on it and builds shared edges.
    pub fn finish(&mut self) -> KernelResult<()> {
        for c in 0..self.chains.len() {
            self.split_chain(c)?;
        }
        Ok(())
    }

    fn split_chain(&mut self, c: usize) -> KernelResult<()> {
        let chain = &self.chains[c];
        let (curve, a, b) = (chain.curve.clone(), chain.a, chain.b);
        let mut cuts = chain.splits.clone();
        let (lo, hi) = (chain.bbox.min, chain.bbox.max);
        for (v, &p) in self.verts.points.iter().enumerate() {
            let inside = p.x >= lo.x - 1e-5
                && p.y >= lo.y - 1e-5
                && p.z >= lo.z - 1e-5
                && p.x <= hi.x + 1e-5
                && p.y <= hi.y + 1e-5
                && p.z <= hi.z + 1e-5;
            if !inside || cuts.iter().any(|x| x.1 == v) {
                continue;
            }
            let (t, d) = curve::project(curve.as_ref(), a, b, p);
            if d <= MERGE {
                cuts.push((t, v));
            }
        }
        // Drop cuts at the chain ends; those vertices are already present.
        cuts.retain(|x| x.1 != chain.v0 && x.1 != chain.v1);
        cuts.sort_by(|x, y| x.0.total_cmp(&y.0));
        cuts.dedup_by_key(|x| x.1);
        let mut nodes = vec![(a, chain.v0)];
        nodes.extend(cuts);
        nodes.push((b, chain.v1));
        let mut pieces = Vec::new();
        for w in nodes.windows(2) {
            let ((ta, va), (tb, vb)) = (w[0], w[1]);
            if tb - ta <= 1e-12 {
                return Err(unsupported("degenerate curve piece"));
            }
            pieces.push(self.edge(curve.clone(), ta, tb, va, vb)?);
        }
        self.chains[c].pieces = pieces;
        Ok(())
    }

    fn edge(
        &mut self,
        curve: Arc<dyn Curve3d>,
        a: f64,
        b: f64,
        v0: usize,
        v1: usize,
    ) -> KernelResult<(usize, bool)> {
        let key = (v0.min(v1), v0.max(v1));
        let candidate = PEdge {
            curve,
            a,
            b,
            v0,
            v1,
        };
        if let Some(list) = self.by_ends.get(&key) {
            for &i in list {
                let e = &self.edges[i];
                let same = [0.31, 0.5, 0.77].iter().all(|&s| {
                    let p = candidate.point(s);
                    curve::project(e.curve.as_ref(), e.a, e.b, p).1 <= 4.0 * MERGE
                });
                if !same {
                    continue;
                }
                let forward = if v0 != v1 {
                    v0 == e.v0
                } else {
                    let p = candidate.point(0.25);
                    let (t, _) = curve::project(e.curve.as_ref(), e.a, e.b, p);
                    t < 0.5 * (e.a + e.b)
                };
                return Ok((i, forward));
            }
        }
        self.edges.push(candidate);
        self.by_ends
            .entry(key)
            .or_default()
            .push(self.edges.len() - 1);
        Ok((self.edges.len() - 1, true))
    }
}
