//! Converts store solids into faces bounded by true boundary loops only.
//! Periodic seams and degenerate edges are artifacts and are rebuilt later.

use std::collections::{HashMap, HashSet};
use std::sync::Arc;

use occt_core::{Curve3d, KernelResult};
use occt_geom::Line3d;
use occt_topo::{BRepStore, EdgeId, Orientation, SolidId, VertexId};

use super::pool::{Chain, Pool};
use super::surf::{Kind, Surf};
use super::unsupported;

/// Directed reference to a chain.
pub(super) type Use = (usize, bool);

pub(super) struct Face {
    pub side: usize,
    pub surf: Surf,
    /// True when the effective face normal equals the natural surface normal.
    pub sense: bool,
    /// Boundary loops, the face lying to the left seen along the natural normal.
    pub loops: Vec<Vec<Use>>,
    pub seams: Vec<usize>,
    /// Vertices of degenerate input edges (poles and apices inside the face).
    pub singular: Vec<usize>,
}

impl Face {
    pub fn boundary(&self) -> impl Iterator<Item = &Use> {
        self.loops.iter().flatten()
    }
}

struct Loader<'a> {
    store: &'a BRepStore,
    verts: HashMap<VertexId, usize>,
    chains: HashMap<EdgeId, usize>,
}

impl Loader<'_> {
    fn vertex(&mut self, pool: &mut Pool, id: VertexId) -> KernelResult<usize> {
        if let Some(&v) = self.verts.get(&id) {
            return Ok(v);
        }
        let v = pool.verts.add(self.store.vertex(id)?.point)?;
        self.verts.insert(id, v);
        Ok(v)
    }

    fn chain(&mut self, pool: &mut Pool, id: EdgeId) -> KernelResult<usize> {
        if let Some(&c) = self.chains.get(&id) {
            return Ok(c);
        }
        let edge = self.store.edge(id)?;
        let v0 = self.vertex(pool, edge.start)?;
        let v1 = self.vertex(pool, edge.end)?;
        let (curve, a, b): (Arc<dyn Curve3d>, f64, f64) = match &edge.curve {
            Some(curve) => (curve.clone(), edge.range.start, edge.range.end),
            None => {
                let line = Line3d::from_points(pool.verts.points[v0], pool.verts.points[v1])?;
                let r = line.domain();
                (Arc::new(line), r.start, r.end)
            }
        };
        let slack = 1e-5_f64.max(edge.tolerance);
        if curve.point(a).distance(pool.verts.points[v0]) > slack
            || curve.point(b).distance(pool.verts.points[v1]) > slack
        {
            return Err(unsupported("edge curve does not meet its vertices"));
        }
        let c = pool.add_chain(Chain::new(curve, a, b, v0, v1));
        self.chains.insert(id, c);
        Ok(c)
    }
}

/// Appends the faces of `solid` to `faces`.
pub(super) fn solid(
    store: &BRepStore,
    pool: &mut Pool,
    id: SolidId,
    side: usize,
    faces: &mut Vec<Face>,
) -> KernelResult<()> {
    let first = faces.len();
    let mut loader = Loader {
        store,
        verts: HashMap::new(),
        chains: HashMap::new(),
    };
    for oriented in store.solid_faces(id)? {
        let face = store.face(oriented.id)?;
        let surf = Surf::from_surface(face.surface.as_ref())?;
        let sense = oriented.orientation.compose(face.orientation) == Orientation::Forward;
        let wires: Vec<_> = std::iter::once(face.outer_wire)
            .chain(face.inner_wires.iter().copied())
            .collect();
        let mut count: HashMap<EdgeId, usize> = HashMap::new();
        for &w in &wires {
            for oe in &store.wire(w)?.edges {
                *count.entry(oe.id).or_default() += 1;
            }
        }
        let mut uses: Vec<(Use, usize, usize)> = Vec::new();
        let mut singular = Vec::new();
        let mut seen = HashSet::new();
        for &w in &wires {
            for oe in &store.wire(w)?.edges {
                let edge = store.edge(oe.id)?;
                if edge.is_degenerated {
                    singular.push(loader.vertex(pool, edge.start)?);
                    continue;
                }
                if count[&oe.id] > 1 {
                    if surf.is_plane() && seen.insert(oe.id) {
                        return Err(unsupported("planar face uses an edge twice"));
                    }
                    continue;
                }
                let c = loader.chain(pool, oe.id)?;
                let forward = oe.orientation == Orientation::Forward;
                let (v0, v1) = (pool.chains[c].v0, pool.chains[c].v1);
                let (from, to) = if forward { (v0, v1) } else { (v1, v0) };
                uses.push(((c, forward), from, to));
            }
        }
        let mut loops = Vec::new();
        let mut used = vec![false; uses.len()];
        for first in 0..uses.len() {
            if used[first] {
                continue;
            }
            used[first] = true;
            let mut lp = vec![uses[first].0];
            let (start, mut end) = (uses[first].1, uses[first].2);
            while end != start {
                let Some(next) = (0..uses.len()).find(|&i| !used[i] && uses[i].1 == end) else {
                    return Err(unsupported("open boundary loop on an input face"));
                };
                used[next] = true;
                lp.push(uses[next].0);
                end = uses[next].2;
            }
            loops.push(lp);
        }
        let closed = matches!(
            surf.kind,
            Kind::Sphere { .. } | Kind::Torus { .. } | Kind::Nurbs(_)
        );
        if loops.is_empty() && !closed {
            return Err(unsupported("face without a boundary loop"));
        }
        faces.push(Face {
            side,
            surf,
            sense,
            loops,
            seams: Vec::new(),
            singular,
        });
    }
    orient(pool, &mut faces[first..])
}

fn reverse(lp: &mut [Use]) {
    lp.reverse();
    for u in lp {
        u.1 = !u.1;
    }
}

/// Signed area enclosed by a loop in the parameters of a plane.
fn planar_area(pool: &Pool, surf: &Surf, lp: &[Use]) -> f64 {
    let mut points = Vec::new();
    for &(c, forward) in lp {
        let c = &pool.chains[c];
        for i in 0..64 {
            let s = f64::from(i) / 64.0;
            let s = if forward { s } else { 1.0 - s };
            points.push(surf.invert(c.curve.point(c.a + (c.b - c.a) * s)));
        }
    }
    let n = points.len();
    (0..n)
        .map(|i| {
            let (a, b) = (points[i], points[(i + 1) % n]);
            0.5 * (a[0] * b[1] - a[1] * b[0])
        })
        .sum()
}

/// Makes every loop run with its face on the left. Producers disagree about
/// the wire direction of reversed faces, so planar faces are oriented from
/// their geometry and the others through the edges they share.
fn orient(pool: &Pool, faces: &mut [Face]) -> KernelResult<()> {
    let mut known: Vec<Vec<bool>> = faces.iter().map(|f| vec![false; f.loops.len()]).collect();
    for (f, face) in faces.iter_mut().enumerate() {
        if !face.surf.is_plane() {
            continue;
        }
        let areas: Vec<f64> = face
            .loops
            .iter()
            .map(|lp| planar_area(pool, &face.surf, lp))
            .collect();
        let outer = (0..areas.len()).max_by(|&i, &j| areas[i].abs().total_cmp(&areas[j].abs()));
        for (i, lp) in face.loops.iter_mut().enumerate() {
            if (areas[i] > 0.0) != (Some(i) == outer) {
                reverse(lp);
            }
            known[f][i] = true;
        }
    }
    let mut uses: HashMap<usize, Vec<(usize, usize)>> = HashMap::new();
    for (f, face) in faces.iter().enumerate() {
        for (l, lp) in face.loops.iter().enumerate() {
            for u in lp {
                uses.entry(u.0).or_default().push((f, l));
            }
        }
    }
    // Direction of the chain as traversed with the outward normal up.
    let effective = |face: &Face, l: usize, chain: usize| {
        face.loops[l]
            .iter()
            .find(|u| u.0 == chain)
            .map(|u| u.1 == face.sense)
    };
    loop {
        let mut progress = false;
        for f in 0..faces.len() {
            for l in 0..faces[f].loops.len() {
                if known[f][l] {
                    continue;
                }
                let wanted = faces[f].loops[l].iter().find_map(|u| {
                    let &(g, m) = uses[&u.0].iter().find(|&&(g, m)| known[g][m])?;
                    let other = effective(&faces[g], m, u.0)?;
                    Some(effective(&faces[f], l, u.0)? != other)
                });
                if let Some(agrees) = wanted {
                    if !agrees {
                        reverse(&mut faces[f].loops[l]);
                    }
                    known[f][l] = true;
                    progress = true;
                }
            }
        }
        if progress {
            continue;
        }
        // No oriented neighbour: trust the stored direction of one loop.
        let Some(next) = known.iter_mut().flatten().find(|k| !**k) else {
            break;
        };
        *next = true;
    }
    for (&chain, list) in &uses {
        if let [(f, l), (g, m)] = list[..] {
            if effective(&faces[f], l, chain) == effective(&faces[g], m, chain) {
                return Err(unsupported("input face loops are inconsistently oriented"));
            }
        }
    }
    Ok(())
}
