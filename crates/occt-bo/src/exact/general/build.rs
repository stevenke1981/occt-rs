//! Assembles selected face regions into shells and solids.

use std::collections::HashMap;

use occt_core::KernelResult;
use occt_math::Point3;
use occt_topo::{BRepStore, Edge, Face, Orientation, Oriented, Shell, Solid, SolidId, Wire};

use super::arrange::{self, Half};
use super::inside::{self, Place, Side, Trim, Where};
use super::measure;
use super::pool::{MERGE, Pool};
use super::surf::Surf;
use super::{curve, unsupported};

/// One face of the result: a surface region and its orientation.
pub(super) struct OutFace {
    pub surf: Surf,
    /// Effective normal equals the natural surface normal.
    pub sense: bool,
    pub halves: Vec<Half>,
    pub loops: Vec<Vec<usize>>,
}

impl OutFace {
    pub fn measure(&self, pool: &Pool, center: Point3, accurate: bool) -> [f64; 2] {
        let [v, a] = measure::region(
            &self.surf,
            &pool.edges,
            &self.halves,
            &self.loops,
            center,
            accurate,
        );
        [if self.sense { v } else { -v }, a]
    }

    fn trim(&self, pool: &Pool) -> Trim {
        let sides = self
            .loops
            .iter()
            .flatten()
            .map(|&h| {
                let half = &self.halves[h];
                match half.edge {
                    Some(e) => {
                        let e = &pool.edges[e];
                        Side::new(&self.surf, e.curve.clone(), e.a, e.b, half.fwd)
                    }
                    None => Side::degenerate(half.uv.clone()),
                }
            })
            .collect();
        Trim::from_sides(self.surf.clone(), sides)
    }

    fn interior_point(&self) -> KernelResult<Point3> {
        let region = arrange::Region {
            loops: self.loops.clone(),
        };
        let q = arrange::interiors(&self.surf, &self.halves, &region)?[0];
        Ok(self.surf.point(q[0], q[1]))
    }
}

fn find(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

/// Groups faces into closed shells, rejecting anything non-manifold.
fn shells(faces: &[OutFace]) -> KernelResult<Vec<Vec<usize>>> {
    let mut uses: HashMap<usize, Vec<(usize, bool)>> = HashMap::new();
    for (f, face) in faces.iter().enumerate() {
        for &h in face.loops.iter().flatten() {
            let half = &face.halves[h];
            if let Some(e) = half.edge {
                uses.entry(e).or_default().push((f, half.fwd == face.sense));
            }
        }
    }
    let mut parent: Vec<usize> = (0..faces.len()).collect();
    for list in uses.values() {
        let [(f, a), (g, b)] = list[..] else {
            return Err(unsupported("the result would be open or non-manifold"));
        };
        if a == b {
            return Err(unsupported("the result has inconsistent orientation"));
        }
        let (x, y) = (find(&mut parent, f), find(&mut parent, g));
        parent[x] = y;
    }
    let mut groups: Vec<(usize, Vec<usize>)> = Vec::new();
    for f in 0..faces.len() {
        let root = find(&mut parent, f);
        match groups.iter_mut().find(|g| g.0 == root) {
            Some(g) => g.1.push(f),
            None => groups.push((root, vec![f])),
        }
    }
    Ok(groups.into_iter().map(|g| g.1).collect())
}

/// Each result solid as `[outer, cavities...]` face groups.
fn solids(pool: &Pool, faces: &[OutFace]) -> KernelResult<Vec<Vec<Vec<usize>>>> {
    let center = pool.verts.points.first().copied().unwrap_or(Point3::ORIGIN);
    let mut outers: Vec<(f64, Vec<Vec<usize>>)> = Vec::new();
    let mut cavities = Vec::new();
    for shell in shells(faces)? {
        let volume: f64 = shell
            .iter()
            .map(|&f| faces[f].measure(pool, center, false)[0])
            .sum();
        if volume.abs() < 1e-9 {
            return Err(unsupported("the result contains a shell without volume"));
        }
        if volume > 0.0 {
            outers.push((volume, vec![shell]));
        } else {
            cavities.push(shell);
        }
    }
    let mut reach: f64 = 1.0;
    for p in &pool.verts.points {
        reach = reach.max(p.distance(center));
    }
    for cavity in cavities {
        let p = faces[cavity[0]].interior_point()?;
        let mut owner: Option<(f64, usize)> = None;
        for (i, outer) in outers.iter().enumerate() {
            if outers.len() > 1 {
                let trims: Vec<Trim> = outer.1[0].iter().map(|&f| faces[f].trim(pool)).collect();
                let refs: Vec<&Trim> = trims.iter().collect();
                if !matches!(inside::point_in_solid(&refs, p, 8.0 * reach)?, Where::In) {
                    continue;
                }
            }
            if owner.is_none_or(|o| outer.0 < o.0) {
                owner = Some((outer.0, i));
            }
        }
        let owner = owner.ok_or_else(|| unsupported("a cavity has no enclosing shell"))?;
        outers[owner.1].1.push(cavity);
    }
    Ok(outers.into_iter().map(|o| o.1).collect())
}

/// Where the operands touch without crossing, the faces meeting at the point
/// must be joined there by an edge or belong to different solids.
fn self_contact(
    pool: &Pool,
    faces: &[OutFace],
    groups: &[Vec<Vec<usize>>],
    touches: &[Point3],
) -> KernelResult<()> {
    if touches.is_empty() {
        return Ok(());
    }
    let trims: Vec<Trim> = faces.iter().map(|f| f.trim(pool)).collect();
    let mut owner = vec![0; faces.len()];
    for (i, group) in groups.iter().enumerate() {
        for &f in group.iter().flatten() {
            owner[f] = i;
        }
    }
    for &p in touches {
        let mut here = Vec::new();
        for (f, trim) in trims.iter().enumerate() {
            if trim.surf.implicit(p).abs() < 1e-6 && trim.place(p)? != Place::Out {
                here.push(f);
            }
        }
        let through: Vec<Vec<usize>> = here
            .iter()
            .map(|&f| {
                let face = &faces[f];
                let edges = face.loops.iter().flatten();
                edges
                    .filter_map(|&h| face.halves[h].edge)
                    .filter(|&e| {
                        let e = &pool.edges[e];
                        curve::project(e.curve.as_ref(), e.a, e.b, p).1 <= 10.0 * MERGE
                    })
                    .collect()
            })
            .collect();
        let mut parent: Vec<usize> = (0..here.len()).collect();
        for i in 0..here.len() {
            for j in 0..i {
                if through[i].iter().any(|e| through[j].contains(e)) {
                    let (a, b) = (find(&mut parent, i), find(&mut parent, j));
                    parent[a] = b;
                }
            }
        }
        for i in 0..here.len() {
            for j in 0..i {
                if owner[here[i]] == owner[here[j]] && find(&mut parent, i) != find(&mut parent, j)
                {
                    return Err(unsupported("the result would touch itself"));
                }
            }
        }
    }
    Ok(())
}

/// Writes the faces into the store and returns one handle per solid.
pub(super) fn write(
    store: &mut BRepStore,
    pool: &Pool,
    faces: &[OutFace],
    touches: &[Point3],
) -> KernelResult<Vec<SolidId>> {
    let groups = solids(pool, faces)?;
    self_contact(pool, faces, &groups, touches)?;
    let tol = 1e-7;
    let mut vertices = HashMap::new();
    let mut edges = HashMap::new();
    let mut degenerates = HashMap::new();
    let mut vertex = |store: &mut BRepStore, v: usize| {
        *vertices
            .entry(v)
            .or_insert_with(|| store.add_vertex(pool.verts.points[v], tol))
    };
    let mut out = Vec::new();
    for group in groups {
        let mut shell_ids = Vec::new();
        for shell in group {
            let mut refs = Vec::new();
            for f in shell {
                let face = &faces[f];
                let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
                let mut wires = Vec::new();
                for cycle in &face.loops {
                    let mut oriented = Vec::new();
                    for &h in cycle {
                        let half = &face.halves[h];
                        for q in &half.uv {
                            for k in 0..2 {
                                lo[k] = lo[k].min(q[k]);
                                hi[k] = hi[k].max(q[k]);
                            }
                        }
                        let id = if let Some(e) = half.edge {
                            if let Some(&id) = edges.get(&e) {
                                id
                            } else {
                                let edge = &pool.edges[e];
                                let start = vertex(store, edge.v0);
                                let end = vertex(store, edge.v1);
                                let curve = curve::restrict(&edge.curve, edge.a, edge.b)?;
                                let id = store.add_edge(Edge {
                                    start,
                                    end,
                                    curve: Some(curve),
                                    range: occt_core::ParamRange::try_new(edge.a, edge.b)?,
                                    tolerance: tol,
                                    is_degenerated: false,
                                });
                                edges.insert(e, id);
                                id
                            }
                        } else {
                            let v = vertex(store, half.from);
                            match degenerates.get(&half.from) {
                                Some(&id) => id,
                                None => {
                                    let id = store.add_edge(Edge {
                                        start: v,
                                        end: v,
                                        curve: None,
                                        range: occt_core::ParamRange::try_new(
                                            0.0,
                                            std::f64::consts::TAU,
                                        )?,
                                        tolerance: tol,
                                        is_degenerated: true,
                                    });
                                    degenerates.insert(half.from, id);
                                    id
                                }
                            }
                        };
                        let forward = half.edge.is_none_or(|_| half.fwd);
                        oriented.push(if forward {
                            Oriented::forward(id)
                        } else {
                            Oriented::reversed(id)
                        });
                    }
                    wires.push(store.add_wire(Wire::new(oriented, true)));
                }
                let id = store.add_face(Face {
                    surface: face
                        .surf
                        .clone()
                        .to_surface([lo[0], hi[0]], [lo[1], hi[1]])?,
                    outer_wire: wires[0],
                    inner_wires: wires[1..].to_vec(),
                    orientation: if face.sense {
                        Orientation::Forward
                    } else {
                        Orientation::Reversed
                    },
                    tolerance: tol,
                });
                refs.push(Oriented::forward(id));
            }
            shell_ids.push(store.add_shell(Shell::new(refs, true)));
        }
        out.push(store.add_solid(Solid::new(shell_ids[0], shell_ids[1..].to_vec())));
    }
    Ok(out)
}
