//! Shape table to `BRepStore`, sharing entities by (shape, placement).

use std::collections::{HashMap, HashSet};
use std::sync::Arc;

use occt_core::{Curve3d, KernelResult, ParamRange};
use occt_math::{BBox3, Point3};
use occt_topo::{
    BRepStore, Edge, EdgeId, FaceId, Oriented, Shell, ShellId, Solid, SolidId, VertexId,
};

use super::convert::{edge_curve, move_curve};
use super::face::build_face;
use super::geom::CurveDef;
use super::lex::{bad, unsupported};
use super::loc::{Chain, Locations, concat};
use super::shapes::{Data, Kind, Orient, SubRef, Tables, item};

/// Bound on shape instances visited, since shared sub-shapes can multiply.
const MAX_VISITS: usize = 1_000_000;
/// Bound on spline poles copied, since many shapes can share one large spline.
const MAX_POLES: usize = 8_000_000;

#[derive(Default)]
pub(super) struct Loaded {
    pub solids: Vec<SolidId>,
    pub shells: Vec<ShellId>,
    pub faces: Vec<FaceId>,
    pub ignored: usize,
}

pub(super) struct Builder<'a> {
    pub tables: &'a Tables,
    pub locations: &'a Locations,
    pub store: &'a mut BRepStore,
    pub unmeshable: Vec<FaceId>,
    vertices: HashMap<(usize, Chain), VertexId>,
    edges: HashMap<(usize, Chain), EdgeId>,
    faces: HashMap<(usize, Chain, Orient), FaceId>,
    visits: usize,
    poles: usize,
}

impl<'a> Builder<'a> {
    pub fn new(tables: &'a Tables, locations: &'a Locations, store: &'a mut BRepStore) -> Self {
        Self {
            tables,
            locations,
            store,
            unmeshable: Vec::new(),
            vertices: HashMap::new(),
            edges: HashMap::new(),
            faces: HashMap::new(),
            visits: 0,
            poles: 0,
        }
    }

    pub fn spend(&mut self, n: usize) -> KernelResult<()> {
        self.visits = self.visits.saturating_add(n);
        if self.visits > MAX_VISITS {
            return Err(bad("shape tree expands beyond the supported size"));
        }
        Ok(())
    }

    pub fn charge(&mut self, poles: usize) -> KernelResult<()> {
        self.poles = self.poles.saturating_add(poles);
        if self.poles > MAX_POLES {
            return Err(bad("shared splines expand beyond the supported size"));
        }
        Ok(())
    }

    fn child(&self, chain: &Chain, parent: Orient, sub: SubRef) -> KernelResult<(Chain, Orient)> {
        Ok((
            concat(chain, self.locations.entry(sub.loc)?)?,
            sub.orient.under(parent),
        ))
    }

    /// Walks the tree below `root` without recursion, since compounds nest freely.
    pub fn load(&mut self, root: SubRef) -> KernelResult<Loaded> {
        let mut out = Loaded::default();
        let mut stack = vec![(
            root.shape,
            self.locations.entry(root.loc)?.to_vec(),
            root.orient,
        )];
        while let Some((index, chain, orient)) = stack.pop() {
            self.spend(1)?;
            let record = &self.tables.records[index];
            match record.kind {
                Kind::Compound | Kind::CompSolid => {
                    self.spend(record.subs.len())?;
                    for &sub in record.subs.iter().rev() {
                        let (c, o) = self.child(&chain, orient, sub)?;
                        stack.push((sub.shape, c, o));
                    }
                }
                Kind::Solid => {
                    if let Some(id) = self.solid(index, &chain, orient)? {
                        out.solids.push(id);
                    }
                }
                Kind::Shell => out.shells.push(self.shell(index, &chain, orient)?.0),
                Kind::Face if orient.is_boundary() => {
                    out.faces.push(self.face(index, &chain, orient)?);
                }
                Kind::Face | Kind::Wire | Kind::Edge | Kind::Vertex => out.ignored += 1,
            }
        }
        Ok(out)
    }

    fn face(&mut self, record: usize, chain: &Chain, orient: Orient) -> KernelResult<FaceId> {
        let key = (record, chain.clone(), orient);
        if let Some(&id) = self.faces.get(&key) {
            return Ok(id);
        }
        let id = build_face(self, record, chain, orient)?;
        self.faces.insert(key, id);
        Ok(id)
    }

    fn shell(
        &mut self,
        record: usize,
        chain: &Chain,
        orient: Orient,
    ) -> KernelResult<(ShellId, Vec<FaceId>)> {
        let subs = &self.tables.records[record].subs;
        let mut faces = Vec::new();
        for &sub in subs {
            self.spend(1)?;
            let (c, o) = self.child(chain, orient, sub)?;
            if !o.is_boundary() {
                return Err(unsupported("internal or external face in a shell"));
            }
            faces.push(self.face(sub.shape, &c, o)?);
        }
        if faces.is_empty() {
            return Err(unsupported("shell without faces"));
        }
        let mut uses: HashMap<EdgeId, usize> = HashMap::new();
        for &id in &faces {
            let face = self.store.face(id)?;
            for &wire in std::iter::once(&face.outer_wire).chain(&face.inner_wires) {
                for oe in &self.store.wire(wire)?.edges {
                    if !self.store.edge(oe.id)?.is_degenerated {
                        *uses.entry(oe.id).or_default() += 1;
                    }
                }
            }
        }
        let closed = uses.values().all(|&n| n == 2);
        let oriented = faces.iter().map(|&f| Oriented::forward(f)).collect();
        Ok((self.store.add_shell(Shell::new(oriented, closed)), faces))
    }

    fn solid(
        &mut self,
        record: usize,
        chain: &Chain,
        orient: Orient,
    ) -> KernelResult<Option<SolidId>> {
        let subs = &self.tables.records[record].subs;
        let mut shells = Vec::new();
        for &sub in subs {
            if self.tables.records[sub.shape].kind != Kind::Shell {
                continue;
            }
            let (c, o) = self.child(chain, orient, sub)?;
            if !o.is_boundary() {
                return Err(unsupported("internal or external shell in a solid"));
            }
            shells.push(self.shell(sub.shape, &c, o)?);
        }
        if shells.is_empty() {
            return Ok(None);
        }
        // Cavities lie inside the outer shell, so the widest shell bounds the solid.
        let mut outer = 0;
        if shells.len() > 1 {
            let mut best = 0.0;
            for (i, (_, faces)) in shells.iter().enumerate() {
                let size = self.extent(faces)?;
                if size > best {
                    (outer, best) = (i, size);
                }
            }
        }
        let outer = shells.remove(outer).0;
        let inner = shells.into_iter().map(|(id, _)| id).collect();
        Ok(Some(self.store.add_solid(Solid::new(outer, inner))))
    }

    fn extent(&self, faces: &[FaceId]) -> KernelResult<f64> {
        let mut bbox: Option<BBox3> = None;
        let mut seen = HashSet::new();
        for &id in faces {
            let face = self.store.face(id)?;
            for &wire in std::iter::once(&face.outer_wire).chain(&face.inner_wires) {
                for oe in &self.store.wire(wire)?.edges {
                    if !seen.insert(oe.id) {
                        continue;
                    }
                    let edge = self.store.edge(oe.id)?;
                    let mut points = vec![self.store.vertex(edge.start)?.point];
                    if let Some(curve) = &edge.curve {
                        points.extend(
                            (0..8).map(|i| curve.point(edge.range.lerp(f64::from(i) / 8.0))),
                        );
                    }
                    for p in points {
                        match &mut bbox {
                            Some(b) => b.expand_point(p),
                            None => bbox = Some(BBox3::from_point(p)),
                        }
                    }
                }
            }
        }
        Ok(bbox.map_or(0.0, |b| b.min.distance(b.max)))
    }

    fn vertex(&mut self, record: usize, chain: Chain) -> KernelResult<VertexId> {
        if let Some(&id) = self.vertices.get(&(record, chain.clone())) {
            return Ok(id);
        }
        let Data::Vertex { tolerance, point } = self.tables.records[record].data else {
            return Err(bad("vertex record expected"));
        };
        let placed: Point3 = self.locations.motion(&chain).point(point);
        let id = self.store.add_vertex(placed, tolerance);
        self.vertices.insert((record, chain), id);
        Ok(id)
    }

    /// `uv` is the trace on the requesting face; a degenerate edge takes its
    /// parameter range from it.
    pub fn edge(&mut self, record: usize, chain: &Chain, uv: &[[f64; 2]]) -> KernelResult<EdgeId> {
        if let Some(&id) = self.edges.get(&(record, chain.clone())) {
            return Ok(id);
        }
        let tables = self.tables;
        let shape = &tables.records[record];
        let Data::Edge {
            tolerance,
            degenerated,
            curve: rep,
            ..
        } = shape.data
        else {
            return Err(bad("edge record expected"));
        };
        let (mut start, mut end) = (None, None);
        for &sub in &shape.subs {
            if !sub.orient.is_boundary() {
                continue;
            }
            let vertex_chain = concat(chain, self.locations.entry(sub.loc)?)?;
            let id = self.vertex(sub.shape, vertex_chain)?;
            if sub.orient == Orient::Forward {
                start = Some(id);
            } else {
                end = Some(id);
            }
        }
        let (Some(start), Some(end)) = (start, end) else {
            return Err(unsupported("edge without two bounding vertices"));
        };
        let (curve, range): (Option<Arc<dyn Curve3d>>, ParamRange) = if degenerated {
            // The length of the UV segment is the meaningful parameter span.
            let span = uv.first().zip(uv.last()).map(|(a, z)| {
                let dim = usize::from((z[0] - a[0]).abs() < (z[1] - a[1]).abs());
                (a[dim].min(z[dim]), a[dim].max(z[dim]))
            });
            let (lo, hi) = span.ok_or_else(|| bad("degenerate edge without a p-curve"))?;
            (None, ParamRange::try_new(lo, hi)?)
        } else {
            let rep = rep.ok_or_else(|| unsupported("edge without a 3D curve"))?;
            let curve_chain = concat(chain, self.locations.entry(rep.loc)?)?;
            let motion = self.locations.motion(&curve_chain);
            let def = item(&tables.curves, rep.curve, "curve")?;
            if let CurveDef::Spline(s) = def {
                self.charge(s.poles.len())?;
            }
            let placed = move_curve(&motion, def);
            let range = ParamRange::try_new(rep.first, rep.last)?;
            (Some(edge_curve(&placed, range)?), range)
        };
        let id = self.store.add_edge(Edge {
            start,
            end,
            curve,
            range,
            tolerance,
            is_degenerated: degenerated,
        });
        self.edges.insert((record, chain.clone()), id);
        Ok(id)
    }
}
