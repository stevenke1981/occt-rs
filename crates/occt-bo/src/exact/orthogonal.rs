//! Plane arrangement for rectilinear solids. All split coordinates are input
//! vertex coordinates. Classify open cells by their ordered boundary indices
//! so even adjacent floating-point values need no representable midpoint.
use super::{BooleanOp, unsupported};
use crate::unify_same_domain;
use occt_core::{CurveDescriptor, KernelError, KernelResult, SurfaceDescriptor};
use occt_math::{Point3, Tolerance};
use occt_topo::{BRepStore, Solid, SolidId, make_planar_face, make_polygon_wire, sew_faces};
use std::collections::{BTreeSet, HashMap};

type Index = [usize; 3];
type Planes = [Vec<f64>; 3];
struct Crossing<T> {
    x: T,
    loops: Vec<Vec<[T; 2]>>,
}

fn crossings(
    store: &BRepStore,
    id: SolidId,
    planes: &mut Planes,
    eps: f64,
) -> KernelResult<Vec<Crossing<f64>>> {
    let mut cuts = Vec::new();
    for of in store.solid_faces(id)? {
        let f = store.face(of.id)?;
        let Some(SurfaceDescriptor::Plane { frame }) = f.surface.descriptor() else {
            return Err(unsupported(
                "expected planar or supported cylindrical faces",
            ));
        };
        let normal = frame.z_dir.as_vec().to_array();
        let axis = (0..3)
            .find(|&i| {
                (normal[i].abs() - 1.).abs() < 1e-12
                    && normal[(i + 1) % 3].abs() < 1e-12
                    && normal[(i + 2) % 3].abs() < 1e-12
            })
            .ok_or_else(|| unsupported("planes must be axis aligned"))?;
        let mut loops = Vec::new();
        let x = frame.origin.to_array()[axis];
        let mut plane_coord = None;
        for wid in std::iter::once(f.outer_wire).chain(f.inner_wires.iter().copied()) {
            let wire = store.wire(wid)?;
            if !wire.is_closed || wire.edges.len() < 4 {
                return Err(unsupported("expected closed rectilinear wires"));
            }
            let mut yz = Vec::new();
            for oe in &wire.edges {
                let edge = store.edge(oe.id)?;
                let p = store.vertex(edge.oriented_start(oe.orientation))?.point;
                let q = store.vertex(edge.oriented_end(oe.orientation))?.point;
                if !matches!(
                    edge.curve.as_ref().and_then(|c| c.descriptor()),
                    Some(CurveDescriptor::Line { .. })
                ) || !p.is_finite()
                    || !q.is_finite()
                    || (p.to_array()[axis] - x).abs() > eps
                    || (q - p).to_array().iter().filter(|v| v.abs() > eps).count() != 1
                {
                    return Err(unsupported(
                        "expected straight, axis-aligned edges on each face",
                    ));
                }
                for (coords, v) in planes.iter_mut().zip(p.to_array()) {
                    coords.push(v);
                }
                if axis == 0 {
                    plane_coord.get_or_insert(p.x);
                    yz.push([p.y, p.z]);
                }
            }
            if axis == 0 {
                loops.push(yz);
            }
        }
        if let Some(x) = plane_coord {
            cuts.push(Crossing { x, loops });
        }
    }
    if cuts.is_empty() {
        return Err(unsupported("missing X-normal boundaries"));
    }
    Ok(cuts)
}

fn indexed(cuts: Vec<Crossing<f64>>, planes: &Planes, eps: f64) -> Vec<Crossing<usize>> {
    // dedup_by kept the smallest value in each tolerance cluster.
    let index = |axis: usize, v: f64| planes[axis].partition_point(|&lower| v - lower > eps);
    cuts.into_iter()
        .map(|c| Crossing {
            x: index(0, c.x),
            loops: c
                .loops
                .into_iter()
                .map(|ring| {
                    ring.into_iter()
                        .map(|[y, z]| [index(1, y), index(2, z)])
                        .collect()
                })
                .collect(),
        })
        .collect()
}

// Parity over all rings accounts for face holes and nested void shells.
fn inside(cuts: &[Crossing<usize>], [x, y, z]: Index) -> bool {
    let mut odd = false;
    for cut in cuts {
        if cut.x <= x {
            continue;
        }
        for ring in &cut.loops {
            for (p, q) in ring.iter().zip(ring.iter().cycle().skip(1)) {
                if (p[1] > z) != (q[1] > z) && p[0] > y {
                    odd = !odd;
                }
            }
        }
    }
    odd
}

pub(super) fn apply(
    store: &mut BRepStore,
    a: SolidId,
    b: SolidId,
    op: BooleanOp,
    tol: Tolerance,
) -> KernelResult<Vec<SolidId>> {
    let mut planes: Planes = Default::default();
    let eps = tol.confusion;
    let ca = crossings(store, a, &mut planes, eps)?;
    let cb = crossings(store, b, &mut planes, eps)?;
    let mut count = 1usize;
    let mut simplify = true;
    for coords in &mut planes {
        coords.sort_by(f64::total_cmp);
        coords.dedup_by(|p, q| (*p - *q).abs() <= eps);
        if coords.len() < 2 {
            return Err(unsupported("dimensions collapse at this tolerance"));
        }
        // Unification uses a broader plane grouping tolerance. Keep the exact
        // split faces if that could merge distinct parallel planes.
        simplify &= coords
            .windows(2)
            .all(|w| w[1] - w[0] > eps.max(1e-7) * 100.);
        count = count.saturating_mul(coords.len() - 1);
    }
    if count > 65_536 {
        return Err(unsupported("more than 65536 orthogonal arrangement cells"));
    }
    let ca = indexed(ca, &planes, eps);
    let cb = indexed(cb, &planes, eps);
    let mut occupied = BTreeSet::new();
    for i in 0..planes[0].len() - 1 {
        for j in 0..planes[1].len() - 1 {
            for k in 0..planes[2].len() - 1 {
                let cell = [i, j, k];
                let (left, right) = (inside(&ca, cell), inside(&cb, cell));
                if match op {
                    BooleanOp::Fuse => left || right,
                    BooleanOp::Common => left && right,
                    BooleanOp::Cut => left && !right,
                } {
                    occupied.insert(cell);
                }
            }
        }
    }
    let mut remaining = occupied.clone();
    let mut ids = Vec::new();
    while let Some(seed) = remaining.pop_first() {
        let mut todo = vec![seed];
        let mut panels = Vec::new();
        while let Some(cell) = todo.pop() {
            for axis in 0..3 {
                for high in [false, true] {
                    let mut neighbor = cell;
                    neighbor[axis] = if high {
                        cell[axis] + 1
                    } else {
                        cell[axis].wrapping_sub(1)
                    };
                    if remaining.remove(&neighbor) {
                        todo.push(neighbor);
                    }
                    if !occupied.contains(&neighbor) {
                        panels.push(panel(cell, axis, high));
                    }
                }
            }
        }
        let id = build_component(store, &planes, &panels, tol)?;
        ids.push(if simplify {
            unify_same_domain(store, id, tol)?
        } else {
            id
        });
    }
    Ok(ids)
}

fn panel(mut base: Index, axis: usize, high: bool) -> [Index; 4] {
    base[axis] += usize::from(high);
    let mut corners = [base; 4];
    let u = (axis + 1) % 3;
    let v = (axis + 2) % 3;
    corners[1][u] += 1;
    corners[2][u] += 1;
    corners[2][v] += 1;
    corners[3][v] += 1;
    if !high {
        corners.swap(1, 3);
    }
    corners
}

// Split the boundary of one connected volume into closed shells. Panel zero
// is the -X wall of its lexicographically first cell, hence on the outside.
fn build_component(
    store: &mut BRepStore,
    planes: &Planes,
    panels: &[[Index; 4]],
    tol: Tolerance,
) -> KernelResult<SolidId> {
    let mut neighbors = vec![Vec::new(); panels.len()];
    let mut edges: HashMap<(Index, Index), Vec<usize>> = HashMap::new();
    for (id, panel) in panels.iter().enumerate() {
        for i in 0..4 {
            let (p, q) = (panel[i], panel[(i + 1) % 4]);
            edges.entry((p.min(q), p.max(q))).or_default().push(id);
        }
    }
    for pair in edges.values() {
        let &[a, b] = pair.as_slice() else {
            return Err(unsupported("non-manifold orthogonal boundary"));
        };
        neighbors[a].push(b);
        neighbors[b].push(a);
    }
    let mut seen = vec![false; panels.len()];
    let mut shells = Vec::new();
    for start in 0..panels.len() {
        if seen[start] {
            continue;
        }
        let mut faces = Vec::new();
        let mut todo = vec![start];
        while let Some(i) = todo.pop() {
            if std::mem::replace(&mut seen[i], true) {
                continue;
            }
            todo.extend(&neighbors[i]);
            let points =
                panels[i].map(|[x, y, z]| Point3::new(planes[0][x], planes[1][y], planes[2][z]));
            let wire = make_polygon_wire(store, &points)?;
            faces.push(make_planar_face(store, wire, Vec::new())?);
        }
        let sewn = sew_faces(store, &faces, tol)?;
        if !sewn.is_closed_manifold {
            return Err(KernelError::InvalidTopology {
                detail: "could not sew orthogonal boundary".into(),
            });
        }
        shells.push(sewn.shell);
    }
    let outer = shells.remove(0);
    Ok(store.add_solid(Solid::new(outer, shells)))
}
