//! Tolerance diagnostics (`ShapeAnalysis_ShapeTolerance`) and immutable clamping/updating
//! (`ShapeFix_ShapeTolerance`) across a B-Rep solid's vertices, edges, and faces.

use std::collections::HashMap;

use occt_core::{KernelError, KernelResult};

use crate::explore::TopExp;
use crate::store::BRepStore;
use crate::types::{
    Edge, EdgeId, Face, FaceId, Oriented, Shell, ShellId, Solid, SolidId, VertexId, Wire, WireId,
};

/// Summary tolerance bounds across vertices, edges, and faces of a solid.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ToleranceStats {
    pub min: f64,
    pub max: f64,
    pub avg: f64,
    pub vertex_max: f64,
    pub edge_max: f64,
    pub face_max: f64,
    pub count: usize,
}

/// Computes `min`, `max`, `avg`, and per-kind maximum tolerances across `solid_id`.
pub fn analyze_solid_tolerance(
    store: &BRepStore,
    solid_id: SolidId,
) -> KernelResult<ToleranceStats> {
    let exp = TopExp::from_solid(store, solid_id)?;
    let (mut min_t, mut max_t, mut sum, mut count) = (f64::INFINITY, 0.0_f64, 0.0_f64, 0usize);
    let (mut v_max, mut e_max, mut f_max) = (0.0_f64, 0.0_f64, 0.0_f64);

    let mut record = |t: f64, kind_max: &mut f64| {
        min_t = min_t.min(t);
        max_t = max_t.max(t);
        *kind_max = (*kind_max).max(t);
        sum += t;
        count += 1;
    };

    for &vid in &exp.vertices {
        record(store.vertex(vid)?.tolerance, &mut v_max);
    }
    for &eid in &exp.edges {
        record(store.edge(eid)?.tolerance, &mut e_max);
    }
    for &fid in &exp.faces {
        record(store.face(fid)?.tolerance, &mut f_max);
    }
    if count == 0 {
        return Ok(ToleranceStats {
            min: 0.0,
            max: 0.0,
            avg: 0.0,
            vertex_max: 0.0,
            edge_max: 0.0,
            face_max: 0.0,
            count: 0,
        });
    }
    Ok(ToleranceStats {
        min: min_t,
        max: max_t,
        avg: sum / count as f64,
        vertex_max: v_max,
        edge_max: e_max,
        face_max: f_max,
        count,
    })
}

/// Returns a new deep-copied solid whose vertex, edge, and face tolerances are clamped to
/// `[min_tol, max_tol]` (`ShapeFix_ShapeTolerance::LimitTolerance`) without mutating the input.
pub fn limit_solid_tolerance(
    store: &mut BRepStore,
    solid_id: SolidId,
    min_tol: f64,
    max_tol: f64,
) -> KernelResult<SolidId> {
    if !min_tol.is_finite() || !max_tol.is_finite() || min_tol <= 0.0 || max_tol < min_tol {
        return Err(KernelError::InvalidParameter {
            context: "limit_solid_tolerance",
            detail: "require 0 < min_tol <= max_tol (finite)".to_owned(),
        });
    }
    let solid = store.solid(solid_id)?.clone();
    let mut ctx = LimitCtx {
        min_tol,
        max_tol,
        v_map: HashMap::new(),
        e_map: HashMap::new(),
        w_map: HashMap::new(),
        f_map: HashMap::new(),
    };
    let outer = limit_shell(store, solid.outer_shell, &mut ctx)?;
    let mut inners = Vec::with_capacity(solid.inner_shells.len());
    for is in solid.inner_shells {
        inners.push(limit_shell(store, is, &mut ctx)?);
    }
    Ok(store.add_solid(Solid::new(outer, inners)))
}

/// Returns a new deep-copied shell whose entity tolerances are clamped to
/// `[min_tol, max_tol]` without mutating the input shell.
pub(crate) fn limit_shell_tolerances(
    store: &mut BRepStore,
    shell_id: ShellId,
    min_tol: f64,
    max_tol: f64,
) -> KernelResult<ShellId> {
    if !min_tol.is_finite() || !max_tol.is_finite() || min_tol <= 0.0 || max_tol < min_tol {
        return Err(KernelError::InvalidParameter {
            context: "limit_shell_tolerances",
            detail: "require 0 < min_tol <= max_tol (finite)".to_owned(),
        });
    }
    let mut ctx = LimitCtx {
        min_tol,
        max_tol,
        v_map: HashMap::new(),
        e_map: HashMap::new(),
        w_map: HashMap::new(),
        f_map: HashMap::new(),
    };
    limit_shell(store, shell_id, &mut ctx)
}

struct LimitCtx {
    min_tol: f64,
    max_tol: f64,
    v_map: HashMap<VertexId, VertexId>,
    e_map: HashMap<EdgeId, EdgeId>,
    w_map: HashMap<WireId, WireId>,
    f_map: HashMap<FaceId, FaceId>,
}

fn limit_shell(
    store: &mut BRepStore,
    shell_id: ShellId,
    ctx: &mut LimitCtx,
) -> KernelResult<ShellId> {
    let shell = store.shell(shell_id)?.clone();
    let mut faces = Vec::with_capacity(shell.faces.len());
    for of in shell.faces {
        let fid = if let Some(&c) = ctx.f_map.get(&of.id) {
            c
        } else {
            let f = store.face(of.id)?.clone();
            let ow = limit_wire(store, f.outer_wire, ctx)?;
            let mut iws = Vec::with_capacity(f.inner_wires.len());
            for iw in f.inner_wires {
                iws.push(limit_wire(store, iw, ctx)?);
            }
            let nf = store.add_face(Face {
                surface: f.surface,
                outer_wire: ow,
                inner_wires: iws,
                orientation: f.orientation,
                tolerance: f.tolerance.clamp(ctx.min_tol, ctx.max_tol),
            });
            ctx.f_map.insert(of.id, nf);
            nf
        };
        faces.push(Oriented::new(fid, of.orientation));
    }
    Ok(store.add_shell(Shell::new(faces, shell.is_closed)))
}

fn limit_wire(store: &mut BRepStore, wire_id: WireId, ctx: &mut LimitCtx) -> KernelResult<WireId> {
    if let Some(&c) = ctx.w_map.get(&wire_id) {
        return Ok(c);
    }
    let wire = store.wire(wire_id)?.clone();
    let mut edges = Vec::with_capacity(wire.edges.len());
    for oe in wire.edges {
        let eid = if let Some(&c) = ctx.e_map.get(&oe.id) {
            c
        } else {
            let e = store.edge(oe.id)?.clone();
            let s = limit_vertex(store, e.start, ctx)?;
            let en = limit_vertex(store, e.end, ctx)?;
            let ne = store.add_edge(Edge {
                start: s,
                end: en,
                curve: e.curve,
                range: e.range,
                tolerance: e.tolerance.clamp(ctx.min_tol, ctx.max_tol),
                is_degenerated: e.is_degenerated,
            });
            ctx.e_map.insert(oe.id, ne);
            ne
        };
        edges.push(Oriented::new(eid, oe.orientation));
    }
    let nw = store.add_wire(Wire::new(edges, wire.is_closed));
    ctx.w_map.insert(wire_id, nw);
    Ok(nw)
}

fn limit_vertex(
    store: &mut BRepStore,
    vid: VertexId,
    ctx: &mut LimitCtx,
) -> KernelResult<VertexId> {
    if let Some(&c) = ctx.v_map.get(&vid) {
        return Ok(c);
    }
    let v = *store.vertex(vid)?;
    let nv = store.add_vertex(v.point, v.tolerance.clamp(ctx.min_tol, ctx.max_tol));
    ctx.v_map.insert(vid, nv);
    Ok(nv)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::explore::{make_planar_face, make_polygon_wire};
    use crate::types::{Oriented, Shell, Solid};
    use occt_math::Point3;

    #[test]
    fn analyze_and_limit_solid_tolerance() {
        let mut store = BRepStore::new();
        let w = make_polygon_wire(
            &mut store,
            &[
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
            ],
        )
        .expect("w");
        let f = make_planar_face(&mut store, w, Vec::new()).expect("f");
        let sh = store.add_shell(Shell::new(vec![Oriented::forward(f)], false));
        let sol = store.add_solid(Solid::new(sh, Vec::new()));

        let before = analyze_solid_tolerance(&store, sol).expect("stats");
        assert_eq!(before.count, 9); // 4V + 4E + 1F
        let clamped = limit_solid_tolerance(&mut store, sol, 1e-4, 5e-4).expect("limit");
        let after = analyze_solid_tolerance(&store, clamped).expect("after");
        assert!((after.min - 1e-4).abs() < 1e-12);
        assert!((after.max - 1e-4).abs() < 1e-12);
        // Original solid unchanged.
        let orig_check = analyze_solid_tolerance(&store, sol).expect("orig");
        assert_eq!(orig_check, before);
    }
}
