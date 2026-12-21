//! Subdivided Bézier control-hull normal-cone, self-intersection,
//! adjacent seam-collar, and non-adjacent separation checks.

use super::super::bezier::{BezierPatch, HCurve, SurfaceBezierGrid, subcurve_bezier};
use super::{invalid, valid_weight};
use occt_core::{KernelError, KernelResult, NurbsCurveData};
use occt_math::{BBox2, BBox3, Point2};
use occt_topo::{EdgeId, VertexId};
use std::collections::{HashMap, HashSet};

const INITIAL_DEPTH: u8 = 2;
const MAX_DEPTH: u8 = 4;
const SEAM_DEPTH: u8 = 7;
const MICRO_DEPTH: u8 = 3;
const COLLAR_FRACTION: f64 = 0.02;
const UV_MARGIN: f64 = 1e-9;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ActiveState {
    Outside,
    Boundary,
    Interior,
}

#[derive(Debug)]
pub(super) struct TrimEdgeRef<'a> {
    pub edge: EdgeId,
    pub start: VertexId,
    pub end: VertexId,
    pub uv: &'a NurbsCurveData,
}

#[derive(Debug)]
struct UvSeg {
    edge: EdgeId,
    hcurve: HCurve,
    bbox: BBox2,
    micro_boxes: Vec<BBox2>,
    witnesses: Vec<Point2>,
}

#[derive(Debug)]
struct FaceDomain {
    collar_u: f64,
    collar_v: f64,
    segs: Vec<UvSeg>,
    vertex_uv: HashMap<VertexId, Vec<Point2>>,
}

impl FaceDomain {
    fn build(grid: &SurfaceBezierGrid, edges: &[TrimEdgeRef<'_>]) -> KernelResult<Self> {
        let [u0, u1] = grid.u_domain();
        let [v0, v1] = grid.v_domain();
        let mut segs = Vec::new();
        let mut vertex_uv: HashMap<VertexId, Vec<Point2>> = HashMap::new();
        for item in edges {
            let uv = item.uv;
            let p = uv.degree;
            let scale = uv.weights.iter().copied().fold(0.0_f64, f64::max);
            if !valid_weight(scale) {
                return Err(invalid("trim UV curve weight scale is invalid"));
            }
            if let Some(&first) = uv.control_points.first() {
                vertex_uv
                    .entry(item.start)
                    .or_default()
                    .push(Point2::new(first.x, first.y));
            }
            if let Some(&last) = uv.control_points.last() {
                vertex_uv
                    .entry(item.end)
                    .or_default()
                    .push(Point2::new(last.x, last.y));
            }
            for span in p..uv.control_points.len() {
                let a = uv.knots[span];
                let b = uv.knots[span + 1];
                if b <= a {
                    continue;
                }
                let hcurve = subcurve_bezier(uv, a, b, scale)?;
                let bbox = curve_bbox2(&hcurve)?;
                let mut micro_boxes = Vec::with_capacity(1 << MICRO_DEPTH);
                collect_micro_boxes(&hcurve, 0, &mut micro_boxes)?;
                let witnesses = (0..=128)
                    .filter_map(|i| {
                        let p = hcurve.eval_point(a + (b - a) * f64::from(i) / 128.0)?;
                        Some(Point2::new(p.x, p.y))
                    })
                    .collect();
                segs.push(UvSeg {
                    witnesses,
                    edge: item.edge,
                    hcurve,
                    bbox,
                    micro_boxes,
                });
            }
        }
        Ok(Self {
            collar_u: COLLAR_FRACTION * (u1 - u0),
            collar_v: COLLAR_FRACTION * (v1 - v0),
            segs,
            vertex_uv,
        })
    }

    fn classify(&self, uv_box: &BBox2) -> ActiveState {
        for seg in &self.segs {
            if seg.bbox.overlaps(uv_box, UV_MARGIN)
                && seg
                    .micro_boxes
                    .iter()
                    .any(|mb| mb.overlaps(uv_box, UV_MARGIN))
            {
                return ActiveState::Boundary;
            }
        }
        let center = uv_box.center();
        let mut inside = false;
        for seg in &self.segs {
            inside ^= ray_crosses_curve(&seg.hcurve, &seg.bbox, center, 0);
        }
        if inside {
            ActiveState::Interior
        } else {
            ActiveState::Outside
        }
    }

    fn inside_collar(
        &self,
        uv_box: &BBox2,
        shared_edges: &HashSet<EdgeId>,
        shared_verts: &[VertexId],
    ) -> bool {
        // Every corner must lie within the collar of the SAME actual seam point.
        // Missing a witness only induces further subdivision or a rejection.
        if uv_box.size().x > 2.0 * self.collar_u || uv_box.size().y > 2.0 * self.collar_v {
            return false;
        }
        let witness_box = BBox2 {
            min: Point2::new(uv_box.max.x - self.collar_u, uv_box.max.y - self.collar_v),
            max: Point2::new(uv_box.min.x + self.collar_u, uv_box.min.y + self.collar_v),
        };
        for seg in &self.segs {
            if shared_edges.contains(&seg.edge)
                && seg.bbox.overlaps(&witness_box, 0.0)
                && seg
                    .witnesses
                    .iter()
                    .any(|&p| witness_box.contains_point(p, 0.0))
            {
                return true;
            }
        }
        for vert in shared_verts {
            if let Some(points) = self.vertex_uv.get(vert) {
                if points.iter().any(|&pt| witness_box.contains_point(pt, 0.0)) {
                    return true;
                }
            }
        }
        false
    }
}

fn curve_bbox2(curve: &HCurve) -> KernelResult<BBox2> {
    let first = curve.poles[0]
        .project()
        .ok_or_else(|| invalid("trim UV control point is invalid"))?;
    let mut bbox = BBox2::from_point(Point2::new(first.x, first.y));
    for hp in &curve.poles[1..=curve.degree] {
        let p = hp
            .project()
            .ok_or_else(|| invalid("trim UV control point is invalid"))?;
        bbox.expand_point(Point2::new(p.x, p.y));
    }
    Ok(bbox)
}

fn collect_micro_boxes(curve: &HCurve, depth: u8, out: &mut Vec<BBox2>) -> KernelResult<()> {
    let bbox = curve_bbox2(curve)?;
    if depth == MICRO_DEPTH || bbox.size().norm() <= 1e-6 {
        out.push(bbox);
        return Ok(());
    }
    let (left, right) = curve.split_half();
    collect_micro_boxes(&left, depth + 1, out)?;
    collect_micro_boxes(&right, depth + 1, out)
}

fn ray_crosses_curve(curve: &HCurve, bbox: &BBox2, point: Point2, depth: u8) -> bool {
    if bbox.max.x < point.x || bbox.max.y < point.y || bbox.min.y > point.y {
        return false;
    }
    if bbox.min.x > point.x || depth >= 24 {
        let y0 = curve.poles[0].v.y / curve.poles[0].w;
        let y1 = curve.poles[curve.degree].v.y / curve.poles[curve.degree].w;
        return (y0 > point.y) != (y1 > point.y);
    }
    let (left, right) = curve.split_half();
    let lb = curve_bbox2(&left).unwrap_or(*bbox);
    let rb = curve_bbox2(&right).unwrap_or(*bbox);
    ray_crosses_curve(&left, &lb, point, depth + 1)
        ^ ray_crosses_curve(&right, &rb, point, depth + 1)
}

#[derive(Debug)]
struct PatchNode {
    patch: BezierPatch,
    uv: BBox2,
    bbox3: BBox3,
    state: ActiveState,
    depth: u8,
    children: Option<Vec<usize>>,
}

#[derive(Debug)]
struct PatchTree {
    nodes: Vec<PatchNode>,
    roots: Vec<usize>,
}

impl PatchTree {
    fn build(grid: &SurfaceBezierGrid, domain: &FaceDomain) -> KernelResult<Self> {
        let mut nodes = Vec::with_capacity(grid.patches.len() * 21);
        let mut roots = Vec::with_capacity(grid.patches.len());
        for patch in &grid.patches {
            let uv = BBox2 {
                min: Point2::new(patch.u[0], patch.v[0]),
                max: Point2::new(patch.u[1], patch.v[1]),
            };
            let state = domain.classify(&uv);
            if state == ActiveState::Outside {
                continue;
            }
            let bbox3 = patch.bbox3()?;
            let idx = nodes.len();
            nodes.push(PatchNode {
                patch: patch.clone(),
                uv,
                bbox3,
                state,
                depth: 0,
                children: None,
            });
            roots.push(idx);
        }
        let mut tree = Self { nodes, roots };
        for i in 0..tree.roots.len() {
            let root = tree.roots[i];
            tree.pre_refine_and_check_normals(root, domain)?;
        }
        Ok(tree)
    }

    fn ensure_children(&mut self, idx: usize, domain: &FaceDomain) -> KernelResult<()> {
        if self.nodes[idx].children.is_some() {
            return Ok(());
        }
        let next_depth = self.nodes[idx].depth + 1;
        let quads = self.nodes[idx].patch.split_quad();
        let mut kids = Vec::with_capacity(4);
        for child in quads {
            let uv = BBox2 {
                min: Point2::new(child.u[0], child.v[0]),
                max: Point2::new(child.u[1], child.v[1]),
            };
            let state = domain.classify(&uv);
            if state == ActiveState::Outside {
                continue;
            }
            let bbox3 = child.bbox3()?;
            let child_idx = self.nodes.len();
            self.nodes.push(PatchNode {
                patch: child,
                uv,
                bbox3,
                state,
                depth: next_depth,
                children: None,
            });
            kids.push(child_idx);
        }
        self.nodes[idx].children = Some(kids);
        Ok(())
    }

    fn pre_refine_and_check_normals(
        &mut self,
        idx: usize,
        domain: &FaceDomain,
    ) -> KernelResult<()> {
        let depth = self.nodes[idx].depth;
        if depth >= INITIAL_DEPTH {
            check_patch_normal_cone(&self.nodes[idx].patch)?;
            return Ok(());
        }
        self.ensure_children(idx, domain)?;
        let count = self.nodes[idx].children.as_ref().map_or(0, Vec::len);
        for k in 0..count {
            let child = self.nodes[idx].children.as_ref().map(|c| c[k]);
            if let Some(child_idx) = child {
                self.pre_refine_and_check_normals(child_idx, domain)?;
            }
        }
        Ok(())
    }
}

fn check_whole_surface_normals(grid: &SurfaceBezierGrid) -> KernelResult<()> {
    let [u0, u1] = grid.u_domain();
    let [v0, v1] = grid.v_domain();
    let normal = |a: f64, b: f64| {
        let (_, du, dv) = grid.point_and_d1(u0 + (u1 - u0) * a, v0 + (v1 - v0) * b);
        du.cross(dv)
    };
    let reference = normal(0.5, 0.5);
    if !reference.is_finite() || reference.norm_squared() == 0.0 {
        return Err(invalid(
            "a trimmed surface has a sampled fold or singular normal",
        ));
    }
    for i in 0..=8 {
        for j in 0..=8 {
            let candidate = normal(f64::from(i) / 8.0, f64::from(j) / 8.0);
            if !candidate.is_finite() || candidate.dot(reference) <= 0.0 {
                return Err(invalid(
                    "a trimmed surface has a sampled fold or singular normal",
                ));
            }
        }
    }
    Ok(())
}

fn check_patch_normal_cone(patch: &BezierPatch) -> KernelResult<()> {
    let [u0, u1] = patch.u;
    let [v0, v1] = patch.v;
    let normal = |u: f64, v: f64| {
        let (_, du, dv) = patch.eval_point_and_d1(u, v);
        du.cross(dv)
    };
    let center = normal(u0.midpoint(u1), v0.midpoint(v1));
    if !center.is_finite() || center.norm_squared() == 0.0 {
        return Err(invalid(
            "a trimmed surface has a sampled fold or singular normal",
        ));
    }
    for (u, v) in [(u0, v0), (u1, v0), (u0, v1), (u1, v1)] {
        let corner = normal(u, v);
        if !corner.is_finite() || corner.dot(center) <= 0.0 {
            return Err(invalid(
                "a trimmed surface has a sampled fold or singular normal",
            ));
        }
    }
    Ok(())
}

/// Validates whole-surface and subdivided active patch normals, non-local self-intersections,
/// non-adjacent face separation, and adjacent face separation outside shared seam collars.
pub(super) fn validate(
    grids: &[SurfaceBezierGrid],
    face_edges: &[Vec<TrimEdgeRef<'_>>],
    vertices: &[HashSet<VertexId>],
    eps: f64,
) -> KernelResult<()> {
    let mut domains = Vec::with_capacity(grids.len());
    let mut trees = Vec::with_capacity(grids.len());
    for (grid, edges) in grids.iter().zip(face_edges) {
        check_whole_surface_normals(grid)?;
        let domain = FaceDomain::build(grid, edges)?;
        let tree = PatchTree::build(grid, &domain)?;
        domains.push(domain);
        trees.push(tree);
    }

    // Non-local self-intersection guard on each face.
    for i in 0..trees.len() {
        let roots = trees[i].roots.clone();
        for (ri, &a) in roots.iter().enumerate() {
            for &b in &roots[ri..] {
                check_self_pair(&mut trees[i], &domains[i], a, b, i, eps)?;
            }
        }
    }

    // Pairwise non-adjacent and adjacent sub-patch intersection guards.
    for i in 0..trees.len() {
        for j in (i + 1)..trees.len() {
            let shared_verts: Vec<VertexId> =
                vertices[i].intersection(&vertices[j]).copied().collect();
            let (left, right) = trees.split_at_mut(j);
            let tree_a = &mut left[i];
            let tree_b = &mut right[0];
            let roots_a = tree_a.roots.clone();
            let roots_b = tree_b.roots.clone();
            if shared_verts.is_empty() {
                for &ra in &roots_a {
                    for &rb in &roots_b {
                        check_non_adjacent(
                            tree_a,
                            &domains[i],
                            tree_b,
                            &domains[j],
                            ra,
                            rb,
                            i,
                            j,
                            eps,
                        )?;
                    }
                }
            } else {
                let edges_i: HashSet<EdgeId> = face_edges[i].iter().map(|e| e.edge).collect();
                let shared_edges: HashSet<EdgeId> = face_edges[j]
                    .iter()
                    .map(|e| e.edge)
                    .filter(|id| edges_i.contains(id))
                    .collect();
                for &ra in &roots_a {
                    for &rb in &roots_b {
                        check_adjacent(
                            tree_a,
                            &domains[i],
                            tree_b,
                            &domains[j],
                            ra,
                            rb,
                            &shared_edges,
                            &shared_verts,
                            i,
                            j,
                            eps,
                        )?;
                    }
                }
            }
        }
    }
    Ok(())
}

fn uv_separated(a: &BBox2, b: &BBox2, cu: f64, cv: f64) -> bool {
    let expanded = BBox2 {
        min: Point2::new(a.min.x - cu, a.min.y - cv),
        max: Point2::new(a.max.x + cu, a.max.y + cv),
    };
    !expanded.overlaps(b, 0.0)
}

fn hulls_separated(a: &BezierPatch, b: &BezierPatch, eps: f64) -> bool {
    let (pa, dua, dva) = a.eval_point_and_d1(a.u[0].midpoint(a.u[1]), a.v[0].midpoint(a.v[1]));
    let (pb, dub, dvb) = b.eval_point_and_d1(b.u[0].midpoint(b.u[1]), b.v[0].midpoint(b.v[1]));
    let na = dua.cross(dva);
    let nb = dub.cross(dvb);
    let axes = [
        pb - pa,
        dua,
        dva,
        na,
        dub,
        dvb,
        nb,
        dua.cross(na),
        dva.cross(na),
        dub.cross(nb),
        dvb.cross(nb),
        dua.cross(dub),
        dva.cross(dvb),
        dua.cross(dvb),
        dva.cross(dub),
    ];
    let project_range = |patch: &BezierPatch, axis: occt_math::Vec3| -> (f64, f64) {
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for hp in &patch.poles {
            let p = hp.project_unchecked();
            let d = p.x * axis.x + p.y * axis.y + p.z * axis.z;
            lo = lo.min(d);
            hi = hi.max(d);
        }
        (lo, hi)
    };
    for raw in axes {
        let len = raw.norm();
        if !len.is_finite() || len <= 1e-12 {
            continue;
        }
        let axis = raw * (1.0 / len);
        let (alo, ahi) = project_range(a, axis);
        let (blo, bhi) = project_range(b, axis);
        if ahi + eps < blo || bhi + eps < alo {
            return true;
        }
    }
    false
}

fn check_self_pair(
    tree: &mut PatchTree,
    domain: &FaceDomain,
    a: usize,
    b: usize,
    face_index: usize,
    eps: f64,
) -> KernelResult<()> {
    let node_a = &tree.nodes[a];
    let node_b = &tree.nodes[b];
    if a != b && !node_a.bbox3.overlaps(&node_b.bbox3, eps) {
        return Ok(());
    }
    let da = node_a.depth;
    let db = node_b.depth;
    if da >= MAX_DEPTH && db >= MAX_DEPTH {
        if a != b
            && node_a.state != ActiveState::Outside
            && node_b.state != ActiveState::Outside
            && uv_separated(&node_a.uv, &node_b.uv, domain.collar_u, domain.collar_v)
            && !hulls_separated(&node_a.patch, &node_b.patch, eps)
        {
            return Err(KernelError::InvalidTopology {
                detail: format!(
                    "trimmed face {} control hulls self-intersect",
                    face_index + 1
                ),
            });
        }
        return Ok(());
    }
    if a == b {
        tree.ensure_children(a, domain)?;
        let count = tree.nodes[a].children.as_ref().map_or(0, Vec::len);
        for i in 0..count {
            for j in i..count {
                let ci = tree.nodes[a].children.as_ref().map(|c| c[i]);
                let cj = tree.nodes[a].children.as_ref().map(|c| c[j]);
                if let (Some(ci), Some(cj)) = (ci, cj) {
                    check_self_pair(tree, domain, ci, cj, face_index, eps)?;
                }
            }
        }
        return Ok(());
    }
    let split_a = db >= MAX_DEPTH
        || (da < MAX_DEPTH && node_a.bbox3.size().norm() >= node_b.bbox3.size().norm());
    if split_a {
        tree.ensure_children(a, domain)?;
        let count = tree.nodes[a].children.as_ref().map_or(0, Vec::len);
        for i in 0..count {
            if let Some(ca) = tree.nodes[a].children.as_ref().map(|c| c[i]) {
                check_self_pair(tree, domain, ca, b, face_index, eps)?;
            }
        }
    } else {
        tree.ensure_children(b, domain)?;
        let count = tree.nodes[b].children.as_ref().map_or(0, Vec::len);
        for j in 0..count {
            if let Some(cb) = tree.nodes[b].children.as_ref().map(|c| c[j]) {
                check_self_pair(tree, domain, a, cb, face_index, eps)?;
            }
        }
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn check_non_adjacent(
    tree_a: &mut PatchTree,
    dom_a: &FaceDomain,
    tree_b: &mut PatchTree,
    dom_b: &FaceDomain,
    a: usize,
    b: usize,
    i: usize,
    j: usize,
    eps: f64,
) -> KernelResult<()> {
    let node_a = &tree_a.nodes[a];
    let node_b = &tree_b.nodes[b];
    if !node_a.bbox3.overlaps(&node_b.bbox3, eps) {
        return Ok(());
    }
    let da = node_a.depth;
    let db = node_b.depth;
    if da >= MAX_DEPTH && db >= MAX_DEPTH {
        if hulls_separated(&node_a.patch, &node_b.patch, eps) {
            return Ok(());
        }
        return Err(KernelError::InvalidTopology {
            detail: format!(
                "control nets of non-adjacent trimmed faces {} and {} cannot be separated",
                i + 1,
                j + 1
            ),
        });
    }
    let split_a = db >= MAX_DEPTH
        || (da < MAX_DEPTH && node_a.bbox3.size().norm() >= node_b.bbox3.size().norm());
    if split_a {
        tree_a.ensure_children(a, dom_a)?;
        let count = tree_a.nodes[a].children.as_ref().map_or(0, Vec::len);
        for k in 0..count {
            if let Some(ca) = tree_a.nodes[a].children.as_ref().map(|c| c[k]) {
                check_non_adjacent(tree_a, dom_a, tree_b, dom_b, ca, b, i, j, eps)?;
            }
        }
    } else {
        tree_b.ensure_children(b, dom_b)?;
        let count = tree_b.nodes[b].children.as_ref().map_or(0, Vec::len);
        for k in 0..count {
            if let Some(cb) = tree_b.nodes[b].children.as_ref().map(|c| c[k]) {
                check_non_adjacent(tree_a, dom_a, tree_b, dom_b, a, cb, i, j, eps)?;
            }
        }
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn check_adjacent(
    tree_a: &mut PatchTree,
    dom_a: &FaceDomain,
    tree_b: &mut PatchTree,
    dom_b: &FaceDomain,
    a: usize,
    b: usize,
    shared_edges: &HashSet<EdgeId>,
    shared_verts: &[VertexId],
    i: usize,
    j: usize,
    eps: f64,
) -> KernelResult<()> {
    let node_a = &tree_a.nodes[a];
    let node_b = &tree_b.nodes[b];
    if !node_a.bbox3.overlaps(&node_b.bbox3, eps) {
        return Ok(());
    }
    let da = node_a.depth;
    let db = node_b.depth;
    if (dom_a.inside_collar(&node_a.uv, shared_edges, shared_verts)
        && dom_b.inside_collar(&node_b.uv, shared_edges, shared_verts))
        || (da >= MAX_DEPTH
            && db >= MAX_DEPTH
            && hulls_separated(&node_a.patch, &node_b.patch, eps))
    {
        return Ok(());
    }
    if da >= SEAM_DEPTH && db >= SEAM_DEPTH {
        return Err(KernelError::InvalidTopology {
            detail: format!(
                "adjacent trimmed faces {} and {} intersect away from their shared seam",
                i + 1,
                j + 1
            ),
        });
    }
    let split_a = db >= SEAM_DEPTH
        || (da < SEAM_DEPTH && node_a.bbox3.size().norm() >= node_b.bbox3.size().norm());
    if split_a {
        tree_a.ensure_children(a, dom_a)?;
        let count = tree_a.nodes[a].children.as_ref().map_or(0, Vec::len);
        for k in 0..count {
            if let Some(ca) = tree_a.nodes[a].children.as_ref().map(|c| c[k]) {
                check_adjacent(
                    tree_a,
                    dom_a,
                    tree_b,
                    dom_b,
                    ca,
                    b,
                    shared_edges,
                    shared_verts,
                    i,
                    j,
                    eps,
                )?;
            }
        }
    } else {
        tree_b.ensure_children(b, dom_b)?;
        let count = tree_b.nodes[b].children.as_ref().map_or(0, Vec::len);
        for k in 0..count {
            if let Some(cb) = tree_b.nodes[b].children.as_ref().map(|c| c[k]) {
                check_adjacent(
                    tree_a,
                    dom_a,
                    tree_b,
                    dom_b,
                    a,
                    cb,
                    shared_edges,
                    shared_verts,
                    i,
                    j,
                    eps,
                )?;
            }
        }
    }
    Ok(())
}
