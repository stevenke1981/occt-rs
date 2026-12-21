//! Subdivided Bézier control-hull normal-cone, self-intersection,
//! adjacent seam-collar, and non-adjacent separation checks.

use super::super::bezier::{BezierPatch, HCurve, SurfaceBezierGrid, subcurve_bezier};
use super::{invalid, valid_weight};
use occt_core::{KernelError, KernelResult, NurbsCurveData};
use occt_math::{BBox2, BBox3, Point2, Point3, Vec3};
use occt_topo::{EdgeId, VertexId};
use std::cell::OnceCell;
use std::collections::{HashMap, HashSet};
use std::ops::Range;

mod contact;
mod regular;
#[cfg(test)]
mod tests;
mod wedge;

const INITIAL_DEPTH: u8 = 2;
const MAX_DEPTH: u8 = 4;
const SEAM_DEPTH: u8 = 7;
const MICRO_DEPTH: u8 = 3;
const UV_MARGIN: f64 = 1e-9;

#[derive(Debug, Clone, Copy)]
struct UvMargin {
    u: f64,
    v: f64,
}

impl UvMargin {
    fn for_box(bbox: &BBox2) -> Self {
        let size = bbox.size();
        Self {
            u: UV_MARGIN * size.x.min(1.0),
            v: UV_MARGIN * size.y.min(1.0),
        }
    }

    fn overlaps(self, a: &BBox2, b: &BBox2) -> bool {
        a.min.x <= b.max.x + self.u
            && a.max.x + self.u >= b.min.x
            && a.min.y <= b.max.y + self.v
            && a.max.y + self.v >= b.min.y
    }

    fn contains(self, bbox: &BBox2, point: Point2) -> bool {
        point.x >= bbox.min.x - self.u
            && point.x <= bbox.max.x + self.u
            && point.y >= bbox.min.y - self.v
            && point.y <= bbox.max.y + self.v
    }
}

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
    edge_params: [f64; 2],
}

#[derive(Debug)]
struct FaceDomain {
    segs: Vec<UvSeg>,
    vertex_uv: HashMap<VertexId, Vec<Point2>>,
    trim_margin: UvMargin,
}

impl FaceDomain {
    fn build(edges: &[TrimEdgeRef<'_>]) -> KernelResult<Self> {
        let mut segs = Vec::new();
        let mut vertex_uv: HashMap<VertexId, Vec<Point2>> = HashMap::new();
        for item in edges {
            let uv = item.uv;
            let p = uv.degree;
            let lo = uv.knots[p];
            let hi = uv.knots[uv.control_points.len()];
            let forward = item.start.index() < item.end.index();
            let parameter = |value| {
                if forward {
                    (value - lo) / (hi - lo)
                } else {
                    (hi - value) / (hi - lo)
                }
            };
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
                segs.push(UvSeg {
                    edge: item.edge,
                    hcurve,
                    bbox,
                    micro_boxes,
                    edge_params: [parameter(a), parameter(b)],
                });
            }
        }
        let trim_bounds =
            BBox2::from_points(segs.iter().flat_map(|seg| [seg.bbox.min, seg.bbox.max]));
        Ok(Self {
            segs,
            vertex_uv,
            trim_margin: trim_bounds
                .map_or(UvMargin { u: 0.0, v: 0.0 }, |bbox| UvMargin::for_box(&bbox)),
        })
    }

    fn margin(&self, uv_box: &BBox2) -> UvMargin {
        // An inactive span may be much wider than the entire trimmed domain.
        // Limit the collar by both the active extent and the local patch size.
        let local = UvMargin::for_box(uv_box);
        UvMargin {
            u: self.trim_margin.u.min(local.u),
            v: self.trim_margin.v.min(local.v),
        }
    }

    fn classify(&self, uv_box: &BBox2) -> ActiveState {
        let margin = self.margin(uv_box);
        for seg in &self.segs {
            if margin.overlaps(&seg.bbox, uv_box)
                && seg.micro_boxes.iter().any(|mb| margin.overlaps(mb, uv_box))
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

    fn witnesses_vertex(&self, vertex: VertexId, uv: &BBox2) -> bool {
        self.vertex_uv.get(&vertex).is_some_and(|points| {
            let margin = self.margin(uv);
            points.iter().any(|&pt| margin.contains(uv, pt))
        })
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
    diameter: f64,
    state: ActiveState,
    depth: u8,
    children: Option<Range<usize>>,
    hull: OnceCell<HullFrame>,
    contacts: OnceCell<Vec<contact::EdgeContact>>,
}

#[derive(Debug)]
struct HullFrame {
    center: Point3,
    du: Vec3,
    dv: Vec3,
    normal: Vec3,
    poles: OnceCell<Vec<Point3>>,
    corners: [Point3; 4],
}

impl PatchNode {
    fn edge_contacts(&self, domain: &FaceDomain) -> &[contact::EdgeContact] {
        if self.state != ActiveState::Boundary {
            return &[];
        }
        self.contacts
            .get_or_init(|| contact::edge_contacts(domain, &self.uv))
    }

    fn hull(&self) -> &HullFrame {
        self.hull.get_or_init(|| {
            let p = &self.patch;
            let (center, du, dv) =
                p.eval_point_and_d1(p.u[0].midpoint(p.u[1]), p.v[0].midpoint(p.v[1]));
            HullFrame {
                center,
                du,
                dv,
                normal: du.cross(dv),
                poles: OnceCell::new(),
                corners: [(0, 0), (p.deg_u, 0), (0, p.deg_v), (p.deg_u, p.deg_v)]
                    .map(|(i, j)| p.pole(i, j).project_unchecked()),
            }
        })
    }
}

#[derive(Debug)]
struct PatchTree {
    nodes: Vec<PatchNode>,
    roots: Vec<usize>,
}

impl PatchTree {
    fn build(grid: &SurfaceBezierGrid, domain: &FaceDomain, reference: Vec3) -> KernelResult<Self> {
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
                diameter: bbox3.size().norm(),
                state,
                depth: 0,
                children: None,
                hull: OnceCell::new(),
                contacts: OnceCell::new(),
            });
            roots.push(idx);
        }
        let mut tree = Self { nodes, roots };
        for i in 0..tree.roots.len() {
            let root = tree.roots[i];
            tree.pre_refine_and_check_normals(root, domain, reference)?;
        }
        Ok(tree)
    }

    fn children(&mut self, idx: usize, domain: &FaceDomain) -> KernelResult<Range<usize>> {
        if let Some(children) = &self.nodes[idx].children {
            return Ok(children.clone());
        }
        let parent = &self.nodes[idx];
        let next_depth = parent.depth + 1;
        let interior = parent.state == ActiveState::Interior;
        let quads = parent.patch.split_quad();
        let first = self.nodes.len();
        for child in quads {
            let uv = BBox2 {
                min: Point2::new(child.u[0], child.v[0]),
                max: Point2::new(child.u[1], child.v[1]),
            };
            let state = if interior {
                // The parent's UV box has no trim curve anywhere in it.
                ActiveState::Interior
            } else {
                domain.classify(&uv)
            };
            if state == ActiveState::Outside {
                continue;
            }
            let bbox3 = child.bbox3()?;
            self.nodes.push(PatchNode {
                patch: child,
                uv,
                bbox3,
                diameter: bbox3.size().norm(),
                state,
                depth: next_depth,
                children: None,
                hull: OnceCell::new(),
                contacts: OnceCell::new(),
            });
        }
        let children = first..self.nodes.len();
        self.nodes[idx].children = Some(children.clone());
        Ok(children)
    }

    fn pre_refine_and_check_normals(
        &mut self,
        idx: usize,
        domain: &FaceDomain,
        reference: Vec3,
    ) -> KernelResult<()> {
        let depth = self.nodes[idx].depth;
        if depth >= INITIAL_DEPTH {
            let patch = &self.nodes[idx].patch;
            let (center, du, dv) = patch.eval_point_and_d1(
                patch.u[0].midpoint(patch.u[1]),
                patch.v[0].midpoint(patch.v[1]),
            );
            check_patch_normal_cone(patch, du.cross(dv), reference)?;
            if regular::positive_jacobian(patch, reference, center, du) {
                return Ok(());
            }
            if depth >= SEAM_DEPTH {
                return Err(invalid(
                    "a trimmed surface Jacobian cannot be bounded away from a fold",
                ));
            }
        }
        for child in self.children(idx, domain)? {
            self.pre_refine_and_check_normals(child, domain, reference)?;
        }
        Ok(())
    }
}

fn check_whole_surface_normals(grid: &SurfaceBezierGrid) -> KernelResult<Vec3> {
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
    Ok(reference)
}

fn check_patch_normal_cone(patch: &BezierPatch, center: Vec3, reference: Vec3) -> KernelResult<()> {
    let valid = |normal: Vec3| normal.is_finite() && normal.dot(reference) > 0.0;
    if !valid(center) {
        return Err(invalid(
            "a trimmed surface has a sampled fold or singular normal",
        ));
    }
    for (u, v) in [(false, false), (true, false), (false, true), (true, true)] {
        let (du, dv) = patch.corner_d1(u, v);
        if !valid(du.cross(dv)) {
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
        let reference = check_whole_surface_normals(grid)?;
        let domain = FaceDomain::build(edges)?;
        let tree = PatchTree::build(grid, &domain, reference)?;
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
                if wedge::inverted(&grids[i], &domains[i], &grids[j], &domains[j], eps) {
                    return Err(KernelError::InvalidTopology {
                        detail: format!(
                            "adjacent trimmed faces {} and {} reverse their opening along a shared edge",
                            i + 1,
                            j + 1
                        ),
                    });
                }
                for &ra in &roots_a {
                    for &rb in &roots_b {
                        check_adjacent(
                            tree_a,
                            &domains[i],
                            tree_b,
                            &domains[j],
                            ra,
                            rb,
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

fn hulls_separated(a: &PatchNode, b: &PatchNode, eps: f64) -> bool {
    let patch_a = &a.patch;
    let patch_b = &b.patch;
    let a = a.hull();
    let b = b.hull();
    let (dua, dva, na) = (a.du, a.dv, a.normal);
    let (dub, dvb, nb) = (b.du, b.dv, b.normal);
    let axes = [
        b.center - a.center,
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
    let (short, patch_short, long, patch_long) = if patch_a.poles.len() <= patch_b.poles.len() {
        (a, patch_a, b, patch_b)
    } else {
        (b, patch_b, a, patch_a)
    };
    let project = |p: Point3, axis: Vec3| p.x * axis.x + p.y * axis.y + p.z * axis.z;
    let project_range = |poles: &[Point3], axis: Vec3| -> (f64, f64) {
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for &p in poles {
            let d = project(p, axis);
            lo = lo.min(d);
            hi = hi.max(d);
        }
        (lo, hi)
    };
    'axes: for raw in axes {
        let len = raw.norm();
        if !len.is_finite() || len <= 1e-12 {
            continue;
        }
        let axis = raw * (1.0 / len);
        // The corners are included in the hull. Overlapping corner
        // intervals cannot become separated by adding the other poles.
        let (short_min, short_max) = project_range(&short.corners, axis);
        let (mut blo, mut bhi) = project_range(&long.corners, axis);
        if bhi + eps >= short_min && short_max + eps >= blo {
            continue;
        }
        let poles = short.poles.get_or_init(|| {
            patch_short
                .poles
                .iter()
                .map(|p| p.project_unchecked())
                .collect()
        });
        let (alo, ahi) = project_range(poles, axis);
        if bhi + eps >= alo && ahi + eps >= blo {
            continue;
        }
        let poles = long.poles.get_or_init(|| {
            patch_long
                .poles
                .iter()
                .map(|p| p.project_unchecked())
                .collect()
        });
        for &p in poles {
            let d = project(p, axis);
            blo = blo.min(d);
            bhi = bhi.max(d);
            // The remaining poles can only enlarge this interval.
            if bhi + eps >= alo && ahi + eps >= blo {
                continue 'axes;
            }
        }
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
        // Knot and subdivision boundaries are shared exactly. An absolute
        // margin here can hide intersections across distinct small UV spans.
        if a != b && !node_a.uv.overlaps(&node_b.uv, 0.0) && !hulls_separated(node_a, node_b, eps) {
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
        let children = tree.children(a, domain)?;
        for ci in children.clone() {
            for cj in ci..children.end {
                check_self_pair(tree, domain, ci, cj, face_index, eps)?;
            }
        }
        return Ok(());
    }
    let split_a = db >= MAX_DEPTH || (da < MAX_DEPTH && node_a.diameter >= node_b.diameter);
    if split_a {
        for ca in tree.children(a, domain)? {
            check_self_pair(tree, domain, ca, b, face_index, eps)?;
        }
    } else {
        for cb in tree.children(b, domain)? {
            check_self_pair(tree, domain, a, cb, face_index, eps)?;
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
        if hulls_separated(node_a, node_b, eps) {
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
    let split_a = db >= MAX_DEPTH || (da < MAX_DEPTH && node_a.diameter >= node_b.diameter);
    if split_a {
        for ca in tree_a.children(a, dom_a)? {
            check_non_adjacent(tree_a, dom_a, tree_b, dom_b, ca, b, i, j, eps)?;
        }
    } else {
        for cb in tree_b.children(b, dom_b)? {
            check_non_adjacent(tree_a, dom_a, tree_b, dom_b, a, cb, i, j, eps)?;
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
    let seam_depth = da >= SEAM_DEPTH && db >= SEAM_DEPTH;
    if !seam_depth {
        if da >= MAX_DEPTH && db >= MAX_DEPTH && hulls_separated(node_a, node_b, eps) {
            return Ok(());
        }
        // One level before the ordinary check, parent hull separation
        // also certifies every descendant. Allow for projection and
        // subdivision roundoff when applying this certificate early.
        if da + 1 == MAX_DEPTH && da == db {
            let extent = |node: &PatchNode| {
                let (lo, hi) = (node.bbox3.min, node.bbox3.max);
                [lo.x, lo.y, lo.z, hi.x, hi.y, hi.z]
                    .into_iter()
                    .map(f64::abs)
                    .fold(0.0_f64, f64::max)
            };
            let scale = extent(node_a).max(extent(node_b));
            if scale < f64::MAX / 4.0
                && hulls_separated(node_a, node_b, eps + (128.0 * f64::EPSILON) * scale)
            {
                return Ok(());
            }
        }
    }
    // Tangent planes close to parallel can hide a second crossing in the
    // last boundary cell. Refine those pairs only, not every regular seam.
    let mut limit = SEAM_DEPTH;
    if seam_depth {
        let shared = shared_verts.iter().any(|&vertex| {
            dom_a.witnesses_vertex(vertex, &node_a.uv) && dom_b.witnesses_vertex(vertex, &node_b.uv)
        }) || contact::same_edge_contact(
            node_a.edge_contacts(dom_a),
            node_b.edge_contacts(dom_b),
        );
        let na = node_a.hull().normal;
        let nb = node_b.hull().normal;
        limit += 3;
        if shared
            && ((da >= limit && db >= limit) || na.cross(nb).norm() > 0.04 * na.norm() * nb.norm())
        {
            return Ok(());
        }
        if hulls_separated(node_a, node_b, eps) {
            return Ok(());
        }
        if !shared {
            return Err(KernelError::InvalidTopology {
                detail: format!(
                    "adjacent trimmed faces {} and {} intersect away from their shared seam",
                    i + 1,
                    j + 1
                ),
            });
        }
    }
    let split_a = db >= limit || (da < limit && node_a.diameter >= node_b.diameter);
    if split_a {
        for ca in tree_a.children(a, dom_a)? {
            check_adjacent(tree_a, dom_a, tree_b, dom_b, ca, b, shared_verts, i, j, eps)?;
        }
    } else {
        for cb in tree_b.children(b, dom_b)? {
            check_adjacent(tree_a, dom_a, tree_b, dom_b, a, cb, shared_verts, i, j, eps)?;
        }
    }
    Ok(())
}
