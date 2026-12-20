//! Exact polygon-level BSP CSG for general (including non-convex and cavity-bearing)
//! planar closed solids. Preserves exact `Plane` and `Line3d` geometry without triangulation.
//! Written without `let` chains to preserve Rust 1.85 compatibility.
use super::fragments::conform_faces;
use super::{BooleanOp, HalfSpace, build_poly_solid, polygon_area, unsupported};
use occt_core::{CurveDescriptor, KernelResult, SurfaceDescriptor};
use occt_math::{BBox3, Dir3, Point3, Tolerance};
use occt_topo::{BRepStore, Orientation, Solid, SolidId};
use std::collections::HashMap;

#[derive(Clone)]
struct Poly {
    plane: HalfSpace,
    pts: Vec<Point3>,
}

struct Node {
    normal: Dir3,
    offset: f64,
    front: Option<usize>,
    back: Option<usize>,
}

fn invert_poly(p: &Poly) -> Poly {
    let mut pts = p.pts.clone();
    pts.reverse();
    Poly {
        plane: HalfSpace {
            normal: -p.plane.normal,
            offset: -p.plane.offset,
            from_b: p.plane.from_b,
        },
        pts,
    }
}

fn extract_planar_polys(
    store: &BRepStore,
    id: SolidId,
    eps: f64,
    from_b: bool,
) -> KernelResult<(Vec<Poly>, BBox3)> {
    let faces = store.solid_faces(id)?;
    let mut all_pts = Vec::new();
    let mut polys = Vec::with_capacity(faces.len());
    for of in faces {
        let f = store.face(of.id)?;
        let frame = match f.surface.descriptor() {
            Some(SurfaceDescriptor::Plane { frame }) => frame,
            _ => return Err(unsupported("planar BSP requires planar faces")),
        };
        if !f.inner_wires.is_empty() {
            return Err(unsupported(
                "planar BSP does not yet split faces with inner wires",
            ));
        }
        let wire = store.wire(f.outer_wire)?;
        if wire.edges.len() < 3 {
            return Err(unsupported("face wire has fewer than 3 edges"));
        }
        let eff = of.orientation.compose(f.orientation);
        let normal = if eff == Orientation::Reversed {
            -frame.z_dir
        } else {
            frame.z_dir
        };
        let mut pts = Vec::with_capacity(wire.edges.len());
        for oe in &wire.edges {
            let e = store.edge(oe.id)?;
            if !matches!(
                e.curve.as_ref().and_then(|c| c.descriptor()),
                Some(CurveDescriptor::Line { .. })
            ) {
                return Err(unsupported("planar BSP requires straight edges"));
            }
            let e_eff = oe.orientation.compose(eff);
            let p = store.vertex(e.oriented_start(e_eff))?.point;
            all_pts.push(p);
            pts.push(p);
        }
        if eff == Orientation::Reversed {
            pts.reverse();
        }
        let offset = normal.as_vec().dot(frame.origin - Point3::ORIGIN);
        let plane = HalfSpace {
            normal,
            offset,
            from_b,
        };
        if polygon_area(&pts, normal) < -eps * eps {
            pts.reverse();
        }
        // Decompose concave faces into coplanar triangles so every BSP polygon is convex.
        if is_convex_poly(&pts, normal, eps) {
            polys.push(Poly { plane, pts });
        } else {
            for tri in triangulate_simple_poly(&pts, normal, eps)? {
                polys.push(Poly { plane, pts: tri });
            }
        }
    }
    let bbox =
        BBox3::from_points(all_pts).ok_or_else(|| unsupported("planar solid has no vertices"))?;
    Ok((polys, bbox))
}

fn is_convex_poly(pts: &[Point3], normal: Dir3, eps: f64) -> bool {
    let n = pts.len();
    if n <= 3 {
        return true;
    }
    let nv = normal.as_vec();
    for i in 0..n {
        let a = pts[i];
        let b = pts[(i + 1) % n];
        let c = pts[(i + 2) % n];
        if (b - a).cross(c - b).dot(nv) < -eps {
            return false;
        }
    }
    true
}

fn triangulate_simple_poly(
    pts: &[Point3],
    normal: Dir3,
    eps: f64,
) -> KernelResult<Vec<Vec<Point3>>> {
    let nv = normal.as_vec();
    let mut ring: Vec<Point3> = pts.to_vec();
    let mut tris = Vec::new();
    while ring.len() > 3 {
        let len = ring.len();
        let mut clipped = false;
        for i in 0..len {
            let prev = ring[(i + len - 1) % len];
            let curr = ring[i];
            let next = ring[(i + 1) % len];
            let cross = (curr - prev).cross(next - prev);
            if cross.dot(nv) <= eps * eps {
                continue;
            }
            let contains_other = ring.iter().enumerate().any(|(j, &p)| {
                if j == i || j == (i + len - 1) % len || j == (i + 1) % len {
                    return false;
                }
                let c0 = (curr - prev).cross(p - prev).dot(nv);
                let c1 = (next - curr).cross(p - curr).dot(nv);
                let c2 = (prev - next).cross(p - next).dot(nv);
                c0 >= -eps && c1 >= -eps && c2 >= -eps
            });
            if !contains_other {
                tris.push(vec![prev, curr, next]);
                ring.remove(i);
                clipped = true;
                break;
            }
        }
        if !clipped {
            return Err(unsupported("could not decompose concave planar face"));
        }
    }
    if ring.len() == 3 && polygon_area(&ring, normal).abs() > eps * eps {
        tris.push(ring);
    }
    Ok(tris)
}

fn split_poly(poly: &Poly, normal: Dir3, offset: f64, eps: f64) -> (Option<Poly>, Option<Poly>) {
    let n = normal.as_vec();
    let dists: Vec<f64> = poly
        .pts
        .iter()
        .map(|p| n.dot(*p - Point3::ORIGIN) - offset)
        .collect();
    let has_front = dists.iter().any(|&d| d > eps);
    let has_back = dists.iter().any(|&d| d < -eps);
    if !has_front && !has_back {
        return (None, None);
    }
    if !has_back {
        return (Some(poly.clone()), None);
    }
    if !has_front {
        return (None, Some(poly.clone()));
    }
    let mut front = Vec::with_capacity(poly.pts.len() + 1);
    let mut back = Vec::with_capacity(poly.pts.len() + 1);
    let count = poly.pts.len();
    for i in 0..count {
        let j = (i + 1) % count;
        let (p, q) = (poly.pts[i], poly.pts[j]);
        let (dp, dq) = (dists[i], dists[j]);
        if dp >= -eps {
            front.push(p);
        }
        if dp <= eps {
            back.push(p);
        }
        if (dp > eps && dq < -eps) || (dp < -eps && dq > eps) {
            let t = dp / (dp - dq);
            let mid = p + (q - p) * t;
            front.push(mid);
            back.push(mid);
        }
    }
    let clean = |mut pts: Vec<Point3>| -> Option<Poly> {
        pts.dedup_by(|a, b| a.distance(*b) <= eps);
        if pts.len() >= 2 {
            let first = pts[0];
            let last = pts[pts.len() - 1];
            if first.distance(last) <= eps {
                pts.pop();
            }
        }
        if pts.len() >= 3 && polygon_area(&pts, poly.plane.normal).abs() > (eps * eps).max(1e-12) {
            Some(Poly {
                plane: poly.plane,
                pts,
            })
        } else {
            None
        }
    };
    (clean(front), clean(back))
}

struct BspTree {
    nodes: Vec<Node>,
    root: Option<usize>,
}

impl BspTree {
    fn build(polys: &[Poly], eps: f64) -> Self {
        let mut nodes: Vec<Node> = Vec::new();
        if polys.is_empty() {
            return Self { nodes, root: None };
        }
        // Build iteratively using an explicit work stack to stay stack-safe on large models.
        type BuildTask = (Option<(usize, bool)>, Vec<Poly>);
        let mut stack: Vec<BuildTask> = vec![(None, polys.to_vec())];
        let mut root = None;
        while let Some((parent, list)) = stack.pop() {
            if list.is_empty() {
                continue;
            }
            let pivot = list[0].plane;
            let idx = nodes.len();
            nodes.push(Node {
                normal: pivot.normal,
                offset: pivot.offset,
                front: None,
                back: None,
            });
            match parent {
                None => root = Some(idx),
                Some((p_idx, true)) => nodes[p_idx].front = Some(idx),
                Some((p_idx, false)) => nodes[p_idx].back = Some(idx),
            }
            let mut front = Vec::new();
            let mut back = Vec::new();
            for poly in &list[1..] {
                let (fp, bp) = split_poly(poly, pivot.normal, pivot.offset, eps);
                match (fp, bp) {
                    (Some(f), Some(b)) => {
                        front.push(f);
                        back.push(b);
                    }
                    (Some(f), None) => front.push(f),
                    (None, Some(b)) => back.push(b),
                    (None, None) => {}
                }
            }
            if !back.is_empty() {
                stack.push((Some((idx, false)), back));
            }
            if !front.is_empty() {
                stack.push((Some((idx, true)), front));
            }
        }
        Self { nodes, root }
    }

    fn clip(
        &self,
        polys: &[Poly],
        eps: f64,
        keep_front_leaf: bool,
        keep_back_leaf: bool,
        same_goes_front: bool,
        opp_goes_front: bool,
    ) -> Vec<Poly> {
        let root = match self.root {
            Some(r) => r,
            None => {
                return if keep_front_leaf {
                    polys.to_vec()
                } else {
                    Vec::new()
                };
            }
        };
        let mut out = Vec::new();
        let mut stack: Vec<(usize, Poly)> = polys.iter().cloned().map(|p| (root, p)).collect();
        while let Some((node_idx, poly)) = stack.pop() {
            let node = &self.nodes[node_idx];
            let (fp, bp) = split_poly(&poly, node.normal, node.offset, eps);
            let mut route = |go_front: bool, p: Poly| {
                let next = if go_front { node.front } else { node.back };
                match next {
                    Some(child) => stack.push((child, p)),
                    None => {
                        let keep = if go_front {
                            keep_front_leaf
                        } else {
                            keep_back_leaf
                        };
                        if keep {
                            out.push(p);
                        }
                    }
                }
            };
            match (fp, bp) {
                (Some(f), Some(b)) => {
                    route(true, f);
                    route(false, b);
                }
                (Some(f), None) => route(true, f),
                (None, Some(b)) => route(false, b),
                (None, None) => {
                    let same = poly.plane.normal.dot(node.normal) > 0.0;
                    route(
                        if same {
                            same_goes_front
                        } else {
                            opp_goes_front
                        },
                        poly,
                    );
                }
            }
        }
        out
    }
}

pub(super) fn apply(
    store: &mut BRepStore,
    a: SolidId,
    b: SolidId,
    op: BooleanOp,
    tol: Tolerance,
) -> KernelResult<Vec<SolidId>> {
    let eps = tol.confusion.max(1e-7);
    let snap = eps * 16.0;
    let (polys_a, bbox_a) = extract_planar_polys(store, a, snap, false)?;
    let (polys_b, _bbox_b) = extract_planar_polys(store, b, snap, true)?;
    let tree_a = BspTree::build(&polys_a, snap);
    let tree_b = BspTree::build(&polys_b, snap);

    let result_polys = match op {
        BooleanOp::Fuse => {
            let mut out = tree_b.clip(&polys_a, snap, true, false, true, false);
            out.extend(tree_a.clip(&polys_b, snap, true, false, false, false));
            out
        }
        BooleanOp::Cut => {
            let mut out = tree_b.clip(&polys_a, snap, true, false, false, true);
            let b_in = tree_a.clip(&polys_b, snap, false, true, true, true);
            out.extend(b_in.iter().map(invert_poly));
            out
        }
        BooleanOp::Common => {
            let mut out = tree_b.clip(&polys_a, snap, false, true, false, true);
            out.extend(tree_a.clip(&polys_b, snap, false, true, true, true));
            out
        }
    };
    if result_polys.is_empty() {
        return Ok(Vec::new());
    }
    let mut faces: Vec<(HalfSpace, Vec<Point3>)> =
        result_polys.into_iter().map(|p| (p.plane, p.pts)).collect();
    let groups = conform_faces(&mut faces, snap)?;
    let origin = bbox_a.center();
    let mut outer: Vec<(SolidId, BBox3)> = Vec::new();
    let mut inner: Vec<(occt_topo::ShellId, Point3)> = Vec::new();
    for group in groups {
        let part: Vec<(HalfSpace, Vec<Point3>)> = group.iter().map(|&i| faces[i].clone()).collect();
        let volume6: f64 = part
            .iter()
            .map(|(_, p)| {
                let p0 = p[0] - origin;
                (1..p.len() - 1)
                    .map(|i| p0.dot((p[i] - origin).cross(p[i + 1] - origin)))
                    .sum::<f64>()
            })
            .sum();
        if volume6.abs() <= snap.powi(3) {
            continue;
        }
        let solid_id = build_poly_solid(store, &part, snap.max(eps))?;
        if volume6 > 0.0 {
            let bb = store.solid_bbox(solid_id)?;
            outer.push((solid_id, bb));
        } else {
            let sample = part[0].1[0];
            inner.push((store.solid(solid_id)?.outer_shell, sample));
        }
    }
    if inner.is_empty() {
        return Ok(outer.into_iter().map(|(id, _)| id).collect());
    }
    let mut shells_by_outer: HashMap<usize, Vec<occt_topo::ShellId>> = HashMap::new();
    for (cavity_shell, pt) in inner {
        let host = outer
            .iter()
            .enumerate()
            .filter(|(_, (_, bb))| bb.contains_point(pt, snap))
            .min_by(|a, b| {
                let va = a.1.1.size();
                let vb = b.1.1.size();
                (va.x * va.y * va.z).total_cmp(&(vb.x * vb.y * vb.z))
            })
            .map(|(idx, _)| idx)
            .ok_or_else(|| unsupported("cavity shell has no enclosing outer shell"))?;
        shells_by_outer.entry(host).or_default().push(cavity_shell);
    }
    let mut out = Vec::with_capacity(outer.len());
    for (idx, (sid, _)) in outer.into_iter().enumerate() {
        if let Some(cavities) = shells_by_outer.remove(&idx) {
            let shell = store.solid(sid)?.outer_shell;
            out.push(store.add_solid(Solid::new(shell, cavities)));
        } else {
            out.push(sid);
        }
    }
    Ok(out)
}
