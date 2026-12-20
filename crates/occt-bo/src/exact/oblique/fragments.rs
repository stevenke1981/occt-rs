//! Boundary fragments for the difference and union of two convex polyhedra.
use super::*;
use std::collections::HashMap;

fn opposite(h: HalfSpace) -> HalfSpace {
    HalfSpace {
        normal: -h.normal,
        offset: -h.offset,
        from_b: h.from_b,
    }
}

fn useful(poly: &[Point3], h: HalfSpace, eps: f64) -> bool {
    poly.len() >= 3 && polygon_area(poly, h.normal).abs() > (eps * 10.0).powi(2).max(1e-12)
}

/// Partition a convex face into disjoint convex pieces outside the cutter.
fn subtract(
    poly: Vec<Point3>,
    face: HalfSpace,
    cutter: &[HalfSpace],
    eps: f64,
) -> Vec<Vec<Point3>> {
    let mut remaining = poly;
    let mut out = Vec::new();
    for &h in cutter {
        if remaining
            .iter()
            .any(|p| h.normal.as_vec().dot(*p - Point3::ORIGIN) > h.offset + eps)
        {
            let part = clip_polygon_by_plane(&remaining, opposite(h), eps);
            if useful(&part, face, eps) {
                out.push(part);
            }
        }
        remaining = clip_polygon_by_plane(&remaining, h, eps);
        if remaining.len() < 3 {
            break;
        }
    }
    out
}

pub(super) fn conform_faces(
    faces: &mut [(HalfSpace, Vec<Point3>)],
    eps: f64,
) -> KernelResult<Vec<Vec<usize>>> {
    conform(faces, eps)
}

/// Split all edges at collinear vertices and group faces by shared edges.
fn conform(faces: &mut [(HalfSpace, Vec<Point3>)], eps: f64) -> KernelResult<Vec<Vec<usize>>> {
    let points: Vec<Point3> = faces.iter().flat_map(|(_, p)| p.iter().copied()).collect();
    for (_, poly) in faces.iter_mut() {
        let mut split = Vec::new();
        for i in 0..poly.len() {
            let a = poly[i];
            let b = poly[(i + 1) % poly.len()];
            let d = b - a;
            let len2 = d.dot(d);
            if len2 <= eps * eps {
                continue;
            }
            let mut cuts = vec![(0.0, a)];
            for &p in &points {
                let t = (p - a).dot(d) / len2;
                if t > eps / len2.sqrt()
                    && t < 1.0 - eps / len2.sqrt()
                    && (a + d * t).distance(p) <= eps
                {
                    cuts.push((t, p));
                }
            }
            cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
            cuts.dedup_by(|a, b| a.1.distance(b.1) <= eps);
            split.extend(cuts.into_iter().map(|(_, p)| p));
        }
        *poly = split;
    }
    let mut vertices: Vec<Point3> = Vec::new();
    let mut edges: HashMap<(usize, usize), Vec<(usize, bool)>> = HashMap::new();
    for (fi, (_, poly)) in faces.iter().enumerate() {
        let ids: Vec<usize> = poly
            .iter()
            .map(|&p| {
                if let Some(i) = vertices.iter().position(|q| q.distance(p) <= eps) {
                    i
                } else {
                    vertices.push(p);
                    vertices.len() - 1
                }
            })
            .collect();
        if ids.len() < 3 {
            return Err(unsupported("degenerate cut fragment"));
        }
        for i in 0..ids.len() {
            let (a, b) = (ids[i], ids[(i + 1) % ids.len()]);
            if a == b {
                return Err(unsupported("degenerate cut edge"));
            }
            let key = (a.min(b), a.max(b));
            edges.entry(key).or_default().push((fi, a < b));
        }
    }
    if edges.values().any(|e| e.len() != 2 || e[0].1 == e[1].1) {
        return Err(unsupported("cut boundary is not a closed manifold"));
    }
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); faces.len()];
    for e in edges.values() {
        let (f0, f1) = (e[0].0, e[1].0);
        adj[f0].push(f1);
        adj[f1].push(f0);
    }
    let mut reached = vec![false; faces.len()];
    let mut groups = Vec::new();
    for start in 0..faces.len() {
        if reached[start] {
            continue;
        }
        reached[start] = true;
        let mut group = vec![start];
        let mut cursor = 0;
        while cursor < group.len() {
            let current = group[cursor];
            for &next in &adj[current] {
                if !reached[next] {
                    reached[next] = true;
                    group.push(next);
                }
            }
            cursor += 1;
        }
        groups.push(group);
    }
    Ok(groups)
}

fn coincident(face: HalfSpace, planes: &[HalfSpace], snap: f64) -> bool {
    planes
        .iter()
        .any(|p| p.normal.dot(face.normal) > 1.0 - 1e-10 && (p.offset - face.offset).abs() <= snap)
}

pub(super) fn fuse(
    store: &mut BRepStore,
    a: &ConvexPoly,
    b: &ConvexPoly,
    snap: f64,
) -> KernelResult<Vec<SolidId>> {
    let mut faces = Vec::new();
    for (piece, other, first) in [(a, b, true), (b, a, false)] {
        for (h, poly) in intersect_planes(&piece.planes, piece.bbox, snap) {
            // Own each coplanar overlap once. The second operand contributes
            // just the part of its face lying outside the first operand.
            if first && coincident(h, &other.planes, snap) {
                faces.push((h, poly));
            } else {
                faces.extend(
                    subtract(poly, h, &other.planes, snap)
                        .into_iter()
                        .map(|part| (h, part)),
                );
            }
        }
    }
    if conform(&mut faces, snap)?.len() != 1 {
        return Err(unsupported(
            "overlapping convex union must have one connected shell",
        ));
    }
    Ok(vec![build_poly_solid(store, &faces, snap)?])
}

pub(super) fn cut(
    store: &mut BRepStore,
    a: &ConvexPoly,
    b: &ConvexPoly,
    eps: f64,
    snap: f64,
) -> KernelResult<Vec<SolidId>> {
    let mut faces = Vec::new();
    for (h, poly) in intersect_planes(&a.planes, a.bbox, snap) {
        for part in subtract(poly, h, &b.planes, snap) {
            faces.push((h, part));
        }
    }
    for (h, mut poly) in intersect_planes(&b.planes, b.bbox, snap) {
        // Coincident outward faces do not form a boundary of the difference.
        if coincident(h, &a.planes, snap) {
            continue;
        }
        for &plane in &a.planes {
            poly = clip_polygon_by_plane(&poly, plane, snap);
            if poly.len() < 3 {
                break;
            }
        }
        if useful(&poly, h, snap) {
            poly.reverse();
            faces.push((opposite(h), poly));
        }
    }
    if faces.is_empty() {
        return Ok(Vec::new());
    }
    let groups = conform(&mut faces, snap)?;
    let mut outer = Vec::new();
    let mut inner = Vec::new();
    let origin = a.bbox.center();
    for group in groups {
        let part: Vec<_> = group.iter().map(|&i| faces[i].clone()).collect();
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
            return Err(unsupported("degenerate cut shell"));
        }
        let id = build_poly_solid(store, &part, snap.max(eps))?;
        if volume6 > 0.0 {
            outer.push(id);
        } else {
            inner.push(store.solid(id)?.outer_shell);
        }
    }
    if !inner.is_empty() {
        if outer.len() != 1 {
            return Err(unsupported("ambiguous cut cavity"));
        }
        let shell = store.solid(outer[0])?.outer_shell;
        return Ok(vec![store.add_solid(Solid::new(shell, inner))]);
    }
    Ok(outer)
}
