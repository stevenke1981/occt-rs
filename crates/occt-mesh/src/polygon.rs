//! Planar polygon and polygon-with-holes ear-clipping triangulation (Eberly hole bridging).

use occt_core::uv_polygon::{UvPolygon, uv_signed_area_twice};
use occt_core::{KernelError, KernelResult, TriangleMesh};
use occt_math::{Dir3, Point3};

const DUPLICATE_POINT_SQ_EPS: f64 = 1e-24;
const PLANAR_EPS: f64 = 1e-12;

/// Triangulates a validated polygon in the UV plane, including each hole boundary.
pub fn tessellate_uv_polygon(polygon: &UvPolygon) -> KernelResult<TriangleMesh> {
    let points = |ring: &[[f64; 2]]| {
        ring.iter()
            .map(|[u, v]| Point3::new(*u, *v, 0.0))
            .collect::<Vec<_>>()
    };
    let outer = points(polygon.outer());
    let holes = polygon
        .holes()
        .iter()
        .map(|ring| points(ring))
        .collect::<Vec<_>>();
    let mut mesh = tessellate_planar_polygon_with_holes(&outer, &holes, Dir3::Z)?;
    let expected: f64 = polygon.rings().map(uv_signed_area_twice).sum();
    let triangulated: f64 = mesh
        .indices
        .iter()
        .map(|&triangle| {
            let corners = triangle.map(|vertex| {
                let p = mesh.positions[vertex as usize];
                [p.x, p.y]
            });
            uv_signed_area_twice(&corners)
        })
        .sum();
    if (triangulated - expected).abs() > 1e-11 {
        return Err(KernelError::DegenerateGeometry {
            context: "tessellate_uv_polygon(area mismatch)",
        });
    }
    // The bridge algorithm intentionally duplicates its endpoints. Unify them before
    // surface subdivision so adjacent faces use the same vertices along an edge.
    let mut seen = std::collections::HashMap::new();
    let mut positions = Vec::new();
    let remap: Vec<_> = mesh
        .positions
        .into_iter()
        .map(|p| {
            let key = [p.x, p.y].map(|x| if x == 0.0 { 0 } else { x.to_bits() });
            *seen.entry(key).or_insert_with(|| {
                let index = positions.len() as u32;
                positions.push(p);
                index
            })
        })
        .collect();
    for index in mesh.indices.iter_mut().flatten() {
        *index = remap[*index as usize];
    }
    mesh.normals = vec![Dir3::Z.as_vec(); positions.len()];
    mesh.positions = positions;
    Ok(mesh)
}

pub(crate) fn tessellate_planar_polygon(
    points: &[Point3],
    normal: Dir3,
) -> KernelResult<TriangleMesh> {
    tessellate_planar_polygon_with_holes(points, &[], normal)
}

pub(crate) fn tessellate_planar_polygon_with_holes(
    outer: &[Point3],
    holes: &[Vec<Point3>],
    normal: Dir3,
) -> KernelResult<TriangleMesh> {
    let cleaned_outer = clean_loop(outer, "tessellate_planar_polygon_with_holes(outer)")?;
    let origin = cleaned_outer[0];
    let n = normal.as_vec();
    let u_axis = normal.any_orthogonal().as_vec();
    let v_axis = n.cross(u_axis);

    let project = |pts: &[Point3]| -> Vec<[f64; 2]> {
        pts.iter()
            .map(|&p| {
                let d = p - origin;
                [d.dot(u_axis), d.dot(v_axis)]
            })
            .collect()
    };

    let mut poly3d = cleaned_outer;
    let mut poly2d = project(&poly3d);
    let outer_area2 = signed_polygon_area_twice(&poly2d);
    if outer_area2.abs() <= PLANAR_EPS {
        return Err(KernelError::DegenerateGeometry {
            context: "tessellate_planar_polygon_with_holes(zero area outer)",
        });
    }
    if outer_area2 < 0.0 {
        poly3d.reverse();
        poly2d.reverse();
    }

    if !holes.is_empty() {
        let mut prepared_holes: Vec<(f64, Vec<Point3>, Vec<[f64; 2]>)> =
            Vec::with_capacity(holes.len());
        for hole in holes {
            let mut h3 = clean_loop(hole, "tessellate_planar_polygon_with_holes(hole)")?;
            let mut h2 = project(&h3);
            let h_area2 = signed_polygon_area_twice(&h2);
            if h_area2.abs() <= PLANAR_EPS {
                return Err(KernelError::DegenerateGeometry {
                    context: "tessellate_planar_polygon_with_holes(zero area hole)",
                });
            }
            if h_area2 > 0.0 {
                h3.reverse();
                h2.reverse();
            }
            let max_x = h2.iter().map(|p| p[0]).fold(f64::NEG_INFINITY, f64::max);
            prepared_holes.push((max_x, h3, h2));
        }
        // Merge rightmost hole first so +X rays only hit the already-merged outer boundary.
        prepared_holes.sort_by(|a, b| b.0.total_cmp(&a.0));

        for (_, h3, h2) in prepared_holes {
            bridge_hole(&mut poly3d, &mut poly2d, &h3, &h2)?;
        }
    }

    let indices = ear_clip_2d(&poly2d)?;
    Ok(TriangleMesh {
        normals: vec![n; poly3d.len()],
        positions: poly3d,
        indices,
    })
}

fn clean_loop(points: &[Point3], ctx: &'static str) -> KernelResult<Vec<Point3>> {
    if points.len() < 3 {
        return Err(KernelError::InvalidParameter {
            context: ctx,
            detail: "polygon requires at least 3 points".to_owned(),
        });
    }
    if points.iter().any(|p| !p.is_finite()) {
        return Err(KernelError::InvalidParameter {
            context: ctx,
            detail: "polygon contains non-finite vertex".to_owned(),
        });
    }
    let mut cleaned: Vec<Point3> = Vec::with_capacity(points.len());
    for &p in points {
        let is_dup = cleaned
            .last()
            .is_some_and(|prev| prev.distance_squared(p) <= DUPLICATE_POINT_SQ_EPS);
        if !is_dup {
            cleaned.push(p);
        }
    }
    while cleaned.len() >= 2
        && cleaned[0].distance_squared(cleaned[cleaned.len() - 1]) <= DUPLICATE_POINT_SQ_EPS
    {
        cleaned.pop();
    }
    if cleaned.len() < 3 {
        return Err(KernelError::DegenerateGeometry { context: ctx });
    }
    Ok(cleaned)
}

fn bridge_hole(
    outer3d: &mut Vec<Point3>,
    outer2d: &mut Vec<[f64; 2]>,
    hole3d: &[Point3],
    hole2d: &[[f64; 2]],
) -> KernelResult<()> {
    let m_idx = hole2d
        .iter()
        .enumerate()
        .max_by(|a, b| a.1[0].total_cmp(&b.1[0]))
        .map(|(i, _)| i)
        .ok_or(KernelError::DegenerateGeometry {
            context: "bridge_hole(empty hole)",
        })?;
    let m = hole2d[m_idx];

    let n = outer2d.len();
    let mut best_x = f64::INFINITY;
    let mut best_edge_pt_idx = 0usize;
    let mut found = false;
    let mut exact_vertex = None;

    for i in 0..n {
        let j = (i + 1) % n;
        let a = outer2d[i];
        let b = outer2d[j];
        // Horizontal vertex hit strictly to the right (or coincident).
        if (a[1] - m[1]).abs() <= PLANAR_EPS && a[0] >= m[0] - PLANAR_EPS && a[0] < best_x {
            best_x = a[0];
            best_edge_pt_idx = i;
            exact_vertex = Some(i);
            found = true;
            continue;
        }
        let crosses = (a[1] < m[1] && b[1] > m[1]) || (b[1] < m[1] && a[1] > m[1]);
        if !crosses {
            continue;
        }
        let t = (m[1] - a[1]) / (b[1] - a[1]);
        let ix = a[0] + t * (b[0] - a[0]);
        if ix >= m[0] - PLANAR_EPS && ix < best_x {
            best_x = ix;
            best_edge_pt_idx = if a[0] >= b[0] { i } else { j };
            exact_vertex = None;
            found = true;
        }
    }

    if !found {
        return Err(KernelError::DegenerateGeometry {
            context: "bridge_hole(hole outside outer boundary)",
        });
    }

    let bridge_idx = if let Some(vi) = exact_vertex {
        vi
    } else {
        let inter = [best_x, m[1]];
        let p = outer2d[best_edge_pt_idx];
        let mut chosen = best_edge_pt_idx;
        let mut best_tan = f64::INFINITY;
        let mut best_d2 = f64::INFINITY;
        for i in 0..n {
            let r = outer2d[i];
            if r[0] < m[0] - PLANAR_EPS {
                continue;
            }
            let prev = outer2d[(i + n - 1) % n];
            let next = outer2d[(i + 1) % n];
            if cross2d(prev, r, next) >= -PLANAR_EPS {
                continue; // only reflex vertices can block visibility
            }
            if !point_in_triangle_2d_any_winding(r, m, inter, p) {
                continue;
            }
            let dx = (r[0] - m[0]).abs().max(PLANAR_EPS);
            let dy = (r[1] - m[1]).abs();
            let tan = dy / dx;
            let d2 = dist2_2d(m, r);
            if tan < best_tan - PLANAR_EPS || ((tan - best_tan).abs() <= PLANAR_EPS && d2 < best_d2)
            {
                best_tan = tan;
                best_d2 = d2;
                chosen = i;
            }
        }
        chosen
    };

    let h_len = hole2d.len();
    let mut merged3d = Vec::with_capacity(n + h_len + 2);
    let mut merged2d = Vec::with_capacity(n + h_len + 2);
    merged3d.extend_from_slice(&outer3d[..=bridge_idx]);
    merged2d.extend_from_slice(&outer2d[..=bridge_idx]);
    for k in 0..=h_len {
        let hi = (m_idx + k) % h_len;
        merged3d.push(hole3d[hi]);
        merged2d.push(hole2d[hi]);
    }
    merged3d.push(outer3d[bridge_idx]);
    merged2d.push(outer2d[bridge_idx]);
    merged3d.extend_from_slice(&outer3d[bridge_idx + 1..]);
    merged2d.extend_from_slice(&outer2d[bridge_idx + 1..]);

    *outer3d = merged3d;
    *outer2d = merged2d;
    Ok(())
}

fn ear_clip_2d(proj: &[[f64; 2]]) -> KernelResult<Vec<[u32; 3]>> {
    let mut remaining: Vec<usize> = (0..proj.len()).collect();
    let mut indices: Vec<[u32; 3]> = Vec::with_capacity(proj.len().saturating_sub(2));
    let max_iters = proj.len() * proj.len() + 32;
    let mut iter = 0usize;

    while remaining.len() > 3 {
        iter += 1;
        if iter > max_iters {
            return Err(KernelError::DegenerateGeometry {
                context: "SurfaceTessellator::ear_clip_2d(stalled)",
            });
        }
        let count = remaining.len();
        let mut clipped = false;
        for i in 0..count {
            let i_prev = remaining[(i + count - 1) % count];
            let i_curr = remaining[i];
            let i_next = remaining[(i + 1) % count];
            let (a, b, c) = (proj[i_prev], proj[i_curr], proj[i_next]);
            if cross2d(a, b, c) <= PLANAR_EPS {
                continue;
            }
            let contains_other = remaining.iter().any(|&idx| {
                if idx == i_prev || idx == i_curr || idx == i_next {
                    return false;
                }
                let p = proj[idx];
                // Skip duplicate bridge vertices coinciding with triangle corners.
                if dist2_2d(p, a) <= DUPLICATE_POINT_SQ_EPS
                    || dist2_2d(p, b) <= DUPLICATE_POINT_SQ_EPS
                    || dist2_2d(p, c) <= DUPLICATE_POINT_SQ_EPS
                {
                    return false;
                }
                point_in_triangle_2d(p, a, b, c)
            });
            if !contains_other {
                indices.push([i_prev as u32, i_curr as u32, i_next as u32]);
                remaining.remove(i);
                clipped = true;
                break;
            }
        }
        if !clipped {
            let mut removed_collinear = false;
            for i in 0..count {
                let i_prev = remaining[(i + count - 1) % count];
                let i_curr = remaining[i];
                let i_next = remaining[(i + 1) % count];
                if cross2d(proj[i_prev], proj[i_curr], proj[i_next]).abs() <= PLANAR_EPS {
                    remaining.remove(i);
                    removed_collinear = true;
                    break;
                }
            }
            if !removed_collinear {
                return Err(KernelError::DegenerateGeometry {
                    context: "SurfaceTessellator::ear_clip_2d(self-intersecting)",
                });
            }
        }
    }

    if remaining.len() == 3 {
        let (a, b, c) = (remaining[0], remaining[1], remaining[2]);
        if cross2d(proj[a], proj[b], proj[c]).abs() > PLANAR_EPS {
            indices.push([a as u32, b as u32, c as u32]);
        }
    }
    Ok(indices)
}

fn signed_polygon_area_twice(pts: &[[f64; 2]]) -> f64 {
    let n = pts.len();
    (0..n)
        .map(|i| {
            let a = pts[i];
            let b = pts[(i + 1) % n];
            a[0] * b[1] - b[0] * a[1]
        })
        .sum()
}

fn dist2_2d(a: [f64; 2], b: [f64; 2]) -> f64 {
    let dx = a[0] - b[0];
    let dy = a[1] - b[1];
    dx * dx + dy * dy
}

fn cross2d(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

fn point_in_triangle_2d(p: [f64; 2], a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> bool {
    cross2d(a, b, p) >= -PLANAR_EPS
        && cross2d(b, c, p) >= -PLANAR_EPS
        && cross2d(c, a, p) >= -PLANAR_EPS
}

fn point_in_triangle_2d_any_winding(p: [f64; 2], a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> bool {
    let c1 = cross2d(a, b, p);
    let c2 = cross2d(b, c, p);
    let c3 = cross2d(c, a, p);
    let has_neg = c1 < -PLANAR_EPS || c2 < -PLANAR_EPS || c3 < -PLANAR_EPS;
    let has_pos = c1 > PLANAR_EPS || c2 > PLANAR_EPS || c3 > PLANAR_EPS;
    !(has_neg && has_pos)
}
