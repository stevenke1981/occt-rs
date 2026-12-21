//! Reject non-adjacent faces whose positive-weight control hulls cannot be separated.

use std::collections::HashSet;
use std::sync::Arc;

use occt_core::{KernelError, KernelResult, ParamRange, Surface, UvRange};
use occt_geom::BSplineSurface;
use occt_math::{BBox3, Vec3};
use occt_topo::VertexId;

const MAX_DEPTH: u8 = 14;
const MAX_PAIRS: usize = 512;

pub(super) fn validate(
    surfaces: &[BSplineSurface],
    vertices: &[HashSet<VertexId>],
    eps: f64,
) -> KernelResult<()> {
    let faces: Vec<_> = surfaces
        .iter()
        .map(|surface| Piece::new(surface.clone()))
        .collect();
    for (i, a) in faces.iter().enumerate() {
        for (j, b) in faces.iter().enumerate().skip(i + 1) {
            if vertices[i].is_disjoint(&vertices[j]) && !separated(a, b, eps)? {
                return Err(KernelError::InvalidTopology {
                    detail: format!(
                        "could not separate non-adjacent NURBS faces {} and {}",
                        i + 1,
                        j + 1
                    ),
                });
            }
        }
    }
    Ok(())
}

#[derive(Clone)]
struct Piece {
    surface: Arc<BSplineSurface>,
    bounds: BBox3,
    normal: Vec3,
}

impl Piece {
    fn new(surface: BSplineSurface) -> Self {
        let grid = surface.control_grid();
        let mut bounds = BBox3::from_point(grid[0][0]);
        for &point in grid.iter().flatten() {
            bounds.expand_point(point);
        }
        let domain = surface.domain();
        let (du, dv) = surface.d1(domain.u.lerp(0.5), domain.v.lerp(0.5));
        let normal = du.cross(dv);
        let len = normal.norm();
        let normal = if len.is_finite() && len > 0.0 {
            normal / len
        } else {
            Vec3::ZERO
        };
        Self {
            surface: Arc::new(surface),
            bounds,
            normal,
        }
    }

    fn split(&self, along_u: bool) -> KernelResult<[Self; 2]> {
        let UvRange { u, v } = self.surface.domain();
        let range = if along_u { u } else { v };
        let mid = range.lerp(0.5);
        let domain = |start, end| {
            let range = ParamRange { start, end };
            if along_u {
                UvRange::new(range, v)
            } else {
                UvRange::new(u, range)
            }
        };
        Ok([
            Self::new(self.surface.trim_rectangle(domain(range.start, mid))?),
            Self::new(self.surface.trim_rectangle(domain(mid, range.end))?),
        ])
    }
}

fn disjoint(a: &Piece, b: &Piece, tolerance: f64) -> bool {
    let coordinates = [a.bounds.min, a.bounds.max, b.bounds.min, b.bounds.max];
    let scale = coordinates
        .into_iter()
        .flat_map(|p| p.to_array())
        .fold(0.0_f64, |acc, v| acc.max(v.abs()));
    let margin = tolerance + 128.0 * f64::EPSILON * scale;
    if !a.bounds.overlaps(&b.bounds, margin) {
        return true;
    }
    let origin = a.bounds.min;
    [a.normal, b.normal].into_iter().any(|normal| {
        let extent = |piece: &Piece| {
            piece
                .surface
                .control_grid()
                .iter()
                .flatten()
                .map(|&p| (p - origin).dot(normal))
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(min, max), p| {
                    (min.min(p), max.max(p))
                })
        };
        let (a_min, a_max) = extent(a);
        let (b_min, b_max) = extent(b);
        a_min > b_max + margin || b_min > a_max + margin
    })
}

fn separated(a: &Piece, b: &Piece, eps: f64) -> KernelResult<bool> {
    if disjoint(a, b, eps) {
        return Ok(true);
    }
    let mut pending = vec![(a.clone(), b.clone(), 0)];
    let mut processed = 0;
    while let Some((a, b, depth)) = pending.pop() {
        if disjoint(&a, &b, eps) {
            continue;
        }
        if depth == MAX_DEPTH || processed == MAX_PAIRS {
            return Ok(false);
        }
        processed += 1;
        let along_u = depth % 4 < 2;
        if depth % 2 == 0 {
            for piece in a.split(along_u)? {
                pending.push((piece, b.clone(), depth + 1));
            }
        } else {
            for piece in b.split(along_u)? {
                pending.push((a.clone(), piece, depth + 1));
            }
        }
    }
    Ok(true)
}
