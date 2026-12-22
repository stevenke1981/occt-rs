//! Tight bounding boxes from exact edge curves and surface extrema.

use occt_core::{KernelResult, Surface, TessellationParams};
use occt_math::{BBox3, Point3};
use occt_topo::BRepStore;

use super::facemesh::{body_faces, mesh_face};
use super::load::unsupported;
use super::region::minimize;
use super::section::surface_parameters;
use super::{Body, ShapeSet};

fn coordinate(p: Point3, axis: usize) -> f64 {
    [p.x, p.y, p.z][axis]
}

/// Climbs from `uv` to a local extremum of one coordinate on the surface.
fn climb(surface: &dyn Surface, mut uv: (f64, f64), axis: usize, sign: f64) -> Option<Point3> {
    let domain = surface.domain();
    let value = |u, v| sign * coordinate(surface.point(u, v), axis);
    let clamp = |(u, v): (f64, f64)| {
        (
            if surface.is_u_periodic() {
                u
            } else {
                u.clamp(domain.u.start, domain.u.end)
            },
            if surface.is_v_periodic() {
                v
            } else {
                v.clamp(domain.v.start, domain.v.end)
            },
        )
    };
    let mut best = value(uv.0, uv.1);
    let mut step = 0.1;
    for _ in 0..200 {
        let (du, dv) = surface.d1(uv.0, uv.1);
        let g = [du, dv].map(|d| sign * [d.x, d.y, d.z][axis]);
        let norm = g[0].hypot(g[1]);
        if norm.is_nan() || norm <= 1e-10 || step < 1e-10 {
            break;
        }
        let next = clamp((uv.0 + step * g[0] / norm, uv.1 + step * g[1] / norm));
        let trial = value(next.0, next.1);
        if trial > best {
            (uv, best) = (next, trial);
            step *= 1.6;
        } else {
            step *= 0.4;
        }
    }
    let p = surface.point(uv.0, uv.1);
    p.is_finite().then_some(p)
}

/// Bounding box of one body.
pub fn body_bbox(store: &mut BRepStore, body: Body) -> KernelResult<BBox3> {
    let mut points = Vec::new();
    let faces = body_faces(store, body)?;
    for &face in &faces {
        let data = store.face(face.id)?;
        let surface = data.surface.clone();
        let wires: Vec<_> = std::iter::once(data.outer_wire)
            .chain(data.inner_wires.iter().copied())
            .collect();
        for wire in wires {
            for oriented in &store.wire(wire)?.edges {
                let edge = store.edge(oriented.id)?;
                points.push(store.vertex(edge.start)?.point);
                points.push(store.vertex(edge.end)?.point);
                let Some(curve) = edge.curve.as_ref().filter(|_| !edge.is_degenerated) else {
                    continue;
                };
                let (a, b) = (edge.range.start, edge.range.end);
                let at = |i: usize| a + (b - a) * i as f64 / 128.0;
                let samples: Vec<Point3> = (0..=128).map(|i| curve.point(at(i))).collect();
                for axis in 0..3 {
                    for sign in [1.0, -1.0] {
                        let f = |i: &usize| sign * coordinate(samples[*i], axis);
                        let Some(i) = (0..=128).max_by(|x, y| f(x).total_cmp(&f(y))) else {
                            continue;
                        };
                        let t = minimize(at(i.saturating_sub(1)), at((i + 1).min(128)), |t| {
                            -sign * coordinate(curve.point(t), axis)
                        });
                        points.push(samples[i]);
                        points.push(curve.point(t));
                    }
                }
            }
        }
        // Planes reach their extremes on their boundary.
        if matches!(
            surface.descriptor(),
            Some(occt_core::SurfaceDescriptor::Plane { .. })
        ) {
            continue;
        }
        let params = TessellationParams {
            angular_deflection: 0.15,
            linear_deflection: 0.01,
            ..TessellationParams::default()
        };
        let mesh = mesh_face(store, face, params)?;
        for axis in 0..3 {
            for sign in [1.0, -1.0] {
                let Some(&top) = mesh.positions.iter().max_by(|a, b| {
                    (sign * coordinate(**a, axis)).total_cmp(&(sign * coordinate(**b, axis)))
                }) else {
                    continue;
                };
                points.push(top);
                if let Some(uv) = surface_parameters(surface.as_ref(), top) {
                    if let Some(p) = climb(surface.as_ref(), uv, axis, sign) {
                        // The climb may leave the face; a genuine interior
                        // extremum stays within the mesh sagitta of the seed.
                        if (coordinate(p, axis) - coordinate(top, axis)) * sign <= 0.05 {
                            points.push(p);
                        }
                    }
                }
            }
        }
    }
    let Some(&first) = points.first() else {
        return Err(unsupported("a body without geometry has no bounding box"));
    };
    let mut bbox = BBox3::from_point(first);
    for p in points {
        bbox.expand_point(p);
    }
    Ok(bbox)
}

/// Bounding box of every part together.
pub fn set_bbox(set: &mut ShapeSet) -> KernelResult<BBox3> {
    let mut total: Option<BBox3> = None;
    for index in 0..set.parts.len() {
        let b = body_bbox(&mut set.store, set.parts[index].body)?;
        match &mut total {
            Some(t) => {
                t.expand_point(b.min);
                t.expand_point(b.max);
            }
            None => total = Some(b),
        }
    }
    total.ok_or_else(|| unsupported("an empty shape set has no bounding box"))
}
