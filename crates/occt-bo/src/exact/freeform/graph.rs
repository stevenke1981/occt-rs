//! Recognition and reconstruction of a six-face spline height field.
use super::limit;
use crate::exact::blind::linear_edge;
use occt_core::{
    Curve3d, CurveDescriptor, KernelResult, NurbsSurfaceData, ParamRange, Surface,
    SurfaceDescriptor, UvRange,
};
use occt_geom::{BSplineCurve3d, BSplineSurface, Plane};
use occt_math::{Ax3, Dir3, Point3};
use occt_topo::{
    BRepStore, Edge, Face, FaceId, Orientation, Oriented, Shell, Solid, SolidId, Wire,
};
use std::{collections::HashSet, sync::Arc};

const RINGS: [[usize; 4]; 6] = [
    [4, 5, 6, 7],
    [0, 3, 2, 1],
    [0, 1, 5, 4],
    [1, 2, 6, 5],
    [2, 3, 7, 6],
    [3, 0, 4, 7],
];

pub(super) struct HeightField {
    pub roof: BSplineSurface,
    pub min: [f64; 2],
    pub max: [f64; 2],
    pub floor: f64,
    pub low: f64,
    pub high: f64,
}

impl HeightField {
    pub fn read(store: &BRepStore, solid: SolidId, eps: f64) -> KernelResult<Option<Self>> {
        let faces = &store.shell(store.solid(solid)?.outer_shell)?.faces;
        if faces.len() != 6 || !store.solid(solid)?.inner_shells.is_empty() {
            return Ok(None);
        }
        if faces.iter().all(|of| {
            store
                .face(of.id)
                .is_ok_and(|f| f.surface.descriptor().is_some())
        }) {
            return Ok(None);
        }
        let vertices = store.solid_vertices(solid)?;
        if vertices.len() != 8 || store.solid_edges(solid)?.len() != 12 {
            return Ok(None);
        }
        let floor = vertices.iter().try_fold(f64::INFINITY, |low, &v| {
            Ok::<_, occt_core::KernelError>(low.min(store.vertex(v)?.point.z))
        })?;
        let mut has_spline = false;
        for of in faces {
            let face = store.face(of.id)?;
            let Some(data) = face.surface.nurbs_surface_data() else {
                continue;
            };
            has_spline = true;
            let Some(roof) = clamped_polynomial(data) else {
                continue;
            };
            let (low, high) = elevations(&roof);
            if low <= floor + eps || !low.is_finite() || !high.is_finite() {
                continue;
            }
            let pts = corners(&roof, floor);
            let min = [pts[4].x, pts[4].y];
            let max = [pts[6].x, pts[6].y];
            if !affine_xy(&roof, min, max, eps) {
                continue;
            }
            if matches_shell(store, faces, of.id, &roof, &pts, eps)? {
                return Ok(Some(Self {
                    roof,
                    min,
                    max,
                    floor,
                    low,
                    high,
                }));
            }
        }
        if has_spline {
            return Err(limit(
                "expected one untrimmed, nonrational, rectangular +Z spline roof over a flat base with four vertical planar walls",
            ));
        }
        Ok(None)
    }
}

fn clamped_polynomial(data: NurbsSurfaceData) -> Option<BSplineSurface> {
    if data.control_grid.len() > 64 || data.control_grid.iter().any(|row| row.len() > 64) {
        return None;
    }
    let surface = BSplineSurface::new(
        data.degree_u,
        data.degree_v,
        data.knots_u,
        data.knots_v,
        data.control_grid,
        data.weights,
    )
    .ok()?;
    let weight = surface.weights()[0][0];
    if surface.weights().iter().flatten().any(|&w| w != weight) {
        return None;
    }
    surface.trim_rectangle(surface.domain()).ok()
}

fn elevations(roof: &BSplineSurface) -> (f64, f64) {
    roof.control_grid()
        .iter()
        .flatten()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
            (lo.min(p.z), hi.max(p.z))
        })
}

fn corners(roof: &BSplineSurface, floor: f64) -> [Point3; 8] {
    let uv = roof.domain();
    let top = [
        roof.point(uv.u.start, uv.v.start),
        roof.point(uv.u.end, uv.v.start),
        roof.point(uv.u.end, uv.v.end),
        roof.point(uv.u.start, uv.v.end),
    ];
    std::array::from_fn(|i| {
        let p = top[i % 4];
        if i < 4 {
            Point3::new(p.x, p.y, floor)
        } else {
            p
        }
    })
}

fn affine_xy(roof: &BSplineSurface, min: [f64; 2], max: [f64; 2], eps: f64) -> bool {
    let domain = roof.domain();
    let expected = |knots: &[f64], degree: usize, domain: ParamRange, axis: usize| {
        knots[1..knots.len() - 1]
            .windows(degree)
            .map(|span| {
                let t = span
                    .iter()
                    .map(|k| (k - domain.start) / domain.length())
                    .sum::<f64>()
                    / degree as f64;
                min[axis] + (max[axis] - min[axis]) * t
            })
            .collect::<Vec<_>>()
    };
    let v = expected(roof.knots_v(), roof.degree_v(), domain.v, 1);
    (0..2).all(|i| max[i] - min[i] > eps)
        && roof
            .control_grid()
            .iter()
            .zip(expected(roof.knots_u(), roof.degree_u(), domain.u, 0))
            .all(|(row, x)| {
                row.iter().zip(&v).all(|(p, &y)| {
                    p.is_finite() && (p.x - x).abs() <= eps && (p.y - y).abs() <= eps
                })
            })
}

fn curves(roof: &BSplineSurface) -> KernelResult<[BSplineCurve3d; 4]> {
    let uv = roof.domain();
    Ok([
        roof.iso_v(uv.v.start)?,
        roof.iso_u(uv.u.end)?,
        roof.iso_v(uv.v.end)?,
        roof.iso_u(uv.u.start)?,
    ])
}

fn matches_shell(
    store: &BRepStore,
    faces: &[Oriented<Face>],
    roof_id: FaceId,
    roof: &BSplineSurface,
    points: &[Point3; 8],
    eps: f64,
) -> KernelResult<bool> {
    let seam = curves(roof)?;
    let mut seen = HashSet::new();
    for of in faces {
        let face = store.face(of.id)?;
        let wire = store.wire(face.outer_wire)?;
        if !face.inner_wires.is_empty() || !wire.is_closed || wire.edges.len() != 4 {
            return Ok(false);
        }
        let mut ring = [0; 4];
        for (corner, oe) in ring.iter_mut().zip(&wire.edges) {
            let edge = store.edge(oe.id)?;
            let p = store.vertex(edge.oriented_start(oe.orientation))?.point;
            let Some(i) = points.iter().position(|q| p.distance(*q) <= eps) else {
                return Ok(false);
            };
            *corner = i;
        }
        let Some(which) = RINGS
            .iter()
            .position(|expected| same_cycle(&ring, expected))
        else {
            return Ok(false);
        };
        if !seen.insert(which) || (which == 0) != (of.id == roof_id) {
            return Ok(false);
        }
        let face_seams = if which != 0 {
            let axis = [0, 2, 1, 0, 1, 0][which];
            let point = points[ring[0]];
            if let Some(SurfaceDescriptor::Plane { frame }) = face.surface.descriptor() {
                if !in_plane(frame, point, axis, eps) {
                    return Ok(false);
                }
                None
            } else {
                let Some(support) = face
                    .surface
                    .nurbs_surface_data()
                    .and_then(clamped_polynomial)
                else {
                    return Ok(false);
                };
                if !planar_strip(&support, point, axis, eps) {
                    return Ok(false);
                }
                Some(curves(&support)?)
            }
        } else {
            None
        };
        for (i, oe) in wire.edges.iter().enumerate() {
            let edge = store.edge(oe.id)?;
            let (p, q) = if oe.orientation.is_forward() {
                (ring[i], ring[(i + 1) % 4])
            } else {
                (ring[(i + 1) % 4], ring[i])
            };
            let spline = (p >= 4 && q >= 4).then(|| {
                let j = if (p + 1 - 4) % 4 + 4 == q {
                    p - 4
                } else {
                    q - 4
                };
                &seam[j]
            });
            if !matches_edge(edge, points[p], points[q], spline, eps) {
                return Ok(false);
            }
            if let Some(seams) = &face_seams {
                let matching = seams.iter().any(|c| {
                    let bounds = c.domain();
                    let a = c.point(bounds.start);
                    let b = c.point(bounds.end);
                    (a.distance(points[p]) <= eps && b.distance(points[q]) <= eps
                        || b.distance(points[p]) <= eps && a.distance(points[q]) <= eps)
                        && matches_edge(edge, points[p], points[q], Some(c), eps)
                });
                if !matching {
                    return Ok(false);
                }
            }
        }
    }
    Ok(true)
}

fn same_cycle(a: &[usize; 4], b: &[usize; 4]) -> bool {
    (0..4).any(|shift| {
        (0..4).all(|i| a[i] == b[(shift + i) % 4]) || (0..4).all(|i| a[i] == b[(shift + 4 - i) % 4])
    })
}

fn in_plane(frame: Ax3, point: Point3, axis: usize, eps: f64) -> bool {
    let normal = frame.z_dir.as_vec().to_array();
    (normal[axis].abs() - 1.).abs() <= 1e-12
        && normal[(axis + 1) % 3].abs() <= 1e-12
        && normal[(axis + 2) % 3].abs() <= 1e-12
        && (frame.origin.to_array()[axis] - point.to_array()[axis]).abs() <= eps
}

// A ruled polynomial strip has a one-to-one planar map when its coordinate
// along the rail is independent of V and monotone in U, and every V segment
// travels strictly in the same transverse direction. This excludes folded
// planar splines, even when their poles happen to share the support plane.
fn planar_strip(surface: &BSplineSurface, anchor: Point3, axis: usize, eps: f64) -> bool {
    let grid = surface.control_grid();
    if surface.degree_v() != 1
        || grid[0].len() != 2
        || !grid
            .iter()
            .flatten()
            .all(|p| (p.to_array()[axis] - anchor.to_array()[axis]).abs() <= eps)
    {
        return false;
    }
    [(axis + 1) % 3, (axis + 2) % 3].into_iter().any(|rail| {
        let transverse = 3 - axis - rail;
        let measure = |p: Point3, i| p.to_array()[i];
        let dir = (measure(grid[1][0], rail) - measure(grid[0][0], rail)).signum();
        let across = (measure(grid[0][1], transverse) - measure(grid[0][0], transverse)).signum();
        grid.iter().all(|row| {
            measure(row[0], rail) == measure(row[1], rail)
                && across * (measure(row[1], transverse) - measure(row[0], transverse)) > eps
        }) && grid
            .windows(2)
            .all(|pair| dir * (measure(pair[1][0], rail) - measure(pair[0][0], rail)) > eps)
    })
}

fn on_line(poles: &[Point3], start: Point3, end: Point3, eps: f64) -> bool {
    let delta = end - start;
    let length = delta.norm();
    let direction = delta / length;
    let mut previous = 0.0;
    poles.iter().all(|&p| {
        let t = (p - start).dot(direction);
        let matches =
            t >= previous - eps && t <= length + eps && (start + direction * t).distance(p) <= eps;
        previous = t;
        matches
    })
}

fn matches_edge(
    edge: &Edge,
    start: Point3,
    end: Point3,
    spline: Option<&BSplineCurve3d>,
    eps: f64,
) -> bool {
    let Some(curve) = &edge.curve else {
        return false;
    };
    if edge.is_degenerated || edge.range.length() <= 0. || start.distance(end) <= eps {
        return false;
    }
    if curve.point(edge.range.start).distance(start) > eps
        || curve.point(edge.range.end).distance(end) > eps
    {
        return false;
    }
    if let Some(expected) = spline {
        let native = expected.domain();
        let reverse = expected.point(native.start).distance(start) > eps;
        if let Some(data) = curve.nurbs_curve_data() {
            let knots = expected.knots();
            let control = expected.control_points();
            let same_spline = data.degree == expected.degree()
                && data.weights.iter().all(|&w| w == data.weights[0])
                && data.knots.len() == knots.len()
                && data.control_points.len() == control.len()
                && data.knots.iter().enumerate().all(|(i, k)| {
                    let t = (k - edge.range.start) / edge.range.length();
                    let s = if reverse {
                        (native.end - knots[knots.len() - 1 - i]) / native.length()
                    } else {
                        (knots[i] - native.start) / native.length()
                    };
                    (t - s).abs() <= 1e-12
                })
                && data.control_points.iter().enumerate().all(|(i, p)| {
                    p.distance(control[if reverse { control.len() - 1 - i } else { i }]) <= eps
                });
            if same_spline {
                return true;
            }
        }
        let (lo, hi) = if reverse { (end, start) } else { (start, end) };
        if !on_line(expected.control_points(), lo, hi, eps) {
            return false;
        }
    }
    matches!(curve.descriptor(), Some(CurveDescriptor::Line { .. }))
        || curve
            .nurbs_curve_data()
            .is_some_and(|data| on_line(&data.control_points, start, end, eps))
}

pub(super) fn build(
    store: &mut BRepStore,
    roof: BSplineSurface,
    floor: f64,
    eps: f64,
) -> KernelResult<SolidId> {
    let pts = corners(&roof, floor);
    let (_, high) = elevations(&roof);
    let seam = curves(&roof)?;
    let vertices = pts.map(|p| store.add_vertex(p, eps));
    let mut bottom = Vec::new();
    let mut top = Vec::new();
    let mut risers = Vec::new();
    for (i, curve) in seam.into_iter().enumerate() {
        let j = (i + 1) % 4;
        bottom.push(linear_edge(store, vertices[i], vertices[j], eps)?);
        risers.push(linear_edge(store, vertices[i], vertices[i + 4], eps)?);
        let (from, to) = if i < 2 { (i, j) } else { (j, i) };
        let range = curve.domain();
        let edge = store.add_edge(Edge {
            start: vertices[from + 4],
            end: vertices[to + 4],
            curve: Some(Arc::new(curve)),
            range,
            tolerance: eps,
            is_degenerated: false,
        });
        top.push(Oriented::new(
            edge,
            if i < 2 {
                Orientation::Forward
            } else {
                Orientation::Reversed
            },
        ));
    }
    let top_wire = store.add_wire(Wire::new(top.clone(), true));
    let lid = store.add_face(Face {
        surface: Arc::new(roof),
        outer_wire: top_wire,
        inner_wires: Vec::new(),
        orientation: Orientation::Forward,
        tolerance: eps,
    });
    let width = pts[1].x - pts[0].x;
    let depth = pts[3].y - pts[0].y;
    let mut faces = vec![Oriented::forward(lid)];
    let base = plane(pts[0], Dir3::NEG_Z, Dir3::Y, depth, width)?;
    let bottom_ring = bottom
        .iter()
        .rev()
        .map(|&edge| Oriented::reversed(edge))
        .collect();
    faces.push(planar_face(store, base, bottom_ring, eps));
    let sides = [
        (Dir3::NEG_Y, Dir3::X, width),
        (Dir3::X, Dir3::Y, depth),
        (Dir3::Y, Dir3::NEG_X, width),
        (Dir3::NEG_X, Dir3::NEG_Y, depth),
    ];
    for (i, (normal, tangent, length)) in sides.into_iter().enumerate() {
        let j = (i + 1) % 4;
        let surface = plane(pts[i], normal, tangent, length, high - floor)?;
        faces.push(planar_face(
            store,
            surface,
            vec![
                Oriented::forward(bottom[i]),
                Oriented::forward(risers[j]),
                top[i].flipped(),
                Oriented::reversed(risers[i]),
            ],
            eps,
        ));
    }
    let shell = store.add_shell(Shell::new(faces, true));
    Ok(store.add_solid(Solid::new(shell, Vec::new())))
}

fn plane(origin: Point3, normal: Dir3, tangent: Dir3, u: f64, v: f64) -> KernelResult<Plane> {
    let frame = Ax3::try_from_origin_z_x(origin, normal, tangent)
        .ok_or_else(|| limit("invalid cap frame"))?;
    Ok(Plane::new(
        frame,
        UvRange::new(ParamRange::try_new(0., u)?, ParamRange::try_new(0., v)?),
    ))
}

fn planar_face(
    store: &mut BRepStore,
    surface: Plane,
    ring: Vec<Oriented<occt_topo::Edge>>,
    eps: f64,
) -> Oriented<Face> {
    let outer_wire = store.add_wire(Wire::new(ring, true));
    Oriented::forward(store.add_face(Face {
        surface: Arc::new(surface),
        outer_wire,
        inner_wires: Vec::new(),
        orientation: Orientation::Forward,
        tolerance: eps,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn planar_support_rejects_folds_along_and_across_the_rail() {
        let strip = |xs: [f64; 4], tops: [f64; 4]| {
            BSplineSurface::new(
                3,
                1,
                vec![0., 0., 0., 0., 1., 1., 1., 1.],
                vec![0., 0., 1., 1.],
                xs.into_iter()
                    .zip(tops)
                    .map(|(x, z)| vec![Point3::new(x, 0., 0.), Point3::new(x, 0., z)])
                    .collect(),
                vec![vec![1.; 2]; 4],
            )
        };
        let good = strip([0., 1., 2., 3.], [1., 2., 1., 2.]).expect("monotone strip");
        let folded_u = strip([0., 4., -1., 3.], [1.; 4]).expect("folded U strip");
        let folded_v = strip([0., 1., 2., 3.], [1., -2., -2., 1.]).expect("folded V strip");
        assert!(planar_strip(&good, Point3::ORIGIN, 1, 1e-7));
        assert!(!planar_strip(&folded_u, Point3::ORIGIN, 1, 1e-7));
        assert!(!planar_strip(&folded_v, Point3::ORIGIN, 1, 1e-7));
    }
}
