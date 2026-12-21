//! Solid construction from nondegenerate NURBS faces with rectangular UV boundaries.

use std::{
    collections::{HashMap, HashSet},
    sync::Arc,
};

use occt_core::{Curve3d, KernelError, KernelResult, NurbsCurveData, Surface};
use occt_geom::{BSplineCurve3d, BSplineSurface};
use occt_math::{Point3, Tolerance};
use occt_topo::{
    BRepStore, Edge, EdgeId, Face, FaceId, Orientation, Oriented, Shell, Solid, SolidId, VertexId,
    Wire, sew_faces, validate_solid, validate_solid_geometry,
};

mod separation;

fn invalid(detail: &str) -> KernelError {
    KernelError::InvalidTopology {
        detail: detail.into(),
    }
}

/// Sews a single closed shell from clamped, nonperiodic splines. Each face uses its entire
/// rectangular domain. Adjacent edge curves must have matching normalized spline data
/// (including degree, knots and proportional weights), up to reversal and numerical tolerance.
///
/// Input faces must be regular and meet only at shared boundaries. The checks verify oriented
/// manifold topology, seam geometry, and separation of faces without a common vertex.
/// Self-intersections within a face and extra intersections between neighboring faces are
/// outside the geometric checks. The volume estimate uses Gauss quadrature per span.
pub fn sew_nurbs_solid(
    surfaces: &[BSplineSurface],
    tol: Tolerance,
) -> KernelResult<(BRepStore, SolidId, f64)> {
    let eps = tol.confusion;
    if surfaces.len() < 4 || !eps.is_finite() || eps < 1e-9 {
        return Err(invalid(
            "a spline solid requires at least four faces and a finite tolerance >= 1e-9",
        ));
    }
    let mut store = BRepStore::new();
    let origin = surfaces[0].control_grid()[0][0];
    let mut faces = Vec::with_capacity(surfaces.len());
    let mut boundaries = Vec::with_capacity(surfaces.len());
    let mut volumes = Vec::with_capacity(surfaces.len());
    for surface in surfaces {
        let surface = surface.trim_rectangle(surface.domain())?;
        volumes.push(volume(&surface, origin)?);
        let (face, curves) = add_face(&mut store, surface, eps)?;
        faces.push(face);
        boundaries.push(curves);
    }
    let sewn = sew_faces(&mut store, &faces, tol)?;
    if !sewn.is_closed_manifold {
        return Err(invalid("spline faces do not form a closed manifold shell"));
    }
    let shell = store.shell(sewn.shell)?;
    let orientations = validate_shell(&store, &shell.faces, &boundaries, surfaces, eps)?;
    let signed = volumes
        .into_iter()
        .zip(&orientations)
        .map(|(v, o)| if o.is_forward() { v } else { -v })
        .sum::<f64>();
    if !signed.is_finite() || signed.abs() <= eps.powi(3) {
        return Err(invalid(
            "spline shell has zero or unresolved enclosed volume",
        ));
    }
    let faces = shell
        .faces
        .iter()
        .zip(orientations)
        .map(|(face, o)| Oriented::new(face.id, if signed > 0.0 { o } else { o.flip() }))
        .collect();
    let shell = store.add_shell(Shell::new(faces, true));
    let solid = store.add_solid(Solid::new(shell, Vec::new()));
    if !validate_solid(&store, solid)?.is_closed_manifold {
        return Err(invalid("spline shell is not a consistently oriented solid"));
    }
    validate_solid_geometry(&store, solid, tol)?;
    Ok((store, solid, signed.abs()))
}

fn add_face(
    store: &mut BRepStore,
    surface: BSplineSurface,
    eps: f64,
) -> KernelResult<(FaceId, [NurbsCurveData; 4])> {
    let domain = surface.domain();
    let [u, v, r, s] = [domain.u.start, domain.v.start, domain.u.end, domain.v.end];
    let curves = [
        normalized(surface.iso_v(v)?, false)?,
        normalized(surface.iso_u(r)?, false)?,
        normalized(surface.iso_v(s)?, true)?,
        normalized(surface.iso_u(u)?, true)?,
    ];
    let data = curves.each_ref().map(|c| NurbsCurveData {
        degree: c.degree(),
        knots: c.knots().to_vec(),
        control_points: c.control_points().to_vec(),
        weights: c.weights().to_vec(),
    });
    let vertices =
        [[u, v], [r, v], [r, s], [u, s]].map(|[u, v]| store.add_vertex(surface.point(u, v), eps));
    let edges = curves
        .into_iter()
        .enumerate()
        .map(|(i, curve)| {
            Oriented::forward(store.add_edge(Edge {
                start: vertices[i],
                end: vertices[(i + 1) % 4],
                range: curve.domain(),
                curve: Some(Arc::new(curve)),
                tolerance: eps,
                is_degenerated: false,
            }))
        })
        .collect();
    let outer_wire = store.add_wire(Wire::new(edges, true));
    let face = store.add_face(Face {
        surface: Arc::new(surface),
        outer_wire,
        inner_wires: Vec::new(),
        orientation: Orientation::Forward,
        tolerance: eps,
    });
    Ok((face, data))
}

fn normalized(curve: BSplineCurve3d, reversed: bool) -> KernelResult<BSplineCurve3d> {
    let domain = curve.domain();
    let mut knots: Vec<_> = curve
        .knots()
        .iter()
        .map(|&k| (k - domain.start) / domain.length())
        .collect();
    let mut poles = curve.control_points().to_vec();
    let mut weights = curve.weights().to_vec();
    if reversed {
        knots.reverse();
        knots.iter_mut().for_each(|k| *k = 1.0 - *k);
        poles.reverse();
        weights.reverse();
    }
    BSplineCurve3d::new(curve.degree(), knots, poles, weights)
}

fn compatible(a: &NurbsCurveData, b: &NurbsCurveData, reverse: bool, eps: f64) -> bool {
    let np = a.control_points.len();
    let nk = a.knots.len();
    if a.degree != b.degree || np != b.control_points.len() || nk != b.knots.len() {
        return false;
    }
    let roundoff = 8.0 * f64::EPSILON;
    (0..nk).all(|i| {
        let k = if reverse {
            1.0 - b.knots[nk - 1 - i]
        } else {
            b.knots[i]
        };
        (a.knots[i] - k).abs() <= roundoff
    }) && (0..np).all(|i| {
        let (j, first) = if reverse {
            (np - 1 - i, np - 1)
        } else {
            (i, 0)
        };
        let p = a.control_points[i];
        let q = b.control_points[j];
        let w = a.weights[i] / a.weights[0];
        let z = b.weights[j] / b.weights[first];
        p.distance(q) <= eps && (w - z).abs() <= roundoff * w.max(z)
    })
}

fn validate_shell(
    store: &BRepStore,
    faces: &[Oriented<Face>],
    boundary: &[[NurbsCurveData; 4]],
    surfaces: &[BSplineSurface],
    eps: f64,
) -> KernelResult<Vec<Orientation>> {
    let mut uses: HashMap<EdgeId, Vec<(usize, usize, Orientation)>> = HashMap::new();
    let mut corners: HashMap<VertexId, Vec<(EdgeId, EdgeId)>> = HashMap::new();
    let mut vertices = vec![HashSet::new(); faces.len()];
    for (i, of) in faces.iter().enumerate() {
        let face = store.face(of.id)?;
        let wire = store.wire(face.outer_wire)?;
        for (j, edge) in wire.edges.iter().enumerate() {
            let topology = store.edge(edge.id)?;
            if topology.start == topology.end {
                return Err(invalid("a rectangular spline boundary collapsed"));
            }
            uses.entry(edge.id)
                .or_default()
                .push((i, j, edge.orientation));
            let previous = wire.edges[(j + wire.edges.len() - 1) % wire.edges.len()].id;
            let vertex = topology.oriented_start(edge.orientation);
            vertices[i].insert(vertex);
            corners.entry(vertex).or_default().push((previous, edge.id));
        }
    }
    let mut adjacency = vec![Vec::new(); faces.len()];
    for group in uses.values() {
        let &[(a, aj, ao), (b, bj, bo)] = group.as_slice() else {
            return Err(invalid("each spline seam requires two uses"));
        };
        if a == b || !compatible(&boundary[a][aj], &boundary[b][bj], ao != bo, eps) {
            return Err(invalid(
                "paired spline seam does not match in knots, control points and weights",
            ));
        }
        let relative = ao.compose(bo).flip();
        adjacency[a].push((b, relative));
        adjacency[b].push((a, relative));
    }
    for link in corners.values() {
        validate_vertex_link(link)?;
    }
    separation::validate(surfaces, &vertices, eps)?;
    let mut orientation = vec![None; faces.len()];
    orientation[0] = Some(Orientation::Forward);
    let mut pending = vec![(0, Orientation::Forward)];
    while let Some((a, facing)) = pending.pop() {
        for &(b, relative) in &adjacency[a] {
            let required = facing.compose(relative);
            match orientation[b] {
                None => {
                    orientation[b] = Some(required);
                    pending.push((b, required));
                }
                Some(found) if found != required => {
                    return Err(invalid("spline shell is not orientable"));
                }
                Some(_) => {}
            }
        }
    }
    orientation
        .into_iter()
        .collect::<Option<_>>()
        .ok_or_else(|| invalid("spline shell is disconnected"))
}

// Opposite edge uses give each edge in the link degree two. Connectivity therefore rejects
// pinched vertices whose incident faces form two or more disjoint rings.
fn validate_vertex_link(corners: &[(EdgeId, EdgeId)]) -> KernelResult<()> {
    let mut adjacency = HashMap::<EdgeId, Vec<EdgeId>>::new();
    for &(a, b) in corners {
        adjacency.entry(a).or_default().push(b);
        adjacency.entry(b).or_default().push(a);
    }
    let mut visited = HashSet::new();
    let mut pending = vec![corners[0].0];
    while let Some(edge) = pending.pop() {
        if visited.insert(edge) {
            pending.extend(adjacency[&edge].iter().copied());
        }
    }
    if visited.len() != adjacency.len() {
        return Err(invalid("spline shell contains a pinched vertex"));
    }
    Ok(())
}

const GAUSS: [(f64, f64); 5] = [
    (-0.906_179_845_938_664, 0.236_926_885_056_189),
    (-0.538_469_310_105_683, 0.478_628_670_499_366),
    (0.0, 0.568_888_888_888_889),
    (0.538_469_310_105_683, 0.478_628_670_499_366),
    (0.906_179_845_938_664, 0.236_926_885_056_189),
];

fn quadrature(knots: &[f64]) -> Vec<(f64, f64)> {
    knots
        .windows(2)
        .filter(|k| k[0] < k[1])
        .flat_map(|k| {
            let mid = k[0].midpoint(k[1]);
            let half = (k[1] - k[0]) * 0.5;
            GAUSS.map(|(t, w)| (mid + t * half, w * half))
        })
        .collect()
}

fn volume(surface: &BSplineSurface, origin: Point3) -> KernelResult<f64> {
    let u = quadrature(surface.knots_u());
    let v = quadrature(surface.knots_v());
    let mut volume = 0.0;
    for &(u, wu) in &u {
        for &(v, wv) in &v {
            let (du, dv) = surface.d1(u, v);
            let normal = du.cross(dv);
            if !normal.is_finite() || normal.norm() == 0.0 {
                return Err(invalid("spline surface has a singular sampled normal"));
            }
            volume += (surface.point(u, v) - origin).dot(normal) * wu * wv;
        }
    }
    Ok(volume / 3.0)
}
