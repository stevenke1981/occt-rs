//! B-Rep export as type 186 manifold solids or type 144 trimmed surfaces.

use std::collections::HashMap;

use occt_core::{KernelResult, NurbsSurfaceData, SurfaceDescriptor};
use occt_math::Point3;
use occt_topo::{
    BRepStore, Edge, EdgeId, Face, Orientation, Oriented, ShellId, SolidId, VertexId, WireId,
};

use super::topology::{PCurve, clockwise_loops, parameter_lines};
use super::write::{CHILD, Curve, PARAMETRIC, Patch, ROOT, Records, outward, unsupported};

/// How [`write_iges_shapes`] describes faces.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IgesWriteMode {
    /// Independent type 144 trimmed surfaces (Open CASCADE BRep mode 0).
    TrimmedSurfaces,
    /// Type 186 manifold solids and type 514 shells (Open CASCADE BRep mode 1).
    BrepSolid,
}

/// One face ready for writing: loops run counterclockwise about the IGES normal.
struct Plan {
    patch: Patch,
    /// The outward normal of the face is the IGES surface normal.
    agrees: bool,
    loops: Vec<Vec<(EdgeId, bool)>>,
    samples: Vec<Point3>,
    /// Parameter curves in IGES units, where they are exact lines.
    pcurves: Option<Vec<Vec<ParameterCurve>>>,
}

/// A piece of a loop in the parameter plane, in traversal order.
struct ParameterCurve {
    /// Position in the loop's edge list.
    edge: usize,
    pole: bool,
    curve: Curve,
}

/// Parameter curves help readers choose the right side of a loop on surfaces
/// that close on themselves.
fn pcurves(
    store: &BRepStore,
    face: &Face,
    patch: &Patch,
    loops: &[Vec<(EdgeId, bool)>],
) -> Option<Vec<Vec<ParameterCurve>>> {
    // IGES angles of the quadrics are in degrees; spline parameters are our own.
    let unit = match patch {
        Patch::Analytic(SurfaceDescriptor::Sphere { .. } | SurfaceDescriptor::Torus { .. }) => {
            180.0 / std::f64::consts::PI
        }
        Patch::Spline(_) => 1.0,
        Patch::Analytic(_) => return None,
    };
    let oriented: Vec<Vec<Oriented<Edge>>> = loops
        .iter()
        .map(|edges| {
            edges
                .iter()
                .map(|&(id, forward)| {
                    if forward {
                        Oriented::forward(id)
                    } else {
                        Oriented::reversed(id)
                    }
                })
                .collect()
        })
        .collect();
    let Some(found) = parameter_lines(store, face, &oriented) else {
        return match patch {
            Patch::Spline(data) => planar_curves(store, data, loops),
            Patch::Analytic(_) => None,
        };
    };
    let at = |p: [f64; 2]| Point3::new(p[0] * unit, p[1] * unit, 0.0);
    let line = |piece: PCurve| ParameterCurve {
        edge: piece.edge,
        pole: piece.pole,
        curve: Curve::Line(at(piece.from), at(piece.to)),
    };
    Some(
        found
            .into_iter()
            .map(|pieces| pieces.into_iter().map(line).collect())
            .collect(),
    )
}

/// On a flat bilinear patch the parameters are an affine image of space, so the
/// parameter curve of a line or B-spline has the mapped control points.
fn planar_curves(
    store: &BRepStore,
    data: &NurbsSurfaceData,
    loops: &[Vec<(EdgeId, bool)>],
) -> Option<Vec<Vec<ParameterCurve>>> {
    let bilinear = data.degree_u == 1
        && data.degree_v == 1
        && !data.is_rational()
        && data.control_grid.len() == 2
        && data.control_grid.iter().all(|row| row.len() == 2);
    if !bilinear {
        return None;
    }
    let origin = data.control_grid[0][0];
    let a = data.control_grid[1][0] - origin;
    let b = data.control_grid[0][1] - origin;
    let fourth = origin + a + b;
    let (aa, ab, bb) = (a.dot(a), a.dot(b), b.dot(b));
    let det = aa * bb - ab * ab;
    if fourth.distance(data.control_grid[1][1]) > 1e-9 || det <= 1e-12 * aa * bb {
        return None;
    }
    let (u0, u1) = (data.knots_u[1], data.knots_u[2]);
    let (v0, v1) = (data.knots_v[1], data.knots_v[2]);
    let map = |p: Point3| {
        let d = p - origin;
        let s = (d.dot(a) * bb - d.dot(b) * ab) / det;
        let t = (d.dot(b) * aa - d.dot(a) * ab) / det;
        let flat = (origin + a * s + b * t).distance(p) <= 1e-7;
        flat.then(|| Point3::new(u0 + s * (u1 - u0), v0 + t * (v1 - v0), 0.0))
    };
    loops
        .iter()
        .map(|edges| {
            edges
                .iter()
                .enumerate()
                .map(|(edge, &(id, forward))| {
                    let (curve, _, backwards) = edge_curve(store, id).ok()?;
                    let curve = if forward != backwards {
                        curve
                    } else {
                        curve.reversed()
                    };
                    let curve = match curve {
                        Curve::Line(p, q) => Curve::Line(map(p)?, map(q)?),
                        Curve::Spline(mut spline, t0, t1) => {
                            for p in &mut spline.control_points {
                                *p = map(*p)?;
                            }
                            Curve::Spline(spline, t0, t1)
                        }
                        Curve::Conic { .. } => return None,
                    };
                    Some(ParameterCurve {
                        edge,
                        pole: false,
                        curve,
                    })
                })
                .collect()
        })
        .collect()
}

/// Whether the surface normal of the face is the IGES normal of its descriptor.
fn normals_agree(face: &Face, desc: SurfaceDescriptor) -> KernelResult<bool> {
    let domain = face.surface.domain();
    for a in [0.5, 0.31, 0.73, 0.11] {
        for b in [0.5, 0.29, 0.83] {
            let (u, v) = (domain.u.lerp(a), domain.v.lerp(b));
            let Some(normal) = face.surface.normal(u, v) else {
                continue;
            };
            let expected = outward(desc, face.surface.point(u, v));
            let dot = normal.as_vec().dot(expected);
            if dot.abs() > 1e-9 * expected.norm() {
                return Ok(dot > 0.0);
            }
        }
    }
    Err(unsupported("surface without a defined normal"))
}

fn plan(store: &BRepStore, oriented: Oriented<Face>) -> KernelResult<Plan> {
    let face = store.face(oriented.id)?;
    let forward = oriented.orientation.compose(face.orientation) == Orientation::Forward;
    let (patch, same) = match face.surface.descriptor() {
        Some(desc) => (Patch::Analytic(desc), normals_agree(face, desc)?),
        None => {
            let data = face
                .surface
                .nurbs_surface_data()
                .ok_or_else(|| unsupported("surface without an analytic or NURBS form"))?;
            (Patch::Spline(data), true)
        }
    };
    let wires: Vec<WireId> = std::iter::once(face.outer_wire)
        .chain(face.inner_wires.iter().copied())
        .collect();
    let clockwise = clockwise_loops(store, face);
    let mut loops = Vec::with_capacity(wires.len());
    let mut samples = Vec::new();
    for (i, &wire) in wires.iter().enumerate() {
        let mut edges: Vec<(EdgeId, bool)> = store
            .wire(wire)?
            .edges
            .iter()
            .map(|e| (e.id, e.orientation == Orientation::Forward))
            .collect();
        // Against the surface normal in storage, or a surface read backwards.
        if clockwise.get(i).copied().unwrap_or(false) == same {
            edges.reverse();
            for edge in &mut edges {
                edge.1 = !edge.1;
            }
        }
        for &(id, _) in &edges {
            let edge = store.edge(id)?;
            if let Some(curve) = &edge.curve {
                samples.extend((0..=4).map(|k| curve.point(edge.range.lerp(f64::from(k) / 4.0))));
            }
        }
        if !edges.is_empty() {
            loops.push(edges);
        }
    }
    let pcurves = pcurves(store, face, &patch, &loops);
    Ok(Plan {
        patch,
        agrees: forward == same,
        loops,
        samples,
        pcurves,
    })
}

/// Whether every edge is a seam, used once in each direction: on a closed
/// surface such loops leave nothing outside the face.
fn covers_surface(store: &BRepStore, loops: &[Vec<(EdgeId, bool)>]) -> KernelResult<bool> {
    let mut balance: HashMap<EdgeId, (u32, u32)> = HashMap::new();
    for &(id, forward) in loops.iter().flatten() {
        if !store.edge(id)?.is_degenerated {
            let uses = balance.entry(id).or_default();
            if forward {
                uses.0 += 1;
            } else {
                uses.1 += 1;
            }
        }
    }
    Ok(balance.values().all(|&uses| uses == (1, 1)))
}

/// The curve of an edge as written: along its own direction, with its end
/// vertices in that order.
fn edge_curve(store: &BRepStore, id: EdgeId) -> KernelResult<(Curve, [VertexId; 2], bool)> {
    let edge = store.edge(id)?;
    let start = store.vertex(edge.start)?.point;
    let end = store.vertex(edge.end)?.point;
    let curve = Curve::of(edge, start, end)?;
    let at = curve.start()?;
    // Some builders run the curve from the end vertex to the start vertex.
    let backwards = at.distance(start) > at.distance(end) + 1e-7;
    Ok(if backwards {
        (curve, [edge.end, edge.start], true)
    } else {
        (curve, [edge.start, edge.end], false)
    })
}

fn pointer_list(items: &[(usize, bool)]) -> Vec<String> {
    let mut params = vec![items.len().to_string()];
    for &(de, flag) in items {
        params.extend([de.to_string(), u8::from(flag).to_string()]);
    }
    params
}

/// Vertex and edge lists shared by the faces of one solid or shell.
struct Lists {
    vertex_list: usize,
    edge_list: usize,
    vertices: HashMap<VertexId, usize>,
    /// 1-based list index and whether the entry runs against the edge.
    edges: HashMap<EdgeId, (usize, bool)>,
}

fn write_lists(store: &BRepStore, plans: &[Plan], records: &mut Records) -> KernelResult<Lists> {
    let mut vertices: HashMap<VertexId, usize> = HashMap::new();
    let mut points = Vec::new();
    let mut edges: HashMap<EdgeId, (usize, bool)> = HashMap::new();
    let mut entries: Vec<(usize, [usize; 2])> = Vec::new();
    let mut index_of = |id: VertexId| -> KernelResult<usize> {
        if let Some(&i) = vertices.get(&id) {
            return Ok(i);
        }
        points.push(store.vertex(id)?.point);
        vertices.insert(id, points.len());
        Ok(points.len())
    };
    for &(id, _) in plans.iter().flat_map(|p| p.loops.iter().flatten()) {
        if !store.edge(id)?.is_degenerated && !edges.contains_key(&id) {
            let (curve, ends, backwards) = edge_curve(store, id)?;
            let ends = [index_of(ends[0])?, index_of(ends[1])?];
            entries.push((curve.write(records, CHILD), ends));
            edges.insert(id, (entries.len(), backwards));
        }
    }
    let mut params = vec![points.len().to_string()];
    for p in &points {
        params.extend([p.x, p.y, p.z].map(super::write::real));
    }
    let vertex_list = records.add(502, 1, params, CHILD, 0);
    let mut params = vec![entries.len().to_string()];
    for (curve, [a, b]) in entries {
        let v = vertex_list.to_string();
        params.extend([
            curve.to_string(),
            v.clone(),
            a.to_string(),
            v,
            b.to_string(),
        ]);
    }
    let edge_list = records.add(504, 1, params, CHILD, 0);
    Ok(Lists {
        vertex_list,
        edge_list,
        vertices,
        edges,
    })
}

/// A type 514 shell of `faces`, closed (form 1) or open (form 2).
fn write_shell(
    store: &BRepStore,
    shell: ShellId,
    records: &mut Records,
    status: &str,
) -> KernelResult<usize> {
    let shell = store.shell(shell)?;
    let plans = shell
        .faces
        .iter()
        .map(|&f| plan(store, f))
        .collect::<KernelResult<Vec<_>>>()?;
    let lists = write_lists(store, &plans, records)?;
    let mut faces = Vec::with_capacity(plans.len());
    for p in &plans {
        let surface = p.patch.write(records, &p.samples)?;
        let mut loops = Vec::with_capacity(p.loops.len());
        for (at, edges) in p.loops.iter().enumerate() {
            let entry = |i: usize| {
                let (id, forward) = edges[i];
                let &(index, backwards) = lists.edges.get(&id)?;
                Some((index, forward != backwards))
            };
            let mut params = Vec::new();
            let mut count = 0usize;
            match p.pcurves.as_ref().map(|all| &all[at]) {
                Some(pieces) => {
                    for piece in pieces {
                        let (kind, list, index, forward) = if piece.pole {
                            let (id, forward) = edges[piece.edge];
                            let edge = store.edge(id)?;
                            let vertex = if forward { edge.start } else { edge.end };
                            let Some(&vertex) = lists.vertices.get(&vertex) else {
                                return Err(unsupported("pole without a vertex"));
                            };
                            (1, lists.vertex_list, vertex, true)
                        } else {
                            let Some((index, forward)) = entry(piece.edge) else {
                                continue;
                            };
                            (0, lists.edge_list, index, forward)
                        };
                        let curve = piece.curve.write(records, PARAMETRIC);
                        let fields = [kind, list, index, usize::from(forward), 1, 0, curve];
                        params.extend(fields.map(|x| x.to_string()));
                        count += 1;
                    }
                }
                // Poles are left out: without parameter curves a reader rebuilds them.
                None => {
                    for (index, forward) in (0..edges.len()).filter_map(entry) {
                        let fields = [0, lists.edge_list, index, usize::from(forward), 0];
                        params.extend(fields.map(|x| x.to_string()));
                        count += 1;
                    }
                }
            }
            if count > 0 {
                params.insert(0, count.to_string());
                loops.push(records.add(508, 1, params, CHILD, 0));
            }
        }
        let mut params = vec![
            surface.to_string(),
            loops.len().to_string(),
            u8::from(!loops.is_empty()).to_string(),
        ];
        params.extend(loops.iter().map(ToString::to_string));
        faces.push((records.add(510, 1, params, CHILD, 0), p.agrees));
    }
    let form = if shell.is_closed { 1 } else { 2 };
    Ok(records.add(514, form, pointer_list(&faces), status, 0))
}

fn write_solid(store: &BRepStore, solid: SolidId, records: &mut Records) -> KernelResult<()> {
    let solid = store.solid(solid)?;
    let outer = write_shell(store, solid.outer_shell, records, CHILD)?;
    let voids = solid
        .inner_shells
        .iter()
        .map(|&s| Ok((write_shell(store, s, records, CHILD)?, true)))
        .collect::<KernelResult<Vec<_>>>()?;
    let mut params = vec![outer.to_string(), "1".to_owned()];
    params.extend(pointer_list(&voids));
    records.add(186, 0, params, ROOT, 0);
    Ok(())
}

/// One type 144 entity per face of `shell`.
fn write_trimmed(store: &BRepStore, shell: ShellId, records: &mut Records) -> KernelResult<()> {
    for &face in &store.shell(shell)?.faces {
        let p = plan(store, face)?;
        let surface = p.patch.write(records, &p.samples)?;
        let mut boundaries = Vec::with_capacity(p.loops.len());
        // A closed surface bounded only by seams is written without a boundary.
        let whole = matches!(
            p.patch,
            Patch::Analytic(SurfaceDescriptor::Sphere { .. } | SurfaceDescriptor::Torus { .. })
        ) && covers_surface(store, &p.loops)?;
        for (at, edges) in p.loops.iter().enumerate().filter(|_| !whole) {
            let mut curves = Vec::with_capacity(edges.len());
            for &(id, forward) in edges {
                if store.edge(id)?.is_degenerated {
                    continue;
                }
                let (curve, _, backwards) = edge_curve(store, id)?;
                let curve = if forward != backwards {
                    curve
                } else {
                    curve.reversed()
                };
                curves.push(curve.write(records, CHILD));
            }
            if curves.is_empty() {
                continue;
            }
            let mut params = vec![curves.len().to_string()];
            params.extend(curves.iter().map(ToString::to_string));
            let composite = records.add(102, 0, params, CHILD, 0);
            let mut parametric = 0;
            if let Some(pieces) = p.pcurves.as_ref().map(|all| &all[at]) {
                let mut params = vec![pieces.len().to_string()];
                for piece in pieces {
                    params.push(piece.curve.write(records, PARAMETRIC).to_string());
                }
                parametric = records.add(102, 0, params, PARAMETRIC, 0);
            }
            let preferred = if parametric == 0 { 2 } else { 3 };
            let params = [0, surface, parametric, composite, preferred].map(|x| x.to_string());
            boundaries.push(records.add(142, 0, params, CHILD, 0));
        }
        let outer = boundaries.first().copied();
        let mut params = [
            surface,
            usize::from(outer.is_some()),
            boundaries.len().saturating_sub(1),
            outer.unwrap_or(0),
        ]
        .map(|x| x.to_string())
        .to_vec();
        params.extend(boundaries.iter().skip(1).map(ToString::to_string));
        records.add(144, 0, params, ROOT, 0);
    }
    Ok(())
}

/// Writes solids and free shells, in millimetres, as an IGES 5.3 document.
///
/// Faces need an analytic or NURBS surface and edges an analytic or NURBS curve;
/// anything else is reported as unsupported.
pub fn write_iges_shapes(
    store: &BRepStore,
    solids: &[SolidId],
    shells: &[ShellId],
    mode: IgesWriteMode,
) -> KernelResult<String> {
    write_iges_wireframe(store, solids, shells, &[], mode)
}

/// One free wire: its edge curve, or a type 102 composite of them in order.
fn write_wire(store: &BRepStore, id: WireId, records: &mut Records) -> KernelResult<()> {
    let mut curves = Vec::new();
    for oriented in &store.wire(id)?.edges {
        let edge = store.edge(oriented.id)?;
        if edge.is_degenerated {
            continue;
        }
        let start = store.vertex(edge.start)?.point;
        let end = store.vertex(edge.end)?.point;
        let curve = Curve::of(edge, start, end)?;
        curves.push(match oriented.orientation {
            Orientation::Forward => curve,
            _ => curve.reversed(),
        });
    }
    match curves.as_slice() {
        [] => return Err(unsupported("a wire without edge curves")),
        [only] => {
            only.write(records, ROOT);
        }
        many => {
            let pointers: Vec<usize> = many.iter().map(|c| c.write(records, CHILD)).collect();
            let params = std::iter::once(pointers.len())
                .chain(pointers)
                .map(|p| p.to_string());
            records.add(102, 0, params, ROOT, 0);
        }
    }
    Ok(())
}

/// Solids, shells and free wires in one IGES file.
pub fn write_iges_wireframe(
    store: &BRepStore,
    solids: &[SolidId],
    shells: &[ShellId],
    wires: &[WireId],
    mode: IgesWriteMode,
) -> KernelResult<String> {
    if solids.is_empty() && shells.is_empty() && wires.is_empty() {
        return Err(unsupported("nothing to write"));
    }
    let mut records = Records::default();
    for &solid in solids {
        match mode {
            IgesWriteMode::BrepSolid => write_solid(store, solid, &mut records)?,
            IgesWriteMode::TrimmedSurfaces => {
                let solid = store.solid(solid)?;
                for shell in std::iter::once(solid.outer_shell).chain(solid.inner_shells.clone()) {
                    write_trimmed(store, shell, &mut records)?;
                }
            }
        }
    }
    for &shell in shells {
        match mode {
            IgesWriteMode::BrepSolid => {
                write_shell(store, shell, &mut records, ROOT)?;
            }
            IgesWriteMode::TrimmedSurfaces => write_trimmed(store, shell, &mut records)?,
        }
    }
    for &wire in wires {
        write_wire(store, wire, &mut records)?;
    }
    Ok(records.finish())
}
