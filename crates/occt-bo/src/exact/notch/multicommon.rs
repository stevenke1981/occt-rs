//! Convex intersection of a box section and a disk with multiple arcs.
use super::*;

enum Piece {
    Line,
    Arc(ParamRange),
}

pub(super) fn common(
    s: &mut BRepStore,
    sections: &[Section],
    frame: Ax3,
    r: f64,
    lo: f64,
    hi: f64,
    eps: f64,
) -> KernelResult<SolidId> {
    let base = &sections[0].points;
    let n = base.len();
    let mut vertices = Vec::new();
    let mut pieces = Vec::new();
    let mut i = 0;
    loop {
        let p = base[i];
        vertices.push(p);
        if let Some(sec) = sections.iter().find(|sec| sec.points[0].distance(p) <= eps) {
            pieces.push(Piece::Arc(sec.span));
            let end = sec.points[sec.split];
            i = base
                .iter()
                .position(|q| q.distance(end) <= eps)
                .ok_or_else(|| unsupported("arc endpoint missing"))?;
        } else {
            pieces.push(Piece::Line);
            i = (i + 1) % n;
        }
        if i == 0 {
            break;
        }
        if pieces.len() > 2 * n {
            return Err(unsupported("invalid intersection boundary"));
        }
    }
    let make_rim = |s: &mut BRepStore, z: f64| -> KernelResult<_> {
        let ids: Vec<_> = vertices
            .iter()
            .map(|p| s.add_vertex(Point3::new(p.x, p.y, z), eps))
            .collect();
        let axis = Ax3 {
            origin: Point3::new(frame.origin.x, frame.origin.y, z),
            ..frame
        };
        let mut edges = Vec::new();
        for (j, piece) in pieces.iter().enumerate() {
            let k = (j + 1) % ids.len();
            let edge = match piece {
                Piece::Line => linear_edge(s, ids[j], ids[k], eps)?,
                Piece::Arc(span) => s.add_edge(Edge {
                    start: ids[j],
                    end: ids[k],
                    curve: Some(Arc::new(Circle3d::new(axis, r, *span)?)),
                    range: *span,
                    tolerance: eps,
                    is_degenerated: false,
                }),
            };
            edges.push(Oriented::forward(edge));
        }
        Ok((ids, edges))
    };
    let (lower, le) = make_rim(s, lo)?;
    let (upper, ue) = make_rim(s, hi)?;
    let vertical = (0..pieces.len())
        .map(|i| linear_edge(s, lower[i], upper[i], eps))
        .collect::<KernelResult<Vec<_>>>()?;
    let mut faces = Vec::new();
    for (j, piece) in pieces.iter().enumerate() {
        let k = (j + 1) % pieces.len();
        let wire = s.add_wire(Wire::new(
            vec![
                le[j],
                Oriented::forward(vertical[k]),
                ue[j].flipped(),
                Oriented::reversed(vertical[j]),
            ],
            true,
        ));
        let face = match piece {
            Piece::Line => make_planar_face(s, wire, vec![])?,
            Piece::Arc(span) => {
                let axis = Ax3 {
                    origin: Point3::new(frame.origin.x, frame.origin.y, lo),
                    ..frame
                };
                let uv = UvRange::new(*span, ParamRange::try_new(0., hi - lo)?);
                s.add_face(Face {
                    surface: Arc::new(Cylinder::new(axis, r, uv)?),
                    outer_wire: wire,
                    inner_wires: vec![],
                    orientation: Orientation::Forward,
                    tolerance: eps,
                })
            }
        };
        faces.push(Oriented::forward(face));
    }
    for edges in [le.iter().rev().map(|e| e.flipped()).collect(), ue] {
        let wire = s.add_wire(Wire::new(edges, true));
        faces.push(Oriented::forward(make_planar_face(s, wire, vec![])?));
    }
    let shell = s.add_shell(Shell::new(faces, true));
    Ok(s.add_solid(Solid::new(shell, vec![])))
}
