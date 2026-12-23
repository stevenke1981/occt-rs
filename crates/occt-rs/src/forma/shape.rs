//! The `shape(data)` and `transform(shape, matrix)` of the worker: a STEP
//! product, a rational Bezier patch, a BREP text or a triangle mesh, loaded as
//! parts of one shape set.

use std::collections::HashMap;
use std::ops::Range;
use std::path::Path;
use std::sync::Arc;

use occt_core::{Curve3d, KernelError, KernelResult};
use occt_geom::Line3d;
use occt_math::{Point3, Tolerance, Trsf};
use occt_topo::{
    BRepStore, Edge, EdgeId, Oriented, Shell, ShellId, Solid, VertexId, Wire, make_planar_face,
    transform_solid,
};

use super::json::Value;
use super::{Refusal, missing, nurbs, require};
use crate::exchange::{self, Body, Format, Part, ShapeSet};

/// A shape set holding nothing yet.
pub(super) fn empty() -> ShapeSet {
    ShapeSet {
        store: BRepStore::new(),
        parts: Vec::new(),
        format: Format::Brep,
        source_units: Vec::new(),
        skipped: 0,
        wires: Vec::new(),
        meshes: Vec::new(),
        details: HashMap::new(),
        face_colors: HashMap::new(),
        definition_face_colors: HashMap::new(),
        face_layers: HashMap::new(),
        warnings: Vec::new(),
    }
}

pub(super) fn part(body: Body) -> Part {
    Part {
        body,
        name: String::new(),
        color: None,
        placement: Trsf::IDENTITY,
    }
}

/// Runs `action` while the set holds only the parts in `range`.
pub(super) fn with_parts<T>(
    set: &mut ShapeSet,
    range: Range<usize>,
    action: impl FnOnce(&mut ShapeSet) -> T,
) -> T {
    let only = set.parts[range].to_vec();
    let all = std::mem::replace(&mut set.parts, only);
    let details = std::mem::take(&mut set.details);
    let out = action(set);
    set.parts = all;
    set.details = details;
    out
}

/// `matrix`: twelve numbers, the three rows of a 3 x 4 transform.
pub(super) fn matrix(value: &Value) -> Result<Trsf, Refusal> {
    let m: [f64; 12] = value.tuple()?;
    let trsf = Trsf {
        m: [
            [m[0], m[1], m[2], m[3]],
            [m[4], m[5], m[6], m[7]],
            [m[8], m[9], m[10], m[11]],
        ],
    };
    require(
        trsf.is_finite() && trsf.determinant().abs() > 1e-15,
        "退化的變換矩陣",
    )?;
    Ok(trsf)
}

/// The quarter turn that stands a Forma history part (Y up) in CAD axes.
const STAND: Trsf = Trsf {
    m: [
        [1.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, -1.0, 0.0, 0.0],
    ],
};

/// Loads the shape `data` describes and places it by `trsf`. Returns its parts.
pub(super) fn load(set: &mut ShapeSet, data: &Value, trsf: &Trsf) -> Result<Range<usize>, Refusal> {
    if let Some(step) = data.get("step") {
        let range = load_step(set, step.str()?)?;
        place(set, range.clone(), &trsf.compose(&STAND))?;
        return Ok(range);
    }
    if data.get("poles").is_some() {
        // Affine maps of rational patches only move the poles.
        return nurbs::patch(set, data, trsf);
    }
    if let Some(brep) = data.get("brep") {
        let range = load_brep(set, brep.str()?)?;
        place(set, range.clone(), trsf)?;
        return Ok(range);
    }
    load_mesh(set, data, trsf)
}

/// `transform(shape(item), item['matrix'])`.
pub(super) fn load_placed(set: &mut ShapeSet, item: &Value) -> Result<Range<usize>, Refusal> {
    let trsf = matrix(item.field("matrix")?)?;
    load(set, item, &trsf)
}

/// A BREP text kept in a Forma project.
pub(super) fn load_brep(set: &mut ShapeSet, text: &str) -> Result<Range<usize>, Refusal> {
    let failed = "無法讀取專案內的 CAD 形體";
    require(text.is_ascii(), failed)?;
    set.append_bytes(text.as_bytes(), Some(Path::new("input.brep")))
        .map_err(|e| load_error(failed, &e))
}

/// A load failure; a file with nothing but curves reads in Open CASCADE and is
/// then refused for having no faces.
pub(super) fn load_error(context: &str, error: &KernelError) -> Refusal {
    match error {
        KernelError::UnsupportedOperation { detail } if detail.contains("holds no solid") => {
            Refusal::new("僅支援包含面的 CAD 檔")
        }
        other => Refusal::kernel(context, other),
    }
}

/// The single solid of a single STEP product.
fn load_step(set: &mut ShapeSet, text: &str) -> Result<Range<usize>, Refusal> {
    let failed = "原生 STEP 轉換失敗";
    require(text.is_ascii(), failed)?;
    let meshes = set.meshes.len();
    let range = set
        .append_bytes(text.as_bytes(), Some(Path::new("input.step")))
        .map_err(|e| Refusal::kernel(failed, &e))?;
    require(
        range.len() == 1 && set.meshes.len() == meshes,
        "需要單一 STEP 產品",
    )?;
    let invalid = "STEP 實體未通過 OCP 幾何驗證";
    require(is_solid(set, range.start), invalid)?;
    require(is_valid(set, range.clone())?, invalid)?;
    Ok(range)
}

pub(super) fn is_solid(set: &ShapeSet, part: usize) -> bool {
    matches!(set.parts[part].body, Body::Solid(_))
}

/// The check `BRepCheck_Analyzer` makes for the worker.
pub(super) fn is_valid(set: &mut ShapeSet, range: Range<usize>) -> Result<bool, Refusal> {
    with_parts(set, range, exchange::report)
        .map(|report| report.valid)
        .map_err(|e| Refusal::kernel("B-Rep 檢查失敗", &e))
}

/// `single(shape)`: the parts must be one valid solid.
pub(super) fn single(set: &mut ShapeSet, range: Range<usize>) -> Result<usize, Refusal> {
    require(!range.is_empty(), "空白布林結果")?;
    require(range.len() == 1, "結果含多個分離實體，請調整參數")?;
    let message = "僅支援單一有效封閉實體";
    require(is_solid(set, range.start), message)?;
    require(is_valid(set, range.clone())?, message)?;
    Ok(range.start)
}

/// Applies `trsf` to the parts in `range`.
pub(super) fn place(set: &mut ShapeSet, range: Range<usize>, trsf: &Trsf) -> Result<(), Refusal> {
    if *trsf == Trsf::IDENTITY {
        return Ok(());
    }
    if trsf.similarity_scale(Tolerance::STANDARD).is_none() {
        return missing::general_affine(set, range, trsf);
    }
    if trsf.determinant() < 0.0 {
        return missing::mirrored(set, range, trsf);
    }
    for index in range {
        let body = set.parts[index].body;
        set.parts[index].body =
            moved(&mut set.store, body, trsf).map_err(|e| Refusal::kernel("座標變換失敗", &e))?;
    }
    Ok(())
}

/// A similar copy of a body.
fn moved(store: &mut BRepStore, body: Body, trsf: &Trsf) -> KernelResult<Body> {
    match body {
        Body::Solid(id) => Ok(Body::Solid(transform_solid(store, id, trsf)?)),
        Body::Shell(id) => {
            let holder = store.add_solid(Solid::new(id, Vec::new()));
            let copy = transform_solid(store, holder, trsf)?;
            Ok(Body::Shell(store.solid(copy)?.outer_shell))
        }
    }
}

struct Mesh {
    points: Vec<Point3>,
    triangles: Vec<[usize; 3]>,
}

const DEGENERATE: &str = "退化三角面，請先修復網格";

fn read_mesh(data: &Value, trsf: &Trsf) -> Result<Mesh, Refusal> {
    let p = data.field("p")?.nums()?;
    let i = data.field("i")?.arr()?;
    require(i.len() % 3 == 0, DEGENERATE)?;
    let points: Vec<Point3> = p
        .chunks_exact(3)
        .map(|c| trsf.apply_point(Point3::new(c[0], c[1], c[2])))
        .collect();
    let mut triangles = Vec::with_capacity(i.len() / 3);
    for t in i.chunks_exact(3) {
        let mut face = [0; 3];
        for (slot, value) in face.iter_mut().zip(t) {
            let n = value.num()?;
            require(
                n >= 0.0 && n.fract() == 0.0 && n < points.len() as f64,
                "網格索引超出頂點範圍",
            )?;
            *slot = n as usize;
        }
        // Mirrored points run the other way around the same outward side.
        if trsf.determinant() < 0.0 {
            face.swap(1, 2);
        }
        let [a, b, c] = face.map(|k| points[k]);
        let longest = a.distance(b).max(b.distance(c)).max(c.distance(a));
        let twice_area = (b - a).cross(c - a).norm();
        require(longest > 1e-7 && twice_area > 1e-7 * longest, DEGENERATE)?;
        triangles.push(face);
    }
    require(!triangles.is_empty(), "僅支援包含面的 CAD 檔")?;
    Ok(Mesh { points, triangles })
}

/// Triangles connected through shared edges, so that each group is a shell.
fn components(triangles: &[[usize; 3]]) -> Vec<Vec<usize>> {
    let mut parent: Vec<usize> = (0..triangles.len()).collect();
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    let mut owner: HashMap<[usize; 2], usize> = HashMap::new();
    for (i, t) in triangles.iter().enumerate() {
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            let j = *owner.entry([a.min(b), a.max(b)]).or_insert(i);
            let (x, y) = (root(&mut parent, i), root(&mut parent, j));
            parent[x.max(y)] = x.min(y);
        }
    }
    let mut groups: Vec<Vec<usize>> = Vec::new();
    let mut slot: HashMap<usize, usize> = HashMap::new();
    for i in 0..triangles.len() {
        let top = root(&mut parent, i);
        let k = *slot.entry(top).or_insert_with(|| {
            groups.push(Vec::new());
            groups.len() - 1
        });
        groups[k].push(i);
    }
    groups
}

fn shells(store: &mut BRepStore, mesh: &Mesh) -> KernelResult<Vec<ShellId>> {
    let tol = Tolerance::STANDARD.confusion;
    let mut vertices: HashMap<usize, VertexId> = HashMap::new();
    // An edge is shared by two triangles; a third gets its own copy.
    let mut edges: HashMap<[usize; 2], (EdgeId, usize)> = HashMap::new();
    let mut out = Vec::new();
    for group in components(&mesh.triangles) {
        let mut faces = Vec::with_capacity(group.len());
        for i in group {
            let t = mesh.triangles[i];
            let mut wire = Vec::with_capacity(3);
            for k in 0..3 {
                let (a, b) = (t[k], t[(k + 1) % 3]);
                let [start, end] = [a.min(b), a.max(b)];
                let found = edges.get(&[start, end]).filter(|e| e.1 < 2).map(|e| e.0);
                let id = match found {
                    Some(id) => id,
                    None => {
                        let mut vertex = |k: usize, store: &mut BRepStore| {
                            *vertices
                                .entry(k)
                                .or_insert_with(|| store.add_vertex(mesh.points[k], tol))
                        };
                        let va = vertex(start, store);
                        let vb = vertex(end, store);
                        let line = Line3d::from_points(mesh.points[start], mesh.points[end])?;
                        let range = line.domain();
                        let id = store.add_edge(Edge {
                            start: va,
                            end: vb,
                            curve: Some(Arc::new(line)),
                            range,
                            tolerance: tol,
                            is_degenerated: false,
                        });
                        edges.insert([start, end], (id, 0));
                        id
                    }
                };
                if let Some(entry) = edges.get_mut(&[start, end]) {
                    entry.1 += 1;
                }
                wire.push(if a == start {
                    Oriented::forward(id)
                } else {
                    Oriented::reversed(id)
                });
            }
            let wire = store.add_wire(Wire::new(wire, true));
            let face = make_planar_face(store, wire, Vec::new())?;
            faces.push(Oriented::forward(face));
        }
        out.push(store.add_shell(Shell::new(faces, false)));
    }
    Ok(out)
}

/// A mesh as planar faces; moving its points is exact for any affine map.
fn load_mesh(set: &mut ShapeSet, data: &Value, trsf: &Trsf) -> Result<Range<usize>, Refusal> {
    let mesh = read_mesh(data, trsf)?;
    let first = set.parts.len();
    let shells = shells(&mut set.store, &mesh).map_err(|e| Refusal::kernel(DEGENERATE, &e))?;
    set.parts
        .extend(shells.into_iter().map(|id| part(Body::Shell(id))));
    Ok(first..set.parts.len())
}
