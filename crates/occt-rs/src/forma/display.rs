//! The worker's `display(shape)`: `result.json` with the BREP text of the
//! result and a triangle mesh of its faces.

use std::path::Path;

use occt_core::SurfaceDescriptor;
use occt_io::StepProtocol;

use super::{Refusal, require, write_file};
use crate::exchange::json::Json;
use crate::exchange::{self, Format, ShapeSet};

/// Longest BREP text a Forma project keeps.
const MAX_BREP: usize = 64 * 1024 * 1024;

/// The BREP text of every part.
pub(super) fn serialize(set: &mut ShapeSet) -> Result<String, Refusal> {
    let empty = "CAD 形體為空或超過 64 MiB";
    require(!set.parts.is_empty(), empty)?;
    let all = 0..set.parts.len();
    let text = exchange::write_shapes(set, all, Format::Brep, StepProtocol::DEFAULT)
        .map_err(|e| Refusal::kernel("B-Rep 寫入失敗", &e))?;
    require(!text.is_empty() && text.len() <= MAX_BREP, empty)?;
    Ok(text)
}

/// Open CASCADE also turns at most 0.3 radians per triangle edge. The mesh here
/// bounds the chord only, so small round faces get a tighter chord, at most
/// four times so.
fn chord(set: &ShapeSet, tolerance: f64) -> f64 {
    let mut radius = f64::INFINITY;
    for part in &set.parts {
        let faces = match part.body {
            exchange::Body::Solid(id) => set.store.solid_faces(id),
            exchange::Body::Shell(id) => set.store.shell(id).map(|s| s.faces.clone()),
        };
        for face in faces.iter().flatten() {
            let Ok(face) = set.store.face(face.id) else {
                continue;
            };
            let r = match face.surface.descriptor() {
                Some(
                    SurfaceDescriptor::Cylinder { radius, .. }
                    | SurfaceDescriptor::Sphere { radius, .. },
                ) => radius,
                Some(SurfaceDescriptor::Torus { minor_radius, .. }) => minor_radius,
                _ => continue,
            };
            radius = radius.min(r);
        }
    }
    // 1 - cos(0.15) is the sagitta of a 0.3 radian chord on a unit circle.
    tolerance.min((radius * 0.011_228).max(tolerance / 4.0))
}

/// Positions and triangle indices of every face, one patch after another.
pub(super) fn triangles(set: &mut ShapeSet, tolerance: f64) -> Result<(Json, Json), Refusal> {
    let display = exchange::display_mesh(set, tolerance).map_err(|e| {
        let message = e.to_string();
        if message.contains("too many triangles") {
            Refusal::new("面數過高，請增加 CAD 弦高誤差")
        } else if message.contains("no triangles") {
            Refusal::new("部分面無法細分，請檢查來源")
        } else {
            Refusal::kernel("CAD 顯示網格建立失敗", &e)
        }
    })?;
    require(display.triangles > 0, "僅支援包含面的 CAD 檔")?;
    let mut p = Vec::with_capacity(display.vertices * 3);
    let mut i = Vec::with_capacity(display.triangles * 3);
    let mut base = 0;
    for face in &display.faces {
        for point in &face.mesh.positions {
            p.extend([point.x, point.y, point.z].map(Json::Num));
        }
        i.extend(
            face.mesh
                .indices
                .iter()
                .flatten()
                .map(|&k| Json::Int(i64::from(k) + base as i64)),
        );
        base += face.mesh.positions.len();
    }
    Ok((Json::Arr(p), Json::Arr(i)))
}

/// Writes `result.json` for the parts of `set`.
pub(super) fn display(set: &mut ShapeSet, tolerance: f64, dir: &Path) -> Result<(), Refusal> {
    let brep = serialize(set)?;
    let tolerance = chord(set, tolerance);
    let (p, i) = triangles(set, tolerance)?;
    let out = Json::Obj(vec![("p", p), ("i", i), ("brep", Json::Str(brep))]);
    write_file(&dir.join("result.json"), out.to_string().as_bytes())
}
