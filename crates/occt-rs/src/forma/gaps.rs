//! The `solid-gaps` operation: which solids overlap, touch or come closer than
//! a gap, over every pair whose boxes are near enough.

use std::path::Path;

use occt_bo::BooleanOp;
use occt_math::BBox3;
use occt_topo::SolidId;

use super::json::Value;
use super::shape;
use super::{Refusal, require, write_file};
use crate::analysis::{PreparedShape, Shape};
use crate::exchange::json::Json;
use crate::exchange::{self, Body, ShapeSet};

const MAX_CANDIDATES: usize = 4096;
/// Open CASCADE's confusion distance: solids this close are in contact.
const CONTACT: f64 = 1e-7;

struct Item {
    id: Json,
    part: usize,
    solid: SolidId,
    bounds: BBox3,
    prepared: Option<PreparedShape>,
}

fn id_json(value: &Value) -> Result<Json, Refusal> {
    Ok(match value {
        Value::Str(text) => Json::Str(text.clone()),
        other => {
            let number = other.num()?;
            if number.fract() == 0.0 && number.abs() < 9e15 {
                Json::Int(number as i64)
            } else {
                Json::Num(number)
            }
        }
    })
}

fn axes(b: &BBox3) -> [[f64; 2]; 3] {
    [[b.min.x, b.max.x], [b.min.y, b.max.y], [b.min.z, b.max.z]]
}

/// An upper bound of the volume two solids can share.
fn box_volume(a: &BBox3, b: &BBox3) -> f64 {
    axes(a)
        .iter()
        .zip(axes(b))
        .map(|(a, b)| (a[1].min(b[1]) - a[0].max(b[0])).max(0.0))
        .product()
}

/// Whether the boxes, each grown by the tolerance, are within `gap`.
fn near(a: &BBox3, b: &BBox3, gap: f64) -> bool {
    let reach = gap + 2.0 * CONTACT;
    axes(a)
        .iter()
        .zip(axes(b))
        .all(|(a, b)| a[1] + reach >= b[0] && b[1] + reach >= a[0])
}

fn prepare(set: &ShapeSet, item: &mut Item) -> Result<(), Refusal> {
    if item.prepared.is_none() {
        let made = PreparedShape::new(&set.store, Shape::Solid(item.solid))
            .map_err(|e| Refusal::kernel("無法確定實體距離", &e))?;
        item.prepared = Some(made);
    }
    Ok(())
}

fn common_volume(set: &mut ShapeSet, a: &Item, b: &Item) -> Result<f64, Refusal> {
    // Touching faces leave the boxes no volume to share: no boolean is needed.
    if box_volume(&a.bounds, &b.bounds) <= 1e-12 {
        return Ok(0.0);
    }
    let (x, y) = (a.part, b.part);
    match exchange::combine(set, x..x + 1, y..y + 1, BooleanOp::Common) {
        Ok(found) => Ok(found.volume.abs()),
        Err(e) if e.to_string().contains("the boolean result is empty") => Ok(0.0),
        Err(e) => Err(Refusal::kernel("無法確認實體共用體積", &e)),
    }
}

pub(super) fn gaps(cfg: &Value, dir: &Path) -> Result<(), Refusal> {
    let gap = cfg.field("gap")?.num()?;
    let mut set = shape::empty();
    let mut items = Vec::new();
    for data in cfg.field("items")?.arr()? {
        let id = id_json(data.field("id")?)?;
        let range = shape::load_placed(&mut set, data)?;
        let part = shape::single(&mut set, range)?;
        let Body::Solid(solid) = set.parts[part].body else {
            return Err(Refusal::new("僅支援單一有效封閉實體"));
        };
        let bounds = exchange::body_bbox(&mut set.store, Body::Solid(solid))
            .map_err(|e| Refusal::kernel("無法取得實體包圍盒", &e))?;
        items.push(Item {
            id,
            part,
            solid,
            bounds,
            prepared: None,
        });
    }
    let reach = gap.max(CONTACT) + CONTACT;
    let mut candidates = Vec::new();
    for i in 0..items.len() {
        for j in i + 1..items.len() {
            if near(&items[i].bounds, &items[j].bounds, reach) {
                require(
                    candidates.len() < MAX_CANDIDATES,
                    "超過 4096 組候選，請縮小範圍",
                )?;
                candidates.push((i, j));
            }
        }
    }
    let mut issues = Vec::new();
    for &(i, j) in &candidates {
        let (head, tail) = items.split_at_mut(j);
        let (a, b) = (&mut head[i], &mut tail[0]);
        prepare(&set, a)?;
        prepare(&set, b)?;
        let (Some(first), Some(second)) = (&a.prepared, &b.prepared) else {
            continue;
        };
        let distance = first
            .distance(second)
            .map_err(|e| Refusal::kernel("無法確定實體距離", &e))?
            .distance;
        if distance > gap.max(CONTACT) {
            continue;
        }
        let mut volume = 0.0;
        let mut status = "clearance";
        if distance <= CONTACT {
            volume = common_volume(&mut set, a, b)?;
            status = if volume > 1e-12 { "overlap" } else { "contact" };
        }
        issues.push(Json::Obj(vec![
            ("ids", Json::Arr(vec![a.id.clone(), b.id.clone()])),
            ("status", Json::str(status)),
            ("distance", Json::Num(distance)),
            ("volume", Json::Num(volume)),
        ]));
    }
    let count = items.len();
    let pairs = count * count.saturating_sub(1) / 2;
    let out = Json::Obj(vec![
        ("method", Json::str("brep")),
        ("objects", Json::count(count)),
        ("pairs", Json::count(pairs)),
        ("candidates", Json::count(candidates.len())),
        ("checked", Json::count(candidates.len())),
        ("pruned", Json::count(pairs - candidates.len())),
        ("broadphase", Json::str("occt-rs")),
        ("unknown", Json::count(0)),
        ("complete", Json::Bool(true)),
        ("gap", Json::Num(gap)),
        ("issues", Json::Arr(issues)),
    ]);
    write_file(&dir.join("result.json"), out.to_string().as_bytes())
}
