//! The `precision` operation: exact booleans of two solids, spline surfaces,
//! prisms, revolutions, lofts and pipes, as `cad.py` builds them.

use std::path::Path;

use occt_bo::BooleanOp;
use occt_core::Curve3d;
use occt_math::{Ax1, Dir3, Point3, Vec3};
use occt_prim::{
    MakeExtrusion, MakePipeShell, MakeRevolved, MakeThruSections, MakeTwistedSweep, Profile, Rail,
};
use occt_topo::{BRepStore, SolidId};

use super::display::display;
use super::json::Value;
use super::nurbs::{self, Spline};
use super::shape::{self, part};
use super::{Refusal, require};
use crate::analysis::{Shape, check_shape};
use crate::exchange::{self, Body, ShapeSet};

const INVALID: &str = "B-Rep 檢查失敗";
const BAD_PROFILE: &str = "封閉輪廓無效";
const BAD_SECTION: &str = "截面不合法";

fn point(value: &Value) -> Result<Point3, Refusal> {
    let [x, y, z] = value.tuple()?;
    Ok(Point3::new(x, y, z))
}

fn is_arc(section: &Value) -> Result<bool, Refusal> {
    Ok(section.field("kind")?.str()? == "arc")
}

/// The distinct corners of a polygon section, lifted by `z`.
fn corners(section: &Value, z: f64) -> Result<Vec<Point3>, Refusal> {
    let mut out: Vec<Point3> = Vec::new();
    for value in section.field("points")?.arr()? {
        let p = point(value)? + Vec3::new(0.0, 0.0, z);
        if out.last().is_none_or(|q| q.distance(p) > 1e-7) {
            out.push(p);
        }
    }
    if out.len() > 1 && out[0].distance(out[out.len() - 1]) <= 1e-7 {
        out.pop();
    }
    require((3..=512).contains(&out.len()), BAD_PROFILE)?;
    Ok(out)
}

/// `profile(data, z)`: a circle about +Z or a closed polygon.
fn profile(section: &Value, z: f64) -> Result<Profile, Refusal> {
    let made = if is_arc(section)? {
        let center = point(section.field("center")?)? + Vec3::new(0.0, 0.0, z);
        let radius = section.field("radius")?.num()?;
        require(radius > 1e-7, BAD_PROFILE)?;
        Profile::circle(center, Dir3::Z, radius)
    } else {
        Profile::polygon(&corners(section, z)?)
    };
    made.map_err(|e| Refusal::kernel(BAD_PROFILE, &e))
}

/// Twice the area the corner `c` leaves to the left of the line `a`-`b`.
fn turn(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

fn crosses(a: [f64; 2], b: [f64; 2], c: [f64; 2], d: [f64; 2], eps: f64) -> bool {
    let side = |x: f64| {
        if x > eps {
            1
        } else if x < -eps {
            -1
        } else {
            0
        }
    };
    let (p, q) = (side(turn(a, b, c)), side(turn(a, b, d)));
    let (r, s) = (side(turn(c, d, a)), side(turn(c, d, b)));
    let within = |a: [f64; 2], b: [f64; 2], p: [f64; 2]| {
        (0..2).all(|k| p[k] >= a[k].min(b[k]) - 1e-9 && p[k] <= a[k].max(b[k]) + 1e-9)
    };
    (p * q < 0 && r * s < 0)
        || (p == 0 && within(a, b, c))
        || (q == 0 && within(a, b, d))
        || (r == 0 && within(c, d, a))
        || (s == 0 && within(c, d, b))
}

/// The face check of a polygon section: planar, with an area, not crossing
/// itself. `BRepBuilderAPI_MakeFace` and `BRepCheck_Analyzer` in the worker.
fn planar_face(section: &Value) -> Result<(), Refusal> {
    if is_arc(section)? {
        return Ok(());
    }
    let points = corners(section, 0.0)?;
    let origin = points[0];
    let sum = points[1..].windows(2).fold(Vec3::ZERO, |sum, w| {
        sum + (w[0] - origin).cross(w[1] - origin)
    });
    let size = points
        .iter()
        .map(|p| p.distance(origin))
        .fold(0.0, f64::max);
    require(sum.norm() > 1e-9 * size * size, BAD_SECTION)?;
    let normal = sum * (1.0 / sum.norm());
    require(
        points
            .iter()
            .all(|&p| (p - origin).dot(normal).abs() <= 1e-7 * size.max(1.0)),
        BAD_SECTION,
    )?;
    // Drop the coordinate the normal points along most.
    let n = [normal.x.abs(), normal.y.abs(), normal.z.abs()];
    let flat: Vec<[f64; 2]> = points
        .iter()
        .map(|p| {
            if n[0] >= n[1] && n[0] >= n[2] {
                [p.y, p.z]
            } else if n[1] >= n[2] {
                [p.z, p.x]
            } else {
                [p.x, p.y]
            }
        })
        .collect();
    let count = flat.len();
    let eps = 1e-9 * size * size;
    for i in 0..count {
        for j in i + 2..count {
            if i == 0 && j == count - 1 {
                continue;
            }
            let (a, b) = (flat[i], flat[(i + 1) % count]);
            let (c, d) = (flat[j], flat[(j + 1) % count]);
            require(!crosses(a, b, c, d, eps), BAD_SECTION)?;
        }
    }
    Ok(())
}

fn section(sections: &[Value], i: usize) -> Result<&Value, Refusal> {
    sections.get(i).ok_or_else(|| Refusal::new("缺少來源曲線"))
}

fn open_path(rail: &Value) -> Result<Rail, Refusal> {
    let failed = "路徑掃掠失敗，請檢查轉角及截面大小";
    if rail.field("kind")?.str()? == "nurbs" {
        let curve = Spline::read(rail)?.curve()?;
        let domain = curve.domain();
        require(
            curve.point(domain.start).distance(curve.point(domain.end)) > 1e-7,
            "路徑需為開放曲線",
        )?;
        return Ok(Rail::Spline(curve));
    }
    let points = rail
        .field("points")?
        .arr()?
        .iter()
        .map(point)
        .collect::<Result<Vec<_>, _>>()?;
    require(
        points.windows(2).all(|w| w[0].distance(w[1]) > 1e-7),
        "路徑點重複",
    )?;
    Rail::polyline(&points).map_err(|e| Refusal::kernel(failed, &e))
}

/// Whether a rail is smooth enough to twist along.
fn twistable(rail: &Value) -> Result<bool, Refusal> {
    if rail.field("kind")?.str()? != "nurbs" {
        return Ok(rail.field("points")?.arr()?.len() == 2);
    }
    let degree = rail.field("degree")?.num()? as usize;
    let knots = rail.field("knots")?.nums()?;
    let inner = knots
        .get(degree + 1..knots.len().saturating_sub(degree + 1))
        .unwrap_or(&[]);
    Ok(degree >= 2
        && inner
            .iter()
            .all(|v| knots.iter().filter(|&k| k == v).count() < degree))
}

/// The middle of a section: a circle's centre or the box centre of a polygon.
fn middle(data: &Value) -> Result<Point3, Refusal> {
    if let Some(center) = data.get("center") {
        return point(center);
    }
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for value in data.field("points")?.arr()? {
        let p: [f64; 3] = value.tuple()?;
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    let c: [f64; 3] = std::array::from_fn(|k| (lo[k] + hi[k]) / 2.0);
    Ok(Point3::new(c[0], c[1], c[2]))
}

fn pipe(
    store: &mut BRepStore,
    data: &Value,
    path: &Value,
    angles: &[f64],
) -> Result<SolidId, Refusal> {
    let rail = open_path(path)?;
    let center = middle(data)?;
    let (roll, twist) = match angles {
        [] => (0.0, 0.0),
        &[roll, twist] => (roll.to_radians(), twist.to_radians()),
        _ => return Err(Refusal::new("路徑掃掠需起始角與扭轉量")),
    };
    let shape = profile(data, 0.0)?;
    if !is_arc(data)? {
        let level = corners(data, 0.0)?;
        require(
            level.iter().all(|p| (p.z - level[0].z).abs() <= 1e-8),
            "unsupported：occt-forma 尚未支援不在 XY 平面的掃掠截面",
        )?;
    }
    if twist != 0.0 {
        require(!is_arc(data)?, "整圓旋轉不改變外形，請使用非圓截面")?;
        require(twistable(path)?, "扭轉需平滑 NURBS 或直線")?;
        return MakeTwistedSweep::new(shape, center, rail, roll, twist)
            .build(store)
            .map(|out| out.solid)
            .map_err(|e| Refusal::kernel("扭轉掃掠失敗，請縮小截面或調整角度", &e));
    }
    let failed = "路徑掃掠失敗，請檢查轉角及截面大小";
    let placed = rail
        .placement(center, roll)
        .and_then(|trsf| shape.transformed(&trsf))
        .map_err(|e| Refusal::kernel(failed, &e))?;
    MakePipeShell::new(placed, rail)
        .build(store)
        .map(|out| out.solid)
        .map_err(|e| Refusal::kernel(failed, &e))
}

/// Builds the solid of one of the swept kinds.
fn swept(store: &mut BRepStore, kind: &str, cfg: &Value) -> Result<SolidId, Refusal> {
    let args = cfg.field("values")?.nums()?;
    require(args.iter().all(|x| x.is_finite()), "來源或參數無效")?;
    let sections = cfg.field("sections")?.arr()?;
    let wrong = || Refusal::new("精確建模參數不符");
    match kind {
        "pipe" => pipe(store, section(sections, 0)?, cfg.field("rail")?, &args),
        "loft" => {
            let &pitch = args.first().ok_or_else(wrong)?;
            require(
                (2..=12).contains(&sections.len()),
                "放樣失敗，請確認截面順序與方向",
            )?;
            let profiles = sections
                .iter()
                .enumerate()
                .map(|(i, data)| profile(data, i as f64 * pitch))
                .collect::<Result<Vec<_>, _>>()?;
            MakeThruSections::new(profiles)
                .build(store)
                .map(|out| out.solid)
                .map_err(|e| Refusal::kernel("放樣失敗，請確認截面順序與方向", &e))
        }
        _ => {
            let data = section(sections, 0)?;
            let shape = profile(data, 0.0)?;
            planar_face(data)?;
            let made = if kind == "sweep" {
                let &[x, y, z] = &args[..] else {
                    return Err(wrong());
                };
                MakeExtrusion::new(shape, Vec3::new(x, y, z)).build(store)
            } else {
                let &[at, angle] = &args[..] else {
                    return Err(wrong());
                };
                require(angle > 0.0 && angle <= 360.0, "精確建模參數不符")?;
                let axis = Ax1 {
                    origin: Point3::new(at, 0.0, 0.0),
                    direction: Dir3::Y,
                };
                MakeRevolved::new(shape, axis, angle.to_radians()).build(store)
            };
            made.map(|out| out.solid)
                .map_err(|e| Refusal::kernel(INVALID, &e))
        }
    }
}

/// The exact boolean of the two operands, leaving only the result in `set`.
fn boolean(set: &mut ShapeSet, kind: &str, cfg: &Value) -> Result<(), Refusal> {
    let [a, b] = cfg.field("operands")?.arr()? else {
        return Err(Refusal::new("布林需兩個不同物件"));
    };
    let mut operands = Vec::new();
    for data in [a, b] {
        let range = shape::load_placed(set, data)?;
        operands.push(shape::single(set, range)?);
    }
    let op = match kind {
        "cut" => BooleanOp::Cut,
        "union" => BooleanOp::Fuse,
        _ => BooleanOp::Common,
    };
    let (a, b) = (operands[0], operands[1]);
    let found = exchange::combine(set, a..a + 1, b..b + 1, op).map_err(|e| {
        if e.to_string().contains("the boolean result is empty") {
            Refusal::new("空白布林結果")
        } else {
            Refusal::kernel("布林運算失敗", &e)
        }
    })?;
    set.parts = found
        .solids
        .into_iter()
        .map(|id| part(Body::Solid(id)))
        .collect();
    Ok(())
}

pub(super) fn precision(cfg: &Value, dir: &Path) -> Result<(), Refusal> {
    let kind = cfg.field("kind")?.str()?;
    let tolerance = cfg.field("tolerance")?.num()?;
    let mut set = shape::empty();
    match kind {
        "surface" => {
            nurbs::net(&mut set, cfg.field("net")?)?;
            // Crossing or stray trim loops show only in the geometric check.
            for p in &set.parts {
                let shape = match p.body {
                    Body::Solid(id) => Shape::Solid(id),
                    Body::Shell(id) => Shape::Shell(id),
                };
                let checked =
                    check_shape(&set.store, shape).map_err(|e| Refusal::kernel(INVALID, &e))?;
                require(checked.problems.is_empty(), INVALID)?;
            }
        }
        "cut" | "union" | "common" => boolean(&mut set, kind, cfg)?,
        "pipe" | "loft" | "sweep" | "revolve" => {
            let solid = swept(&mut set.store, kind, cfg)?;
            set.parts.push(part(Body::Solid(solid)));
        }
        _ => return Err(Refusal::new("精確建模參數不符")),
    }
    let all = 0..set.parts.len();
    require(shape::is_valid(&mut set, all.clone())?, INVALID)?;
    if kind != "surface" {
        shape::single(&mut set, all)?;
    }
    display(&mut set, tolerance, dir)
}
