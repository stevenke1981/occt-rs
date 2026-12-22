//! Cut, add and intersect between two sets of solids through the exact kernel.

use std::ops::Range;

use occt_bo::{BooleanOp, boolean_solids_exact};
use occt_core::{KernelError, KernelResult};
use occt_math::{BBox3, Tolerance};
use occt_topo::{BRepStore, SolidId, validate_solid};

use super::canonical;
use super::load::unsupported;
use super::measure::measure;
use super::{Body, ShapeSet};

/// Largest face count of one operand.
const MAX_FACES: usize = 4096;
/// Largest number of solids in a result.
const MAX_SOLIDS: usize = 256;

#[derive(Debug, Clone, Default)]
pub struct Combined {
    pub solids: Vec<SolidId>,
    pub volume: f64,
    pub area: f64,
}

#[derive(Clone, Copy)]
struct Item {
    id: SolidId,
    bbox: BBox3,
    volume: f64,
}

fn item(store: &mut BRepStore, id: SolidId) -> KernelResult<Item> {
    let properties = measure(store, id)?;
    if !(properties.volume > 0.0) {
        return Err(KernelError::InvalidTopology {
            detail: "a solid has no positive volume".into(),
        });
    }
    Ok(Item {
        id,
        bbox: super::body_bbox(store, Body::Solid(id))?,
        volume: properties.volume,
    })
}

fn near(a: &Item, b: &Item) -> bool {
    let (p, q, t) = (&a.bbox, &b.bbox, 1e-6);
    p.min.x <= q.max.x + t
        && q.min.x <= p.max.x + t
        && p.min.y <= q.max.y + t
        && q.min.y <= p.max.y + t
        && p.min.z <= q.max.z + t
        && q.min.z <= p.max.z + t
}

fn operand(set: &mut ShapeSet, parts: Range<usize>) -> KernelResult<Vec<Item>> {
    let mut out = Vec::new();
    let mut faces = 0;
    for index in parts {
        let Body::Solid(id) = set.parts[index].body else {
            return Err(unsupported("boolean operations require closed solids"));
        };
        let report = validate_solid(&set.store, id)?;
        if !report.is_closed_manifold {
            return Err(KernelError::InvalidTopology {
                detail: "an input solid is not a closed manifold".into(),
            });
        }
        faces += report.face_count;
        let id = canonical::solid(&mut set.store, id)?.unwrap_or(id);
        out.push(item(&mut set.store, id)?);
    }
    if out.is_empty() || faces > MAX_FACES {
        return Err(unsupported(
            "each operand needs at least one solid and at most 4096 faces",
        ));
    }
    Ok(out)
}

fn run(store: &mut BRepStore, a: &Item, b: &Item, op: BooleanOp) -> KernelResult<Vec<Item>> {
    let found = boolean_solids_exact(store, a.id, b.id, op, Tolerance::STANDARD)
        .map_err(|error| explain(store, [a.id, b.id], error))?;
    let items = found
        .into_iter()
        .map(|id| item(store, id))
        .collect::<KernelResult<Vec<_>>>()?;
    // A result outside these bounds is wrong, whatever produced it.
    let total: f64 = items.iter().map(|i| i.volume).sum();
    let slack = 1e-6 * (a.volume + b.volume);
    let (low, high) = match op {
        BooleanOp::Cut => (a.volume - b.volume, a.volume),
        BooleanOp::Common => (0.0, a.volume.min(b.volume)),
        BooleanOp::Fuse => (a.volume.max(b.volume), a.volume + b.volume),
    };
    if total < low - slack || total > high + slack {
        return Err(unsupported(format!(
            "the boolean result has an impossible volume {total}, outside {low}..{high}"
        )));
    }
    Ok(items)
}

/// Names the cause when an operand has faces no exact boolean handles.
fn explain(store: &BRepStore, solids: [SolidId; 2], error: KernelError) -> KernelError {
    let spline = solids.iter().any(|&id| {
        store.solid_faces(id).is_ok_and(|faces| {
            faces.iter().any(|f| {
                store
                    .face(f.id)
                    .is_ok_and(|face| face.surface.descriptor().is_none())
            })
        })
    });
    match error {
        KernelError::UnsupportedOperation { .. } if spline => unsupported(
            "exact booleans on solids with free-form, extruded or revolved faces \
             are not supported",
        ),
        other => other,
    }
}

/// Solids of one operand must not share volume, or the result is ambiguous.
fn disjoint(store: &mut BRepStore, items: &[Item]) -> KernelResult<()> {
    for (i, a) in items.iter().enumerate() {
        for b in &items[i + 1..] {
            if near(a, b) && !run(store, a, b, BooleanOp::Common)?.is_empty() {
                return Err(unsupported("solids within one operand overlap"));
            }
        }
    }
    Ok(())
}

/// The solid as its STEP form loads, so that meshing, properties and writing
/// treat a result like any imported shape.
fn imported(store: &mut BRepStore, id: SolidId) -> KernelResult<SolidId> {
    let text = occt_io::write_step_solids(store, &[id], "result")?;
    occt_io::read_step_solid(&text, store)
}

/// Combines the solids of parts `a` with those of parts `b`.
pub fn combine(
    set: &mut ShapeSet,
    a: Range<usize>,
    b: Range<usize>,
    op: BooleanOp,
) -> KernelResult<Combined> {
    let left = operand(set, a)?;
    let right = operand(set, b)?;
    let store = &mut set.store;
    disjoint(store, &left)?;
    disjoint(store, &right)?;
    let result = match op {
        BooleanOp::Cut => {
            let mut out = Vec::new();
            for a in &left {
                let mut pieces = vec![*a];
                for b in &right {
                    let mut next = Vec::new();
                    for piece in pieces {
                        if near(&piece, b) {
                            next.extend(run(store, &piece, b, op)?);
                        } else {
                            next.push(piece);
                        }
                    }
                    pieces = next;
                }
                out.extend(pieces);
            }
            out
        }
        BooleanOp::Common => {
            let mut out = Vec::new();
            for a in &left {
                for b in right.iter().filter(|b| near(a, b)) {
                    out.extend(run(store, a, b, op)?);
                }
            }
            out
        }
        BooleanOp::Fuse => {
            let mut out = left;
            for b in right {
                let mut current = b;
                let mut i = 0;
                while i < out.len() {
                    if near(&out[i], &current) {
                        let merged = run(store, &out[i], &current, op)?;
                        if let [one] = merged[..] {
                            out.remove(i);
                            current = one;
                            i = 0;
                            continue;
                        }
                    }
                    i += 1;
                }
                out.push(current);
            }
            out
        }
    };
    if result.is_empty() {
        return Err(unsupported("the boolean result is empty"));
    }
    if result.len() > MAX_SOLIDS {
        return Err(unsupported("the boolean result has more than 256 solids"));
    }
    let mut out = Combined::default();
    for item in result {
        let id = imported(&mut set.store, item.id)?;
        let topology = validate_solid(&set.store, id)?;
        if !topology.is_closed_manifold {
            return Err(unsupported("a boolean result is not a closed manifold"));
        }
        let properties = measure(&set.store, id)?;
        out.volume += properties.volume;
        out.area += properties.area;
        out.solids.push(id);
    }
    Ok(out)
}
