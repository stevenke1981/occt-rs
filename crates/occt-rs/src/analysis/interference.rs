//! Interference audit over many bodies: a median bounding-volume hierarchy
//! finds the near pairs, exact distance decides them, and the exact boolean
//! measures the common volume of those in contact.

use occt_core::KernelResult;
use occt_math::{Point3, Tolerance};
use occt_topo::{BRepStore, SolidId};

use super::{CONTACT, PreparedShape, Shape, unsupported};

/// Common volumes up to this are contact rather than overlap.
const VOLUME: f64 = 1e-12;

#[derive(Debug, Clone, PartialEq)]
pub enum InterferenceStatus {
    /// Apart, but by no more than the requested gap.
    Clearance,
    /// Touching with no common volume.
    Contact,
    Overlap,
    /// Touching or overlapping, and the common volume could not be computed.
    Unknown(String),
}

#[derive(Debug, Clone)]
pub struct Interference {
    /// Indices into the audited list, smaller first.
    pub pair: [usize; 2],
    pub status: InterferenceStatus,
    pub distance: f64,
    pub volume: f64,
    pub witnesses: [Point3; 2],
}

#[derive(Debug, Clone, Default)]
pub struct Audit {
    pub objects: usize,
    /// All unordered pairs.
    pub pairs: usize,
    /// Pairs the hierarchy could not separate by more than the gap.
    pub candidates: usize,
    pub issues: Vec<Interference>,
}

type Corners = [Point3; 2];

struct Tree {
    bounds: Corners,
    content: Result<usize, Box<[Tree; 2]>>,
}

fn coordinates(p: Point3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

fn union(boxes: &[Corners], ids: &[usize]) -> Corners {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for &i in ids {
        for k in 0..3 {
            lo[k] = lo[k].min(coordinates(boxes[i][0])[k]);
            hi[k] = hi[k].max(coordinates(boxes[i][1])[k]);
        }
    }
    [lo, hi].map(|c| Point3::new(c[0], c[1], c[2]))
}

fn build(boxes: &[Corners], ids: &mut [usize]) -> Tree {
    let bounds = union(boxes, ids);
    if ids.len() == 1 {
        return Tree {
            bounds,
            content: Ok(ids[0]),
        };
    }
    let size = |k: usize| coordinates(bounds[1])[k] - coordinates(bounds[0])[k];
    let axis = (0..3)
        .max_by(|&a, &b| size(a).total_cmp(&size(b)))
        .unwrap_or(0);
    let centre = |i: usize| coordinates(boxes[i][0])[axis] + coordinates(boxes[i][1])[axis];
    ids.sort_by(|&a, &b| centre(a).total_cmp(&centre(b)));
    let (left, right) = ids.split_at_mut(ids.len() / 2);
    Tree {
        bounds,
        content: Err(Box::new([build(boxes, left), build(boxes, right)])),
    }
}

fn apart(a: &Corners, b: &Corners, gap: f64) -> bool {
    (0..3).any(|k| {
        coordinates(a[1])[k] + gap < coordinates(b[0])[k]
            || coordinates(b[1])[k] + gap < coordinates(a[0])[k]
    })
}

fn visit(a: &Tree, b: &Tree, same: bool, gap: f64, out: &mut Vec<[usize; 2]>) {
    if same {
        if let Err(children) = &a.content {
            let [l, r] = children.as_ref();
            visit(l, l, true, gap, out);
            visit(l, r, false, gap, out);
            visit(r, r, true, gap, out);
        }
        return;
    }
    if apart(&a.bounds, &b.bounds, gap) {
        return;
    }
    match (&a.content, &b.content) {
        (&Ok(i), &Ok(j)) => out.push([i.min(j), i.max(j)]),
        (Err(children), _) => {
            for child in children.iter() {
                visit(child, b, false, gap, out);
            }
        }
        (_, Err(children)) => {
            for child in children.iter() {
                visit(a, child, false, gap, out);
            }
        }
    }
}

fn common_volume(store: &mut BRepStore, a: SolidId, b: SolidId) -> KernelResult<f64> {
    let parts = occt_bo::boolean_solids_exact(
        store,
        a,
        b,
        occt_bo::BooleanOp::Common,
        Tolerance::STANDARD,
    )?;
    let mut volume = 0.0;
    for id in parts {
        let measured = occt_io::solid_properties(store, id)
            .map(|p| p.volume)
            .or_else(|error| {
                occt_bo::exact_solid_measure(store, id)
                    .map(|[v, _]| v)
                    .map_err(|_| error)
            })?;
        volume += measured.abs();
    }
    Ok(volume)
}

/// Reports every pair of solids closer than `gap`, touching or overlapping.
/// The boolean engine adds its results to `store`.
pub fn interference_audit(
    store: &mut BRepStore,
    solids: &[SolidId],
    gap: f64,
) -> KernelResult<Audit> {
    if !gap.is_finite() || gap < 0.0 {
        return Err(unsupported("the gap must be finite and not negative"));
    }
    let mut out = Audit {
        objects: solids.len(),
        pairs: solids.len() * solids.len().saturating_sub(1) / 2,
        ..Audit::default()
    };
    if solids.len() < 2 {
        return Ok(out);
    }
    let shapes: Vec<PreparedShape> = solids
        .iter()
        .map(|&id| PreparedShape::new(store, Shape::Solid(id)))
        .collect::<KernelResult<_>>()?;
    let boxes: Vec<Corners> = shapes.iter().map(PreparedShape::bounds).collect();
    let mut ids: Vec<usize> = (0..solids.len()).collect();
    let tree = build(&boxes, &mut ids);
    let reach = gap.max(CONTACT);
    let mut near = Vec::new();
    visit(&tree, &tree, true, reach + CONTACT, &mut near);
    near.sort_unstable();
    out.candidates = near.len();
    for pair @ [i, j] in near {
        let found = shapes[i].distance(&shapes[j])?;
        if found.distance > reach {
            continue;
        }
        let (status, volume) = if found.distance <= CONTACT {
            match common_volume(store, solids[i], solids[j]) {
                Ok(v) if v > VOLUME => (InterferenceStatus::Overlap, v),
                Ok(v) => (InterferenceStatus::Contact, v),
                Err(error) => (InterferenceStatus::Unknown(error.to_string()), 0.0),
            }
        } else {
            (InterferenceStatus::Clearance, 0.0)
        };
        out.issues.push(Interference {
            pair,
            status,
            distance: found.distance,
            volume,
            witnesses: [found.a.point, found.b.point],
        });
    }
    Ok(out)
}
