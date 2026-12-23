//! General boundary-representation Boolean for solids bounded by planes,
//! cylinders, cones, spheres and tori meeting transversally.
//!
//! Curves of both operands go into one shared vertex and edge pool, every face
//! is split by a planar arrangement in its parameter space, and each region is
//! classified against the other solid with exact ray casting. Degeneracies are
//! reported as errors; nothing is approximated by a mesh.

mod arrange;
mod build;
mod cdt;
mod curve;
mod faces;
mod inside;
mod load;
mod measure;
mod mesh;
mod nurbs;
mod pool;
mod setup;
mod split;
mod ssi;
mod surf;
mod trace;
mod traced;

pub use mesh::tessellate_trimmed_solid;

use occt_core::{KernelError, KernelResult};
use occt_math::{Point3, Tolerance};
use occt_topo::{BRepStore, SolidId};

use crate::BooleanOp;
use build::OutFace;
use inside::{Trim, Where};
use pool::Pool;

pub(super) fn unsupported(reason: &str) -> KernelError {
    KernelError::UnsupportedOperation {
        detail: format!("general boolean: {reason}"),
    }
}

/// Pool, selected faces and the points where the operands only touch.
type Evaluated = (Pool, Vec<OutFace>, Vec<Point3>);

/// Splits every face and returns the selected regions.
fn evaluate(
    store: &BRepStore,
    a: SolidId,
    b: Option<(SolidId, BooleanOp)>,
    attempt: usize,
) -> KernelResult<Evaluated> {
    let mut pool = Pool::default();
    let mut faces = Vec::new();
    load::solid(store, &mut pool, a, 0, &mut faces)?;
    if let Some((b, _)) = b {
        load::solid(store, &mut pool, b, 1, &mut faces)?;
    }
    let mut model = setup::model(pool, faces, attempt)?;
    split::seams(&mut model)?;
    let contacts = if b.is_some() {
        split::operands(&mut model)?
    } else {
        split::Contacts::default()
    };
    model.pool.finish()?;
    let mut reach: f64 = 1.0;
    for p in &model.patches {
        reach = reach.max(p.bbox.max.distance(Point3::ORIGIN));
        reach = reach.max(p.bbox.min.distance(Point3::ORIGIN));
    }
    let mut out = Vec::new();
    for index in 0..model.faces.len() {
        let (halves, regions) = faces::regions(&mut model, &contacts, index)?;
        let side = model.faces[index].side;
        let surf = model.faces[index].surf.clone();
        let sense = model.faces[index].sense;
        let others: Vec<usize> = (0..model.faces.len())
            .filter(|&i| model.faces[i].side != side)
            .collect();
        for region in regions {
            let mut keep = true;
            let mut flip = false;
            if let Some((_, op)) = b {
                let trims: Vec<&Trim> = others.iter().map(|&i| &model.trims[i]).collect();
                // A sample sitting on a face that only grazes this one says
                // nothing about the region, so take the next one.
                let mut sample = None;
                for q in arrange::interiors(&surf, &halves, &region)?
                    .into_iter()
                    .take(12)
                {
                    let p = surf.point(q[0], q[1]);
                    let place = inside::point_in_solid(&trims, p, 4.0 * reach)?;
                    let grazing = match place {
                        Where::On(i) => {
                            let other = &model.faces[others[i]].surf;
                            let (m, n) = (surf.gradient(p), other.gradient(p));
                            surf.same_surface(other, 1e-7).is_none()
                                && m.cross(n).norm() < 1e-2 * m.norm() * n.norm()
                        }
                        _ => false,
                    };
                    sample = Some((q, p, place));
                    if !grazing {
                        break;
                    }
                }
                let (q, p, place) =
                    sample.ok_or_else(|| unsupported("face region is too thin to classify"))?;
                keep = match place {
                    Where::On(i) => {
                        let other = &model.faces[others[i]];
                        if surf.same_surface(&other.surf, 1e-7).is_none() {
                            return Err(unsupported("a face region lies on the other boundary"));
                        }
                        let outward = |s: bool| if s { 1.0 } else { -1.0 };
                        let same = surf.normal(q[0], q[1]).dot(other.surf.gradient(p))
                            * outward(sense)
                            * outward(other.sense)
                            > 0.0;
                        match op {
                            BooleanOp::Fuse | BooleanOp::Common => same && side == 0,
                            BooleanOp::Cut => !same && side == 0,
                        }
                    }
                    Where::In => match op {
                        BooleanOp::Fuse => false,
                        BooleanOp::Common => true,
                        BooleanOp::Cut => side == 1,
                    },
                    Where::Out => match op {
                        BooleanOp::Fuse => true,
                        BooleanOp::Common => false,
                        BooleanOp::Cut => side == 0,
                    },
                };
                flip = op == BooleanOp::Cut && side == 1;
            }
            if !keep {
                continue;
            }
            let mut picked = Vec::new();
            let loops = region
                .loops
                .iter()
                .map(|cycle| {
                    cycle
                        .iter()
                        .map(|&h| {
                            picked.push(halves[h].clone());
                            picked.len() - 1
                        })
                        .collect()
                })
                .collect();
            out.push(OutFace {
                surf: surf.clone(),
                sense: sense != flip,
                halves: picked,
                loops,
            });
        }
    }
    Ok((model.pool, out, contacts.touches))
}

/// Runs `evaluate` with successive seam placements until one is unambiguous.
fn attempts(
    store: &BRepStore,
    a: SolidId,
    b: Option<(SolidId, BooleanOp)>,
) -> KernelResult<Evaluated> {
    let mut first = None;
    for attempt in 0..3 {
        match evaluate(store, a, b, attempt) {
            Ok(result) => return Ok(result),
            Err(error @ KernelError::UnsupportedOperation { .. }) => {
                first.get_or_insert(error);
            }
            Err(error) => return Err(error),
        }
    }
    Err(first.unwrap_or_else(|| unsupported("no seam placement succeeded")))
}

/// General exact Boolean of two closed solids, bypassing the special cases of
/// [`crate::boolean_solids_exact`]. Returns one handle per connected solid.
pub fn general_boolean_solids(
    store: &mut BRepStore,
    a: SolidId,
    b: SolidId,
    op: BooleanOp,
    tol: Tolerance,
) -> KernelResult<Vec<SolidId>> {
    if !(tol.confusion > 0.0 && tol.confusion <= 1e-5) {
        return Err(unsupported("tolerance outside the supported range"));
    }
    for id in [a, b] {
        super::check_solid(store, id, tol)?;
    }
    let (pool, faces, touches) = attempts(store, a, Some((b, op)))?;
    let out = if faces.is_empty() {
        Vec::new()
    } else {
        build::write(store, &pool, &faces, &touches)?
    };
    for &id in &out {
        super::check_solid(store, id, tol)?;
    }
    Ok(out)
}

/// Exact `[volume, area]` of a solid with analytic faces, computed from its
/// trimmed surfaces without tessellation.
pub fn exact_solid_measure(store: &BRepStore, solid: SolidId) -> KernelResult<[f64; 2]> {
    let (pool, faces, _) = attempts(store, solid, None)?;
    let center = pool.verts.points.first().copied().unwrap_or(Point3::ORIGIN);
    let mut total = [0.0; 2];
    for face in &faces {
        let [v, a] = face.measure(&pool, center, true);
        total[0] += v;
        total[1] += a;
    }
    Ok(total)
}
