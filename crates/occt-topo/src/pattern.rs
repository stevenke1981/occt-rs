//! Repeated, independent B-Rep placements. Each transform is relative to the seed.

use crate::{BRepStore, SolidId, transform_solid};
use occt_core::{KernelError, KernelResult};
use occt_math::{Ax1, Dir3, Point3, Trsf, Vec3};

/// Places `count` solids at offsets `i * step`. Entry zero is the original seed.
pub fn linear_pattern(
    store: &mut BRepStore,
    seed: SolidId,
    step: Vec3,
    count: usize,
) -> KernelResult<Vec<SolidId>> {
    if !step.is_finite()
        || (count > 1 && step == Vec3::ZERO)
        || !(step * count.saturating_sub(1) as f64).is_finite()
    {
        return Err(KernelError::InvalidParameter {
            context: "linear_pattern",
            detail: "expected a finite displacement and nonzero spacing for copies".into(),
        });
    }
    pattern(store, seed, count, |i| Trsf::translation(step * i as f64))
}

/// Rotates about a world-space axis by `i * step_rad`, including the original
/// seed at index zero. Use `TAU / count` for a full circle without a duplicate.
pub fn circular_pattern(
    store: &mut BRepStore,
    seed: SolidId,
    axis: Ax1,
    step_rad: f64,
    count: usize,
) -> KernelResult<Vec<SolidId>> {
    if !axis.origin.is_finite()
        || !step_rad.is_finite()
        || (count > 1 && step_rad == 0.0)
        || !(step_rad * count.saturating_sub(1) as f64).is_finite()
    {
        return Err(KernelError::InvalidParameter {
            context: "circular_pattern",
            detail: "expected a finite axis and angular span and nonzero spacing for copies".into(),
        });
    }
    pattern(store, seed, count, |i| {
        Trsf::rotation(axis, step_rad * i as f64)
    })
}

fn pattern(
    store: &mut BRepStore,
    seed: SolidId,
    count: usize,
    placement: impl Fn(usize) -> Trsf,
) -> KernelResult<Vec<SolidId>> {
    store.solid(seed)?;
    let mut ids = Vec::new();
    if count == 0 || ids.try_reserve_exact(count).is_err() {
        return Err(KernelError::InvalidParameter {
            context: "pattern",
            detail: "count must be positive and fit in memory".into(),
        });
    }
    ids.push(seed);
    for i in 1..count {
        ids.push(transform_solid(store, seed, &placement(i))?);
    }
    Ok(ids)
}

/// Reflects the seed across a plane, preserving outward face orientations.
pub fn mirror_solid(
    store: &mut BRepStore,
    seed: SolidId,
    origin: Point3,
    normal: Dir3,
) -> KernelResult<SolidId> {
    transform_solid(store, seed, &Trsf::mirror_plane(origin, normal))
}
