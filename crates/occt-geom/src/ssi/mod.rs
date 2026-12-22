//! Traced surface-surface intersection for arbitrary parametric surfaces
//! (`IntPatch` / `GeomAPI_IntSS`).
//!
//! Pipeline: bounding-volume subdivision of both surfaces (rational Bezier
//! hulls for NURBS), then on every surviving patch pair a Newton seed on the
//! intersection, on the domain boundaries and at collinear-normal points;
//! finally each curve is traced once with curvature-controlled steps.
//!
//! What is found (`h` is `model size / resolution`, by default 1/48 of the
//! smaller surface's bounding-box diagonal):
//! - every branch that reaches a domain boundary;
//! - loops and branches spanning `h` or more;
//! - smaller loops, through the collinear-normal point they enclose, as long as
//!   the surfaces overlap there by more than the tolerance (shallower ones are
//!   reported as contact points). This relies on Newton converging from a
//!   nearby patch, so several features closer together than `h` are not
//!   guaranteed to be separated; raise `resolution` for those.
//!
//! Patches are discarded with control-hull bounds for NURBS and with sampled
//! second-difference margins otherwise; near-parallel pairs are additionally
//! discarded when their sampled signed distance stays clear of zero. The last
//! two are safety margins, not proofs, for surfaces that oscillate within a
//! patch.

mod bounds;
mod critical;
mod march;
mod seeds;
mod surf;
mod trace;
mod types;

pub use types::{
    BranchEnd, BranchKind, ContactKind, ContactPoint, IntersectionStatus, OverlapRegion,
    SurfaceSample, SurfaceTraceOptions, TracedBranch, TracedIntersection,
};

use occt_core::{KernelError, KernelResult, Surface};
use occt_math::{BBox3, Tolerance};

use march::{Marcher, Pole, Singular};
use surf::{Pair, Surf};

/// Intersects two surfaces, returning curves with parameters on both, contact
/// points and coincident regions. See [`TracedBranch`] for conventions.
pub fn intersect_surfaces_traced(
    s1: &dyn Surface,
    s2: &dyn Surface,
    tol: Tolerance,
) -> KernelResult<TracedIntersection> {
    intersect_surfaces_traced_with_options(s1, s2, tol, SurfaceTraceOptions::default())
}

fn extent(s: &dyn Surface) -> f64 {
    let d = s.domain();
    let points = (0..=12).flat_map(|i| {
        (0..=12).map(move |j| (d.u.lerp(i as f64 / 12.0), d.v.lerp(j as f64 / 12.0)))
    });
    BBox3::from_points(points.map(|(u, v)| s.point(u, v))).map_or(0.0, |b| b.size().norm())
}

/// [`intersect_surfaces_traced`] with explicit accuracy controls.
pub fn intersect_surfaces_traced_with_options(
    s1: &dyn Surface,
    s2: &dyn Surface,
    tol: Tolerance,
    opts: SurfaceTraceOptions,
) -> KernelResult<TracedIntersection> {
    let positive = |v: f64| v.is_finite() && v > 0.0;
    if !positive(tol.confusion)
        || !positive(opts.chord_tolerance)
        || !positive(opts.max_angle)
        || opts.max_angle > 0.5
        || opts.resolution < 4
        || opts.max_points < 16
    {
        return Err(KernelError::InvalidParameter {
            context: "intersect_surfaces_traced",
            detail: "tolerances must be > 0, max_angle <= 0.5, resolution >= 4, max_points >= 16"
                .to_owned(),
        });
    }
    let scale = extent(s1).min(extent(s2));
    if !positive(scale) {
        return Err(KernelError::DegenerateGeometry {
            context: "intersect_surfaces_traced(surface without extent)",
        });
    }
    let closure = tol.confusion.max(1e-9 * scale);
    let pair = Pair {
        a: Surf::new(s1, closure),
        b: Surf::new(s2, closure),
    };
    let marcher = Marcher {
        pair,
        scale,
        tol: tol.confusion,
        max_step: scale / 40.0,
        chord: opts.chord_tolerance * scale,
        max_angle: opts.max_angle,
        max_points: opts.max_points,
    };
    let mut tracer = Tracer {
        marcher,
        singular: Vec::new(),
        poles: Vec::new(),
        out: TracedIntersection {
            branches: Vec::new(),
            contacts: Vec::new(),
            overlaps: Vec::new(),
            complete: true,
        },
    };
    let leaf = scale / opts.resolution as f64;
    let seeds = tracer.search(leaf);
    tracer.find_poles();
    tracer.trace(seeds, leaf);
    Ok(tracer.out)
}

struct Tracer<'a> {
    marcher: Marcher<'a>,
    singular: Vec<Singular>,
    poles: Vec<Pole>,
    out: TracedIntersection,
}
