//! Result and option types of the traced surface-surface intersection.

use occt_core::{KernelResult, Surface};
use occt_math::{Point2, Point3, Tolerance, Vec3};

use super::surf::{Pair, Params, Surf};
use crate::surface_intersect::SurfaceIntersectionBranch;

/// One point of an intersection curve with its parameters on both surfaces.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfaceSample {
    /// Midpoint of `s1(uv1)` and `s2(uv2)`.
    pub point: Point3,
    pub uv1: Point2,
    pub uv2: Point2,
    /// Unit curve tangent in the direction of increasing sample index.
    pub tangent: Vec3,
}

/// Why a branch stops at one of its ends.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BranchEnd {
    /// The first and last samples are the same 3D point of a loop.
    Closed,
    /// On the boundary of a surface domain (includes a domain ending at a pole).
    Boundary,
    /// At a point where branches cross, or where tangential contact ends.
    Singular,
    /// The tracer could not continue; the result is incomplete.
    Stalled,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BranchKind {
    /// The surfaces cross along the curve.
    Transversal,
    /// The surfaces are tangent along the curve.
    Tangent,
}

/// One intersection curve.
///
/// Parameters on periodic directions are unwrapped: consecutive samples are
/// continuous and may leave the surface domain by whole periods (use
/// [`TracedBranch::split_at_seams`] for in-domain pieces). A closed branch
/// repeats its first 3D point at the end, with parameters that may differ from
/// the first by whole periods. Where a curve runs through a pole, the pole
/// appears as two consecutive samples with equal `point` and different
/// parameters (a degenerate edge in parameter space).
///
/// Transversal branches are oriented along `n1 x n2`, except that the sense
/// flips between the two sides of a singular point.
#[derive(Debug, Clone, PartialEq)]
pub struct TracedBranch {
    pub samples: Vec<SurfaceSample>,
    pub closed: bool,
    pub kind: BranchKind,
    pub start: BranchEnd,
    pub end: BranchEnd,
    /// Largest `|s1(uv1) - s2(uv2)|` over the samples.
    pub max_residual: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ContactKind {
    /// Isolated point of tangency (or a single boundary touch).
    Touch,
    /// Branches cross here; their ends meet at this point.
    Crossing,
    /// Higher-order tangency that could not be classified further.
    Degenerate,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ContactPoint {
    pub sample: SurfaceSample,
    pub kind: ContactKind,
}

/// A region where the two surfaces coincide within tolerance. The parameter
/// boxes bound the cells found coincident; they are not an exact trim of the
/// shared region, whose outline has to be derived from the domain boundaries.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OverlapRegion {
    pub uv1_min: Point2,
    pub uv1_max: Point2,
    pub uv2_min: Point2,
    pub uv2_max: Point2,
    /// Whether `du x dv` of the two surfaces points the same way.
    pub same_orientation: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IntersectionStatus {
    /// The surfaces do not meet within tolerance.
    Disjoint,
    /// Transversal curves (there may be contacts and tangent curves as well).
    Curves,
    /// Only tangential contact.
    Tangential,
    /// The surfaces share a region.
    Overlapping,
    /// Nothing was found, but the search did not run to completion.
    Incomplete,
}

#[derive(Debug, Clone, PartialEq)]
pub struct TracedIntersection {
    pub branches: Vec<TracedBranch>,
    pub contacts: Vec<ContactPoint>,
    pub overlaps: Vec<OverlapRegion>,
    /// `false` when a branch stalled or a work budget ran out.
    pub complete: bool,
}

/// Accuracy controls; every length is relative to the model size (the smaller
/// bounding-box diagonal of the two surfaces).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfaceTraceOptions {
    /// Largest sagitta between a curve and its sample chords, relative.
    pub chord_tolerance: f64,
    /// Largest tangent turn between two samples, radians.
    pub max_angle: f64,
    /// Seeding patches have size `model size / resolution` or smaller.
    pub resolution: usize,
    /// Cap on the samples of one branch.
    pub max_points: usize,
}

impl Default for SurfaceTraceOptions {
    fn default() -> Self {
        Self {
            chord_tolerance: 1e-4,
            max_angle: 0.12,
            resolution: 48,
            max_points: 20_000,
        }
    }
}

impl TracedIntersection {
    #[must_use]
    pub fn status(&self) -> IntersectionStatus {
        if !self.overlaps.is_empty() {
            IntersectionStatus::Overlapping
        } else if self
            .branches
            .iter()
            .any(|b| b.kind == BranchKind::Transversal)
        {
            IntersectionStatus::Curves
        } else if !self.branches.is_empty() || !self.contacts.is_empty() {
            IntersectionStatus::Tangential
        } else if self.complete {
            IntersectionStatus::Disjoint
        } else {
            IntersectionStatus::Incomplete
        }
    }
}

impl TracedBranch {
    /// Arc length estimated from chords and tangent turns.
    #[must_use]
    pub fn length(&self) -> f64 {
        self.samples
            .windows(2)
            .map(|w| {
                let turn = w[0].tangent.dot(w[1].tangent).clamp(-1.0, 1.0).acos();
                // A large turn marks a corner or a singular end, not an arc.
                let turn = if turn < 0.5 { turn } else { 0.0 };
                w[0].point.distance(w[1].point) * (1.0 + turn * turn / 24.0)
            })
            .sum()
    }

    /// The same curve as a [`SurfaceIntersectionBranch`], for
    /// `fit_intersection_branch` and `fit_intersection_branch_with_pcurves`.
    /// A p-curve cannot be fitted across the parameter jump at a pole; cut the
    /// samples there first.
    #[must_use]
    pub fn to_intersection_branch(&self) -> SurfaceIntersectionBranch {
        SurfaceIntersectionBranch {
            points: self.samples.iter().map(|s| s.point).collect(),
            uv1: self.samples.iter().map(|s| [s.uv1.x, s.uv1.y]).collect(),
            uv2: self.samples.iter().map(|s| [s.uv2.x, s.uv2.y]).collect(),
            closed: self.closed,
            max_residual: self.max_residual,
        }
    }

    /// Splits at the seams of periodic directions, inserting exact seam points,
    /// and shifts every piece into the surface domains. A branch that crosses no
    /// seam comes back as a single piece.
    pub fn split_at_seams(
        &self,
        s1: &dyn Surface,
        s2: &dyn Surface,
        tol: Tolerance,
    ) -> KernelResult<Vec<TracedBranch>> {
        let pair = Pair {
            a: Surf::new(s1, tol.confusion),
            b: Surf::new(s2, tol.confusion),
        };
        let lo = [pair.a.lo[0], pair.a.lo[1], pair.b.lo[0], pair.b.lo[1]];
        let span = pair.span();
        let periodic = [
            pair.a.periodic[0],
            pair.a.periodic[1],
            pair.b.periodic[0],
            pair.b.periodic[1],
        ];
        let params = |s: &SurfaceSample| [s.uv1.x, s.uv1.y, s.uv2.x, s.uv2.y];
        let mut points: Vec<(Params, SurfaceSample)> = Vec::new();
        for (idx, s) in self.samples.iter().enumerate() {
            let x = params(s);
            if idx > 0 {
                let prev = params(&self.samples[idx - 1]);
                let mut cuts = Vec::new();
                for k in 0..4 {
                    if !periodic[k] {
                        continue;
                    }
                    let (a, b) = ((prev[k] - lo[k]) / span[k], (x[k] - lo[k]) / span[k]);
                    let first = (a.min(b) + 1e-9).ceil() as i64;
                    let last = (a.max(b) - 1e-9).floor() as i64;
                    for n in first..=last {
                        let value = lo[k] + n as f64 * span[k];
                        cuts.push(((value - prev[k]) / (x[k] - prev[k]), k, value));
                    }
                }
                cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
                for (alpha, k, value) in cuts {
                    let mut y = prev;
                    for i in 0..4 {
                        y[i] += alpha * (x[i] - prev[i]);
                    }
                    y[k] = value;
                    let mut free = [true; 4];
                    free[k] = false;
                    let mut z = y;
                    let gap = pair.solve(&mut z, free, None, 0.01 * tol.confusion);
                    if gap <= tol.confusion {
                        y = z;
                    }
                    let tangent = self.samples[idx - 1].tangent * (1.0 - alpha) + s.tangent * alpha;
                    points.push((
                        y,
                        SurfaceSample {
                            point: pair.mid(&y),
                            uv1: Point2::new(y[0], y[1]),
                            uv2: Point2::new(y[2], y[3]),
                            tangent: tangent / tangent.norm().max(f64::MIN_POSITIVE),
                        },
                    ));
                }
            }
            points.push((x, *s));
        }
        let cell = |a: &Params, b: &Params| -> [i64; 4] {
            std::array::from_fn(|k| {
                if periodic[k] {
                    ((0.5 * (a[k] + b[k]) - lo[k]) / span[k]).floor() as i64
                } else {
                    0
                }
            })
        };
        let shift = |s: &SurfaceSample, c: [i64; 4]| {
            let back = |k: usize| c[k] as f64 * span[k];
            SurfaceSample {
                uv1: Point2::new(s.uv1.x - back(0), s.uv1.y - back(1)),
                uv2: Point2::new(s.uv2.x - back(2), s.uv2.y - back(3)),
                ..*s
            }
        };
        let mut pieces: Vec<Vec<SurfaceSample>> = Vec::new();
        let mut current = None;
        for w in points.windows(2) {
            let c = cell(&w[0].0, &w[1].0);
            if current != Some(c) {
                current = Some(c);
                pieces.push(vec![shift(&w[0].1, c)]);
            }
            if let Some(piece) = pieces.last_mut() {
                piece.push(shift(&w[1].1, c));
            }
        }
        if pieces.len() <= 1 {
            let mut out = self.clone();
            if let Some(piece) = pieces.pop() {
                out.samples = piece;
            }
            return Ok(vec![out]);
        }
        let count = pieces.len();
        let mut wrapped = false;
        if self.closed {
            // The loop start is interior to a piece unless it lies on a seam.
            let (head, tail) = (pieces[0][0], pieces[count - 1][pieces[count - 1].len() - 1]);
            let near = |a: Point2, b: Point2| a.distance(b) <= 1e-6;
            if near(head.uv1, tail.uv1) && near(head.uv2, tail.uv2) {
                let first = pieces.remove(0);
                if let Some(last) = pieces.last_mut() {
                    last.extend_from_slice(&first[1..]);
                    wrapped = true;
                }
            }
        }
        let count = pieces.len();
        Ok(pieces
            .into_iter()
            .enumerate()
            .map(|(i, samples)| TracedBranch {
                samples,
                closed: false,
                kind: self.kind,
                start: if i == 0 && !self.closed && !wrapped {
                    self.start
                } else {
                    BranchEnd::Boundary
                },
                end: if i + 1 == count && !self.closed && !wrapped {
                    self.end
                } else {
                    BranchEnd::Boundary
                },
                max_residual: self.max_residual,
            })
            .collect())
    }
}
