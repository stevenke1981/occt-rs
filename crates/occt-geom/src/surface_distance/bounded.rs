//! Global distance bounds for pairs of trimmed rational bicubic Bezier patches.

use super::{Domain, Seed, SurfaceClosestPair, refine};
use crate::BSplineSurface;
use occt_core::uv_polygon::UvPolygon;
use occt_core::{KernelError, KernelResult, ParamRange, Surface};
use occt_math::Vec3;
use std::{cmp::Ordering, collections::BinaryHeap};

mod interval;
use interval::{ControlNet, Direction, Hull, Rect, gap, within_tolerance};

/// Closed outer rectangle and an optional open rectangular hole, in native UV coordinates.
/// Each rectangle is ordered [u_min, v_min, u_max, v_max].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BezierTrim {
    pub domain: [f64; 4],
    pub hole: Option<[f64; 4]>,
}

impl Default for BezierTrim {
    fn default() -> Self {
        Self {
            domain: [0.0, 0.0, 1.0, 1.0],
            hole: None,
        }
    }
}

/// Encloses the global distance between the two trimmed patches.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BoundedSurfaceClosestPair {
    pub witness: SurfaceClosestPair,
    pub lower: f64,
    pub upper: f64,
    pub tolerance: f64,
    pub converged: bool,
    pub budget_exhausted: bool,
    /// Number of pair cells bounded, including the initial Cartesian product.
    pub cells: usize,
}

fn invalid(detail: &str) -> KernelError {
    KernelError::InvalidParameter {
        context: "closest_trimmed_bezier_surfaces",
        detail: detail.into(),
    }
}

fn range_error() -> KernelError {
    invalid("geometry is outside the supported finite distance range")
}

impl BezierTrim {
    fn rectangles(self) -> KernelResult<Vec<Rect>> {
        let [u, v, r, s] = self.domain;
        if !(0.0 <= u && u < r && r <= 1.0 && 0.0 <= v && v < s && s <= 1.0) {
            return Err(invalid(
                "the trim rectangle must have positive area in [0, 1] squared",
            ));
        }
        if let Some([l, b, h, t]) = self.hole {
            if !(u < l && l < h && h < r && v < b && b < t && t < s) {
                return Err(invalid(
                    "the hole must have positive area strictly inside the trim",
                ));
            }
            Ok(vec![
                [[u, l], [v, s]],
                [[h, r], [v, s]],
                [[l, h], [v, b]],
                [[l, h], [t, s]],
            ])
        } else {
            Ok(vec![[[u, r], [v, s]]])
        }
    }
}

struct Patch<'a> {
    surface: &'a BSplineSurface,
    controls: ControlNet,
    polygon: Option<&'a UvPolygon>,
}

impl<'a> Patch<'a> {
    fn new(surface: &'a BSplineSurface, polygon: Option<&'a UvPolygon>) -> KernelResult<Self> {
        let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        if surface.degree_u() != 3
            || surface.degree_v() != 3
            || surface.knots_u() != knots
            || surface.knots_v() != knots
        {
            return Err(invalid(
                "both surfaces must be single-span unit-domain bicubic Bezier patches",
            ));
        }
        let controls =
            ControlNet::new(|u, v| (surface.control_grid()[u][v], surface.weights()[u][v]));
        Ok(Self {
            surface,
            controls,
            polygon,
        })
    }

    fn region(&self, rect: Rect, direction: Option<Direction>) -> KernelResult<Region> {
        let hull = self.controls.hull(rect).ok_or_else(range_error)?;
        Ok(Region {
            rect,
            scores: hull.split_scores(),
            bounds: hull.bounds(),
            projection: direction.map_or([f64::NEG_INFINITY, f64::INFINITY], |d| hull.project(d)),
            controls: hull.approximated_controls(),
            hull,
        })
    }

    fn domain(&self, rect: Rect) -> Domain<'_> {
        Domain {
            surface: self.surface,
            ranges: rect.map(|[start, end]| ParamRange { start, end }),
        }
    }

    fn witness_uv(&self, rect: Rect) -> Option<[f64; 2]> {
        let center = rect.map(|[lo, hi]| lo.midpoint(hi));
        let Some(polygon) = self.polygon else {
            return Some(center);
        };
        if polygon.contains(center) {
            return Some(center);
        }
        let within = |p: [f64; 2]| (0..2).all(|i| (rect[i][0]..=rect[i][1]).contains(&p[i]));
        polygon.vertices().find(|&p| within(p)).or_else(|| {
            let samples = [
                [0.25, 0.25],
                [0.25, 0.75],
                [0.75, 0.25],
                [0.75, 0.75],
                [0.0, 0.0],
                [0.0, 1.0],
                [1.0, 0.0],
                [1.0, 1.0],
            ];
            samples
                .into_iter()
                .map(|uv| self.domain(rect).uv(uv))
                .find(|&p| polygon.contains(p))
        })
    }
}

struct Region {
    rect: Rect,
    bounds: [[f64; 2]; 3],
    projection: [f64; 2],
    scores: [f64; 2],
    controls: [Vec3; 16],
    hull: Hull,
}

fn cell_lower(
    [a, b]: [&Region; 2],
    direction: Option<Direction>,
    upper: f64,
    tolerance: f64,
) -> f64 {
    let aabb = gap(a.bounds, b.bounds);
    let lower = aabb.max(direction.map_or(0.0, |d| d.gap(a.projection, b.projection)));
    if within_tolerance(lower, upper, tolerance) {
        return lower;
    }
    let adaptive =
        support_direction(a, b).map_or(0.0, |d| d.gap(a.hull.project(d), b.hull.project(d)));
    lower.max(adaptive)
}

fn support_direction(a: &Region, b: &Region) -> Option<Direction> {
    // Approximate the nearest point of the difference of the convex control hulls
    // by iteratively moving toward its support point. Only the direction is used.
    // A separate interval projection computes the actual bound.
    let center = |r: &Region| {
        let [x, y, z] = r.bounds.map(|[lo, hi]| lo.midpoint(hi));
        Vec3::new(x, y, z)
    };
    let mut q = center(a) - center(b);
    for _ in 0..12 {
        let min = a
            .controls
            .iter()
            .copied()
            .min_by(|u, v| q.dot(*u).total_cmp(&q.dot(*v)))?;
        let max = b
            .controls
            .iter()
            .copied()
            .max_by(|u, v| q.dot(*u).total_cmp(&q.dot(*v)))?;
        let step = min - max - q;
        let squared = step.norm_squared();
        let improve = -q.dot(step);
        if !squared.is_finite() || improve <= 0.0 || squared <= f64::MIN_POSITIVE {
            break;
        }
        q = q + step * (improve / squared).clamp(0.0, 1.0);
    }
    Direction::new(q.to_array())
}

struct Cell {
    regions: [usize; 2],
    lower: f64,
    order: usize,
}

impl PartialEq for Cell {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for Cell {}
impl PartialOrd for Cell {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Cell {
    fn cmp(&self, other: &Self) -> Ordering {
        other
            .lower
            .total_cmp(&self.lower)
            .then_with(|| other.order.cmp(&self.order))
    }
}

impl Cell {
    fn split(regions: [&Region; 2]) -> Option<(usize, [Rect; 2])> {
        let (patch, axis) = (0..2)
            .flat_map(|patch| (0..2).map(move |axis| (patch, axis)))
            .filter(|&(patch, axis)| {
                let [lo, hi] = regions[patch].rect[axis];
                let mid = lo.midpoint(hi);
                lo < mid && mid < hi
            })
            .max_by(|&(p, a), &(q, b)| regions[p].scores[a].total_cmp(&regions[q].scores[b]))?;
        let mut halves = [regions[patch].rect; 2];
        let [lo, hi] = halves[0][axis];
        let mid = lo.midpoint(hi);
        halves[0][axis][1] = mid;
        halves[1][axis][0] = mid;
        Some((patch, halves))
    }
}

struct Witness {
    pair: SurfaceClosestPair,
    upper: f64,
}

fn sample(patches: &[Patch<'_>; 2], [uv_a, uv_b]: [[f64; 2]; 2], best: &mut Option<Witness>) {
    if patches[0].polygon.is_some_and(|p| !p.contains(uv_a))
        || patches[1].polygon.is_some_and(|p| !p.contains(uv_b))
    {
        return;
    }
    let a = patches[0].surface.point(uv_a[0], uv_a[1]);
    let b = patches[1].surface.point(uv_b[0], uv_b[1]);
    let diff = (a - b).to_array();
    let distance = diff[0].hypot(diff[1]).hypot(diff[2]);
    if !distance.is_finite() || best.as_ref().is_some_and(|best| distance >= best.upper) {
        return;
    }
    let Some(upper) = patches[0]
        .controls
        .witness_upper(uv_a, &patches[1].controls, uv_b)
    else {
        return;
    };
    let upper = upper.max(distance);
    if best
        .as_ref()
        .is_none_or(|old| (upper, distance) < (old.upper, old.pair.distance))
    {
        *best = Some(Witness {
            pair: SurfaceClosestPair {
                a,
                b,
                uv_a,
                uv_b,
                distance,
            },
            upper,
        });
    }
}

fn seed(patches: &[Patch<'_>; 2], [a, b]: [Rect; 2], best: &mut Option<Witness>) {
    let a = patches[0].domain(a);
    let b = patches[1].domain(b);
    let grid: [[f64; 2]; 9] = std::array::from_fn(|i| [(i / 3) as f64 * 0.5, (i % 3) as f64 * 0.5]);
    let points_a = grid.map(|uv| a.point(uv));
    let points_b = grid.map(|uv| b.point(uv));
    let mut start = Seed {
        uv: [0.0; 4],
        squared: f64::INFINITY,
    };
    for (i, &p) in points_a.iter().enumerate() {
        for (j, &q) in points_b.iter().enumerate() {
            let squared = p.distance_squared(q);
            if squared < start.squared {
                let [u, v] = grid[i];
                let [r, s] = grid[j];
                start = Seed {
                    uv: [u, v, r, s],
                    squared,
                };
            }
        }
    }
    let [u, v, r, s] = start.uv;
    sample(patches, [a.uv([u, v]), b.uv([r, s])], best);
    let [u, v, r, s] = refine(&a, &b, start, [false; 4]).uv;
    let refined = [a.uv([u, v]), b.uv([r, s])];
    let feasible = std::array::from_fn(|i| {
        patches[i]
            .polygon
            .and_then(|polygon| polygon.witness_near(refined[i]))
            .unwrap_or(refined[i])
    });
    sample(patches, feasible, best);

    if patches.iter().any(|patch| patch.polygon.is_some()) {
        let vertices = |patch: &Patch<'_>, domain: &Domain<'_>| {
            let mut uv: Vec<_> = grid
                .into_iter()
                .map(|p| domain.uv(p))
                .filter(|&p| patch.polygon.is_none_or(|polygon| polygon.contains(p)))
                .collect();
            if let Some(polygon) = patch.polygon {
                uv.extend(polygon.vertices());
            }
            uv.into_iter()
                .map(|p| (p, patch.surface.point(p[0], p[1])))
                .collect::<Vec<_>>()
        };
        let first = vertices(&patches[0], &a);
        let second = vertices(&patches[1], &b);
        let mut nearest = None;
        let mut squared = f64::INFINITY;
        for &(uv_a, point_a) in &first {
            for &(uv_b, point_b) in &second {
                let d = point_a.distance_squared(point_b);
                if d < squared {
                    squared = d;
                    nearest = Some([uv_a, uv_b]);
                }
            }
        }
        if let Some(uv) = nearest {
            sample(patches, uv, best);
        }
    }
}

/// A single-span rational Bézier face and one type of trim.
#[derive(Clone, Copy, Debug)]
pub enum BezierFace<'a> {
    Rectangular(&'a BSplineSurface, BezierTrim),
    Polygonal(&'a BSplineSurface, &'a UvPolygon),
}

impl<'a> BezierFace<'a> {
    fn geometry(self) -> KernelResult<(Patch<'a>, Vec<Rect>)> {
        match self {
            Self::Rectangular(surface, trim) => {
                Ok((Patch::new(surface, None)?, trim.rectangles()?))
            }
            Self::Polygonal(surface, trim) => {
                Ok((Patch::new(surface, Some(trim))?, vec![trim.bounds()]))
            }
        }
    }
}

/// Bounds the global Euclidean distance between two rational bicubic Bezier patches.
///
/// Both patches must have four-by-four positive-weight controls and clamped unit knots.
/// Each hole's rim is included. The search uses outward-rounded homogeneous de Casteljau
/// enclosures to bound each rational convex control hull. Both the box gap and the
/// separation of the hulls along initial and cell-specific projection directions
/// supply conservative lower bounds. Outward rounding at feasible parameters
/// gives upper bounds.
/// The tolerance is an absolute distance in the control points' coordinate units.
///
/// The cell budget must cover the initial region pairs, at most sixteen. When refinement
/// exhausts the budget, the remaining frontier still supplies a conservative lower bound.
/// Precision can also limit refinement, in which case convergence remains false.
pub fn closest_trimmed_bezier_surfaces(
    first: (&BSplineSurface, BezierTrim),
    second: (&BSplineSurface, BezierTrim),
    tolerance: f64,
    max_cells: usize,
) -> KernelResult<BoundedSurfaceClosestPair> {
    closest_bezier_faces(
        BezierFace::Rectangular(first.0, first.1),
        BezierFace::Rectangular(second.0, second.1),
        tolerance,
        max_cells,
    )
}

/// Bounds the distance between two closed rectangular or polygonal Bézier face regions.
/// Polygon cells are culled only when the closed region provably misses the cell.
/// A polygon witness is used only when it is known to belong to the retained region.
pub fn closest_bezier_faces(
    first: BezierFace<'_>,
    second: BezierFace<'_>,
    tolerance: f64,
    max_cells: usize,
) -> KernelResult<BoundedSurfaceClosestPair> {
    if !tolerance.is_finite() || tolerance <= 0.0 {
        return Err(invalid("tolerance must be finite and strictly positive"));
    }
    let (first, a) = first.geometry()?;
    let (second, b) = second.geometry()?;
    let regions = [a, b];
    if max_cells < regions[0].len() * regions[1].len() {
        return Err(invalid(
            "cell budget must cover all initial trim region pairs",
        ));
    }
    let patches = [first, second];
    let mut best = None;
    for &a in &regions[0] {
        for &b in &regions[1] {
            seed(&patches, [a, b], &mut best);
        }
    }
    let initial = best.as_ref().ok_or_else(range_error)?;
    let initial_upper = initial.upper;
    let direction = Direction::new((initial.pair.a - initial.pair.b).to_array());
    let collect_regions = |i: usize| {
        regions[i]
            .iter()
            .map(|&rect| patches[i].region(rect, direction))
            .collect::<KernelResult<Vec<_>>>()
    };
    let mut geometry = [collect_regions(0)?, collect_regions(1)?];
    let mut queue = BinaryHeap::new();
    let mut cells = 0;
    for (i, a) in geometry[0].iter().enumerate() {
        for (j, b) in geometry[1].iter().enumerate() {
            queue.push(Cell {
                regions: [i, j],
                lower: cell_lower([a, b], direction, initial_upper, tolerance),
                order: cells,
            });
            cells += 1;
        }
    }

    // Precision can prevent splitting a cell whose two native UV endpoints are adjacent.
    let mut stalled = f64::INFINITY;
    let mut budget_exhausted = false;
    while let Some(cell) = queue.peek() {
        let upper = best.as_ref().ok_or_else(range_error)?.upper;
        if within_tolerance(stalled.min(cell.lower), upper, tolerance) {
            break;
        }
        if max_cells - cells < 2 {
            budget_exhausted = true;
            break;
        }
        let Some(cell) = queue.pop() else {
            break;
        };
        let region_pair = |[i, j]: [usize; 2]| [&geometry[0][i], &geometry[1][j]];
        let Some((patch, halves)) = Cell::split(region_pair(cell.regions)) else {
            stalled = stalled.min(cell.lower);
            continue;
        };
        for half in halves {
            cells += 1;
            if patches[patch]
                .polygon
                .is_some_and(|polygon| !polygon.may_intersect(half))
            {
                continue;
            }
            let child = patches[patch].region(half, direction)?;
            let [i, j] = cell.regions;
            let mut pair = [&geometry[0][i], &geometry[1][j]];
            pair[patch] = &child;
            let upper = best.as_ref().ok_or_else(range_error)?.upper;
            let lower = cell
                .lower
                .max(cell_lower(pair, direction, upper, tolerance));
            if lower < upper {
                if let [Some(a), Some(b)] =
                    std::array::from_fn(|i| patches[i].witness_uv(pair[i].rect))
                {
                    sample(&patches, [a, b], &mut best);
                    if patches.iter().any(|patch| patch.polygon.is_some()) {
                        let witness = best.as_ref().ok_or_else(range_error)?.pair;
                        let incumbent = [witness.uv_a, witness.uv_b];
                        let biased = std::array::from_fn(|i| {
                            if patches[i].polygon.is_some() {
                                [a, b][i]
                            } else {
                                std::array::from_fn(|axis| {
                                    incumbent[i][axis]
                                        .clamp(pair[i].rect[axis][0], pair[i].rect[axis][1])
                                })
                            }
                        });
                        sample(&patches, biased, &mut best);
                    }
                }
                let mut regions = cell.regions;
                regions[patch] = geometry[patch].len();
                geometry[patch].push(child);
                queue.push(Cell {
                    regions,
                    lower,
                    order: cells,
                });
            }
        }
    }
    let Witness {
        pair: witness,
        upper,
    } = best.ok_or_else(range_error)?;
    let lower = queue
        .peek()
        .map_or(upper, |c| c.lower)
        .min(stalled)
        .min(upper);
    Ok(BoundedSurfaceClosestPair {
        witness,
        lower,
        upper,
        tolerance,
        converged: within_tolerance(lower, upper, tolerance),
        budget_exhausted,
        cells,
    })
}
