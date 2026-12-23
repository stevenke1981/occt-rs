//! Area and volume of B-Reps with arbitrarily trimmed faces, by Green's theorem over
//! the wires in parameter space. No tessellation is involved.

use std::collections::HashMap;

use occt_core::{KernelError, KernelResult, ParamRange, Surface, TrimDomain};
use occt_math::{Point3, Vec3};
use occt_topo::{BRepStore, Face, FaceId, Orientation, ShellId, SolidId};

use crate::trim_uv::{
    Loop, Samples, Segment, Uv, face_loops, invert, near, trimmed_view, unsupported,
};

/// Exact-geometry mass properties in millimetre units.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct BrepProperties {
    pub area: f64,
    /// Signed by face orientations; zero for open shells measured by area only.
    pub volume: f64,
}

const GAUSS: [(f64, f64); 8] = [
    (-0.960_289_856_497_536_2, 0.101_228_536_290_376_26),
    (-0.796_666_477_413_626_7, 0.222_381_034_453_374_47),
    (-0.525_532_409_916_329, 0.313_706_645_877_887_27),
    (-0.183_434_642_495_649_8, 0.362_683_783_378_362),
    (0.183_434_642_495_649_8, 0.362_683_783_378_362),
    (0.525_532_409_916_329, 0.313_706_645_877_887_27),
    (0.796_666_477_413_626_7, 0.222_381_034_453_374_47),
    (0.960_289_856_497_536_2, 0.101_228_536_290_376_26),
];

/// Bisections allowed per boundary segment; a near-cusp needs about thirty.
const MAX_SPLITS: u32 = 96;

/// Ascending integration breakpoints of one parameter direction.
fn breakpoints(knots: Option<&[f64]>, range: ParamRange) -> Vec<f64> {
    let mut breaks = vec![range.start, range.end];
    if let Some(knots) = knots {
        breaks.extend(
            knots
                .iter()
                .copied()
                .filter(|&k| k > range.start && k < range.end),
        );
    }
    breaks.sort_by(f64::total_cmp);
    breaks.dedup_by(|a, b| (*a - *b).abs() <= 1e-12);
    breaks
}

/// Area, volume and the three first moments of volume.
const TERMS: usize = 5;
type Terms = [f64; TERMS];

fn add_scaled(into: &mut Terms, from: Terms, factor: f64) {
    for (total, term) in into.iter_mut().zip(from) {
        *total += factor * term;
    }
}

struct Field<'a> {
    surface: &'a dyn Surface,
    origin: Point3,
    knots: [Vec<f64>; 2],
    period: [Option<f64>; 2],
}

impl Field<'_> {
    /// Area, volume and first volume moments per unit of parameter area. The
    /// volume terms are divergence theorem densities about `origin`.
    fn density(&self, uv: Uv) -> Terms {
        let (du, dv) = self.surface.d1(uv[0], uv[1]);
        let n = du.cross(dv);
        let r: Vec3 = self.surface.point(uv[0], uv[1]) - self.origin;
        let flux = r.dot(n);
        let moment = flux / 4.0;
        [
            n.norm(),
            flux / 3.0,
            r.x * moment,
            r.y * moment,
            r.z * moment,
        ]
    }

    /// Integral of the densities along `axis` from `a` to `b`, the other parameter fixed.
    fn line(&self, axis: usize, fixed: f64, a: f64, b: f64) -> Terms {
        let (lo, hi) = (a.min(b), a.max(b));
        let mut cuts = vec![lo];
        let knots = &self.knots[axis];
        match self.period[axis] {
            _ if knots.is_empty() => {}
            None => cuts.extend(knots.iter().copied().filter(|&k| k > lo && k < hi)),
            Some(period) => {
                let turns = ((lo - knots[0]) / period).floor() as i64;
                for turn in turns..turns + 4 {
                    let offset = turn as f64 * period;
                    cuts.extend(
                        knots
                            .iter()
                            .map(|k| k + offset)
                            .filter(|&k| k > lo && k < hi),
                    );
                }
            }
        }
        cuts.push(hi);
        cuts.sort_by(f64::total_cmp);
        let pieces = (12 / cuts.len()).max(1);
        let mut sum = [0.0; TERMS];
        for span in cuts.windows(2) {
            let width = (span[1] - span[0]) / pieces as f64;
            if width <= 0.0 {
                continue;
            }
            for i in 0..pieces {
                let mid = span[0] + (i as f64 + 0.5) * width;
                for (x, w) in GAUSS {
                    let s = mid + 0.5 * width * x;
                    let uv = if axis == 0 { [s, fixed] } else { [fixed, s] };
                    add_scaled(&mut sum, self.density(uv), 0.5 * width * w);
                }
            }
        }
        let sign = if b >= a { 1.0 } else { -1.0 };
        sum.map(|v| sign * v)
    }

    fn whole(&self, trim: &TrimDomain) -> Terms {
        let us = breakpoints(Some(&self.knots[0]), trim.natural.u);
        let mut sum = [0.0; TERMS];
        for span in us.windows(2) {
            let pieces = (12 / us.len()).max(1);
            let width = (span[1] - span[0]) / pieces as f64;
            for i in 0..pieces {
                let mid = span[0] + (i as f64 + 0.5) * width;
                for (x, w) in GAUSS {
                    let column = self.line(
                        1,
                        mid + 0.5 * width * x,
                        trim.natural.v.start,
                        trim.natural.v.end,
                    );
                    add_scaled(&mut sum, column, 0.5 * width * w);
                }
            }
        }
        sum
    }
}

/// Which parameter the line integral advances in, and where its primitive vanishes.
fn gauge(loops: &[Loop], trim: &TrimDomain) -> KernelResult<(usize, f64)> {
    let net: i32 = loops.iter().map(|l| l.winding[0]).sum();
    let u_winds = loops.iter().any(|l| l.winding[0] != 0);
    let v_winds = loops.iter().any(|l| l.winding[1] != 0);
    if u_winds && v_winds {
        return Err(unsupported("face loops wind around both surface periods"));
    }
    let first = loops
        .first()
        .and_then(|l| l.segments.first())
        .map_or([0.0, 0.0], |s| s.ends().0);
    if v_winds {
        return Ok((1, first[0]));
    }
    let pole = match net.signum() {
        1 => trim.upper_pole,
        -1 => trim.lower_pole,
        _ => return Ok((0, first[1])),
    };
    pole.map(|v| (0, v))
        .ok_or_else(|| unsupported("face loop winds without a closing pole"))
}

fn segment_integral(
    store: &BRepStore,
    field: &Field<'_>,
    samples: &Samples,
    segment: &Segment,
    (axis, reference): (usize, f64),
) -> KernelResult<Terms> {
    // Du form: -F du with F integrated in v; Dv form: +G dv with G integrated in u.
    let sign = if axis == 0 { -1.0 } else { 1.0 };
    let primitive = |uv: Uv| {
        if axis == 0 {
            field.line(1, uv[0], reference, uv[1])
        } else {
            field.line(0, uv[1], reference, uv[0])
        }
    };
    let (uv0, uv1) = segment.ends();
    // Contribution per unit of the segment fraction `s`.
    let integrand = |s: f64| -> KernelResult<Terms> {
        let guess = [
            uv0[0] + (uv1[0] - uv0[0]) * s,
            uv0[1] + (uv1[1] - uv0[1]) * s,
        ];
        let (uv, rate) = match *segment {
            Segment::Pole { .. } => (guess, [uv1[0] - uv0[0], uv1[1] - uv0[1]]),
            Segment::Edge {
                edge,
                from,
                to,
                pulls,
                ..
            } => {
                let curve = store
                    .edge(edge)?
                    .curve
                    .as_ref()
                    .ok_or_else(|| unsupported("face edge without a 3D curve"))?;
                let params = &samples[&edge];
                let span = params[to] - params[from];
                let t = params[from] + span * s;
                let found = invert(
                    field.surface,
                    curve.point(t) + pulls[0] * (1.0 - s) + pulls[1] * s,
                    Some(guess),
                )?;
                let uv = [
                    near(found[0], guess[0], field.period[0]),
                    near(found[1], guess[1], field.period[1]),
                ];
                let (du, dv) = field.surface.d1(uv[0], uv[1]);
                let c = curve.d1(t) * span + (pulls[1] - pulls[0]);
                let (e, f, g) = (du.dot(du), du.dot(dv), dv.dot(dv));
                let (a, b) = (du.dot(c), dv.dot(c));
                let det = e * g - f * f;
                let rate = if det > 1e-12 * e * g && det > 0.0 {
                    [(g * a - f * b) / det, (e * b - f * a) / det]
                } else if g > e && g > 0.0 {
                    [0.0, b / g]
                } else if e > 0.0 {
                    [a / e, 0.0]
                } else {
                    [0.0, 0.0]
                };
                (uv, rate)
            }
        };
        let step = rate[axis];
        if step == 0.0 {
            return Ok([0.0; TERMS]);
        }
        let value = primitive(uv);
        Ok(value.map(|v| sign * v * step))
    };
    let whole = gauss(&integrand, 0.0, 1.0)?;
    let mut splits = MAX_SPLITS;
    adaptive(&integrand, (0.0, 1.0), whole, 0, &mut splits)
}

/// Straight pieces closing the gaps between consecutive edges, which edges
/// joined within a tolerance leave in the parameter plane.
fn gap_segments(found: &Loop, period: [Option<f64>; 2]) -> Vec<Segment> {
    let mut out = Vec::new();
    let mut close = |uv0: Uv, uv1: Uv| {
        if (0..2).any(|k| (uv1[k] - uv0[k]).abs() > 1e-9) {
            out.push(Segment::Pole { uv0, uv1 });
        }
    };
    for pair in found.segments.windows(2) {
        close(pair[0].ends().1, pair[1].ends().0);
    }
    if let (Some(first), Some(last)) = (found.segments.first(), found.segments.last()) {
        let start = first.ends().0;
        let turned = |k: usize| start[k] + f64::from(found.winding[k]) * period[k].unwrap_or(0.0);
        close(last.ends().1, [turned(0), turned(1)]);
    }
    out
}

fn gauss(f: &dyn Fn(f64) -> KernelResult<Terms>, a: f64, b: f64) -> KernelResult<Terms> {
    let half = 0.5 * (b - a);
    let mut sum = [0.0; TERMS];
    for (x, w) in GAUSS {
        add_scaled(&mut sum, f(a + half * (x + 1.0))?, half * w);
    }
    Ok(sum)
}

/// Bisects while the two halves disagree with the whole: speeds of spline
/// boundaries can dip towards a cusp where a fixed rule is inaccurate.
fn adaptive(
    f: &dyn Fn(f64) -> KernelResult<Terms>,
    (a, b): (f64, f64),
    whole: Terms,
    depth: u8,
    splits: &mut u32,
) -> KernelResult<Terms> {
    let mid = 0.5 * (a + b);
    let left = gauss(f, a, mid)?;
    let right = gauss(f, mid, b)?;
    let mut sum = left;
    add_scaled(&mut sum, right, 1.0);
    // Area and volume drive the refinement.
    let close = (0..2).all(|i| (sum[i] - whole[i]).abs() <= 1e-9 * (1.0 + sum[i].abs()));
    if close || depth >= 10 {
        return Ok(sum);
    }
    // Only boundaries that leave their surface never settle; refuse them.
    *splits = splits
        .checked_sub(1)
        .ok_or_else(|| unsupported("face boundary integral does not converge"))?;
    let left = adaptive(f, (a, mid), left, depth + 1, splits)?;
    let right = adaptive(f, (mid, b), right, depth + 1, splits)?;
    let mut sum = left;
    add_scaled(&mut sum, right, 1.0);
    Ok(sum)
}

/// Integration pieces per edge, split at curve knots.
fn measure_samples(store: &BRepStore, face: &Face, samples: &mut Samples) -> KernelResult<()> {
    for wire in std::iter::once(face.outer_wire).chain(face.inner_wires.iter().copied()) {
        for oriented in &store.wire(wire)?.edges {
            let edge = store.edge(oriented.id)?;
            let Some(curve) = &edge.curve else { continue };
            if samples.contains_key(&oriented.id) {
                continue;
            }
            let data = curve.nurbs_curve_data();
            let breaks = breakpoints(data.as_ref().map(|d| d.knots.as_slice()), edge.range);
            let pieces = (16 / (breaks.len() - 1).max(1)).max(3);
            let mut params = vec![edge.range.start];
            for span in breaks.windows(2) {
                for i in 1..=pieces {
                    params.push(span[0] + (span[1] - span[0]) * i as f64 / pieces as f64);
                }
            }
            samples.insert(oriented.id, params);
        }
    }
    Ok(())
}

fn face_integral(store: &BRepStore, face: FaceId, origin: Point3) -> KernelResult<Terms> {
    let face = store.face(face)?;
    let (surface, trim) = trimmed_view(face)?;
    let data = surface.nurbs_surface_data();
    let field = Field {
        surface: surface.as_ref(),
        origin,
        knots: match &data {
            Some(d) => [
                breakpoints(Some(&d.knots_u), trim.natural.u),
                breakpoints(Some(&d.knots_v), trim.natural.v),
            ],
            None => [Vec::new(), Vec::new()],
        },
        period: [trim.u_period, trim.v_period],
    };
    let mut samples = HashMap::new();
    measure_samples(store, face, &mut samples)?;
    let loops = face_loops(store, face, field.surface, &trim, &samples)?;
    let closed = trim.u_period.is_some()
        && (trim.v_period.is_some() || (trim.lower_pole.is_some() && trim.upper_pole.is_some()));
    if loops.is_empty() {
        if !closed {
            return Err(unsupported("unbounded face without edges"));
        }
        return Ok(field.whole(&trim));
    }
    let gauge = gauge(&loops, &trim)?;
    let mut sum = [0.0; TERMS];
    for found in &loops {
        let gaps = gap_segments(found, field.period);
        for segment in found.segments.iter().chain(&gaps) {
            let part = segment_integral(store, &field, &samples, segment, gauge)?;
            add_scaled(&mut sum, part, 1.0);
        }
    }
    if closed {
        // On a closed surface the loops define the region modulo the whole surface.
        let whole = field.whole(&trim);
        if sum[0] <= 1e-9 * whole[0] {
            add_scaled(&mut sum, whole, 1.0);
        }
    }
    if !(sum[0] > 0.0 && sum[1].is_finite()) {
        return Err(KernelError::InvalidTopology {
            detail: "face boundary does not enclose a positive area".into(),
        });
    }
    Ok(sum)
}

fn reference_point(store: &BRepStore, shell: ShellId) -> KernelResult<Point3> {
    for face in &store.shell(shell)?.faces {
        let wire = store.wire(store.face(face.id)?.outer_wire)?;
        if let Some(edge) = wire.edges.first() {
            return Ok(store.vertex(store.edge(edge.id)?.start)?.point);
        }
    }
    Ok(Point3::ORIGIN)
}

fn add_shell(
    store: &BRepStore,
    shell: ShellId,
    origin: Point3,
    into: &mut Terms,
) -> KernelResult<()> {
    for oriented in &store.shell(shell)?.faces {
        let terms = face_integral(store, oriented.id, origin)?;
        let orientation = oriented
            .orientation
            .compose(store.face(oriented.id)?.orientation);
        let sign = match orientation {
            Orientation::Forward => 1.0,
            Orientation::Reversed => -1.0,
        };
        into[0] += terms[0];
        for (total, term) in into.iter_mut().zip(terms).skip(1) {
            *total += sign * term;
        }
    }
    Ok(())
}

/// Surface area of a shell and, when it is closed, the volume it bounds.
pub fn shell_properties(store: &BRepStore, shell: ShellId) -> KernelResult<BrepProperties> {
    let mut out = [0.0; TERMS];
    add_shell(store, shell, reference_point(store, shell)?, &mut out)?;
    let closed = store.shell(shell)?.is_closed;
    Ok(BrepProperties {
        area: out[0],
        volume: if closed { out[1] } else { 0.0 },
    })
}

fn solid_terms(store: &BRepStore, solid: SolidId) -> KernelResult<(Point3, Terms)> {
    let solid = store.solid(solid)?;
    let origin = reference_point(store, solid.outer_shell)?;
    let mut out = [0.0; TERMS];
    for shell in std::iter::once(solid.outer_shell).chain(solid.inner_shells.iter().copied()) {
        add_shell(store, shell, origin, &mut out)?;
    }
    Ok((origin, out))
}

/// Volume and boundary area of a solid, including its void shells.
pub fn solid_properties(store: &BRepStore, solid: SolidId) -> KernelResult<BrepProperties> {
    let (_, terms) = solid_terms(store, solid)?;
    Ok(BrepProperties {
        area: terms[0],
        volume: terms[1],
    })
}

/// Centre of volume of a solid.
pub fn solid_centroid(store: &BRepStore, solid: SolidId) -> KernelResult<Point3> {
    let (origin, [_, volume, x, y, z]) = solid_terms(store, solid)?;
    if !(volume.abs() > 0.0 && volume.is_finite()) {
        return Err(unsupported("a solid without volume has no centre"));
    }
    Ok(origin + Vec3::new(x / volume, y / volume, z / volume))
}
