//! Makes loft sections compatible: one orientation, one edge count and matching
//! start points, following `BRepFill_CompatibleWires`.

use std::f64::consts::TAU;

use occt_core::KernelResult;
use occt_math::{Dir3, Point3};

use super::profile::{Profile, ProfileEdge, frame_zx};
use super::{invalid, minimal_rotation, unsupported};

struct Placed {
    profile: Profile,
    center: Point3,
    normal: Dir3,
}

/// Orients all loops the same way round the loft direction.
fn oriented(sections: &[Profile]) -> KernelResult<Vec<Placed>> {
    let centers: Vec<Point3> = sections.iter().map(Profile::centroid).collect();
    let mut out: Vec<Placed> = Vec::with_capacity(sections.len());
    for (i, section) in sections.iter().enumerate() {
        let mut normal = Dir3::try_from_vec(section.area_vector())
            .ok_or_else(|| invalid("a section encloses no area"))?;
        let before = centers[i.saturating_sub(1)];
        let after = centers[(i + 1).min(centers.len() - 1)];
        let along = after - before;
        let reference = match out.last() {
            Some(previous) if previous.normal.dot(normal).abs() > 0.1 => previous.normal.as_vec(),
            Some(previous) => {
                along + previous.normal.as_vec() * along.dot(previous.normal.as_vec())
            }
            None => along,
        };
        let mut profile = section.clone();
        if normal.as_vec().dot(reference) < 0.0 {
            profile = profile.reversed()?;
            normal = -normal;
        }
        out.push(Placed {
            profile,
            center: centers[i],
            normal,
        });
    }
    Ok(out)
}

pub(super) fn compatible(sections: &[Profile]) -> KernelResult<Vec<Profile>> {
    let placed = oriented(sections)?;
    let count = placed[0].profile.edges().len();
    if placed.iter().any(|p| p.profile.edges().len() != count) {
        return split_by_angle(&placed);
    }
    let mut out: Vec<Profile> = vec![placed[0].profile.clone()];
    for i in 1..placed.len() {
        let (previous, this) = (&placed[i - 1], &placed[i]);
        let turn = minimal_rotation(previous.normal, this.normal)?;
        let last = &out[i - 1];
        let offsets: Vec<_> = last
            .edges()
            .iter()
            .map(|e| turn.apply_vec(e.start() - previous.center))
            .collect();
        out.push(if count == 1 {
            reseam(this, offsets[0])?
        } else {
            let cost = |shift: usize| {
                (0..count)
                    .map(|k| {
                        let p = this.profile.edges()[(k + shift) % count].start();
                        (p - this.center - offsets[k]).norm_squared()
                    })
                    .sum::<f64>()
            };
            let mut best = (0, cost(0));
            for shift in 1..count {
                let found = cost(shift);
                if found < best.1 - 1e-9 {
                    best = (shift, found);
                }
            }
            let best = best.0;
            this.profile.shifted(best)
        });
    }
    Ok(out)
}

/// Turns a full circle so that it starts nearest to `toward`.
fn reseam(section: &Placed, toward: occt_math::Vec3) -> KernelResult<Profile> {
    let ProfileEdge::Arc {
        frame,
        radius,
        sweep,
    } = &section.profile.edges()[0]
    else {
        return Ok(section.profile.clone());
    };
    let z = frame.z_dir.as_vec();
    let offset = (section.center - frame.origin) + toward;
    let target = offset + z * -z.dot(offset);
    let x = Dir3::try_from_vec(target).unwrap_or(frame.x_dir);
    Ok(Profile::from_edges(vec![ProfileEdge::Arc {
        frame: frame_zx(frame.origin, frame.z_dir, x)?,
        radius: *radius,
        sweep: *sweep,
    }]))
}

/// Splits every section where rays from its centre at the vertex angles of
/// all sections cross it.
fn split_by_angle(placed: &[Placed]) -> KernelResult<Vec<Profile>> {
    let mut x = placed[0].profile.edges()[0].start() - placed[0].center;
    let n0 = placed[0].normal.as_vec();
    x = x + n0 * -x.dot(n0);
    let mut axes = Vec::with_capacity(placed.len());
    for (i, section) in placed.iter().enumerate() {
        if i > 0 {
            x = minimal_rotation(placed[i - 1].normal, section.normal)?.apply_vec(x);
        }
        let x = Dir3::try_from_vec(x).ok_or_else(|| invalid("section centre on its start"))?;
        let y = Dir3::try_from_vec(section.normal.cross(x))
            .ok_or_else(|| invalid("degenerate section frame"))?;
        axes.push((x, y));
    }
    let raw = |i: usize, p: Point3| {
        let d = p - placed[i].center;
        d.dot(axes[i].1.as_vec())
            .atan2(d.dot(axes[i].0.as_vec()))
            .rem_euclid(TAU)
    };
    let angle = |i: usize, p: Point3| {
        let a = raw(i, p);
        if a > TAU - 1e-6 { 0.0 } else { a }
    };
    let mut angles: Vec<f64> = Vec::new();
    for (i, section) in placed.iter().enumerate() {
        angles.extend(section.profile.edges().iter().map(|e| angle(i, e.start())));
    }
    angles.sort_by(f64::total_cmp);
    angles.dedup_by(|a, b| (*a - *b).abs() <= 1e-6);

    let mut out = Vec::with_capacity(placed.len());
    for (i, section) in placed.iter().enumerate() {
        let mut pieces: Vec<(f64, ProfileEdge)> = Vec::new();
        let mut turned = 0.0;
        for edge in section.profile.edges() {
            let from = angle(i, edge.start());
            let relative = |t: f64| {
                let a = (raw(i, edge.point(t)) - from).rem_euclid(TAU);
                if a > TAU - 1e-6 { 0.0 } else { a }
            };
            let steps = edge.samples() * 4;
            let mut span = 0.0;
            for k in 1..=steps {
                let mut a = relative(k as f64 / steps as f64);
                // A single closed edge comes back to its own start angle.
                if k == steps && a < 0.5 * span {
                    a += TAU;
                }
                if a < span - 1e-9 || a - span > 2.0 {
                    return Err(unsupported(
                        "sections with different edge counts must be star-shaped",
                    ));
                }
                span = a;
            }
            turned += span;
            let mut cuts: Vec<f64> = angles
                .iter()
                .map(|a| (a - from).rem_euclid(TAU))
                .filter(|&a| a > 1e-6 && a < span - 1e-6)
                .collect();
            cuts.sort_by(f64::total_cmp);
            let mut params = vec![0.0];
            for cut in cuts {
                let (mut lo, mut hi) = (*params.last().unwrap_or(&0.0), 1.0);
                for _ in 0..60 {
                    let mid = 0.5 * (lo + hi);
                    if relative(mid) < cut {
                        lo = mid
                    } else {
                        hi = mid
                    }
                }
                params.push(0.5 * (lo + hi));
            }
            let mut rest = edge.clone();
            let mut done = 0.0;
            for k in 0..params.len() {
                let start = angle(i, edge.point(params[k]));
                if k + 1 < params.len() {
                    let t = (params[k + 1] - done) / (1.0 - done);
                    let (head, tail) = rest.split(t)?;
                    pieces.push((start, head));
                    rest = tail;
                    done = params[k + 1];
                } else {
                    pieces.push((start, rest.clone()));
                }
            }
        }
        if (turned - TAU).abs() > 1e-6 || pieces.len() != angles.len() {
            return Err(unsupported(
                "sections with different edge counts must be star-shaped",
            ));
        }
        let first = (0..pieces.len())
            .min_by(|&a, &b| pieces[a].0.total_cmp(&pieces[b].0))
            .unwrap_or(0);
        pieces.rotate_left(first);
        out.push(Profile::from_edges(
            pieces.into_iter().map(|p| p.1).collect(),
        ));
    }
    Ok(out)
}
