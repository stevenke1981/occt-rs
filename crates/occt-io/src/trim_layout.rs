//! Turns the loops of a periodic or collapsed surface into one planar region:
//! virtual seams and pole rows close loops that wind around a period.

use occt_core::{KernelResult, Surface, TessellationParams, TrimDomain};
use occt_math::Point3;

use crate::trim_mesh::surface_step;
use crate::trim_uv::{Uv, unsupported};

pub(crate) type Ring = Vec<(Uv, Point3)>;

pub(crate) struct Region {
    /// Closed rings bounding the material by even-odd parity.
    pub rings: Vec<Ring>,
    /// The rings are in `(v, u)` coordinates.
    pub transposed: bool,
}

struct Frame<'a> {
    surface: &'a dyn Surface,
    period: [Option<f64>; 2],
    poles: [Option<f64>; 2],
    natural: [(f64, f64); 2],
    transposed: bool,
    params: TessellationParams,
}

impl Frame<'_> {
    fn point(&self, uv: Uv) -> Point3 {
        if self.transposed {
            self.surface.point(uv[1], uv[0])
        } else {
            self.surface.point(uv[0], uv[1])
        }
    }

    fn pieces(&self, axis: usize, lo: Uv, hi: Uv) -> usize {
        let original = if self.transposed { 1 - axis } else { axis };
        let swap = |p: Uv| if self.transposed { [p[1], p[0]] } else { p };
        let step = surface_step(self.surface, original, (swap(lo), swap(hi)), self.params);
        (((hi[axis] - lo[axis]).abs() / step.abs().max(1e-12)).ceil() as usize).clamp(1, 512)
    }

    /// Interior points of the straight parameter segment `a -> b`.
    fn line(&self, a: Uv, b: Uv, pieces: usize) -> Vec<Uv> {
        (1..pieces)
            .map(|i| {
                let t = i as f64 / pieces as f64;
                [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t]
            })
            .collect()
    }
}

fn signed_area(ring: &Ring) -> f64 {
    (0..ring.len())
        .map(|i| {
            let (a, b) = (ring[i].0, ring[(i + 1) % ring.len()].0);
            0.5 * (a[0] * b[1] - a[1] * b[0])
        })
        .sum()
}

fn centre(ring: &Ring, axis: usize) -> f64 {
    let (lo, hi) = ring
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), (uv, _)| {
            (lo.min(uv[axis]), hi.max(uv[axis]))
        });
    0.5 * (lo + hi)
}

fn shift(ring: &mut Ring, delta: Uv) {
    for (uv, _) in ring {
        uv[0] += delta[0];
        uv[1] += delta[1];
    }
}

/// Moves `ring` by whole periods next to `target`.
fn gather(ring: &mut Ring, target: Uv, period: [Option<f64>; 2]) {
    let mut delta = [0.0; 2];
    for axis in 0..2 {
        if let Some(p) = period[axis] {
            delta[axis] = p * ((target[axis] - centre(ring, axis)) / p).round();
        }
    }
    shift(ring, delta);
}

fn crosses(a: Uv, b: Uv, c: Uv, d: Uv) -> bool {
    let side = |a: Uv, b: Uv, c: Uv| (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    side(a, b, c) * side(a, b, d) < 0.0 && side(c, d, a) * side(c, d, b) < 0.0
}

/// Start of the widest free arc among the values taken modulo `period`.
fn widest_gap(values: impl Iterator<Item = f64>, period: f64, fallback: f64) -> f64 {
    let mut wrapped: Vec<f64> = values.map(|x| x.rem_euclid(period)).collect();
    wrapped.sort_by(f64::total_cmp);
    let Some(&first) = wrapped.first() else {
        return fallback;
    };
    let mut best = (0.0, fallback);
    for (i, &a) in wrapped.iter().enumerate() {
        let b = wrapped.get(i + 1).copied().unwrap_or(first + period);
        if b - a > best.0 {
            best = (b - a, a + 0.5 * (b - a));
        }
    }
    best.1
}

/// The whole surface as a rectangle whose seam avoids `holes`.
fn rectangle(frame: &Frame<'_>, holes: &[Ring]) -> Ring {
    let start = |axis: usize| match frame.period[axis] {
        Some(p) => widest_gap(
            holes.iter().flatten().map(|(uv, _)| uv[axis]),
            p,
            frame.natural[axis].0,
        ),
        None => frame.natural[axis].0,
    };
    let lo = [start(0), start(1)];
    let hi = [0, 1].map(|axis| match frame.period[axis] {
        Some(p) => lo[axis] + p,
        None => frame.natural[axis].1,
    });
    let nu = frame.pieces(0, lo, hi).max(3);
    let nv = frame.pieces(1, lo, hi).max(2);
    let at =
        |i: usize, n: usize, axis: usize| lo[axis] + (hi[axis] - lo[axis]) * i as f64 / n as f64;
    // Opposite sides of a periodic direction must use the very same positions.
    let position = |i: usize, j: usize| {
        let u = if frame.period[0].is_some() && i == nu {
            0
        } else {
            i
        };
        let v = if frame.period[1].is_some() && j == nv {
            0
        } else {
            j
        };
        let collapsed =
            (j == 0 && frame.poles[0].is_some()) || (j == nv && frame.poles[1].is_some());
        frame.point([at(if collapsed { 0 } else { u }, nu, 0), at(v, nv, 1)])
    };
    let corner = |i: usize, j: usize| ([at(i, nu, 0), at(j, nv, 1)], position(i, j));
    let mut ring = Vec::with_capacity(2 * (nu + nv));
    ring.extend((0..nu).map(|i| corner(i, 0)));
    ring.extend((0..nv).map(|j| corner(nu, j)));
    ring.extend((0..nu).map(|i| corner(nu - i, nv)));
    ring.extend((0..nv).map(|j| corner(0, nv - j)));
    ring
}

/// `ring` restarted at index `start`, ending one winding later.
fn rotate(ring: &Ring, start: usize, turn: f64) -> Ring {
    let mut out: Ring = ring[start..].to_vec();
    out.extend(
        ring[..start]
            .iter()
            .map(|&(uv, p)| ([uv[0] + turn, uv[1]], p)),
    );
    out.push(([out[0].0[0] + turn, out[0].0[1]], out[0].1));
    out
}

/// Joins a loop travelling `+u` and one travelling `-u` by two copies of a seam.
fn band(
    frame: &Frame<'_>,
    lower: Option<Ring>,
    upper: Option<Ring>,
    mut holes: Vec<Ring>,
) -> KernelResult<Vec<Ring>> {
    let period = frame.period[0].ok_or_else(|| unsupported("winding loop on an open surface"))?;
    let row = |pole: Option<f64>, from: f64, turn: f64, like: usize| -> KernelResult<Ring> {
        let v = pole.ok_or_else(|| unsupported("face loop winds without a closing pole"))?;
        let pieces = like.clamp(8, 512);
        let point = frame.point([from, v]);
        Ok((0..pieces)
            .map(|i| ([from + turn * i as f64 / pieces as f64, v], point))
            .collect())
    };
    let (lower, mut upper) = match (lower, upper) {
        (Some(a), Some(b)) => (a, b),
        (Some(a), None) => {
            let b = row(frame.poles[1], a[0].0[0] + period, -period, a.len())?;
            (a, b)
        }
        (None, Some(b)) => {
            let a = row(frame.poles[0], b[0].0[0] - period, period, b.len())?;
            (a, b)
        }
        (None, None) => return Err(unsupported("band without boundary loops")),
    };
    if let Some(q) = frame.period[1] {
        // On a torus the upper boundary lies within one period above the lower.
        let gap = centre(&upper, 1) - centre(&lower, 1);
        let delta = gap.rem_euclid(q) - gap;
        shift(&mut upper, [0.0, delta]);
    }
    let stride = (lower.len() / 64).max(1);
    for start in (0..lower.len()).step_by(stride) {
        let first = rotate(&lower, start, period);
        let end = first[first.len() - 1].0;
        let distance = |u: f64| {
            let d = u - end[0];
            (d - period * (d / period).round()).abs()
        };
        let Some(pick) = (0..upper.len())
            .min_by(|&a, &b| distance(upper[a].0[0]).total_cmp(&distance(upper[b].0[0])))
        else {
            return Err(unsupported("empty boundary loop"));
        };
        let mut second = rotate(&upper, pick, -period);
        let offset = period * ((end[0] - second[0].0[0]) / period).round();
        shift(&mut second, [offset, 0.0]);
        let top = second[0].0;
        let pieces = frame
            .pieces(
                1,
                [end[0].min(top[0]), end[1].min(top[1])],
                [end[0].max(top[0]) + 1e-9, end[1].max(top[1])],
            )
            .max(2);
        let seam: Ring = frame
            .line(end, top, pieces)
            .into_iter()
            .map(|uv| (uv, frame.point(uv)))
            .collect();
        let mut polygon = first;
        polygon.extend(seam.iter().copied());
        polygon.extend(second);
        polygon.extend(
            seam.iter()
                .rev()
                .map(|&(uv, p)| ([uv[0] - period, uv[1]], p)),
        );
        let middle = centre(&polygon, 0);
        for hole in &mut holes {
            gather(hole, [middle, centre(hole, 1)], [Some(period), None]);
        }
        let seams = [
            (end, top),
            ([end[0] - period, end[1]], [top[0] - period, top[1]]),
        ];
        let clear = seams.iter().all(|&(a, b)| {
            std::iter::once(&polygon).chain(&holes).all(|ring| {
                (0..ring.len()).all(|i| !crosses(a, b, ring[i].0, ring[(i + 1) % ring.len()].0))
            })
        });
        if clear {
            let mut rings = vec![polygon];
            rings.append(&mut holes);
            return Ok(rings);
        }
    }
    Err(unsupported("no seam position avoids the face holes"))
}

pub(crate) fn layout(
    surface: &dyn Surface,
    trim: &TrimDomain,
    loops: Vec<(Ring, [i32; 2])>,
    params: TessellationParams,
) -> KernelResult<Region> {
    let u_winds = loops.iter().any(|l| l.1[0] != 0);
    let v_winds = loops.iter().any(|l| l.1[1] != 0);
    if u_winds && v_winds {
        return Err(unsupported("face loops wind around both surface periods"));
    }
    let n = trim.natural;
    let mut frame = Frame {
        surface,
        period: [trim.u_period, trim.v_period],
        poles: [trim.lower_pole, trim.upper_pole],
        natural: [(n.u.start, n.u.end), (n.v.start, n.v.end)],
        transposed: false,
        params,
    };
    let mut loops = loops;
    if v_winds {
        frame.transposed = true;
        frame.period.swap(0, 1);
        frame.natural.swap(0, 1);
        frame.poles = [None, None];
        for (ring, winding) in &mut loops {
            for (uv, _) in ring.iter_mut() {
                uv.swap(0, 1);
            }
            winding.swap(0, 1);
        }
    }
    let (mut lower, mut upper, mut rest) = (None, None, Vec::new());
    for (ring, winding) in loops {
        let slot = match winding[0] {
            0 => {
                rest.push(ring);
                continue;
            }
            1 => &mut lower,
            -1 => &mut upper,
            _ => return Err(unsupported("face loop winds more than once")),
        };
        if slot.replace(ring).is_some() {
            return Err(unsupported("several loops wind the same way"));
        }
    }
    if frame.transposed {
        // Transposing mirrors orientation, so the material changes sides.
        let flip = |ring: Option<Ring>| {
            ring.map(|mut ring| {
                ring.reverse();
                ring
            })
        };
        (lower, upper) = (flip(upper), flip(lower));
    }
    let rings = if lower.is_some() || upper.is_some() {
        band(&frame, lower, upper, rest)?
    } else {
        let closed = frame.period[0].is_some()
            && (frame.period[1].is_some() || frame.poles.iter().all(Option::is_some));
        let total: f64 = rest.iter().map(signed_area).sum();
        let outer = rest
            .iter()
            .max_by(|a, b| signed_area(a).abs().total_cmp(&signed_area(b).abs()));
        let area = outer.map_or(0.0, |r| signed_area(r).abs());
        let complement = closed && (rest.is_empty() || total <= 1e-9 * area);
        if complement {
            let outer = rectangle(&frame, &rest);
            let middle = [centre(&outer, 0), centre(&outer, 1)];
            for hole in &mut rest {
                gather(hole, middle, frame.period);
            }
            rest.push(outer);
        } else if let Some(middle) = outer.map(|r| [centre(r, 0), centre(r, 1)]) {
            for ring in &mut rest {
                gather(ring, middle, frame.period);
            }
        }
        rest
    };
    if rings.is_empty() {
        return Err(unsupported("face without a meshable boundary"));
    }
    Ok(Region {
        rings,
        transposed: frame.transposed,
    })
}
