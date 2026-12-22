//! Builds the parameter-space half-edges of each face and traces its regions.

use std::collections::HashSet;

use occt_core::KernelResult;

use super::arrange::{self, Half, Region, Role};
use super::inside::{Place, pcurve, sample_count};
use super::setup::Model;
use super::split::Contacts;
use super::surf::Kind;
use super::unsupported;

struct Builder<'a> {
    model: &'a Model,
    face: usize,
    halves: Vec<Half>,
    used: HashSet<usize>,
}

impl Builder<'_> {
    /// Adds one directed half of canonical edge `e`.
    fn half(&mut self, e: usize, fwd: bool, role: Role) {
        let model = self.model;
        let surf = model.faces[self.face].surf.clone();
        let edge = &model.pool.edges[e];
        let n = sample_count(edge.curve.as_ref());
        let mut uv = pcurve(&surf, edge.curve.as_ref(), edge.a, edge.b, n);
        let window = model.patches[self.face].lo;
        let periodic = [surf.period(0), surf.period(1)];
        for k in 0..2 {
            let Some(period) = periodic[k] else {
                continue;
            };
            let shift = period * ((uv[n / 2][k] - window[k]) / period).floor();
            for q in &mut uv {
                q[k] -= shift;
            }
        }
        // A curve running along a window edge belongs to the side holding the face.
        let sign = if fwd { 1.0 } else { -1.0 };
        let d = [sign * (uv[n][0] - uv[0][0]), sign * (uv[n][1] - uv[0][1])];
        for k in 0..2 {
            let Some(period) = periodic[k] else {
                continue;
            };
            let on_edge = uv.iter().all(|q| {
                let r = (q[k] - window[k]).rem_euclid(period);
                r < 1e-6 || r > period - 1e-6
            });
            if on_edge {
                // Interior lies to the left of the traversal.
                let toward_positive = if k == 0 { -d[1] > 0.0 } else { d[0] > 0.0 };
                let value = if toward_positive {
                    window[k]
                } else {
                    window[k] + period
                };
                for q in &mut uv {
                    q[k] = value;
                }
            }
        }
        let tangent = |t: f64, q: [f64; 2], fallback: [f64; 2]| {
            let d = surf.uv_direction(q[0], q[1], edge.curve.d1(t));
            let d = [sign * d[0], sign * d[1]];
            if d[0].hypot(d[1]) > 1e-9 { d } else { fallback }
        };
        let (first, last) = if fwd { (0, n) } else { (n, 0) };
        let (t0, t1) = if fwd {
            (edge.a, edge.b)
        } else {
            (edge.b, edge.a)
        };
        let step = |i: usize, j: usize| [uv[j][0] - uv[i][0], uv[j][1] - uv[i][1]];
        let second = if fwd { 1 } else { n - 1 };
        let before = if fwd { n - 1 } else { 1 };
        let out_tangent = tangent(t0, uv[first], step(first, second));
        let end = tangent(t1, uv[last], step(before, last));
        let (from, to) = if fwd {
            (edge.v0, edge.v1)
        } else {
            (edge.v1, edge.v0)
        };
        self.halves.push(Half {
            edge: Some(e),
            fwd,
            role,
            from,
            to,
            uv,
            out_tangent,
            back_tangent: [-end[0], -end[1]],
        });
    }

    fn degenerate(&mut self, vertex: usize, v: f64, forward: bool) {
        let [lo, hi] = self.model.faces[self.face].surf.u_window();
        let (a, b) = if forward { (lo, hi) } else { (hi, lo) };
        let sign = if forward { 1.0 } else { -1.0 };
        let uv = (0..=32)
            .map(|i| [a + (b - a) * f64::from(i) / 32.0, v])
            .collect();
        self.halves.push(Half {
            edge: None,
            fwd: true,
            role: Role::Degenerate,
            from: vertex,
            to: vertex,
            uv,
            out_tangent: [sign, 0.0],
            back_tangent: [-sign, 0.0],
        });
    }

    /// Canonical edges of a chain whose sample points the predicate accepts.
    fn pieces(
        &self,
        chain: usize,
        accept: impl Fn(Place) -> bool,
        faces: &[usize],
    ) -> KernelResult<Vec<(usize, bool)>> {
        let mut out = Vec::new();
        for &(e, same) in self.model.pool.chains[chain].pieces() {
            // A piece may graze a boundary at isolated points, so one sample
            // is not enough.
            let mut keep = true;
            for s in [0.5, 0.2718, 0.6871] {
                let p = self.model.pool.edges[e].point(s);
                for &f in faces {
                    keep &= accept(self.model.trims[f].place(p)?);
                }
            }
            if keep {
                out.push((e, same));
            }
        }
        Ok(out)
    }

    fn section(&mut self, e: usize) {
        if self.used.insert(e) {
            self.half(e, true, Role::Section);
            self.half(e, false, Role::Section);
        }
    }
}

/// Half-edges and regions of one face.
pub(super) fn regions(
    model: &mut Model,
    contacts: &Contacts,
    index: usize,
) -> KernelResult<(Vec<Half>, Vec<Region>)> {
    // Poles and apices need pool vertices before the shared borrow below.
    let surf = model.faces[index].surf.clone();
    let mut singular: Vec<(usize, f64, bool)> = Vec::new();
    match surf.kind {
        // A free-form input face lists the poles it contains as degenerate edges.
        Kind::Nurbs(_) => {
            for (v, forward) in surf.poles() {
                let pole = surf.point(surf.u_window()[0], v);
                let found = model.faces[index]
                    .singular
                    .iter()
                    .copied()
                    .find(|&i| model.pool.verts.points[i].distance(pole) < 1e-6);
                if let Some(vertex) = found {
                    singular.push((vertex, v, forward));
                }
            }
        }
        Kind::Sphere { .. } => {
            for (v, forward) in surf.poles() {
                let pole = surf.point(surf.u_window()[0], v);
                match model.trims[index].place(pole)? {
                    Place::In => {
                        singular.push((model.pool.verts.add(pole)?, v, forward));
                    }
                    Place::On => {
                        return Err(unsupported("a sphere pole lies on a face boundary"));
                    }
                    Place::Out => {}
                }
            }
        }
        Kind::Cone { .. } if !model.faces[index].singular.is_empty() => {
            if let Some(v) = surf.apex_v() {
                let low = (v - model.patches[index].lo[1]).abs() < 1e-9;
                let apex = surf.point(0.0, v);
                singular.push((model.pool.verts.add(apex)?, v, low));
            }
        }
        _ => {}
    }
    let face = &model.faces[index];
    let mut b = Builder {
        model,
        face: index,
        halves: Vec::new(),
        used: HashSet::new(),
    };
    for &(chain, fwd) in face.boundary() {
        let mut pieces = model.pool.chains[chain].pieces().to_vec();
        if !fwd {
            pieces.reverse();
        }
        for (e, same) in pieces {
            b.used.insert(e);
            b.half(e, fwd == same, Role::Boundary);
        }
    }
    for &chain in &face.seams {
        for (e, _) in b.pieces(chain, |p| p != Place::Out, &[index])? {
            if b.used.insert(e) {
                b.half(e, true, Role::Seam);
                b.half(e, false, Role::Seam);
            }
        }
    }
    for section in &contacts.sections {
        if !section.faces.contains(&index) {
            continue;
        }
        for (e, _) in b.pieces(section.chain, |p| p != Place::Out, &section.faces)? {
            b.section(e);
        }
    }
    for pair in &contacts.shared {
        let other = match pair {
            [f, g] if *f == index => *g,
            [f, g] if *g == index => *f,
            _ => continue,
        };
        let partner = &model.faces[other];
        for &(chain, _) in partner.boundary() {
            for (e, _) in b.pieces(chain, |p| p == Place::In, &[index])? {
                b.section(e);
            }
        }
        for &chain in &partner.seams {
            for (e, _) in b.pieces(chain, |p| p != Place::Out, &[other])? {
                let p = model.pool.edges[e].point(0.5);
                if model.trims[index].place(p)? == Place::In {
                    b.section(e);
                }
            }
        }
    }
    for (vertex, v, forward) in singular {
        b.degenerate(vertex, v, forward);
    }
    let halves = b.halves;
    let regions = arrange::regions(&surf, &halves)?;
    Ok((halves, regions))
}
