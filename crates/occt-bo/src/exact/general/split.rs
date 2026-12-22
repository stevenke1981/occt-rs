//! Finds every point where curves and faces of the two operands meet.

use std::collections::BTreeSet;

use occt_math::{BBox3, Point3};

use super::curve::{self, Roots};
use super::inside::Place;
use super::pool::{Chain, MERGE};
use super::setup::Model;
use super::ssi::{self, Branch};
use super::unsupported;
use occt_core::KernelResult;
use occt_geom::Circle3d;
use occt_math::Ax3;
use std::sync::Arc;

/// An intersection curve and the two faces that produced it.
pub(super) struct SectionChain {
    pub chain: usize,
    pub faces: [usize; 2],
}

#[derive(Default)]
pub(super) struct Contacts {
    pub sections: Vec<SectionChain>,
    /// Pairs of faces lying on the same surface.
    pub shared: Vec<[usize; 2]>,
}

fn overlap(a: &BBox3, b: &BBox3) -> bool {
    let pad = 1e-5;
    a.min.x <= b.max.x + pad
        && b.min.x <= a.max.x + pad
        && a.min.y <= b.max.y + pad
        && b.min.y <= a.max.y + pad
        && a.min.z <= b.max.z + pad
        && b.min.z <= a.max.z + pad
}

fn closest_pairs(c: &Chain, d: &Chain) -> Vec<(f64, f64, Point3, bool)> {
    let count = |x: &Chain| {
        if x.curve.descriptor().is_some() {
            48
        } else {
            192
        }
    };
    let (n, m) = (count(c), count(d));
    let s_at = |i: usize| c.a + (c.b - c.a) * i as f64 / n as f64;
    let t_at = |j: usize| d.a + (d.b - d.a) * j as f64 / m as f64;
    let dp: Vec<Point3> = (0..=m).map(|j| d.curve.point(t_at(j))).collect();
    let nearest: Vec<(f64, usize)> = (0..=n)
        .map(|i| {
            let p = c.curve.point(s_at(i));
            let mut best = (f64::INFINITY, 0);
            for (j, &q) in dp.iter().enumerate() {
                let x = p.distance_squared(q);
                if x < best.0 {
                    best = (x, j);
                }
            }
            (best.0.sqrt(), best.1)
        })
        .collect();
    let reach = c.speed * (c.b - c.a) / n as f64 + d.speed * (d.b - d.a) / m as f64;
    let mut out: Vec<(f64, f64, Point3, bool)> = Vec::new();
    for i in 0..=n {
        let here = nearest[i].0;
        if here > reach || (i > 0 && nearest[i - 1].0 < here) || (i < n && nearest[i + 1].0 <= here)
        {
            continue;
        }
        let (mut s, mut t) = (s_at(i), t_at(nearest[i].1));
        let mut lambda = 1e-6;
        let mut value = c.curve.point(s).distance_squared(d.curve.point(t));
        for _ in 0..60 {
            let r = c.curve.point(s) - d.curve.point(t);
            let (u, v) = (c.curve.d1(s), d.curve.d1(t));
            let (a, b, e) = (u.dot(u), -u.dot(v), v.dot(v));
            let (g, h) = (u.dot(r), -v.dot(r));
            let (aa, ee) = (a * (1.0 + lambda), e * (1.0 + lambda));
            let det = aa * ee - b * b;
            if det.abs() < 1e-30 {
                break;
            }
            let ns = (s - (ee * g - b * h) / det).clamp(c.a, c.b);
            let nt = (t - (aa * h - b * g) / det).clamp(d.a, d.b);
            let next = c.curve.point(ns).distance_squared(d.curve.point(nt));
            if next < value {
                (s, t, value) = (ns, nt, next);
                lambda *= 0.2;
            } else {
                lambda *= 10.0;
                if lambda > 1e8 {
                    break;
                }
            }
        }
        if value.sqrt() > MERGE * 0.5 {
            continue;
        }
        let p = c.curve.point(s);
        let (u, v) = (c.curve.d1(s), d.curve.d1(t));
        let parallel = u.cross(v).norm() < 1e-4 * u.norm() * v.norm();
        if !out.iter().any(|x| x.2.distance(p) < MERGE) {
            out.push((s, t, p, parallel));
        }
    }
    out
}

fn split_pair(model: &mut Model, c: usize, d: usize) -> KernelResult<()> {
    let (x, y) = (&model.pool.chains[c], &model.pool.chains[d]);
    if !overlap(&x.bbox, &y.bbox) {
        return Ok(());
    }
    let mut hits = closest_pairs(x, y);
    // Overlapping stretches are resolved by the end vertices alone.
    hits.retain(|h| {
        if !h.3 {
            return true;
        }
        let step = (x.b - x.a) * 1e-3;
        let s = if h.0 + step <= x.b {
            h.0 + step
        } else {
            h.0 - step
        };
        curve::project(y.curve.as_ref(), y.a, y.b, x.curve.point(s)).1 > MERGE
    });
    for (s, t, p, _) in hits {
        let v = model.pool.verts.add(p)?;
        model.pool.chains[c].split(s, v);
        model.pool.chains[d].split(t, v);
    }
    Ok(())
}

fn side_chains(model: &Model, side: usize) -> (BTreeSet<usize>, BTreeSet<usize>) {
    let mut boundary = BTreeSet::new();
    let mut seams = BTreeSet::new();
    for f in model.faces.iter().filter(|f| f.side == side) {
        boundary.extend(f.boundary().map(|u| u.0));
        seams.extend(f.seams.iter().copied());
    }
    (boundary, seams)
}

/// Splits each face's seams where they cross its own boundary.
pub(super) fn seams(model: &mut Model) -> KernelResult<()> {
    for i in 0..model.faces.len() {
        let seams = model.faces[i].seams.clone();
        let boundary: Vec<usize> = model.faces[i].boundary().map(|u| u.0).collect();
        for &s in &seams {
            for &c in &boundary {
                split_pair(model, s, c)?;
            }
        }
        if let [a, b] = seams[..] {
            split_pair(model, a, b)?;
        }
    }
    Ok(())
}

fn edges_against_faces(model: &mut Model, side: usize) -> KernelResult<()> {
    let (boundary, seams) = side_chains(model, side);
    let others: Vec<usize> = (0..model.faces.len())
        .filter(|&i| model.faces[i].side != side)
        .collect();
    for &c in boundary.iter().chain(&seams) {
        for &g in &others {
            let chain = &model.pool.chains[c];
            if !overlap(&chain.bbox, &model.patches[g].bbox) {
                continue;
            }
            let surf = model.faces[g].surf;
            let curve = chain.curve.clone();
            let f = |t: f64| surf.implicit(curve.point(t));
            match curve::roots(&f, chain.speed, chain.a, chain.b) {
                Roots::Coincident => {
                    if surf.is_plane() || !boundary.contains(&c) {
                        continue;
                    }
                    let shared = model.faces.iter().any(|x| {
                        x.side == side
                            && x.boundary().any(|u| u.0 == c)
                            && x.surf.same_surface(&surf, 1e-7).is_some()
                    });
                    if shared {
                        continue;
                    }
                    for s in [0.07, 0.29, 0.5, 0.71, 0.93] {
                        let p = curve.point(chain.a + (chain.b - chain.a) * s);
                        if model.trims[g].place(p)? != Place::Out {
                            return Err(unsupported(
                                "an edge lies on a curved face of the other solid",
                            ));
                        }
                    }
                }
                Roots::Isolated { cross, touch } => {
                    for t in touch {
                        if model.trims[g].place(curve.point(t))? != Place::Out {
                            return Err(unsupported("an edge touches a face tangentially"));
                        }
                    }
                    for t in cross {
                        let p = curve.point(t);
                        if model.trims[g].place(p)? != Place::Out {
                            let v = model.pool.verts.add(p)?;
                            model.pool.chains[c].split(t, v);
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

fn add_branch(model: &mut Model, branch: Branch) -> KernelResult<usize> {
    let Branch {
        mut curve,
        a,
        b,
        closed,
    } = branch;
    let (v0, v1) = if closed {
        // Start the loop at an existing vertex when one lies on it.
        let found = model
            .pool
            .verts
            .points
            .iter()
            .enumerate()
            .find(|&(_, &p)| curve::project(curve.as_ref(), a, b, p).1 <= MERGE)
            .map(|(i, &p)| (i, p));
        let v = match found {
            Some((v, p)) => {
                if let Some(occt_core::CurveDescriptor::Circle { frame, radius }) =
                    curve.descriptor()
                {
                    let x = occt_math::Dir3::try_from_vec(p - frame.origin)
                        .and_then(|x| Ax3::try_from_origin_z_x(frame.origin, frame.z_dir, x));
                    if let Some(frame) = x {
                        curve = Arc::new(Circle3d::full(frame, radius)?);
                    }
                }
                v
            }
            None => model.pool.verts.add(curve.point(a))?,
        };
        (v, v)
    } else {
        (
            model.pool.verts.add(curve.point(a))?,
            model.pool.verts.add(curve.point(b))?,
        )
    };
    // A loop whose start vertex lies inside its range is split there instead.
    let mut chain = Chain::new(curve.clone(), a, b, v0, v1);
    if closed && curve.point(a).distance(model.pool.verts.points[v0]) > MERGE {
        let start = model.pool.verts.add(curve.point(a))?;
        chain = Chain::new(curve.clone(), a, b, start, start);
        let (t, _) = curve::project(curve.as_ref(), a, b, model.pool.verts.points[v0]);
        chain.split(t, v0);
    }
    Ok(model.pool.add_chain(chain))
}

fn surfaces(model: &mut Model, out: &mut Contacts) -> KernelResult<()> {
    let count = model.faces.len();
    for f in 0..count {
        for g in 0..count {
            if model.faces[f].side != 0
                || model.faces[g].side != 1
                || !overlap(&model.patches[f].bbox, &model.patches[g].bbox)
            {
                continue;
            }
            if model.faces[f]
                .surf
                .same_surface(&model.faces[g].surf, 1e-7)
                .is_some()
            {
                out.shared.push([f, g]);
                continue;
            }
            let section = ssi::intersect(&model.patches[f], &model.patches[g])?;
            for p in section.tangencies {
                if model.trims[f].place(p)? != Place::Out && model.trims[g].place(p)? != Place::Out
                {
                    return Err(unsupported("two faces touch tangentially"));
                }
            }
            for branch in section.curves {
                let chain = add_branch(model, branch)?;
                out.sections.push(SectionChain {
                    chain,
                    faces: [f, g],
                });
            }
        }
    }
    Ok(())
}

/// Collects all shared vertices and intersection curves of both operands.
pub(super) fn operands(model: &mut Model) -> KernelResult<Contacts> {
    for f in 0..model.faces.len() {
        let Some(v) = model.faces[f].surf.apex_v() else {
            continue;
        };
        if model.faces[f].singular.is_empty() {
            continue;
        }
        let apex = model.faces[f].surf.point(0.0, v);
        for g in 0..model.faces.len() {
            if model.faces[g].side != model.faces[f].side
                && model.faces[g].surf.implicit(apex).abs() < 1e-6
                && model.trims[g].place(apex)? != Place::Out
            {
                return Err(unsupported("a cone apex lies on the other solid"));
            }
        }
    }
    edges_against_faces(model, 0)?;
    edges_against_faces(model, 1)?;
    let (a, sa) = side_chains(model, 0);
    let (b, sb) = side_chains(model, 1);
    for &c in a.iter().chain(&sa) {
        for &d in b.iter().chain(&sb) {
            split_pair(model, c, d)?;
        }
    }
    let mut out = Contacts::default();
    surfaces(model, &mut out)?;
    Ok(out)
}
