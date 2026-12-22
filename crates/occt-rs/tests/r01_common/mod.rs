//! Rebuilds the surfaces of `r01_data/ssi_cases.txt` (see `scripts/ssi_oracle.py`).

#![allow(dead_code)]

use occt_rs::core::{ParamRange, Surface, UvRange};
use occt_rs::geom::{
    BSplineSurface, Cone, Cylinder, Plane, Sphere, Torus, TracedBranch, TracedIntersection,
};
use occt_rs::math::{Ax3, Dir3, Point3};

pub struct Case {
    pub name: String,
    pub a: Box<dyn Surface>,
    pub b: Box<dyn Surface>,
    /// Curve count and total length reported by OCCT.
    pub occt: Option<(usize, f64)>,
}

pub fn uv(u0: f64, u1: f64, v0: f64, v1: f64) -> UvRange {
    UvRange::new(
        ParamRange::try_new(u0, u1).unwrap_or_else(|e| panic!("{e}")),
        ParamRange::try_new(v0, v1).unwrap_or_else(|e| panic!("{e}")),
    )
}

fn dir(v: &[f64]) -> Dir3 {
    Dir3::try_new(v[0], v[1], v[2]).unwrap_or_else(|| panic!("zero direction"))
}

fn surface(text: &str) -> Box<dyn Surface> {
    let mut words = text.split_whitespace();
    let kind = words.next().unwrap_or_default();
    let n: Vec<f64> = words
        .map(|w| w.parse().unwrap_or_else(|_| panic!("number {w}")))
        .collect();
    if kind == "nurbs" {
        let int = |i: usize| n[i] as usize;
        let (pu, pv, nu, nv) = (int(0), int(1), int(2), int(3));
        let ku = n[4..4 + nu + pu + 1].to_vec();
        let kv = n[5 + nu + pu..6 + nu + pu + nv + pv].to_vec();
        let poles = &n[6 + nu + pu + nv + pv..];
        let at = |i: usize, j: usize| &poles[4 * (i * nv + j)..];
        let grid = (0..nu)
            .map(|i| {
                (0..nv)
                    .map(|j| Point3::new(at(i, j)[0], at(i, j)[1], at(i, j)[2]))
                    .collect()
            })
            .collect();
        let weights = (0..nu)
            .map(|i| (0..nv).map(|j| at(i, j)[3]).collect())
            .collect();
        return Box::new(
            BSplineSurface::new(pu, pv, ku, kv, grid, weights).unwrap_or_else(|e| panic!("{e}")),
        );
    }
    let frame = Ax3::try_from_origin_z_x(Point3::new(n[0], n[1], n[2]), dir(&n[3..]), dir(&n[6..]))
        .unwrap_or_else(|| panic!("frame"));
    let p = &n[9..];
    let dom = |i: usize| uv(p[i], p[i + 1], p[i + 2], p[i + 3]);
    match kind {
        "plane" => Box::new(Plane::new(frame, dom(0))),
        "cylinder" => {
            Box::new(Cylinder::new(frame, p[0], dom(1)).unwrap_or_else(|e| panic!("{e}")))
        }
        "cone" => Box::new(Cone::new(frame, p[0], p[1], dom(2)).unwrap_or_else(|e| panic!("{e}"))),
        "sphere" => Box::new(Sphere::new(frame, p[0], dom(1)).unwrap_or_else(|e| panic!("{e}"))),
        "torus" => {
            Box::new(Torus::new(frame, p[0], p[1], dom(2)).unwrap_or_else(|e| panic!("{e}")))
        }
        other => panic!("unknown surface {other}"),
    }
}

pub fn cases() -> Vec<Case> {
    let mut lines = include_str!("../r01_data/ssi_cases.txt")
        .lines()
        .filter(|l| !l.starts_with('#'));
    let mut out = Vec::new();
    while let Some(line) = lines.next() {
        let Some(name) = line.strip_prefix("case ") else {
            panic!("expected a case, got {line}");
        };
        let mut field = |prefix: &str| {
            lines
                .next()
                .and_then(|l| l.strip_prefix(prefix))
                .unwrap_or_else(|| panic!("{name}: missing {prefix}"))
        };
        let a = surface(field("a "));
        let b = surface(field("b "));
        let mut words = field("occt ").split_whitespace();
        let occt = words
            .next()
            .and_then(|w| w.parse().ok())
            .zip(words.next().and_then(|w| w.parse().ok()));
        out.push(Case {
            name: name.to_owned(),
            a,
            b,
            occt,
        });
    }
    out
}

pub fn case(name: &str) -> Case {
    cases()
        .into_iter()
        .find(|c| c.name == name)
        .unwrap_or_else(|| panic!("no case {name}"))
}

/// Curve count as the oracle counts it: pieces meeting two at a time are one.
pub fn topological_count(branches: &[TracedBranch], merge: f64) -> usize {
    let closed = branches.iter().filter(|b| b.closed).count();
    let ends: Vec<Point3> = branches
        .iter()
        .filter(|b| !b.closed)
        .flat_map(|b| [b.samples[0].point, b.samples[b.samples.len() - 1].point])
        .collect();
    let mut nodes: Vec<Point3> = Vec::new();
    let ids: Vec<usize> = ends
        .iter()
        .map(|&p| {
            nodes
                .iter()
                .position(|q| q.distance(p) <= merge)
                .unwrap_or_else(|| {
                    nodes.push(p);
                    nodes.len() - 1
                })
        })
        .collect();
    let mut parent: Vec<usize> = (0..ends.len() / 2).collect();
    let root = |parent: &[usize], mut i: usize| {
        while parent[i] != i {
            i = parent[i];
        }
        i
    };
    for k in 0..nodes.len() {
        let at: Vec<usize> = (0..ids.len()).filter(|&e| ids[e] == k).collect();
        if at.len() == 2 {
            let (a, b) = (root(&parent, at[0] / 2), root(&parent, at[1] / 2));
            parent[a] = b;
        }
    }
    let mut roots: Vec<usize> = (0..parent.len()).map(|i| root(&parent, i)).collect();
    roots.sort_unstable();
    roots.dedup();
    closed + roots.len()
}

pub fn total_length(result: &TracedIntersection) -> f64 {
    result.branches.iter().map(TracedBranch::length).sum()
}

/// Largest mismatch between stored samples and the surfaces at their parameters.
pub fn worst_residual(result: &TracedIntersection, a: &dyn Surface, b: &dyn Surface) -> f64 {
    let wrap = |s: &dyn Surface, u: f64, v: f64| {
        let d = s.domain();
        let fix = |x: f64, r: ParamRange, periodic: bool| {
            if periodic && (x < r.start || x > r.end) {
                r.start + (x - r.start).rem_euclid(r.length())
            } else {
                x
            }
        };
        s.point(
            fix(u, d.u, s.is_u_periodic()),
            fix(v, d.v, s.is_v_periodic()),
        )
    };
    result
        .branches
        .iter()
        .flat_map(|branch| &branch.samples)
        .map(|s| {
            wrap(a, s.uv1.x, s.uv1.y)
                .distance(s.point)
                .max(wrap(b, s.uv2.x, s.uv2.y).distance(s.point))
        })
        .fold(0.0, f64::max)
}
