//! Operand preparation: generic parameter frames, periodic seams and patches.

use std::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use occt_core::{Curve3d, KernelResult, ParamRange};
use occt_geom::{Circle3d, Line3d};
use occt_math::{Ax3, BBox3, Dir3, Point3, Vec3};

use super::inside::{Trim, pcurve, sample_count};
use super::load::Face;
use super::pool::{Chain, Pool};
use super::ssi::Patch;
use super::surf::{Kind, Surf};
use super::unsupported;

/// Seam rotations tried in turn when a choice turns out to be degenerate.
const ANGLES: [f64; 4] = [0.0, 0.713_1, 2.279_1, 3.911_7];

pub(super) struct Model {
    pub pool: Pool,
    pub faces: Vec<Face>,
    pub trims: Vec<Trim>,
    pub patches: Vec<Patch>,
}

fn samples(pool: &Pool, face: &Face) -> Vec<Point3> {
    let mut out = Vec::new();
    for &(c, _) in face.boundary() {
        let c = &pool.chains[c];
        out.extend((0..=64).map(|i| c.curve.point(c.a + (c.b - c.a) * f64::from(i) / 64.0)));
    }
    out
}

fn sphere_frame(pool: &Pool, faces: &[Face], index: usize, r: f64, attempt: usize) -> Surf {
    let face = &faces[index];
    let own = face.surf.frame;
    let axes: [[f64; 3]; 6] = [
        own.z_dir.as_vec().to_array(),
        [0.36, 0.48, 0.80],
        [-0.60, 0.64, 0.48],
        [0.48, -0.80, 0.36],
        [0.80, 0.36, -0.48],
        [-0.2857, -0.4286, 0.8571],
    ];
    let boundary = samples(pool, face);
    let clearance = |z: Vec3| {
        let mut best = f64::INFINITY;
        for pole in [own.origin + z * r, own.origin - z * r] {
            for &p in &boundary {
                best = best.min(p.distance(pole));
            }
            for other in faces.iter().filter(|f| f.side != face.side) {
                best = best.min(other.surf.implicit(pole).abs());
            }
        }
        best
    };
    let mut chosen: Option<(f64, usize)> = None;
    for k in 0..axes.len() {
        let i = (k + attempt) % axes.len();
        let a = axes[i];
        let z = Vec3::new(a[0], a[1], a[2]);
        let score = clearance(z / z.norm());
        if chosen.is_none_or(|c| score > c.0) {
            chosen = Some((score, i));
        }
        if score > 0.05 * r {
            break;
        }
    }
    let i = chosen.map_or(0, |c| c.1);
    let surf = if i == 0 {
        face.surf.clone()
    } else {
        let a = axes[i];
        let z = Dir3::try_new(a[0], a[1], a[2]).unwrap_or(Dir3::Z);
        face.surf.with_frame(Ax3::from_origin_and_z(own.origin, z))
    };
    surf.rotated(ANGLES[attempt % ANGLES.len()])
}

fn line_chain(pool: &mut Pool, a: Point3, b: Point3) -> KernelResult<usize> {
    let line = Line3d::from_points(a, b)?;
    let range = line.domain();
    let v0 = pool.verts.add(a)?;
    let v1 = pool.verts.add(b)?;
    Ok(pool.add_chain(Chain::new(Arc::new(line), range.start, range.end, v0, v1)))
}

fn circle_chain(pool: &mut Pool, frame: Ax3, radius: f64, a: f64, b: f64) -> KernelResult<usize> {
    let circle = Circle3d::new(frame, radius, ParamRange::try_new(a, b)?)?;
    let v0 = pool.verts.add(circle.point(a))?;
    let v1 = pool.verts.add(circle.point(b))?;
    Ok(pool.add_chain(Chain::new(Arc::new(circle), a, b, v0, v1)))
}

/// Adds the seams of one face and returns its parameter window.
fn seams(pool: &mut Pool, face: &mut Face, attempt: usize) -> KernelResult<([f64; 2], [f64; 2])> {
    let surf = face.surf.clone();
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for &(c, _) in face.boundary() {
        let c = &pool.chains[c];
        for q in pcurve(
            &surf,
            c.curve.as_ref(),
            c.a,
            c.b,
            sample_count(c.curve.as_ref()),
        ) {
            for k in 0..2 {
                lo[k] = lo[k].min(q[k]);
                hi[k] = hi[k].max(q[k]);
            }
        }
    }
    let frame = surf.frame;
    let (x, y, z) = (frame.x_dir, frame.y_dir, frame.z_dir);
    let meridian = |center: Point3| Ax3 {
        origin: center,
        x_dir: x,
        y_dir: z,
        z_dir: -y,
    };
    match surf.kind {
        Kind::Plane => Ok((lo, hi)),
        Kind::Nurbs(ref n) => {
            for k in 0..2 {
                if n.closed[k] {
                    let curve = Arc::new(n.seam(k)?);
                    let range = curve.domain();
                    let v0 = pool.verts.add(curve.point(range.start))?;
                    let v1 = pool.verts.add(curve.point(range.end))?;
                    let chain = Chain::new(curve, range.start, range.end, v0, v1);
                    face.seams.push(pool.add_chain(chain));
                }
            }
            Ok((n.lo, n.hi))
        }
        Kind::Cylinder { .. } | Kind::Cone { .. } => {
            let apex = surf.apex_v().filter(|_| !face.singular.is_empty());
            let (mut lo, mut hi) = (lo[1], hi[1]);
            if let Some(v) = apex {
                if v < lo {
                    lo = v;
                } else {
                    hi = hi.max(v);
                    lo = lo.min(v);
                }
            }
            if hi - lo < 1e-7 {
                return Err(unsupported("curved face has no axial extent"));
            }
            let pad = 0.03 * (hi - lo) + 0.01;
            let (mut start, mut end) = (lo - pad, hi + pad);
            if let Some(v) = surf.apex_v() {
                if apex.is_some() {
                    if (lo - v).abs() < 1e-9 {
                        start = v;
                    } else {
                        end = v;
                    }
                } else if v < lo {
                    start = start.max(0.5 * (v + lo));
                } else if v > hi {
                    end = end.min(0.5 * (v + hi));
                }
            }
            face.seams.push(line_chain(
                pool,
                surf.point(0.0, start),
                surf.point(0.0, end),
            )?);
            Ok(([0.0, start], [TAU, end]))
        }
        Kind::Sphere { r } => {
            face.seams.push(circle_chain(
                pool,
                meridian(frame.origin),
                r,
                -FRAC_PI_2,
                FRAC_PI_2,
            )?);
            Ok(([0.0, -FRAC_PI_2], [TAU, FRAC_PI_2]))
        }
        Kind::Torus { major, minor } => {
            let v0 = ANGLES[attempt % ANGLES.len()];
            face.seams.push(circle_chain(
                pool,
                meridian(frame.origin + x * major),
                minor,
                v0,
                v0 + TAU,
            )?);
            let ring = Ax3 {
                origin: frame.origin + z * (minor * v0.sin()),
                ..frame
            };
            face.seams.push(circle_chain(
                pool,
                ring,
                major + minor * v0.cos(),
                0.0,
                TAU,
            )?);
            Ok(([0.0, v0], [TAU, v0 + TAU]))
        }
    }
}

fn patch(pool: &Pool, face: &Face, lo: [f64; 2], hi: [f64; 2]) -> Patch {
    let surf = face.surf.clone();
    let (mut lo, mut hi) = (lo, hi);
    let mut bb;
    if surf.is_plane() {
        let points = samples(pool, face);
        bb = BBox3::from_point(points.first().copied().unwrap_or(surf.frame.origin));
        for p in points {
            bb.expand_point(p);
        }
        for k in 0..2 {
            let pad = 0.02 * (hi[k] - lo[k]) + 0.01;
            lo[k] -= pad;
            hi[k] += pad;
        }
    } else {
        bb = BBox3::from_point(surf.point(lo[0], lo[1]));
        for i in 0..=64 {
            for j in 0..=64 {
                bb.expand_point(surf.point(
                    lo[0] + (hi[0] - lo[0]) * f64::from(i) / 64.0,
                    lo[1] + (hi[1] - lo[1]) * f64::from(j) / 64.0,
                ));
            }
        }
    }
    let pad = 0.003 * bb.max.distance(bb.min) + 1e-4;
    let d = Vec3::new(pad, pad, pad);
    bb.expand_point(bb.min - d);
    bb.expand_point(bb.max + d);
    Patch {
        surf,
        lo,
        hi,
        bbox: bb,
    }
}

/// Chooses parameter frames, adds seams and prepares queries for all faces.
pub(super) fn model(mut pool: Pool, mut faces: Vec<Face>, attempt: usize) -> KernelResult<Model> {
    for i in 0..faces.len() {
        faces[i].surf = match faces[i].surf.kind {
            Kind::Sphere { r } => sphere_frame(&pool, &faces, i, r, attempt),
            _ => faces[i].surf.rotated(ANGLES[attempt % ANGLES.len()]),
        };
    }
    let trims: Vec<Trim> = faces.iter().map(|f| Trim::new(&pool, f)).collect();
    let mut patches = Vec::with_capacity(faces.len());
    for face in &mut faces {
        let (lo, hi) = seams(&mut pool, face, attempt)?;
        patches.push(patch(&pool, face, lo, hi));
    }
    Ok(Model {
        pool,
        faces,
        trims,
        patches,
    })
}
