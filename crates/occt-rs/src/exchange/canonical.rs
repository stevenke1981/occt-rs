//! Recognition of analytic geometry written as splines, so that the exact
//! boolean engine can use it. A surface or curve is replaced only when its
//! samples lie on the analytic form to within rounding.

use std::collections::HashMap;
use std::sync::Arc;

use occt_core::{
    Curve3d, DescriptorSurface, KernelResult, ParamRange, Surface, SurfaceDescriptor, UvRange,
};
use occt_geom::{Circle3d, Line3d};
use occt_math::{Ax3, Dir3, Point3, Vec3};
use occt_topo::{
    BRepStore, Edge, EdgeId, Face, Orientation, Oriented, Shell, ShellId, Solid, SolidId, Wire,
    WireId,
};

/// Parameters sampled along each direction.
const GRID: usize = 12;

struct Sample {
    p: Point3,
    n: Vec3,
}

fn samples(surface: &dyn Surface) -> Option<Vec<Sample>> {
    let d = surface.domain();
    let mut out = Vec::new();
    for i in 0..GRID {
        for j in 0..GRID {
            let u = d.u.lerp((i as f64 + 0.37) / GRID as f64);
            let v = d.v.lerp((j as f64 + 0.41) / GRID as f64);
            let n = surface.normal(u, v)?.as_vec();
            out.push(Sample {
                p: surface.point(u, v),
                n,
            });
        }
    }
    Some(out)
}

fn frame(origin: Point3, z: Dir3) -> Ax3 {
    let x = z.any_orthogonal();
    let y = Dir3::try_from_vec(z.as_vec().cross(x.as_vec())).unwrap_or(x);
    Ax3 {
        origin,
        x_dir: x,
        y_dir: y,
        z_dir: z,
    }
}

/// The analytic form of a surface and whether its normal is the opposite one.
fn recognise(surface: &dyn Surface) -> Option<(SurfaceDescriptor, bool)> {
    let data = surface.nurbs_surface_data()?;
    let points = samples(surface)?;
    let size = data
        .control_grid
        .iter()
        .flatten()
        .map(|p| p.distance(points[0].p))
        .fold(1.0_f64, f64::max);
    let tol = 1e-9 * size;
    let n0 = points[0].n;
    let flat = data
        .control_grid
        .iter()
        .flatten()
        .all(|&p| (p - points[0].p).dot(n0).abs() <= tol);
    if flat && points.iter().all(|s| s.n.dot(n0) > 0.999_999) {
        let z = Dir3::try_from_vec(n0)?;
        return Some((
            SurfaceDescriptor::Plane {
                frame: frame(points[0].p, z),
            },
            false,
        ));
    }
    // The pair of normals furthest apart fixes the radius.
    let other = points
        .iter()
        .max_by(|a, b| n0.cross(a.n).norm().total_cmp(&n0.cross(b.n).norm()))?;
    let across = n0 - other.n;
    if across.norm() < 0.1 {
        return None;
    }
    let axis = n0.cross(other.n);
    let axis = axis * (1.0 / axis.norm());
    let project = |v: Vec3| v + axis * -v.dot(axis);
    // Cylinder: every normal is at right angles to one axis.
    if points.iter().all(|s| s.n.dot(axis).abs() <= 1e-9) {
        let r = project(points[0].p - other.p).dot(across) / across.dot(across);
        let centre = points[0].p + n0 * -r;
        let fits = points.iter().all(|s| {
            let radial = project(s.p - centre);
            (radial.norm() - r.abs()).abs() <= tol && (radial * (1.0 / r) + -s.n).norm() <= 1e-7
        });
        if fits && r.abs() > tol {
            return Some((
                SurfaceDescriptor::Cylinder {
                    frame: frame(centre, Dir3::try_from_vec(axis)?),
                    radius: r.abs(),
                },
                r < 0.0,
            ));
        }
        return None;
    }
    let r = (points[0].p - other.p).dot(across) / across.dot(across);
    let centre = points[0].p + n0 * -r;
    let fits = points.iter().all(|s| {
        ((s.p - centre) * (1.0 / r) + -s.n).norm() <= 1e-7 && {
            (s.p.distance(centre) - r.abs()).abs() <= tol
        }
    });
    (fits && r.abs() > tol).then(|| {
        (
            SurfaceDescriptor::Sphere {
                frame: frame(centre, Dir3::Z),
                radius: r.abs(),
            },
            r < 0.0,
        )
    })
}

/// A line or circle equal to a spline edge, with the parameters of its ends.
fn recognise_curve(edge: &Edge) -> Option<(Arc<dyn Curve3d>, ParamRange)> {
    let curve = edge.curve.as_ref()?;
    if curve.descriptor().is_some() || curve.nurbs_curve_data().is_none() {
        return None;
    }
    let range = edge.range;
    let at = |f: f64| curve.point(range.lerp(f));
    let points: Vec<Point3> = (0..=48).map(|i| at(f64::from(i) / 48.0)).collect();
    let (start, end) = (points[0], points[48]);
    let size = points
        .iter()
        .map(|p| p.distance(start))
        .fold(0.0_f64, f64::max);
    let tol = 1e-9 * size.max(1.0);
    let chord = end - start;
    if chord.norm() > tol
        && points
            .iter()
            .all(|&p| (p - start).cross(chord).norm() / chord.norm() <= tol)
    {
        let line = Line3d::from_points(start, end).ok()?;
        let range = line.domain();
        return Some((Arc::new(line), range));
    }
    let (a, b, c) = (points[0], points[16], points[32]);
    let (u, v) = (b - a, c - a);
    let w = u.cross(v);
    let w2 = w.dot(w);
    if !(w2 > 1e-12 * u.dot(u) * v.dot(v)) {
        return None;
    }
    let centre = a + (w.cross(u) * v.dot(v) + v.cross(w) * u.dot(u)) * (0.5 / w2);
    let radius = centre.distance(a);
    let z = Dir3::try_from_vec(w)?;
    if !points.iter().all(|&p| {
        (p.distance(centre) - radius).abs() <= tol && (p - centre).dot(z.as_vec()).abs() <= tol
    }) {
        return None;
    }
    let x = Dir3::try_from_vec(a - centre)?;
    let y = Dir3::try_from_vec(z.as_vec().cross(x.as_vec()))?;
    let angle = |p: Point3| {
        (p - centre)
            .dot(y.as_vec())
            .atan2((p - centre).dot(x.as_vec()))
    };
    let mut sweep = 0.0;
    let mut last = 0.0;
    for &p in &points[1..] {
        let now = angle(p);
        sweep += (now - last + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU)
            - std::f64::consts::PI;
        last = now;
    }
    let range = ParamRange {
        start: 0.0,
        end: sweep,
    };
    let frame = Ax3 {
        origin: centre,
        x_dir: x,
        y_dir: y,
        z_dir: z,
    };
    let circle = Circle3d::new(frame, radius, range).ok()?;
    Some((Arc::new(circle), range))
}

#[derive(Default)]
struct Rebuild {
    edges: HashMap<EdgeId, EdgeId>,
    changed: bool,
}

impl Rebuild {
    fn edge(&mut self, store: &mut BRepStore, id: EdgeId) -> KernelResult<EdgeId> {
        if let Some(&new) = self.edges.get(&id) {
            return Ok(new);
        }
        let mut edge = store.edge(id)?.clone();
        let new = match recognise_curve(&edge) {
            Some((curve, range)) => {
                edge.curve = Some(curve);
                edge.range = range;
                self.changed = true;
                store.add_edge(edge)
            }
            None => id,
        };
        self.edges.insert(id, new);
        Ok(new)
    }

    fn wire(&mut self, store: &mut BRepStore, id: WireId) -> KernelResult<WireId> {
        let wire = store.wire(id)?.clone();
        let edges = wire
            .edges
            .iter()
            .map(|e| {
                Ok(Oriented {
                    id: self.edge(store, e.id)?,
                    ..*e
                })
            })
            .collect::<KernelResult<Vec<_>>>()?;
        Ok(store.add_wire(Wire::new(edges, wire.is_closed)))
    }

    fn shell(&mut self, store: &mut BRepStore, id: ShellId) -> KernelResult<ShellId> {
        let shell = store.shell(id)?.clone();
        let mut faces = Vec::with_capacity(shell.faces.len());
        for oriented in &shell.faces {
            let mut face: Face = store.face(oriented.id)?.clone();
            if face.surface.descriptor().is_none() {
                if let Some((descriptor, flipped)) = recognise(face.surface.as_ref()) {
                    let extent = UvRange::new(
                        ParamRange {
                            start: 0.0,
                            end: std::f64::consts::TAU,
                        },
                        face.surface.domain().v,
                    );
                    face.surface = Arc::new(DescriptorSurface::new(descriptor, extent));
                    if flipped {
                        face.orientation = face.orientation.compose(Orientation::Reversed);
                    }
                    self.changed = true;
                }
            }
            face.outer_wire = self.wire(store, face.outer_wire)?;
            face.inner_wires = face
                .inner_wires
                .iter()
                .map(|&w| self.wire(store, w))
                .collect::<KernelResult<_>>()?;
            faces.push(Oriented {
                id: store.add_face(face),
                ..*oriented
            });
        }
        Ok(store.add_shell(Shell::new(faces, shell.is_closed)))
    }
}

/// A copy of `solid` with spline planes, cylinders, spheres, lines and circles
/// replaced by analytic ones; `None` when there is nothing to replace.
pub(super) fn solid(store: &mut BRepStore, id: SolidId) -> KernelResult<Option<SolidId>> {
    let spline = store.solid_faces(id)?.iter().any(|f| {
        store
            .face(f.id)
            .is_ok_and(|face| face.surface.descriptor().is_none())
    });
    if !spline {
        return Ok(None);
    }
    let original = store.solid(id)?.clone();
    let mut rebuild = Rebuild::default();
    let outer = rebuild.shell(store, original.outer_shell)?;
    let inner = original
        .inner_shells
        .iter()
        .map(|&s| rebuild.shell(store, s))
        .collect::<KernelResult<_>>()?;
    Ok(rebuild
        .changed
        .then(|| store.add_solid(Solid::new(outer, inner))))
}
