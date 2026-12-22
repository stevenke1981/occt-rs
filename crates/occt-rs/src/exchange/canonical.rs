//! Recognition of analytic geometry written as splines, so that the exact
//! boolean engine can use it. A surface or curve is replaced only when its
//! samples lie on the analytic form to within rounding.

use std::collections::HashMap;
use std::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use occt_core::{
    Curve3d, DescriptorSurface, KernelResult, ParamRange, Surface, SurfaceDescriptor, UvRange,
};
use occt_geom::{BSplineSurface, Circle3d, Line3d};
use occt_math::{Ax3, Dir3, Point3, Tolerance, Vec3};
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

/// The B-spline surface equal to a linear extrusion of a spline, found from the
/// face edge that carries the profile's poles.
fn extrusion(store: &BRepStore, face: &Face) -> KernelResult<Option<BSplineSurface>> {
    let surface = face.surface.as_ref();
    if surface.descriptor().is_some() || surface.nurbs_surface_data().is_some() {
        return Ok(None);
    }
    let domain = surface.domain();
    let us: Vec<f64> = (0..=16)
        .map(|i| domain.u.lerp(f64::from(i) / 16.0))
        .collect();
    let direction = surface.d1(us[0], domain.v.lerp(0.5)).1;
    let square = direction.dot(direction);
    let straight = us.iter().all(|&u| {
        [0.1, 0.7]
            .iter()
            .all(|&f| (surface.d1(u, domain.v.lerp(f)).1 - direction).norm() <= 1e-12)
    });
    if !straight || !(square > 0.0) {
        return Ok(None);
    }
    let mut profile = None;
    let mut heights = Vec::new();
    for &wire in std::iter::once(&face.outer_wire).chain(&face.inner_wires) {
        for oriented in &store.wire(wire)?.edges {
            let edge = store.edge(oriented.id)?;
            let Some(curve) = edge.curve.as_ref() else {
                continue;
            };
            let ends = [edge.range.start, edge.range.end].map(|t| curve.point(t));
            for p in ends {
                heights.push((p - surface.point(us[0], 0.0)).dot(direction) / square);
            }
            let Some(data) = curve.nurbs_curve_data() else {
                continue;
            };
            let knots = &data.knots;
            let whole = (knots[data.degree] - domain.u.start).abs() <= 1e-12
                && (knots[knots.len() - 1 - data.degree] - domain.u.end).abs() <= 1e-12;
            if !whole {
                continue;
            }
            // The curve must be the profile moved along the direction.
            let shift = (curve.point(us[0]) - surface.point(us[0], 0.0)).dot(direction) / square;
            let size = data
                .control_points
                .iter()
                .map(|p| p.distance(data.control_points[0]))
                .fold(1.0_f64, f64::max);
            if us
                .iter()
                .all(|&u| curve.point(u).distance(surface.point(u, shift)) <= 1e-9 * size)
            {
                profile = Some((data, shift));
            }
        }
    }
    let Some((data, shift)) = profile else {
        return Ok(None);
    };
    let low = heights.iter().copied().fold(f64::INFINITY, f64::min);
    let high = heights.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if !(high - low > 1e-9) {
        return Ok(None);
    }
    // Heights of edge ends bound the face only if no edge bulges past them.
    let pad = 0.5 * (high - low);
    let (low, high) = (low - pad, high + pad);
    let grid = data
        .control_points
        .iter()
        .map(|&p| {
            vec![
                p + direction * (low - shift),
                p + direction * (high - shift),
            ]
        })
        .collect();
    let weights = data.weights.iter().map(|&w| vec![w, w]).collect();
    BSplineSurface::new(
        data.degree,
        1,
        data.knots.clone(),
        vec![low, low, high, high],
        grid,
        weights,
    )
    .map(Some)
}

/// The solid as its STEP form loads, so that meshing, properties and writing
/// treat it like any imported shape.
pub(super) fn imported(store: &mut BRepStore, id: SolidId) -> KernelResult<SolidId> {
    let text = occt_io::write_step_solids(store, &[id], "shape")?;
    occt_io::read_step_solid(&text, store)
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
            if let Some(spline) = extrusion(store, &face)? {
                face.surface = Arc::new(spline);
                self.changed = true;
            } else if face.surface.descriptor().is_none() {
                if let Some((descriptor, flipped)) = recognise(face.surface.as_ref()) {
                    let extent = UvRange::new(
                        ParamRange {
                            start: 0.0,
                            end: TAU,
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

/// Seam and degenerate pole edges of a whole sphere, as `MakeSphere` builds
/// them. Files may bound such a face by a single vertex, which the STEP writer
/// cannot express again.
fn sphere_wire(store: &mut BRepStore, frame: Ax3, radius: f64) -> KernelResult<WireId> {
    let tol = Tolerance::STANDARD.confusion;
    let south = store.add_vertex(frame.origin + frame.z_dir.as_vec() * -radius, tol);
    let north = store.add_vertex(frame.origin + frame.z_dir.as_vec() * radius, tol);
    let range = ParamRange {
        start: -FRAC_PI_2,
        end: FRAC_PI_2,
    };
    let meridian = Ax3 {
        origin: frame.origin,
        x_dir: frame.x_dir,
        y_dir: frame.z_dir,
        z_dir: -frame.y_dir,
    };
    let mut add = |start, end, curve, range, is_degenerated| {
        store.add_edge(Edge {
            start,
            end,
            curve,
            range,
            tolerance: tol,
            is_degenerated,
        })
    };
    let circle: Arc<dyn Curve3d> = Arc::new(Circle3d::new(meridian, radius, range)?);
    let seam = add(south, north, Some(circle), range, false);
    let turn = ParamRange {
        start: 0.0,
        end: TAU,
    };
    let top = add(north, north, None, turn, true);
    let bottom = add(south, south, None, turn, true);
    Ok(store.add_wire(Wire::new(
        vec![
            Oriented::forward(bottom),
            Oriented::forward(seam),
            Oriented::reversed(top),
            Oriented::reversed(seam),
        ],
        true,
    )))
}

/// A sphere solid whose only face has no edge, given the usual seam.
pub(super) fn close_sphere(store: &mut BRepStore, id: SolidId) -> KernelResult<SolidId> {
    let faces = store.solid_faces(id)?;
    let [only] = faces[..] else {
        return Ok(id);
    };
    let mut face = store.face(only.id)?.clone();
    let Some(SurfaceDescriptor::Sphere { frame, radius }) = face.surface.descriptor() else {
        return Ok(id);
    };
    for &wire in std::iter::once(&face.outer_wire).chain(&face.inner_wires) {
        for edge in &store.wire(wire)?.edges {
            if !store.edge(edge.id)?.is_degenerated {
                return Ok(id);
            }
        }
    }
    face.outer_wire = sphere_wire(store, frame, radius)?;
    face.inner_wires.clear();
    let face = store.add_face(face);
    let shell = store.add_shell(Shell::new(vec![Oriented { id: face, ..only }], true));
    Ok(store.add_solid(Solid::new(shell, Vec::new())))
}

/// A copy of `solid` with spline planes, cylinders, spheres, lines and circles
/// replaced by analytic ones and linear extrusions by B-splines; `None` when
/// there is nothing to replace.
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
    if !rebuild.changed {
        return Ok(None);
    }
    let copy = store.add_solid(Solid::new(outer, inner));
    imported(store, copy).map(Some)
}
