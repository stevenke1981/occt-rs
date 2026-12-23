//! Preserve UV trims of elliptic edges lying on cylindrical faces. Without
//! these p-curves a STEP importer must approximate the edge projection on
//! each adjacent face, which introduces integration drift on cylinder
//! intersections.
use super::{
    Ax3, BRepStore, CurveDescriptor, FaceId, HashMap, KernelResult, StepEmitter, SurfaceDescriptor,
};
use crate::step_nurbs::format_nurbs_curve_entity;
use occt_core::NurbsCurveData;
use occt_math::Point3;
use occt_topo::{Edge, Shell};
use std::f64::consts::{PI, TAU};

const DEGREE: usize = 5;

#[derive(Clone, Copy)]
struct Sample {
    u: f64,
    v: f64,
    du: f64,
    dv: f64,
    ddu: f64,
    ddv: f64,
}

struct Trim {
    param_start: f64,
    knot_step: f64,
    samples: Vec<Sample>,
}

impl Trim {
    fn project(edge: &Edge, cylinder: Ax3, radius: f64, mm: f64) -> Option<Self> {
        let curve = edge.curve.as_ref()?;
        let CurveDescriptor::Ellipse {
            frame,
            major_radius,
            minor_radius,
        } = curve.descriptor()?
        else {
            return None;
        };
        let start_point = curve.point(edge.range.start);
        let rel = start_point - frame.origin;
        let cos_start = rel.dot(frame.x_dir.as_vec()) / major_radius;
        let sin_start = rel.dot(frame.y_dir.as_vec()) / minor_radius;
        let mut param_start = sin_start.atan2(cos_start);
        if param_start < 0.0 {
            param_start += TAU;
        }
        let length = edge.range.length();
        if !length.is_finite() || length <= 1e-12 {
            return None;
        }
        let n = ((16.0 * length / PI).ceil() as usize).clamp(2, 256);
        let knot_step = length / n as f64;
        let mut samples = Vec::with_capacity(n + 1);
        let mut prev_u = 0.0;
        for i in 0..=n {
            let t = edge.range.start + i as f64 * knot_step;
            let p = curve.point(t);
            let d1 = curve.d1(t);
            let d2 = curve.d2(t);
            let (x, y, z) = cylinder.to_local_coords(p);
            if (x.hypot(y) - radius).abs() > 1e-6 * (1.0 + radius) {
                return None;
            }
            let xd = cylinder.x_dir.as_vec();
            let yd = cylinder.y_dir.as_vec();
            let zd = cylinder.z_dir.as_vec();
            let (x1, y1, z1) = (xd.dot(d1), yd.dot(d1), zd.dot(d1));
            let (x2, y2, z2) = (xd.dot(d2), yd.dot(d2), zd.dot(d2));
            let den = x * x + y * y;
            if den <= 1e-24 {
                return None;
            }
            let raw = y.atan2(x);
            let u = if i == 0 {
                raw.rem_euclid(TAU)
            } else {
                let mut u = raw;
                while u - prev_u > PI {
                    u -= TAU;
                }
                while u - prev_u < -PI {
                    u += TAU;
                }
                u
            };
            let cross = x * y1 - y * x1;
            let den_d = 2.0 * (x * x1 + y * y1);
            let du = cross / den;
            let cross_d = x * y2 - y * x2;
            let ddu = (cross_d * den - cross * den_d) / (den * den);
            samples.push(Sample {
                u,
                v: z / mm,
                du,
                dv: z1 / mm,
                ddu,
                ddv: z2 / mm,
            });
            prev_u = u;
        }
        Some(Self {
            param_start,
            knot_step,
            samples,
        })
    }

    fn spline(&self) -> NurbsCurveData {
        let intervals = self.samples.len() - 1;
        let h = self.knot_step;
        let h2 = h * h;
        let hermite = |p0: f64, d0: f64, dd0: f64, p1: f64, d1: f64, dd1: f64| -> [f64; 6] {
            let q0 = d0 * h;
            let r0 = dd0 * h2;
            let q1 = d1 * h;
            let r1 = dd1 * h2;
            [
                p0,
                p0 + q0 / 5.0,
                p0 + 2.0 * q0 / 5.0 + r0 / 20.0,
                p1 - 2.0 * q1 / 5.0 + r1 / 20.0,
                p1 - q1 / 5.0,
                p1,
            ]
        };
        let mut control_points = Vec::with_capacity(DEGREE * intervals + 1);
        let mut knots = Vec::with_capacity(DEGREE * intervals + DEGREE + 2);
        for _ in 0..=DEGREE {
            knots.push(self.param_start);
        }
        for i in 0..intervals {
            let s0 = self.samples[i];
            let s1 = self.samples[i + 1];
            let cu = hermite(s0.u, s0.du, s0.ddu, s1.u, s1.du, s1.ddu);
            let cv = hermite(s0.v, s0.dv, s0.ddv, s1.v, s1.dv, s1.ddv);
            for j in 0..=DEGREE {
                if i > 0 && j == 0 {
                    continue;
                }
                control_points.push(Point3::new(cu[j], cv[j], 0.0));
            }
            let next_t = self.param_start + (i + 1) as f64 * h;
            let mult = if i + 1 == intervals {
                DEGREE + 1
            } else {
                DEGREE
            };
            for _ in 0..mult {
                knots.push(next_t);
            }
        }
        NurbsCurveData {
            degree: DEGREE,
            knots,
            control_points,
            weights: vec![1.0; DEGREE * intervals + 1],
        }
    }
}

/// The meridian arc of a sphere's parameter seam: `v = offset + sense * t`
/// along the parameter `t` of its STEP circle.
fn meridian(store: &BRepStore, edge: &Edge, sphere: Ax3, radius: f64) -> Option<(f64, f64)> {
    let CurveDescriptor::Circle {
        frame: circle,
        radius: circle_radius,
    } = edge.curve.as_ref()?.descriptor()?
    else {
        return None;
    };
    let close = 1e-7 * radius.max(1.0);
    if (circle_radius - radius).abs() > close || circle.origin.distance(sphere.origin) > close {
        return None;
    }
    // STEP placements are right-handed: y is z x x.
    let cx = circle.x_dir.as_vec();
    let cy = circle.z_dir.as_vec().cross(cx);
    let angle = |vertex| {
        let d = store.vertex(vertex).ok()?.point - circle.origin;
        Some(d.dot(cy).atan2(d.dot(cx)))
    };
    // Importers start an edge between 0 and one turn along its circle. The
    // line must hold for those parameters, or `v` is off by a turn on this
    // piece of the seam and not on the next.
    let mut t0 = angle(edge.start)?.rem_euclid(TAU);
    if t0 > TAU - 1e-9 {
        t0 = 0.0;
    }
    let mut t1 = angle(edge.end)?.rem_euclid(TAU);
    if t1 <= t0 + 1e-9 {
        t1 += TAU;
    }
    let (sin, cos) = (0.5 * (t0 + t1)).sin_cos();
    let d = (cx * cos + cy * sin) * radius;
    let (x, z) = (sphere.x_dir.as_vec(), sphere.z_dir.as_vec());
    let y = z.cross(x);
    // Only an arc at longitude zero lies on the surface's own seam.
    if d.dot(x) <= close || d.dot(y).abs() > close {
        return None;
    }
    let tangent = cy * cos - cx * sin;
    let sense = if tangent.dot(z) > 0.0 { 1.0 } else { -1.0 };
    let v = (d.dot(z) / radius).clamp(-1.0, 1.0).asin();
    Some((v - sense * 0.5 * (t0 + t1), sense))
}

impl StepEmitter {
    /// Both p-curves of every sphere seam. Without them an importer has to
    /// guess the side of each use, and Open CASCADE guesses wrong when a hole
    /// crosses the seam, filling in the complement of the face.
    pub(super) fn sphere_seams(
        &mut self,
        store: &BRepStore,
        shell: &Shell,
        surfaces: &mut HashMap<FaceId, u64>,
    ) -> KernelResult<()> {
        let mut context = None;
        for of in &shell.faces {
            let face = store.face(of.id)?;
            let Some(desc @ SurfaceDescriptor::Sphere { frame, radius }) =
                face.surface.descriptor()
            else {
                continue;
            };
            let mut uses = Vec::new();
            for wid in std::iter::once(face.outer_wire).chain(face.inner_wires.iter().copied()) {
                uses.extend(store.wire(wid)?.edges.iter().map(|oe| oe.id));
            }
            for (i, &id) in uses.iter().enumerate() {
                if !uses[i + 1..].contains(&id) {
                    continue;
                }
                let Some((offset, sense)) = meridian(store, store.edge(id)?, frame, radius) else {
                    continue;
                };
                let surface = match surfaces.entry(of.id) {
                    std::collections::hash_map::Entry::Occupied(e) => *e.get(),
                    std::collections::hash_map::Entry::Vacant(e) => *e.insert(self.surface(desc)?),
                };
                let ctx = *context.get_or_insert_with(|| self.emit("(GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT() REPRESENTATION_CONTEXT('2D SPACE',''))"));
                // Going north keeps the face to the west: the first p-curve,
                // for the forward use, is then on the far side of the period.
                let sides = if sense > 0.0 { [TAU, 0.0] } else { [0.0, TAU] };
                let pcurves = sides.map(|u| {
                    let origin = self
                        .emit_args(format_args!("CARTESIAN_POINT('',({u:.16E},{offset:.16E}))"));
                    let along = self.emit(&format!("DIRECTION('',(0.0,{sense:.1}))"));
                    let vector = self.emit(&format!("VECTOR('',#{along},1.0)"));
                    let line = self.emit(&format!("LINE('',#{origin},#{vector})"));
                    let rep =
                        self.emit(&format!("DEFINITIONAL_REPRESENTATION('',(#{line}),#{ctx})"));
                    self.emit(&format!("PCURVE('',#{surface},#{rep})"))
                });
                self.seams.insert(id, pcurves);
            }
        }
        Ok(())
    }
}

impl StepEmitter {
    pub(super) fn ellipse_pcurves(
        &mut self,
        store: &BRepStore,
        shell: &Shell,
    ) -> KernelResult<HashMap<FaceId, u64>> {
        let mut surfaces = HashMap::new();
        let mut context = None;
        let mm = self.unit.millimetres();
        for of in &shell.faces {
            let face = store.face(of.id)?;
            let Some(desc @ SurfaceDescriptor::Cylinder { frame, radius }) =
                face.surface.descriptor()
            else {
                continue;
            };
            let wires = std::iter::once(face.outer_wire).chain(face.inner_wires.iter().copied());
            for wid in wires {
                for oe in &store.wire(wid)?.edges {
                    let Some(trim) = Trim::project(store.edge(oe.id)?, frame, radius, mm) else {
                        continue;
                    };
                    let surface = match surfaces.entry(of.id) {
                        std::collections::hash_map::Entry::Occupied(e) => *e.get(),
                        std::collections::hash_map::Entry::Vacant(e) => {
                            *e.insert(self.surface(desc)?)
                        }
                    };
                    let ctx = *context.get_or_insert_with(|| self.emit("(GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT() REPRESENTATION_CONTEXT('2D SPACE',''))"));
                    let data = trim.spline();
                    let cp_ids: Vec<u64> = data
                        .control_points
                        .iter()
                        .map(|p| {
                            self.emit_args(format_args!(
                                "CARTESIAN_POINT('',({:.16E},{:.16E}))",
                                p.x, p.y
                            ))
                        })
                        .collect();
                    let uv = self.emit(&format_nurbs_curve_entity(&data, &cp_ids));
                    let rep = self.emit(&format!("DEFINITIONAL_REPRESENTATION('',(#{uv}),#{ctx})"));
                    let pc = self.emit(&format!("PCURVE('',#{surface},#{rep})"));
                    self.pcurves.entry(oe.id).or_default().push(pc);
                }
            }
        }
        Ok(surfaces)
    }
}
