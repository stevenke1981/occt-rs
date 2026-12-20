//! Preserve the UV trims of a cylinder cut by a plane. Otherwise a STEP
//! importer must approximate the ellipse separately on both adjacent faces.
use super::{
    Ax3, BRepStore, CurveDescriptor, FaceId, HashMap, KernelResult, StepEmitter, SurfaceDescriptor,
};
use occt_topo::{Edge, Shell};
use std::f64::consts::{PI, TAU};

struct Trim {
    start: f64,
    mid_u: f64,
    sense: f64,
    center: f64,
    cosine: f64,
    sine: f64,
}

impl Trim {
    fn project(edge: &Edge, cylinder: Ax3, radius: f64) -> Option<Self> {
        let curve = edge.curve.as_ref()?;
        let CurveDescriptor::Ellipse {
            frame,
            major_radius,
            minor_radius,
        } = curve.descriptor()?
        else {
            return None;
        };
        if (edge.range.length() - PI).abs() > 1e-10 {
            return None;
        }
        let (x, y, _) = cylinder.to_local_coords(curve.point(edge.range.lerp(0.5)));
        let mid_u = y.atan2(x);
        let sense = cylinder.z_dir.dot(frame.z_dir).signum();
        // The ellipse must project to a circle with uniform angular speed.
        for f in [0., 0.25, 0.5, 0.75, 1.] {
            let (x, y, _) = cylinder.to_local_coords(curve.point(edge.range.lerp(f)));
            let u = mid_u + sense * (f - 0.5) * PI;
            if (x - radius * u.cos()).hypot(y - radius * u.sin()) > 1e-7 {
                return None;
            }
        }
        Some(Self {
            start: edge.range.start.rem_euclid(TAU),
            mid_u,
            sense,
            center: cylinder.to_local_coords(frame.origin).2,
            cosine: major_radius * frame.x_dir.dot(cylinder.z_dir),
            sine: minor_radius * frame.y_dir.dot(cylinder.z_dir),
        })
    }

    // Endpoint value and first three derivatives determine half the
    // Bezier control polygon. Traversing backwards gives the other half.
    fn controls(&self, t: f64, h: f64) -> [f64; 4] {
        let (s, c) = t.sin_cos();
        let value = self.cosine * c + self.sine * s;
        let v = self.center + value;
        let d = (self.sine * c - self.cosine * s) * h / 7.;
        let d2 = -value * h * h / 42.;
        let d3 = -d * h * h / 30.;
        [v, v + d, v + 2. * d + d2, v + 3. * d + 3. * d2 + d3]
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
        for of in &shell.faces {
            let face = store.face(of.id)?;
            let Some(desc @ SurfaceDescriptor::Cylinder { frame, radius }) =
                face.surface.descriptor()
            else {
                continue;
            };
            for oe in &store.wire(face.outer_wire)?.edges {
                let Some(trim) = Trim::project(store.edge(oe.id)?, frame, radius) else {
                    continue;
                };
                let surface = match surfaces.entry(of.id) {
                    std::collections::hash_map::Entry::Occupied(e) => *e.get(),
                    std::collections::hash_map::Entry::Vacant(e) => *e.insert(self.surface(desc)?),
                };
                let ctx=*context.get_or_insert_with(|| self.emit("(GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT() REPRESENTATION_CONTEXT('2D SPACE',''))"));
                let uv = self.trim_spline(&trim);
                let rep = self.emit(&format!("DEFINITIONAL_REPRESENTATION('',(#{uv}),#{ctx})"));
                let pc = self.emit(&format!("PCURVE('',#{surface},#{rep})"));
                self.pcurves.entry(oe.id).or_default().push(pc);
            }
        }
        Ok(surfaces)
    }

    fn trim_spline(&mut self, trim: &Trim) -> u64 {
        // Septic Hermite interpolation of the sinusoidal height has relative
        // amplitude error bounded by h^8 / (256 * 8!) on each interval.
        let n = 16;
        let h = PI / n as f64;
        let mut poles = Vec::new();
        let mut knots = Vec::new();
        let mut mult = Vec::new();
        for i in 0..=n {
            let t = trim.start + i as f64 * h;
            knots.push(format!("{t:.16E}"));
            mult.push(if i == 0 || i == n { "8" } else { "7" });
            if i == n {
                break;
            }
            let left = trim.controls(t, h);
            let right = trim.controls(t + h, -h);
            for j in 0..=7 {
                if i > 0 && j == 0 {
                    continue;
                }
                let v = if j < 4 { left[j] } else { right[7 - j] } / self.unit.millimetres();
                let u = trim.mid_u + trim.sense * ((i as f64 + j as f64 / 7.) * h - PI / 2.);
                let id = self.emit_args(format_args!("CARTESIAN_POINT('',({u:.16E},{v:.16E}))"));
                poles.push(format!("#{id}"));
            }
        }
        self.emit(&format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',7,({}),.UNSPECIFIED.,.F.,.F.,({}),({}),.UNSPECIFIED.)",
            poles.join(","),
            mult.join(","),
            knots.join(",")
        ))
    }
}
