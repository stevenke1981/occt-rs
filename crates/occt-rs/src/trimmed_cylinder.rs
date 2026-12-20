//! Ruled tessellation between paired conic trims of a cylinder.
//! A rectangular UV grid extends beyond the true elliptical seams.
use occt_core::{
    CurveDescriptor, KernelError, KernelResult, ParamRange, SurfaceDescriptor, TessellationParams,
    TriangleMesh,
};
use occt_math::{Ax3, Dir3, Point3, Tolerance};
use occt_topo::{BRepStore, EdgeId, Face};
use std::{collections::HashMap, f64::consts::PI};

struct ArcTrim<'a> {
    id: EdgeId,
    curve: &'a dyn occt_core::Curve3d,
    range: ParamRange,
    forward: bool,
    halves: usize,
}

impl ArcTrim<'_> {
    fn point(&self, t: f64) -> Point3 {
        self.curve
            .point(self.range.lerp(if self.forward { t } else { 1. - t }))
    }
}

pub(super) struct Strip<'a> {
    rims: [Vec<ArcTrim<'a>>; 2],
    frame: Ax3,
    eps: f64,
    pub half_segments: usize,
}

impl<'a> Strip<'a> {
    /// Match either two half-turn trims or two closed rims split at half turns.
    /// Reject other wire patterns before changing the ordinary surface grid.
    pub fn detect(
        store: &'a BRepStore,
        face: &Face,
        params: TessellationParams,
        base: usize,
    ) -> KernelResult<Option<Self>> {
        let Some(SurfaceDescriptor::Cylinder { frame, radius }) = face.surface.descriptor() else {
            return Ok(None);
        };
        let sweep = face.surface.domain().u.length();
        let turns = (sweep / PI).round() as usize;
        if !face.inner_wires.is_empty()
            || !matches!(turns, 1 | 2)
            || (sweep - PI * turns as f64).abs() > 1e-9
        {
            return Ok(None);
        }
        let mut major = 0.0_f64;
        let mut edges = Vec::new();
        let mut lines = 0;
        for oe in &store.wire(face.outer_wire)?.edges {
            let edge = store.edge(oe.id)?;
            let Some(c) = edge.curve.as_deref() else {
                return Ok(None);
            };
            match c.descriptor() {
                Some(CurveDescriptor::Ellipse { major_radius, .. }) => {
                    major = major.max(major_radius)
                }
                Some(CurveDescriptor::Circle { .. }) => {}
                Some(CurveDescriptor::Line { .. }) => {
                    lines += 1;
                    edges.push(None);
                    continue;
                }
                _ => return Ok(None),
            }
            let halves = (edge.range.length() / PI).round() as usize;
            if !matches!(halves, 1 | 2) || (edge.range.length() - PI * halves as f64).abs() > 1e-9 {
                return Ok(None);
            }
            edges.push(Some(ArcTrim {
                id: oe.id,
                curve: c,
                range: edge.range,
                forward: oe.orientation.is_forward(),
                halves,
            }));
        }
        if major <= 0. || !matches!(lines, 0 | 2) {
            return Ok(None);
        }
        if let Some(i) = edges.iter().position(Option::is_none) {
            edges.rotate_left(i + 1);
        }
        let mut rims = [Vec::new(), Vec::new()];
        let mut used = 0;
        for edge in edges {
            let Some(mut arc) = edge else {
                if used != turns && used != 2 * turns {
                    return Ok(None);
                }
                continue;
            };
            let i = used / turns;
            used += arc.halves;
            if i > 1 || used > (i + 1) * turns {
                return Ok(None);
            }
            if i == 1 {
                arc.forward = !arc.forward;
            }
            rims[i].push(arc);
        }
        if used != 2 * turns {
            return Ok(None);
        }
        rims[1].reverse();
        // For an angular step h, the midpoint error is <= major * h^2 / 8.
        let needed = (PI * (major / (8. * params.linear_deflection)).sqrt()).ceil() as usize;
        let half_segments = needed
            .max(base.div_ceil(turns))
            .min((params.max_subdivisions / turns).max(1));
        let eps = Tolerance::STANDARD.confusion.max(face.tolerance);
        let strip = Self {
            rims,
            frame,
            eps,
            half_segments,
        };
        // Points on opposite rims must lie on the same generator at
        // corresponding parameters, independently of edge traversal order.
        let z = frame.z_dir.as_vec();
        for i in 0..=4 * turns {
            let [p, q] = strip.pair(i as f64 / 4.);
            let (x, y, _) = frame.to_local_coords(p);
            if (x.hypot(y) - radius).abs() > eps || (q - p).cross(z).norm() > eps {
                return Ok(None);
            }
        }
        Ok(Some(strip))
    }

    fn pair(&self, t: f64) -> [Point3; 2] {
        self.rims.each_ref().map(|rim| {
            if rim.len() == 2 && t > 1. {
                rim[1].point(t - 1.)
            } else {
                rim[0].point(t / rim[0].halves as f64)
            }
        })
    }

    pub fn record(&self, segments: &mut HashMap<EdgeId, usize>, count: usize) {
        for arc in self.rims.iter().flatten() {
            segments.insert(arc.id, arc.halves * count);
        }
    }

    pub fn mesh(&self, flip: bool, count: usize) -> KernelResult<TriangleMesh> {
        let mut mesh = TriangleMesh::new();
        let z = self.frame.z_dir.as_vec();
        let total = self.rims[0].iter().map(|a| a.halves).sum::<usize>() * count;
        for k in 0..=total {
            let [p, q] = self.pair(k as f64 / count as f64);
            let delta = p - self.frame.origin;
            let radial = delta - z * delta.dot(z);
            let normal = Dir3::try_from_vec(radial)
                .ok_or(KernelError::DegenerateGeometry {
                    context: "cylinder normal",
                })?
                .as_vec();
            let normal = if flip { -normal } else { normal };
            mesh.positions.extend([p, q]);
            mesh.normals.extend([normal, normal]);
            if k > 0 {
                let j = (2 * k) as u32;
                for [a, b, c] in [[j - 2, j, j + 1], [j - 2, j + 1, j - 1]] {
                    let at = |i: u32| mesh.positions[i as usize];
                    // The two trims meet at the poles. Omit the collapsed triangle.
                    if at(a).distance(at(c)) <= self.eps || at(b).distance(at(c)) <= self.eps {
                        continue;
                    }
                    mesh.indices.push(if flip { [a, c, b] } else { [a, b, c] });
                }
            }
        }
        Ok(mesh)
    }
}
