//! Ruled tessellation between paired conic trims of a cylinder.
//! A rectangular UV grid extends beyond the true elliptical seams.
use occt_core::{
    CurveDescriptor, KernelError, KernelResult, ParamRange, SurfaceDescriptor, TessellationParams,
    TriangleMesh,
};
use occt_math::{Ax3, Dir3, Point3, Tolerance};
use occt_topo::{BRepStore, EdgeId, Face};
use std::{collections::HashMap, f64::consts::PI};

/// The opposite rim can have a topological vertex at the half-turn.
/// Keep that sample even when the segment budget is odd.
#[derive(Clone, Copy)]
pub(super) struct Sampling {
    pub count: usize,
    midpoint: Option<usize>,
}

impl Sampling {
    pub fn uniform(count: usize) -> Self {
        Self {
            count,
            midpoint: None,
        }
    }

    pub fn fraction(self, k: usize) -> f64 {
        match self.midpoint {
            Some(mid) if k <= mid => 0.5 * k as f64 / mid as f64,
            Some(mid) => 0.5 + 0.5 * (k - mid) as f64 / (self.count - mid) as f64,
            None => k as f64 / self.count as f64,
        }
    }
}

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
    pub segments: usize,
    pub halves: usize,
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
        if params.max_subdivisions < 2 {
            return Err(KernelError::InvalidParameter {
                context: "TessellationParams::max_subdivisions",
                detail: "a half-turn trim needs an interior sample between its poles".into(),
            });
        }
        rims[1].reverse();
        // For an angular step h, the midpoint error is <= major * h^2 / 8.
        let needed = (PI * (major / (8. * params.linear_deflection)).sqrt()).ceil() as usize;
        let segments = needed
            .saturating_mul(turns)
            .max(base)
            .min(params.max_subdivisions);
        let eps = Tolerance::STANDARD.confusion.max(face.tolerance);
        let strip = Self {
            rims,
            frame,
            eps,
            segments,
            halves: turns,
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

    fn sampling(&self, count: usize) -> Sampling {
        let split = self.rims.iter().any(|r| r.len() == 2);
        Sampling {
            count,
            midpoint: (split && count % 2 == 1).then_some(count.div_ceil(2)),
        }
    }

    pub fn record(&self, segments: &mut HashMap<EdgeId, Sampling>, count: usize) {
        let plan = self.sampling(count);
        for rim in &self.rims {
            if let [first, second] = rim.as_slice() {
                segments.insert(first.id, Sampling::uniform(count.div_ceil(2)));
                segments.insert(second.id, Sampling::uniform(count / 2));
            } else {
                let arc = &rim[0];
                let midpoint = plan
                    .midpoint
                    .map(|mid| if arc.forward { mid } else { count - mid });
                segments.insert(arc.id, Sampling { count, midpoint });
            }
        }
    }

    pub fn mesh(&self, flip: bool, count: usize) -> KernelResult<TriangleMesh> {
        let mut mesh = TriangleMesh::new();
        let z = self.frame.z_dir.as_vec();
        let plan = self.sampling(count);
        for k in 0..=count {
            let [p, q] = self.pair(plan.fraction(k) * self.halves as f64);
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

struct RimEdge<'a> {
    id: EdgeId,
    curve: &'a dyn occt_core::Curve3d,
    range: ParamRange,
    forward: bool,
    circle_frame: Option<Ax3>,
    circle_radius: Option<f64>,
}

impl RimEdge<'_> {
    fn point(&self, t: f64) -> Point3 {
        self.curve
            .point(self.range.lerp(if self.forward { t } else { 1. - t }))
    }

    fn frac_for_angle(&self, frame: &Ax3, p: Point3) -> f64 {
        let (x, y, _) = frame.to_local_coords(p);
        let raw = y.atan2(x);
        let start = self.range.start;
        let len = self.range.length();
        // Shift `raw` by multiples of 2*PI to land closest to the range midpoint.
        let mid = start + 0.5 * len;
        let k = ((mid - raw) / (2. * PI)).round();
        let u = raw + k * (2. * PI);
        let raw_t = ((u - start) / len).clamp(0., 1.);
        if self.forward { raw_t } else { 1. - raw_t }
    }
}

enum RimAlignment {
    /// Both rims stay on the same generator at matching normalized parameters.
    GeneratorMatched,
    /// `rims[spline_idx]` drives sampling; the opposite coaxial circle projects onto it.
    ProjectToCircle { spline_idx: usize },
}

/// Ruled cylindrical patch bounded by two opposing curved rims (conic or B-spline)
/// and optional straight generator side chains (supporting split side vertices).
pub(super) struct GeneralStrip<'a> {
    rims: [RimEdge<'a>; 2],
    side_mids: [Option<Point3>; 2],
    alignment: RimAlignment,
    frame: Ax3,
    eps: f64,
    pub segments: usize,
}

impl<'a> GeneralStrip<'a> {
    pub fn detect(
        store: &'a BRepStore,
        face: &Face,
        params: TessellationParams,
        base: usize,
    ) -> KernelResult<Option<Self>> {
        let Some(SurfaceDescriptor::Cylinder { frame, radius }) = face.surface.descriptor() else {
            return Ok(None);
        };
        if !face.inner_wires.is_empty() {
            return Ok(None);
        }
        let edges = &store.wire(face.outer_wire)?.edges;
        let mut curved_pos = Vec::new();
        for (i, oe) in edges.iter().enumerate() {
            let e = store.edge(oe.id)?;
            if e.is_degenerated {
                return Ok(None);
            }
            let Some(c) = e.curve.as_deref() else {
                return Ok(None);
            };
            if !matches!(c.descriptor(), Some(CurveDescriptor::Line { .. })) {
                curved_pos.push(i);
            }
        }
        if curved_pos.len() != 2 {
            return Ok(None);
        }
        let (i0, i1) = (curved_pos[0], curved_pos[1]);
        let r0 = make_rim(store, edges[i0].id, edges[i0].orientation.is_forward())?;
        let r1 = make_rim(store, edges[i1].id, !edges[i1].orientation.is_forward())?;
        let side_hi_edges = &edges[i0 + 1..i1];
        let mut side_lo_edges = Vec::with_capacity(edges.len() - i1 - 1 + i0);
        side_lo_edges.extend_from_slice(&edges[i1 + 1..]);
        side_lo_edges.extend_from_slice(&edges[..i0]);
        let Some(mid_hi) = line_side_mid(store, side_hi_edges)? else {
            return Ok(None);
        };
        let Some(mid_lo) = line_side_mid(store, &side_lo_edges)? else {
            return Ok(None);
        };
        let has_non_conic = [r0.curve, r1.curve]
            .iter()
            .any(|c| c.descriptor().is_none());
        if !has_non_conic && mid_lo.is_none() && mid_hi.is_none() {
            return Ok(None);
        }
        let eps = Tolerance::STANDARD.confusion.max(face.tolerance).max(1e-4);
        let z = frame.z_dir.as_vec();
        let on_cyl = |p: Point3| {
            let (x, y, _) = frame.to_local_coords(p);
            (x.hypot(y) - radius).abs() <= eps
        };
        let same_gen = |p: Point3, q: Point3| (q - p).cross(z).norm() <= eps;
        let aligned = (0..=4).all(|k| {
            let t = k as f64 / 4.;
            let p = r0.point(t);
            let q = r1.point(t);
            on_cyl(p) && on_cyl(q) && same_gen(p, q)
        });
        let alignment = if aligned {
            RimAlignment::GeneratorMatched
        } else if is_coaxial_circle(&r1, &frame, radius, eps)
            && (0..=4).all(|k| on_cyl(r0.point(k as f64 / 4.)))
            && same_gen(r0.point(0.), r1.point(0.))
            && same_gen(r0.point(1.), r1.point(1.))
        {
            RimAlignment::ProjectToCircle { spline_idx: 0 }
        } else if is_coaxial_circle(&r0, &frame, radius, eps)
            && (0..=4).all(|k| on_cyl(r1.point(k as f64 / 4.)))
            && same_gen(r0.point(0.), r1.point(0.))
            && same_gen(r0.point(1.), r1.point(1.))
        {
            RimAlignment::ProjectToCircle { spline_idx: 1 }
        } else {
            return Ok(None);
        };
        let segments = base
            .max(16.min(params.max_subdivisions))
            .max(params.min_subdivisions)
            .min(params.max_subdivisions);
        Ok(Some(Self {
            rims: [r0, r1],
            side_mids: [mid_lo, mid_hi],
            alignment,
            frame,
            eps,
            segments,
        }))
    }

    pub fn edge_ids(&self) -> [EdgeId; 2] {
        [self.rims[0].id, self.rims[1].id]
    }

    pub fn record(
        &self,
        segments: &mut HashMap<EdgeId, Sampling>,
        custom_fracs: &mut HashMap<EdgeId, Vec<f64>>,
        count: usize,
    ) {
        match self.alignment {
            RimAlignment::GeneratorMatched => {
                for r in &self.rims {
                    segments.insert(r.id, Sampling::uniform(count));
                }
            }
            RimAlignment::ProjectToCircle { spline_idx } => {
                let sp = &self.rims[spline_idx];
                let ci = &self.rims[1 - spline_idx];
                segments.insert(sp.id, Sampling::uniform(count));
                segments.insert(ci.id, Sampling::uniform(count));
                if let Some(cf) = &ci.circle_frame {
                    let mut fracs = Vec::with_capacity(count + 1);
                    for k in 0..=count {
                        let p = sp.point(k as f64 / count as f64);
                        let f = if k == 0 {
                            0.
                        } else if k == count {
                            1.
                        } else {
                            ci.frac_for_angle(cf, p)
                        };
                        let stored = if ci.forward { f } else { 1. - f };
                        fracs.push(stored);
                    }
                    if !ci.forward {
                        fracs.reverse();
                    }
                    custom_fracs.insert(ci.id, fracs);
                }
            }
        }
    }

    fn pair(&self, t: f64) -> [Point3; 2] {
        match self.alignment {
            RimAlignment::GeneratorMatched => [self.rims[0].point(t), self.rims[1].point(t)],
            RimAlignment::ProjectToCircle { spline_idx } => {
                let sp = &self.rims[spline_idx];
                let ci = &self.rims[1 - spline_idx];
                let p = sp.point(t);
                let q = match &ci.circle_frame {
                    Some(cf) => {
                        let f = if t <= 0. {
                            0.
                        } else if t >= 1. {
                            1.
                        } else {
                            ci.frac_for_angle(cf, p)
                        };
                        ci.point(f)
                    }
                    None => ci.point(t),
                };
                if spline_idx == 0 { [p, q] } else { [q, p] }
            }
        }
    }

    pub fn mesh(&self, flip: bool, count: usize) -> KernelResult<TriangleMesh> {
        let mut mesh = TriangleMesh::new();
        let z = self.frame.z_dir.as_vec();
        let push_tri = |m: &mut TriangleMesh, a: u32, b: u32, c: u32| {
            let at = |i: u32| m.positions[i as usize];
            if at(a).distance(at(b)) <= self.eps * 0.01
                || at(b).distance(at(c)) <= self.eps * 0.01
                || at(c).distance(at(a)) <= self.eps * 0.01
            {
                return;
            }
            m.indices.push(if flip { [a, c, b] } else { [a, b, c] });
        };
        let radial_normal = |p: Point3| -> KernelResult<occt_math::Vec3> {
            let delta = p - self.frame.origin;
            let radial = delta - z * delta.dot(z);
            let n = Dir3::try_from_vec(radial)
                .ok_or(KernelError::DegenerateGeometry {
                    context: "cylinder normal",
                })?
                .as_vec();
            Ok(if flip { -n } else { n })
        };
        let mut prev = (0u32, 0u32);
        for k in 0..=count {
            let [p, q] = self.pair(k as f64 / count as f64);
            let n = radial_normal(p)?;
            let p1 = mesh.positions.len() as u32;
            let q1 = p1 + 1;
            mesh.positions.extend([p, q]);
            mesh.normals.extend([n, n]);
            if k == 0 {
                prev = (p1, q1);
                continue;
            }
            let (p0, q0) = prev;
            prev = (p1, q1);
            let lo_mid = if k == 1 { self.side_mids[0] } else { None };
            let hi_mid = if k == count { self.side_mids[1] } else { None };
            match (lo_mid, hi_mid) {
                (Some(ml), None) => {
                    let m = mesh.positions.len() as u32;
                    mesh.positions.push(ml);
                    mesh.normals.push(radial_normal(ml)?);
                    push_tri(&mut mesh, p0, p1, m);
                    push_tri(&mut mesh, m, p1, q1);
                    push_tri(&mut mesh, m, q1, q0);
                }
                (None, Some(mh)) => {
                    let m = mesh.positions.len() as u32;
                    mesh.positions.push(mh);
                    mesh.normals.push(radial_normal(mh)?);
                    push_tri(&mut mesh, p0, p1, m);
                    push_tri(&mut mesh, p0, m, q1);
                    push_tri(&mut mesh, p0, q1, q0);
                }
                (Some(ml), Some(mh)) => {
                    let m0 = mesh.positions.len() as u32;
                    mesh.positions.extend([ml, mh]);
                    mesh.normals
                        .extend([radial_normal(ml)?, radial_normal(mh)?]);
                    push_tri(&mut mesh, p0, p1, m0);
                    push_tri(&mut mesh, m0, p1, m0 + 1);
                    push_tri(&mut mesh, m0, m0 + 1, q1);
                    push_tri(&mut mesh, m0, q1, q0);
                }
                (None, None) => {
                    push_tri(&mut mesh, p0, p1, q1);
                    push_tri(&mut mesh, p0, q1, q0);
                }
            }
        }
        Ok(mesh)
    }
}

fn make_rim<'a>(store: &'a BRepStore, id: EdgeId, forward: bool) -> KernelResult<RimEdge<'a>> {
    let e = store.edge(id)?;
    let curve = e
        .curve
        .as_deref()
        .ok_or_else(|| KernelError::InvalidTopology {
            detail: "edge missing curve in GeneralStrip".into(),
        })?;
    let (circle_frame, circle_radius) = match curve.descriptor() {
        Some(CurveDescriptor::Circle { frame, radius }) => (Some(frame), Some(radius)),
        _ => (None, None),
    };
    Ok(RimEdge {
        id,
        curve,
        range: e.range,
        forward,
        circle_frame,
        circle_radius,
    })
}

fn is_coaxial_circle(rim: &RimEdge<'_>, frame: &Ax3, radius: f64, eps: f64) -> bool {
    let (Some(cf), Some(cr)) = (&rim.circle_frame, rim.circle_radius) else {
        return false;
    };
    (cr - radius).abs() <= eps
        && cf.z_dir.cross(frame.z_dir).norm() <= 1e-12
        && (cf.origin - frame.origin)
            .cross(frame.z_dir.as_vec())
            .norm()
            <= eps
}

fn line_side_mid(
    store: &BRepStore,
    side: &[occt_topo::Oriented<occt_topo::Edge>],
) -> KernelResult<Option<Option<Point3>>> {
    if side.is_empty() {
        return Ok(Some(None));
    }
    if side.len() > 2 {
        return Ok(None);
    }
    for oe in side {
        let e = store.edge(oe.id)?;
        if !matches!(
            e.curve.as_deref().and_then(|c| c.descriptor()),
            Some(CurveDescriptor::Line { .. })
        ) {
            return Ok(None);
        }
    }
    if side.len() == 2 {
        let e0 = store.edge(side[0].id)?;
        let mid_v = e0.oriented_end(side[0].orientation);
        return Ok(Some(Some(store.vertex(mid_v)?.point)));
    }
    Ok(Some(None))
}
