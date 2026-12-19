//! Exports B-Rep solid unique edges as an IGES 5.3 wireframe document (Types 110 & 100/126).

use std::collections::HashSet;

use occt_core::{CurveDescriptor, KernelResult};
use occt_topo::{BRepStore, EdgeId, SolidId};

use crate::iges::{IgesCurve, write_iges_curves};

/// Extracts all unique non-degenerated edges from `solid_id` and exports them as an IGES 5.3 string.
pub fn write_iges_solid_wireframe(store: &BRepStore, solid_id: SolidId) -> KernelResult<String> {
    let faces = store.solid_faces(solid_id)?;
    let mut seen: HashSet<EdgeId> = HashSet::new();
    let mut curves: Vec<IgesCurve> = Vec::new();

    for of in faces {
        let face = store.face(of.id)?;
        let wires = std::iter::once(face.outer_wire).chain(face.inner_wires.iter().copied());
        for wid in wires {
            let wire = store.wire(wid)?;
            for oe in &wire.edges {
                if !seen.insert(oe.id) {
                    continue;
                }
                let edge = store.edge(oe.id)?;
                if edge.is_degenerated {
                    continue;
                }
                if let Some(ref c) = edge.curve {
                    match c.descriptor() {
                        Some(CurveDescriptor::Circle { frame, radius })
                            if frame.z_dir.as_vec().cross(occt_math::Vec3::Z).norm() <= 1e-6 =>
                        {
                            let p0 = c.point(edge.range.start);
                            let p1 = c.point(edge.range.end);
                            let start_angle = (p0.y - frame.origin.y).atan2(p0.x - frame.origin.x);
                            let mut end_angle =
                                (p1.y - frame.origin.y).atan2(p1.x - frame.origin.x);
                            if end_angle <= start_angle {
                                end_angle += std::f64::consts::TAU;
                            }
                            curves.push(IgesCurve::Arc {
                                center: frame.origin,
                                radius,
                                start_angle,
                                end_angle,
                            });
                            continue;
                        }
                        Some(CurveDescriptor::Line { .. }) => {}
                        _ => {
                            // Discretize general curves as chained line segments.
                            let steps = 16usize;
                            for i in 0..steps {
                                let p0 = c.point(edge.range.lerp(i as f64 / steps as f64));
                                let p1 = c.point(edge.range.lerp((i + 1) as f64 / steps as f64));
                                curves.push(IgesCurve::Line { start: p0, end: p1 });
                            }
                            continue;
                        }
                    }
                }
                let start = store.vertex(edge.start)?.point;
                let end = store.vertex(edge.end)?.point;
                curves.push(IgesCurve::Line { start, end });
            }
        }
    }
    write_iges_curves(&curves)
}
