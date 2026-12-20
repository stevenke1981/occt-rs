use super::{Ax3, BRepStore, CurveDescriptor, KernelResult, ParamRange, TAU, Tolerance, WireId};
// A cylindrical wall bounded by two corresponding conic arcs spans only
// their sweep. Project the midpoints to avoid ambiguity across the atan2 seam.
// Split circular rims on full cylinders need the full domain.
pub(super) fn cylinder_span(
    store: &BRepStore,
    wire: WireId,
    frame: Ax3,
) -> KernelResult<ParamRange> {
    let full = ParamRange::try_new(0.0, TAU)?;
    let mut arcs = Vec::new();
    for oe in &store.wire(wire)?.edges {
        let edge = store.edge(oe.id)?;
        let Some(curve) = &edge.curve else {
            continue;
        };
        match curve.descriptor() {
            Some(CurveDescriptor::Ellipse { .. })
                if (edge.range.length() - TAU / 2.).abs() < 1e-9 => {}
            Some(CurveDescriptor::Circle { frame: circle, .. })
                if circle.z_dir.dot(frame.z_dir).abs() >= 1.0 - Tolerance::STANDARD.angular => {}
            Some(CurveDescriptor::Line { .. }) => continue,
            _ => return Ok(full),
        }
        if edge.start == edge.end {
            return Ok(full);
        }
        let (x, y, z) = frame.to_local_coords(curve.point(edge.range.lerp(0.5)));
        arcs.push((y.atan2(x), z, edge.range.length()));
    }
    if let [(a, z0, sweep), (b, z1, other)] = arcs.as_slice() {
        let tol = Tolerance::STANDARD.confusion;
        if (z0 - z1).abs() > tol
            && (sweep - other).abs() < tol
            && (a - b).abs().min(TAU - (a - b).abs()) < tol
        {
            return ParamRange::try_new(a - 0.5 * sweep, a + 0.5 * sweep);
        }
    }
    Ok(full)
}
