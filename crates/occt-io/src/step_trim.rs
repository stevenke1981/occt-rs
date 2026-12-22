//! STEP AP214 exchange for independent trimmed NURBS faces.

mod bezier;
mod lift;
mod solid;

pub use solid::{SewnNurbsSolid, sew_trimmed_nurbs_solid};

use crate::StepLengthUnit;
use crate::step::{StepProtocol, escape_step_string};
use crate::step_brep::{StepEmitter, finish};
use crate::step_nurbs::{format_nurbs_curve_entity, format_nurbs_surface_entity};
use occt_core::{
    KernelError, KernelResult, NurbsCurveData, NurbsSurfaceData, RawNurbsCurve3d, RawNurbsSurface,
    Surface,
};
use occt_math::{Ax3, Point3};

/// One oriented face on a NURBS surface. Each boundary is a closed chain of
/// clamped UV B-splines whose control points have zero Z. In surface parameter
/// space the outer chain is counterclockwise and each hole is clockwise.
/// Callers must supply simple, non-overlapping, nested boundaries.
#[derive(Debug)]
pub struct StepNurbsFace {
    pub surface: NurbsSurfaceData,
    pub outer: Vec<NurbsCurveData>,
    pub holes: Vec<Vec<NurbsCurveData>>,
    /// True when the face normal follows the surface's U × V normal.
    pub forward: bool,
}

const MAX_DEGREE: usize = 25;

fn invalid(detail: &str) -> KernelError {
    KernelError::InvalidParameter {
        context: "write_step_trimmed_nurbs",
        detail: detail.to_owned(),
    }
}

fn validate_axis(knots: &[f64], degree: usize, count: usize) -> KernelResult<()> {
    if !(1..=MAX_DEGREE).contains(&degree) || count > 256 {
        return Err(invalid(
            "degree must be 1–25 and each axis must have at most 256 controls",
        ));
    }
    occt_core::validate_nurbs_knots(knots, count, degree, "write_step_trimmed_nurbs")?;
    let (_, mult) = occt_core::encode_knot_multiplicities(knots);
    let width = knots[count] - knots[degree];
    if mult.first() != Some(&(degree + 1))
        || mult.last() != Some(&(degree + 1))
        || mult[1..mult.len() - 1].iter().any(|&m| m > degree)
        || !width.is_finite()
        || knots
            .windows(2)
            .any(|w| w[0] != w[1] && w[1] - w[0] <= 1e-12)
    {
        return Err(invalid(
            "axes require clamped endpoints and continuous interior knots",
        ));
    }
    Ok(())
}

/// Exports open surface models in millimetres. The original rational UV splines
/// are emitted as the master curves. The accompanying 3D curve is exact for
/// supported single-span Bézier compositions and adaptively fitted otherwise.
pub fn write_step_trimmed_nurbs(faces: &[StepNurbsFace], name: &str) -> KernelResult<String> {
    write_step_trimmed_nurbs_with_protocol(faces, name, StepProtocol::DEFAULT)
}

/// Exports open trimmed NURBS surfaces using the requested STEP protocol.
pub fn write_step_trimmed_nurbs_with_protocol(
    faces: &[StepNurbsFace],
    name: &str,
    protocol: StepProtocol,
) -> KernelResult<String> {
    if faces.is_empty() || faces.len() > 64 {
        return Err(invalid("expected 1–64 trimmed faces"));
    }
    let name = escape_step_string(name);
    let mut out = StepEmitter::with_protocol(StepLengthUnit::Millimetre, protocol);
    let context = out.context();
    let uv_context = out.emit("(GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT() REPRESENTATION_CONTEXT('2D SPACE',''))");
    let origin = out.axis2_placement(Ax3::STANDARD);
    let mut models = format!("#{origin}");
    for face in faces {
        let face_id = emit_face(&mut out, face, uv_context)?;
        let shell = out.emit_args(format_args!("OPEN_SHELL('',(#{face_id}))"));
        let model = out.emit_args(format_args!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
        use std::fmt::Write as _;
        let _ = write!(models, ",#{model}");
    }
    out.surface_product(context, &name, &models);
    Ok(finish(out, &name))
}

fn checked_surface(face: &StepNurbsFace) -> KernelResult<RawNurbsSurface> {
    if face.holes.len() > 32
        || face.outer.len() + face.holes.iter().map(Vec::len).sum::<usize>() > 256
    {
        return Err(invalid(
            "a face supports at most 32 holes and 256 trim curves",
        ));
    }
    let data = &face.surface;
    validate_axis(&data.knots_u, data.degree_u, data.control_grid.len())?;
    validate_axis(
        &data.knots_v,
        data.degree_v,
        data.control_grid.first().map_or(0, Vec::len),
    )?;
    if data.control_grid.iter().flatten().any(|p| !finite(*p))
        || data.weights.iter().flatten().any(|w| !valid_weight(*w))
    {
        return Err(invalid(
            "surface coordinates must be finite and weights positive",
        ));
    }
    RawNurbsSurface::try_new(data.clone())
}

fn emit_surface(out: &mut StepEmitter, data: &NurbsSurfaceData) -> u64 {
    let grid: Vec<Vec<u64>> = data
        .control_grid
        .iter()
        .map(|row| row.iter().map(|&p| out.cartesian_point(p)).collect())
        .collect();
    out.emit(&format_nurbs_surface_entity(data, &grid))
}

fn emit_face(out: &mut StepEmitter, face: &StepNurbsFace, uv_context: u64) -> KernelResult<u64> {
    let data = &face.surface;
    let surface = checked_surface(face)?;
    let surface_id = emit_surface(out, data);
    let mut bounds = Vec::new();
    for (i, ring) in std::iter::once(&face.outer).chain(&face.holes).enumerate() {
        let edge_loop = emit_ring(out, ring, data, &surface, surface_id, uv_context)?;
        let kind = if i == 0 {
            "FACE_OUTER_BOUND"
        } else {
            "FACE_BOUND"
        };
        let sense = if face.forward { ".T." } else { ".F." };
        let bound = out.emit_args(format_args!("{kind}('',#{edge_loop},{sense})"));
        bounds.push(format!("#{bound}"));
    }
    let sense = if face.forward { ".T." } else { ".F." };
    Ok(out.emit_args(format_args!(
        "ADVANCED_FACE('',({}),#{surface_id},{sense})",
        bounds.join(",")
    )))
}

fn finite(point: Point3) -> bool {
    point.x.is_finite() && point.y.is_finite() && point.z.is_finite()
}

fn valid_weight(weight: f64) -> bool {
    weight.is_finite() && weight > 0.0
}

fn checked_ring(
    ring: &[NurbsCurveData],
    surface: &RawNurbsSurface,
) -> KernelResult<Vec<RawNurbsCurve3d>> {
    if ring.is_empty() || ring.len() > 256 {
        return Err(invalid("each trim ring requires 1–256 curves"));
    }
    let domain = surface.domain();
    ring.iter()
        .enumerate()
        .map(|(i, uv)| {
            validate_axis(&uv.knots, uv.degree, uv.control_points.len())?;
            if uv.control_points.last() != ring[(i + 1) % ring.len()].control_points.first() {
                return Err(invalid("trim ring is disconnected"));
            }
            if uv.control_points.iter().any(|p| {
                !(domain.u.start..=domain.u.end).contains(&p.x)
                    || !(domain.v.start..=domain.v.end).contains(&p.y)
                    || p.z != 0.0
            }) {
                return Err(invalid(
                    "UV controls must lie in the surface domain and have zero Z",
                ));
            }
            RawNurbsCurve3d::try_new(uv.clone())
        })
        .collect()
}

fn emit_pcurve(out: &mut StepEmitter, uv: &NurbsCurveData, surface: u64, context: u64) -> u64 {
    let poles: Vec<_> = uv
        .control_points
        .iter()
        .map(|p| {
            out.emit_args(format_args!(
                "CARTESIAN_POINT('',({:.16E},{:.16E}))",
                p.x, p.y
            ))
        })
        .collect();
    let uv_id = out.emit(&format_nurbs_curve_entity(uv, &poles));
    let rep = out.emit_args(format_args!(
        "DEFINITIONAL_REPRESENTATION('',(#{uv_id}),#{context})"
    ));
    out.emit_args(format_args!("PCURVE('',#{surface},#{rep})"))
}

fn emit_ring(
    out: &mut StepEmitter,
    ring: &[NurbsCurveData],
    data: &NurbsSurfaceData,
    surface: &RawNurbsSurface,
    surface_id: u64,
    uv_context: u64,
) -> KernelResult<u64> {
    let curves = checked_ring(ring, surface)?;
    let mut vertices = Vec::with_capacity(ring.len());
    for uv in ring {
        let start = uv.control_points[0];
        let p = surface.point(start.x, start.y);
        if !finite(p) {
            return Err(invalid("cannot evaluate trim vertex"));
        }
        let p = out.cartesian_point(p);
        vertices.push(out.emit_args(format_args!("VERTEX_POINT('',#{p})")));
    }
    let mut edges = Vec::with_capacity(ring.len());
    for (i, (uv, curve)) in ring.iter().zip(&curves).enumerate() {
        let spatial = lift::curve(data, surface, uv, curve)?;
        let spatial_poles: Vec<_> = spatial
            .control_points
            .iter()
            .map(|&p| out.cartesian_point(p))
            .collect();
        let spatial_id = out.emit(&format_nurbs_curve_entity(&spatial, &spatial_poles));
        let pcurve = emit_pcurve(out, uv, surface_id, uv_context);
        let geom = out.emit_args(format_args!(
            "SURFACE_CURVE('',#{spatial_id},(#{pcurve}),.PCURVE_S1.)"
        ));
        let start = vertices[i];
        let end = vertices[(i + 1) % vertices.len()];
        let edge = out.emit_args(format_args!("EDGE_CURVE('',#{start},#{end},#{geom},.T.)"));
        let oriented = out.emit_args(format_args!("ORIENTED_EDGE('',*,*,#{edge},.T.)"));
        edges.push(format!("#{oriented}"));
    }
    Ok(out.emit_args(format_args!("EDGE_LOOP('',({}))", edges.join(","))))
}
