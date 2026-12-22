//! ISO 10303-21 STEP NURBS curve and surface serializer & parser
//! (`B_SPLINE_CURVE_WITH_KNOTS`, `RATIONAL_B_SPLINE_CURVE`,
//!  `B_SPLINE_SURFACE_WITH_KNOTS`, `RATIONAL_B_SPLINE_SURFACE`).

use std::collections::HashMap;
use std::fmt::Write as _;

use occt_core::{
    KernelError, KernelResult, NurbsCurveData, NurbsSurfaceData, RawNurbsCurve3d, RawNurbsSurface,
    decode_knot_multiplicities,
};
use occt_math::Point3;

use crate::step::{StepEntity, StepProtocol, escape_step_string, parse_step, write_step_header};
use crate::step_reader::{parse_f64_list, parse_ref_list, parse_vec3_tuple, split_top_level_args};

/// Formats a `NurbsCurveData` as a STEP entity statement body using `emit_point` for control points.
pub(crate) fn format_nurbs_curve_entity(data: &NurbsCurveData, cp_ids: &[u64]) -> String {
    let cp_list = cp_ids
        .iter()
        .map(|id| format!("#{id}"))
        .collect::<Vec<_>>()
        .join(",");
    let (knots, mults) = data.knots_with_multiplicities();
    let mult_str = mults
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");
    let knot_str = knots
        .iter()
        .map(|k| format!("{k:.16E}"))
        .collect::<Vec<_>>()
        .join(",");
    if data.weights.windows(2).any(|w| w[0] != w[1]) {
        let w_str = data
            .weights
            .iter()
            .map(|w| format!("{w:.16E}"))
            .collect::<Vec<_>>()
            .join(",");
        format!(
            "(BOUNDED_CURVE() B_SPLINE_CURVE({},({cp_list}),.UNSPECIFIED.,.F.,.F.) B_SPLINE_CURVE_WITH_KNOTS(({mult_str}),({knot_str}),.UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE(({w_str})) REPRESENTATION_ITEM(''))",
            data.degree
        )
    } else {
        format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',{},({cp_list}),.UNSPECIFIED.,.F.,.F.,({mult_str}),({knot_str}),.UNSPECIFIED.)",
            data.degree
        )
    }
}

/// Formats a `NurbsSurfaceData` as a STEP entity statement body using `cp_grid_ids`.
pub(crate) fn format_nurbs_surface_entity(
    data: &NurbsSurfaceData,
    cp_grid_ids: &[Vec<u64>],
) -> String {
    let grid_str = cp_grid_ids
        .iter()
        .map(|row| {
            let items = row
                .iter()
                .map(|id| format!("#{id}"))
                .collect::<Vec<_>>()
                .join(",");
            format!("({items})")
        })
        .collect::<Vec<_>>()
        .join(",");
    let (ku, mu) = data.knots_u_with_multiplicities();
    let (kv, mv) = data.knots_v_with_multiplicities();
    let mu_s = mu
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");
    let mv_s = mv
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");
    let ku_s = ku
        .iter()
        .map(|k| format!("{k:.16E}"))
        .collect::<Vec<_>>()
        .join(",");
    let kv_s = kv
        .iter()
        .map(|k| format!("{k:.16E}"))
        .collect::<Vec<_>>()
        .join(",");
    let mut weights = data.weights.iter().flatten();
    if weights
        .next()
        .is_some_and(|first| weights.any(|w| w != first))
    {
        let w_grid = data
            .weights
            .iter()
            .map(|row| {
                let items = row
                    .iter()
                    .map(|w| format!("{w:.16E}"))
                    .collect::<Vec<_>>()
                    .join(",");
                format!("({items})")
            })
            .collect::<Vec<_>>()
            .join(",");
        format!(
            "(BOUNDED_SURFACE() B_SPLINE_SURFACE({},{},({grid_str}),.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS(({mu_s}),({mv_s}),({ku_s}),({kv_s}),.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(({w_grid})) REPRESENTATION_ITEM('') SURFACE())",
            data.degree_u, data.degree_v
        )
    } else {
        format!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',{},{},({grid_str}),.UNSPECIFIED.,.F.,.F.,.F.,({mu_s}),({mv_s}),({ku_s}),({kv_s}),.UNSPECIFIED.)",
            data.degree_u, data.degree_v
        )
    }
}

/// Writes a standalone ISO 10303-21 STEP document containing a single NURBS curve.
pub fn write_step_nurbs_curve(data: &NurbsCurveData, name: &str) -> KernelResult<String> {
    write_step_nurbs_curve_with_protocol(data, name, StepProtocol::DEFAULT)
}

/// Writes a standalone NURBS curve using the requested STEP protocol.
pub fn write_step_nurbs_curve_with_protocol(
    data: &NurbsCurveData,
    name: &str,
    protocol: StepProtocol,
) -> KernelResult<String> {
    let mut out = step_header(name, protocol);
    let mut next_id = 1u64;
    let mut cp_ids = Vec::with_capacity(data.control_points.len());
    for p in &data.control_points {
        let id = next_id;
        next_id += 1;
        let _ = writeln!(
            out,
            "#{id} = CARTESIAN_POINT('',({:.16E},{:.16E},{:.16E}));",
            p.x, p.y, p.z
        );
        cp_ids.push(id);
    }
    let body = format_nurbs_curve_entity(data, &cp_ids);
    let _ = writeln!(out, "#{next_id} = {body};");
    let _ = writeln!(out, "ENDSEC;\nEND-ISO-10303-21;");
    Ok(out)
}

/// Writes a standalone ISO 10303-21 STEP document containing a single NURBS surface.
pub fn write_step_nurbs_surface(data: &NurbsSurfaceData, name: &str) -> KernelResult<String> {
    write_step_nurbs_surface_with_protocol(data, name, StepProtocol::DEFAULT)
}

/// Writes a standalone NURBS surface using the requested STEP protocol.
pub fn write_step_nurbs_surface_with_protocol(
    data: &NurbsSurfaceData,
    name: &str,
    protocol: StepProtocol,
) -> KernelResult<String> {
    let mut out = step_header(name, protocol);
    let mut next_id = 1u64;
    let mut grid_ids = Vec::with_capacity(data.control_grid.len());
    for row in &data.control_grid {
        let mut r_ids = Vec::with_capacity(row.len());
        for p in row {
            let id = next_id;
            next_id += 1;
            let _ = writeln!(
                out,
                "#{id} = CARTESIAN_POINT('',({:.16E},{:.16E},{:.16E}));",
                p.x, p.y, p.z
            );
            r_ids.push(id);
        }
        grid_ids.push(r_ids);
    }
    let body = format_nurbs_surface_entity(data, &grid_ids);
    let _ = writeln!(out, "#{next_id} = {body};");
    let _ = writeln!(out, "ENDSEC;\nEND-ISO-10303-21;");
    Ok(out)
}

/// Parses all NURBS curves from a STEP document into evaluatable [`RawNurbsCurve3d`] instances.
pub fn read_step_nurbs_curves(input: &str) -> KernelResult<Vec<RawNurbsCurve3d>> {
    let doc = parse_step(input)?;
    let map: HashMap<u64, &StepEntity> = doc.entities.iter().map(|e| (e.id, e)).collect();
    let mut out = Vec::new();
    for ent in &doc.entities {
        if let Some(data) = try_parse_nurbs_curve(ent, &map)? {
            out.push(RawNurbsCurve3d::try_new(data)?);
        }
    }
    Ok(out)
}

/// Parses all NURBS surfaces from a STEP document into evaluatable [`RawNurbsSurface`] instances.
pub fn read_step_nurbs_surfaces(input: &str) -> KernelResult<Vec<RawNurbsSurface>> {
    let doc = parse_step(input)?;
    let map: HashMap<u64, &StepEntity> = doc.entities.iter().map(|e| (e.id, e)).collect();
    let mut out = Vec::new();
    for ent in &doc.entities {
        if let Some(data) = try_parse_nurbs_surface(ent, &map)? {
            out.push(RawNurbsSurface::try_new(data)?);
        }
    }
    Ok(out)
}

pub(crate) fn try_parse_nurbs_curve(
    ent: &StepEntity,
    entities: &HashMap<u64, &StepEntity>,
) -> KernelResult<Option<NurbsCurveData>> {
    if ent.entity_type == "B_SPLINE_CURVE_WITH_KNOTS" {
        let args = split_top_level_args(&ent.params);
        let degree = parse_usize(args.get(1).copied().unwrap_or(""), "curve degree")?;
        let cp_ids = parse_ref_list(args.get(2).copied().unwrap_or(""))?;
        let mults = parse_usize_list(args.get(6).copied().unwrap_or(""))?;
        let knots_u = parse_f64_list(args.get(7).copied().unwrap_or(""))?;
        let control_points = load_points(&cp_ids, entities)?;
        let knots = decode_knot_multiplicities(&knots_u, &mults)?;
        let weights = vec![1.0; control_points.len()];
        return Ok(Some(NurbsCurveData {
            degree,
            knots,
            control_points,
            weights,
        }));
    }
    if ent.entity_type.is_empty() && ent.params.contains("B_SPLINE_CURVE_WITH_KNOTS") {
        let parts = extract_complex_parts(&ent.params);
        let bsc = parts
            .get("B_SPLINE_CURVE")
            .ok_or_else(|| io_err("missing B_SPLINE_CURVE"))?;
        let knt = parts
            .get("B_SPLINE_CURVE_WITH_KNOTS")
            .ok_or_else(|| io_err("missing B_SPLINE_CURVE_WITH_KNOTS"))?;
        let b_args = split_top_level_args(bsc);
        let k_args = split_top_level_args(knt);
        let degree = parse_usize(b_args.first().copied().unwrap_or(""), "curve degree")?;
        let cp_ids = parse_ref_list(b_args.get(1).copied().unwrap_or(""))?;
        let mults = parse_usize_list(k_args.first().copied().unwrap_or(""))?;
        let knots_u = parse_f64_list(k_args.get(1).copied().unwrap_or(""))?;
        let control_points = load_points(&cp_ids, entities)?;
        let knots = decode_knot_multiplicities(&knots_u, &mults)?;
        let weights = if let Some(rat) = parts.get("RATIONAL_B_SPLINE_CURVE") {
            let r_args = split_top_level_args(rat);
            parse_f64_list(r_args.first().copied().unwrap_or(""))?
        } else {
            vec![1.0; control_points.len()]
        };
        return Ok(Some(NurbsCurveData {
            degree,
            knots,
            control_points,
            weights,
        }));
    }
    Ok(None)
}

pub(crate) fn try_parse_nurbs_surface(
    ent: &StepEntity,
    entities: &HashMap<u64, &StepEntity>,
) -> KernelResult<Option<NurbsSurfaceData>> {
    if ent.entity_type == "B_SPLINE_SURFACE_WITH_KNOTS" {
        let args = split_top_level_args(&ent.params);
        let du = parse_usize(args.get(1).copied().unwrap_or(""), "degree_u")?;
        let dv = parse_usize(args.get(2).copied().unwrap_or(""), "degree_v")?;
        let grid = parse_point_grid(args.get(3).copied().unwrap_or(""), entities)?;
        let mu = parse_usize_list(args.get(8).copied().unwrap_or(""))?;
        let mv = parse_usize_list(args.get(9).copied().unwrap_or(""))?;
        let ku = parse_f64_list(args.get(10).copied().unwrap_or(""))?;
        let kv = parse_f64_list(args.get(11).copied().unwrap_or(""))?;
        let weights = grid.iter().map(|r| vec![1.0; r.len()]).collect();
        return Ok(Some(NurbsSurfaceData {
            degree_u: du,
            degree_v: dv,
            knots_u: decode_knot_multiplicities(&ku, &mu)?,
            knots_v: decode_knot_multiplicities(&kv, &mv)?,
            control_grid: grid,
            weights,
        }));
    }
    if ent.entity_type.is_empty() && ent.params.contains("B_SPLINE_SURFACE_WITH_KNOTS") {
        let parts = extract_complex_parts(&ent.params);
        let bss = parts
            .get("B_SPLINE_SURFACE")
            .ok_or_else(|| io_err("missing B_SPLINE_SURFACE"))?;
        let knt = parts
            .get("B_SPLINE_SURFACE_WITH_KNOTS")
            .ok_or_else(|| io_err("missing B_SPLINE_SURFACE_WITH_KNOTS"))?;
        let b_args = split_top_level_args(bss);
        let k_args = split_top_level_args(knt);
        let du = parse_usize(b_args.first().copied().unwrap_or(""), "degree_u")?;
        let dv = parse_usize(b_args.get(1).copied().unwrap_or(""), "degree_v")?;
        let grid = parse_point_grid(b_args.get(2).copied().unwrap_or(""), entities)?;
        let mu = parse_usize_list(k_args.first().copied().unwrap_or(""))?;
        let mv = parse_usize_list(k_args.get(1).copied().unwrap_or(""))?;
        let ku = parse_f64_list(k_args.get(2).copied().unwrap_or(""))?;
        let kv = parse_f64_list(k_args.get(3).copied().unwrap_or(""))?;
        let weights = if let Some(rat) = parts.get("RATIONAL_B_SPLINE_SURFACE") {
            let r_args = split_top_level_args(rat);
            parse_f64_grid(r_args.first().copied().unwrap_or(""))?
        } else {
            grid.iter().map(|r| vec![1.0; r.len()]).collect()
        };
        return Ok(Some(NurbsSurfaceData {
            degree_u: du,
            degree_v: dv,
            knots_u: decode_knot_multiplicities(&ku, &mu)?,
            knots_v: decode_knot_multiplicities(&kv, &mv)?,
            control_grid: grid,
            weights,
        }));
    }
    Ok(None)
}

fn step_header(name: &str, protocol: StepProtocol) -> String {
    let escaped = escape_step_string(if name.trim().is_empty() {
        "occt_rs_nurbs"
    } else {
        name.trim()
    });
    let mut out = String::new();
    write_step_header(&mut out, &escaped, "occt-rs NURBS STEP export", protocol);
    out
}

fn load_points(ids: &[u64], entities: &HashMap<u64, &StepEntity>) -> KernelResult<Vec<Point3>> {
    let mut out = Vec::with_capacity(ids.len());
    for &id in ids {
        let ent = entities
            .get(&id)
            .copied()
            .ok_or_else(|| io_err(&format!("missing point #{id}")))?;
        let t = parse_vec3_tuple(&ent.params)?;
        out.push(Point3::new(t[0], t[1], t[2]));
    }
    Ok(out)
}

fn parse_point_grid(
    s: &str,
    entities: &HashMap<u64, &StepEntity>,
) -> KernelResult<Vec<Vec<Point3>>> {
    let inner = strip_outer_parens(s)?;
    split_top_level_args(inner)
        .into_iter()
        .map(|row_s| {
            let ids = parse_ref_list(row_s)?;
            load_points(&ids, entities)
        })
        .collect()
}

fn parse_f64_grid(s: &str) -> KernelResult<Vec<Vec<f64>>> {
    let inner = strip_outer_parens(s)?;
    split_top_level_args(inner)
        .into_iter()
        .map(parse_f64_list)
        .collect()
}

fn parse_usize_list(s: &str) -> KernelResult<Vec<usize>> {
    let inner = strip_outer_parens(s)?;
    if inner.trim().is_empty() {
        return Ok(Vec::new());
    }
    inner
        .split(',')
        .map(|t| parse_usize(t, "multiplicity"))
        .collect()
}

fn parse_usize(s: &str, ctx: &str) -> KernelResult<usize> {
    s.trim()
        .parse::<usize>()
        .map_err(|_| io_err(&format!("invalid usize '{s}' in {ctx}")))
}

fn strip_outer_parens(s: &str) -> KernelResult<&str> {
    s.trim()
        .strip_prefix('(')
        .and_then(|r| r.strip_suffix(')'))
        .ok_or_else(|| io_err(&format!("expected parenthesized list, got '{s}'")))
}

fn extract_complex_parts(s: &str) -> HashMap<&str, &str> {
    let mut parts = HashMap::new();
    let bytes = s.as_bytes();
    let mut i = 0usize;
    while i < bytes.len() {
        while i < bytes.len() && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        let name_start = i;
        while i < bytes.len() && (bytes[i].is_ascii_alphanumeric() || bytes[i] == b'_') {
            i += 1;
        }
        let name = &s[name_start..i];
        if i >= bytes.len() || bytes[i] != b'(' {
            i += 1;
            continue;
        }
        let arg_start = i + 1;
        let mut depth = 1usize;
        i += 1;
        while i < bytes.len() && depth > 0 {
            if bytes[i] == b'(' {
                depth += 1;
            } else if bytes[i] == b')' {
                depth -= 1;
            }
            i += 1;
        }
        if !name.is_empty() && depth == 0 {
            parts.insert(name, s[arg_start..i - 1].trim());
        }
    }
    parts
}

fn io_err(detail: &str) -> KernelError {
    KernelError::IoFormatError {
        format: "STEP",
        detail: detail.to_owned(),
    }
}
