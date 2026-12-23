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

use crate::step::{
    StepEntity, StepProtocol, escape_step_string, parse_step, write_product, write_step_header,
};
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
    let set = next_id + 1;
    let _ = writeln!(out, "#{set} = GEOMETRIC_CURVE_SET('curves',(#{next_id}));");
    write_product(
        &mut out,
        set + 1,
        &product_name(name),
        "GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION",
        &format!("#{set}"),
        protocol,
    );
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
    let set = next_id + 1;
    let _ = writeln!(out, "#{set} = GEOMETRIC_SET('surfaces',(#{next_id}));");
    write_product(
        &mut out,
        set + 1,
        &product_name(name),
        "GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION",
        &format!("#{set}"),
        protocol,
    );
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
    let args = split_top_level_args(&ent.params);
    match ent.entity_type.as_str() {
        "B_SPLINE_CURVE_WITH_KNOTS" => {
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
        "BEZIER_CURVE" | "QUASI_UNIFORM_CURVE" | "UNIFORM_CURVE" => {
            let degree = parse_usize(args.get(1).copied().unwrap_or(""), "curve degree")?;
            let cp_ids = parse_ref_list(args.get(2).copied().unwrap_or(""))?;
            let control_points = load_points(&cp_ids, entities)?;
            let knots = implicit_knots_for_type(&ent.entity_type, control_points.len(), degree)?;
            let weights = vec![1.0; control_points.len()];
            return Ok(Some(NurbsCurveData {
                degree,
                knots,
                control_points,
                weights,
            }));
        }
        "" => {}
        _ => return Ok(None),
    }
    if !ent.params.contains("B_SPLINE_CURVE") {
        return Ok(None);
    }
    let parts = extract_complex_parts(&ent.params);
    let Some(bsc) = parts.get("B_SPLINE_CURVE") else {
        return Ok(None);
    };
    let b_args = split_top_level_args(bsc);
    let degree = parse_usize(b_args.first().copied().unwrap_or(""), "curve degree")?;
    let cp_ids = parse_ref_list(b_args.get(1).copied().unwrap_or(""))?;
    let control_points = load_points(&cp_ids, entities)?;
    let knots = if let Some(knt) = parts.get("B_SPLINE_CURVE_WITH_KNOTS") {
        let k_args = split_top_level_args(knt);
        let mults = parse_usize_list(k_args.first().copied().unwrap_or(""))?;
        let knots_u = parse_f64_list(k_args.get(1).copied().unwrap_or(""))?;
        decode_knot_multiplicities(&knots_u, &mults)?
    } else if let Some(kind) = ["BEZIER_CURVE", "QUASI_UNIFORM_CURVE", "UNIFORM_CURVE"]
        .into_iter()
        .find(|k| parts.contains_key(k))
    {
        implicit_knots_for_type(kind, control_points.len(), degree)?
    } else {
        return Ok(None);
    };
    let weights = if let Some(rat) = parts.get("RATIONAL_B_SPLINE_CURVE") {
        let r_args = split_top_level_args(rat);
        let w = parse_f64_list(r_args.first().copied().unwrap_or(""))?;
        if w.len() != control_points.len() {
            return Err(io_err("rational B-spline curve weight count mismatch"));
        }
        w
    } else {
        vec![1.0; control_points.len()]
    };
    Ok(Some(NurbsCurveData {
        degree,
        knots,
        control_points,
        weights,
    }))
}

pub(crate) fn try_parse_nurbs_surface(
    ent: &StepEntity,
    entities: &HashMap<u64, &StepEntity>,
) -> KernelResult<Option<NurbsSurfaceData>> {
    let args = split_top_level_args(&ent.params);
    match ent.entity_type.as_str() {
        "B_SPLINE_SURFACE_WITH_KNOTS" => {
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
        "BEZIER_SURFACE" | "QUASI_UNIFORM_SURFACE" | "UNIFORM_SURFACE" => {
            let du = parse_usize(args.get(1).copied().unwrap_or(""), "degree_u")?;
            let dv = parse_usize(args.get(2).copied().unwrap_or(""), "degree_v")?;
            let grid = parse_point_grid(args.get(3).copied().unwrap_or(""), entities)?;
            let (nu, nv) = validate_grid_dims(&grid)?;
            let knots_u = implicit_knots_for_type(&ent.entity_type, nu, du)?;
            let knots_v = implicit_knots_for_type(&ent.entity_type, nv, dv)?;
            let weights = grid.iter().map(|r| vec![1.0; r.len()]).collect();
            return Ok(Some(NurbsSurfaceData {
                degree_u: du,
                degree_v: dv,
                knots_u,
                knots_v,
                control_grid: grid,
                weights,
            }));
        }
        "" => {}
        _ => return Ok(None),
    }
    if !ent.params.contains("B_SPLINE_SURFACE") {
        return Ok(None);
    }
    let parts = extract_complex_parts(&ent.params);
    let Some(bss) = parts.get("B_SPLINE_SURFACE") else {
        return Ok(None);
    };
    let b_args = split_top_level_args(bss);
    let du = parse_usize(b_args.first().copied().unwrap_or(""), "degree_u")?;
    let dv = parse_usize(b_args.get(1).copied().unwrap_or(""), "degree_v")?;
    let grid = parse_point_grid(b_args.get(2).copied().unwrap_or(""), entities)?;
    let (nu, nv) = validate_grid_dims(&grid)?;
    let (knots_u, knots_v) = if let Some(knt) = parts.get("B_SPLINE_SURFACE_WITH_KNOTS") {
        let k_args = split_top_level_args(knt);
        let mu = parse_usize_list(k_args.first().copied().unwrap_or(""))?;
        let mv = parse_usize_list(k_args.get(1).copied().unwrap_or(""))?;
        let ku = parse_f64_list(k_args.get(2).copied().unwrap_or(""))?;
        let kv = parse_f64_list(k_args.get(3).copied().unwrap_or(""))?;
        (
            decode_knot_multiplicities(&ku, &mu)?,
            decode_knot_multiplicities(&kv, &mv)?,
        )
    } else if let Some(kind) = ["BEZIER_SURFACE", "QUASI_UNIFORM_SURFACE", "UNIFORM_SURFACE"]
        .into_iter()
        .find(|k| parts.contains_key(k))
    {
        (
            implicit_knots_for_type(kind, nu, du)?,
            implicit_knots_for_type(kind, nv, dv)?,
        )
    } else {
        return Ok(None);
    };
    let weights = if let Some(rat) = parts.get("RATIONAL_B_SPLINE_SURFACE") {
        let r_args = split_top_level_args(rat);
        let w = parse_f64_grid(r_args.first().copied().unwrap_or(""))?;
        if w.len() != nu || w.iter().any(|row| row.len() != nv) {
            return Err(io_err("rational B-spline surface weight grid mismatch"));
        }
        w
    } else {
        grid.iter().map(|r| vec![1.0; r.len()]).collect()
    };
    Ok(Some(NurbsSurfaceData {
        degree_u: du,
        degree_v: dv,
        knots_u,
        knots_v,
        control_grid: grid,
        weights,
    }))
}

fn product_name(name: &str) -> String {
    escape_step_string(if name.trim().is_empty() {
        "occt_rs_nurbs"
    } else {
        name.trim()
    })
}

fn step_header(name: &str, protocol: StepProtocol) -> String {
    let escaped = product_name(name);
    let mut out = String::new();
    write_step_header(&mut out, &escaped, "occt-rs NURBS STEP export", protocol);
    out
}

fn validate_grid_dims(grid: &[Vec<Point3>]) -> KernelResult<(usize, usize)> {
    let Some(first) = grid.first() else {
        return Err(io_err("B-spline surface control grid is empty"));
    };
    let nv = first.len();
    if nv == 0 || grid.iter().any(|r| r.len() != nv) {
        return Err(io_err("B-spline surface control grid must be rectangular"));
    }
    Ok((grid.len(), nv))
}

pub(crate) fn implicit_knots_for_type(
    entity_type: &str,
    n_ctrl: usize,
    degree: usize,
) -> KernelResult<Vec<f64>> {
    if degree == 0 || n_ctrl <= degree {
        return Err(io_err(&format!(
            "invalid {entity_type}: need degree >= 1 and control points ({n_ctrl}) > degree ({degree})"
        )));
    }
    if entity_type.starts_with("BEZIER_") {
        if (n_ctrl - 1) % degree != 0 {
            return Err(io_err(&format!(
                "invalid {entity_type}: control point count {n_ctrl} incompatible with degree {degree}"
            )));
        }
        let spans = (n_ctrl - 1) / degree;
        let mut knots = Vec::with_capacity(n_ctrl + degree + 1);
        knots.extend(std::iter::repeat_n(0.0, degree + 1));
        for s in 1..spans {
            knots.extend(std::iter::repeat_n(s as f64, degree));
        }
        knots.extend(std::iter::repeat_n(spans as f64, degree + 1));
        Ok(knots)
    } else if entity_type.starts_with("QUASI_UNIFORM_") {
        let last = (n_ctrl - degree) as f64;
        let mut knots = Vec::with_capacity(n_ctrl + degree + 1);
        knots.extend(std::iter::repeat_n(0.0, degree + 1));
        for i in 1..(n_ctrl - degree) {
            knots.push(i as f64);
        }
        knots.extend(std::iter::repeat_n(last, degree + 1));
        Ok(knots)
    } else if entity_type.starts_with("UNIFORM_") {
        Ok((0..(n_ctrl + degree + 1)).map(|i| i as f64).collect())
    } else {
        Err(io_err(&format!(
            "unsupported implicit knot entity '{entity_type}'"
        )))
    }
}

fn load_points(ids: &[u64], entities: &HashMap<u64, &StepEntity>) -> KernelResult<Vec<Point3>> {
    let mut out = Vec::with_capacity(ids.len());
    for &id in ids {
        let ent = entities
            .get(&id)
            .copied()
            .ok_or_else(|| io_err(&format!("missing point #{id}")))?;
        if ent.entity_type != "CARTESIAN_POINT" {
            return Err(io_err(&format!(
                "expected CARTESIAN_POINT at #{id}, got '{}'",
                ent.entity_type
            )));
        }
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
        let mut in_quote = false;
        i += 1;
        while i < bytes.len() && depth > 0 {
            let b = bytes[i];
            if in_quote {
                if b == b'\'' {
                    if i + 1 < bytes.len() && bytes[i + 1] == b'\'' {
                        i += 1;
                    } else {
                        in_quote = false;
                    }
                }
            } else if b == b'\'' {
                in_quote = true;
            } else if b == b'(' {
                depth += 1;
            } else if b == b')' {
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
