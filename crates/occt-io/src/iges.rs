//! Pure-Rust IGES 5.3 fixed 80-column writer & reader (`TKIGES`).
//!
//! Supports Entity Types:
//! - `110`: Line
//! - `100`: Circular Arc (in XY plane `Z = ZT`)
//! - `126`: Rational B-Spline Curve
//! - `128`: Rational B-Spline Surface

use std::fmt::Write as _;

use occt_core::{
    KernelError, KernelResult, NurbsCurveData, NurbsSurfaceData, validate_nurbs_knots,
};
use occt_math::Point3;

/// IGES curve entity mapped directly to `occt-core` types.
#[derive(Debug, Clone, PartialEq)]
pub enum IgesCurve {
    /// Type 110: 3D line segment.
    Line { start: Point3, end: Point3 },
    /// Type 100: Planar circular arc in `Z = center.z`.
    Arc {
        center: Point3,
        radius: f64,
        start_angle: f64,
        end_angle: f64,
    },
    /// Type 126: Rational B-spline (NURBS) curve.
    BSpline(NurbsCurveData),
}

/// Writes curves (Types 110, 100, 126) into an IGES 5.3 80-column string.
pub fn write_iges_curves(curves: &[IgesCurve]) -> KernelResult<String> {
    write_iges_document(curves, &[])
}

/// Writes rational B-spline surfaces (Type 128) into an IGES 5.3 80-column string.
pub fn write_iges_surfaces(surfaces: &[NurbsSurfaceData]) -> KernelResult<String> {
    write_iges_document(&[], surfaces)
}

/// Writes mixed curves and NURBS surfaces into a single IGES 5.3 80-column string.
pub fn write_iges_document(
    curves: &[IgesCurve],
    surfaces: &[NurbsSurfaceData],
) -> KernelResult<String> {
    let mut d_lines: Vec<String> = Vec::new();
    let mut p_lines: Vec<String> = Vec::new();

    for curve in curves {
        let (etype, tokens) = encode_curve(curve)?;
        append_entity(&mut d_lines, &mut p_lines, etype, &tokens);
    }
    for surf in surfaces {
        let tokens = encode_nurbs_surface(surf)?;
        append_entity(&mut d_lines, &mut p_lines, 128, &tokens);
    }

    let s_lines = [format_section_line("occt-rs IGES 5.3 export", 'S', 1)];
    let g_payload = "1H,,1H;,7Hocct-rs,7Hocct-rs,7Hocct-rs,7Hocct-rs,32,38,6,308,15,7Hocct-rs,1.0,2,2HMM,1,0.001,15H20261219.000000,1.0E-6,1000.0,7Hocct-rs,7Hocct-rs,11,0,15H20261219.000000;";
    let g_lines = wrap_global_lines(g_payload);
    let t_body = format!(
        "S{:>7}G{:>7}D{:>7}P{:>7}",
        s_lines.len(),
        g_lines.len(),
        d_lines.len(),
        p_lines.len()
    );
    let t_line = format_section_line(&t_body, 'T', 1);

    let mut out = String::new();
    for line in s_lines
        .iter()
        .chain(&g_lines)
        .chain(&d_lines)
        .chain(&p_lines)
        .chain(std::iter::once(&t_line))
    {
        out.push_str(line);
        out.push('\n');
    }
    Ok(out)
}

/// Parses all supported curve entities (Types 110, 100, 126) from an IGES 5.3 string.
pub fn read_iges_curves(src: &str) -> KernelResult<Vec<IgesCurve>> {
    let entries = parse_iges_entities(src)?;
    let mut curves = Vec::new();
    for (etype, fields) in entries {
        match etype {
            110 => curves.push(decode_line(&fields)?),
            100 => curves.push(decode_arc(&fields)?),
            126 => curves.push(IgesCurve::BSpline(decode_nurbs_curve(&fields)?)),
            _ => {}
        }
    }
    Ok(curves)
}

/// Parses all NURBS surface entities (Type 128) from an IGES 5.3 string.
pub fn read_iges_surfaces(src: &str) -> KernelResult<Vec<NurbsSurfaceData>> {
    let entries = parse_iges_entities(src)?;
    let mut surfaces = Vec::new();
    for (etype, fields) in entries {
        if etype == 128 {
            surfaces.push(decode_nurbs_surface(&fields)?);
        }
    }
    Ok(surfaces)
}

fn format_section_line(payload: &str, section: char, seq: usize) -> String {
    format!("{payload:<72}{section}{seq:>7}")
}

fn wrap_global_lines(payload: &str) -> Vec<String> {
    let mut lines = Vec::new();
    let mut rest = payload;
    let mut seq = 1usize;
    while !rest.is_empty() {
        let take = rest.len().min(72);
        let (chunk, next) = rest.split_at(take);
        lines.push(format_section_line(chunk, 'G', seq));
        seq += 1;
        rest = next;
    }
    lines
}

fn append_entity(
    d_lines: &mut Vec<String>,
    p_lines: &mut Vec<String>,
    etype: u32,
    tokens: &[String],
) {
    let d_ptr = d_lines.len() + 1;
    let p_start = p_lines.len() + 1;
    let mut wrapped: Vec<String> = Vec::new();
    let mut cur = String::new();
    let last_idx = tokens.len().saturating_sub(1);
    for (idx, tok) in tokens.iter().enumerate() {
        let suffix = if idx == last_idx { ";" } else { "," };
        let piece_len = tok.len() + suffix.len();
        if !cur.is_empty() && cur.len() + piece_len > 64 {
            wrapped.push(cur);
            cur = String::new();
        }
        cur.push_str(tok);
        cur.push_str(suffix);
    }
    if !cur.is_empty() {
        wrapped.push(cur);
    }
    let p_count = wrapped.len();
    for (offset, row) in wrapped.into_iter().enumerate() {
        let seq = p_start + offset;
        p_lines.push(format!("{row:<64}{d_ptr:>8}P{seq:>7}"));
    }

    let d1 = format!(
        "{etype:>8}{p_start:>8}{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}{}",
        0, 0, 0, 0, 0, 0, "00000000"
    );
    let d2 = format!(
        "{etype:>8}{:>8}{:>8}{p_count:>8}{:>8}{:>8}{:>8}{:>8}{:>8}",
        0, 0, 0, 0, 0, "", 0
    );
    d_lines.push(format!("{d1}D{d_ptr:>7}"));
    d_lines.push(format!("{d2}D{:>7}", d_ptr + 1));
}

fn fmt_f64(v: f64) -> String {
    let mut s = String::with_capacity(24);
    let _ = write!(&mut s, "{v:.15E}");
    s
}

fn encode_curve(curve: &IgesCurve) -> KernelResult<(u32, Vec<String>)> {
    match curve {
        IgesCurve::Line { start, end } => Ok((
            110,
            vec![
                "110".to_owned(),
                fmt_f64(start.x),
                fmt_f64(start.y),
                fmt_f64(start.z),
                fmt_f64(end.x),
                fmt_f64(end.y),
                fmt_f64(end.z),
            ],
        )),
        IgesCurve::Arc {
            center,
            radius,
            start_angle,
            end_angle,
        } => {
            if !radius.is_finite() || *radius <= 0.0 {
                return Err(KernelError::InvalidParameter {
                    context: "write_iges_curves(Arc)",
                    detail: "arc radius must be finite and > 0".to_owned(),
                });
            }
            let (s0, c0) = start_angle.sin_cos();
            let (s1, c1) = end_angle.sin_cos();
            Ok((
                100,
                vec![
                    "100".to_owned(),
                    fmt_f64(center.z),
                    fmt_f64(center.x),
                    fmt_f64(center.y),
                    fmt_f64(center.x + radius * c0),
                    fmt_f64(center.y + radius * s0),
                    fmt_f64(center.x + radius * c1),
                    fmt_f64(center.y + radius * s1),
                ],
            ))
        }
        IgesCurve::BSpline(data) => Ok((126, encode_nurbs_curve(data)?)),
    }
}

fn encode_nurbs_curve(data: &NurbsCurveData) -> KernelResult<Vec<String>> {
    let n_ctrl = data.control_points.len();
    validate_nurbs_knots(&data.knots, n_ctrl, data.degree, "write_iges_curves(126)")?;
    if data.weights.len() != n_ctrl || data.weights.iter().any(|&w| !w.is_finite() || w <= 0.0) {
        return Err(KernelError::InvalidParameter {
            context: "write_iges_curves(126)",
            detail: "weights must match control points and be > 0".to_owned(),
        });
    }
    let k = n_ctrl - 1;
    let m = data.degree;
    let prop3 = i32::from(!data.is_rational());
    let mut tok = vec![
        "126".to_owned(),
        k.to_string(),
        m.to_string(),
        "0".to_owned(),
        "0".to_owned(),
        prop3.to_string(),
        "0".to_owned(),
    ];
    for &t in &data.knots {
        tok.push(fmt_f64(t));
    }
    for &w in &data.weights {
        tok.push(fmt_f64(w));
    }
    for p in &data.control_points {
        tok.push(fmt_f64(p.x));
        tok.push(fmt_f64(p.y));
        tok.push(fmt_f64(p.z));
    }
    tok.push(fmt_f64(data.knots[m]));
    tok.push(fmt_f64(data.knots[n_ctrl]));
    tok.extend(["0.0", "0.0", "1.0"].into_iter().map(str::to_owned));
    Ok(tok)
}

fn encode_nurbs_surface(data: &NurbsSurfaceData) -> KernelResult<Vec<String>> {
    let nu = data.control_grid.len();
    let nv = data.control_grid.first().map_or(0, Vec::len);
    if nu < 2 || nv < 2 || data.control_grid.iter().any(|row| row.len() != nv) {
        return Err(KernelError::InvalidParameter {
            context: "write_iges_surfaces(128)",
            detail: "control grid must be rectangular with >= 2x2 points".to_owned(),
        });
    }
    validate_nurbs_knots(&data.knots_u, nu, data.degree_u, "write_iges_surfaces(128)")?;
    validate_nurbs_knots(&data.knots_v, nv, data.degree_v, "write_iges_surfaces(128)")?;
    let prop3 = i32::from(!data.is_rational());
    let mut tok = vec![
        "128".to_owned(),
        (nu - 1).to_string(),
        (nv - 1).to_string(),
        data.degree_u.to_string(),
        data.degree_v.to_string(),
        "0".to_owned(),
        "0".to_owned(),
        prop3.to_owned_str(),
        "0".to_owned(),
        "0".to_owned(),
    ];
    for &s in &data.knots_u {
        tok.push(fmt_f64(s));
    }
    for &t in &data.knots_v {
        tok.push(fmt_f64(t));
    }
    for j in 0..nv {
        for row in data.weights.iter().take(nu) {
            tok.push(fmt_f64(row[j]));
        }
    }
    for j in 0..nv {
        for row in data.control_grid.iter().take(nu) {
            let p = row[j];
            tok.push(fmt_f64(p.x));
            tok.push(fmt_f64(p.y));
            tok.push(fmt_f64(p.z));
        }
    }
    tok.push(fmt_f64(data.knots_u[data.degree_u]));
    tok.push(fmt_f64(data.knots_u[nu]));
    tok.push(fmt_f64(data.knots_v[data.degree_v]));
    tok.push(fmt_f64(data.knots_v[nv]));
    Ok(tok)
}

trait PropStr {
    fn to_owned_str(self) -> String;
}
impl PropStr for i32 {
    fn to_owned_str(self) -> String {
        self.to_string()
    }
}

fn iges_err(detail: impl Into<String>) -> KernelError {
    KernelError::IoFormatError {
        format: "IGES",
        detail: detail.into(),
    }
}

fn parse_iges_entities(src: &str) -> KernelResult<Vec<(u32, Vec<String>)>> {
    let mut d_raw = Vec::new();
    let mut p_raw = Vec::new();
    let mut saw_terminate = false;

    for (line_no, raw) in src.lines().enumerate() {
        let line = raw.trim_end_matches('\r');
        if line.len() != 80 {
            return Err(iges_err(format!(
                "line {} length {} != 80",
                line_no + 1,
                line.len()
            )));
        }
        let section = line.as_bytes()[72] as char;
        match section {
            'S' | 'G' => {}
            'D' => d_raw.push(line),
            'P' => p_raw.push(&line[..64]),
            'T' => saw_terminate = true,
            other => return Err(iges_err(format!("unknown section '{other}'"))),
        }
    }
    if !saw_terminate {
        return Err(iges_err("missing terminate (T) section"));
    }
    if d_raw.len() % 2 != 0 {
        return Err(iges_err("directory entry (D) section has odd line count"));
    }

    let mut out = Vec::with_capacity(d_raw.len() / 2);
    for pair in d_raw.chunks_exact(2) {
        let etype: u32 = pair[0][0..8]
            .trim()
            .parse()
            .map_err(|_| iges_err("invalid D entity type"))?;
        let p_start: usize = pair[0][8..16]
            .trim()
            .parse()
            .map_err(|_| iges_err("invalid D parameter pointer"))?;
        let p_count: usize = pair[1][24..32]
            .trim()
            .parse()
            .map_err(|_| iges_err("invalid D parameter line count"))?;
        if p_start == 0 || p_start - 1 + p_count > p_raw.len() {
            return Err(iges_err("parameter slice out of bounds"));
        }
        let mut joined = String::new();
        for &chunk in &p_raw[p_start - 1..p_start - 1 + p_count] {
            joined.push_str(chunk);
        }
        let record = joined.split(';').next().unwrap_or("");
        let fields: Vec<String> = record.split(',').map(|s| s.trim().to_owned()).collect();
        out.push((etype, fields));
    }
    Ok(out)
}

fn parse_f(fields: &[String], idx: usize) -> KernelResult<f64> {
    let s = fields
        .get(idx)
        .ok_or_else(|| iges_err(format!("missing float field {idx}")))?;
    s.replace(['D', 'd'], "E")
        .parse::<f64>()
        .map_err(|_| iges_err(format!("invalid float '{s}'")))
}

fn parse_u(fields: &[String], idx: usize) -> KernelResult<usize> {
    let s = fields
        .get(idx)
        .ok_or_else(|| iges_err(format!("missing integer field {idx}")))?;
    s.parse::<usize>()
        .map_err(|_| iges_err(format!("invalid integer '{s}'")))
}

fn decode_line(fields: &[String]) -> KernelResult<IgesCurve> {
    Ok(IgesCurve::Line {
        start: Point3::new(
            parse_f(fields, 1)?,
            parse_f(fields, 2)?,
            parse_f(fields, 3)?,
        ),
        end: Point3::new(
            parse_f(fields, 4)?,
            parse_f(fields, 5)?,
            parse_f(fields, 6)?,
        ),
    })
}

fn decode_arc(fields: &[String]) -> KernelResult<IgesCurve> {
    let zt = parse_f(fields, 1)?;
    let (cx, cy) = (parse_f(fields, 2)?, parse_f(fields, 3)?);
    let (x1, y1) = (parse_f(fields, 4)?, parse_f(fields, 5)?);
    let (x2, y2) = (parse_f(fields, 6)?, parse_f(fields, 7)?);
    let radius = (x1 - cx).hypot(y1 - cy);
    if radius <= 1e-12 {
        return Err(iges_err("degenerate circular arc radius"));
    }
    let start_angle = (y1 - cy).atan2(x1 - cx);
    let mut end_angle = (y2 - cy).atan2(x2 - cx);
    if end_angle <= start_angle {
        end_angle += std::f64::consts::TAU;
    }
    Ok(IgesCurve::Arc {
        center: Point3::new(cx, cy, zt),
        radius,
        start_angle,
        end_angle,
    })
}

fn decode_nurbs_curve(fields: &[String]) -> KernelResult<NurbsCurveData> {
    let k = parse_u(fields, 1)?;
    let m = parse_u(fields, 2)?;
    let n_ctrl = k + 1;
    let n_knots = n_ctrl + m + 1;
    let mut idx = 7usize;
    let mut knots = Vec::with_capacity(n_knots);
    for _ in 0..n_knots {
        knots.push(parse_f(fields, idx)?);
        idx += 1;
    }
    let mut weights = Vec::with_capacity(n_ctrl);
    for _ in 0..n_ctrl {
        weights.push(parse_f(fields, idx)?);
        idx += 1;
    }
    let mut control_points = Vec::with_capacity(n_ctrl);
    for _ in 0..n_ctrl {
        let p = Point3::new(
            parse_f(fields, idx)?,
            parse_f(fields, idx + 1)?,
            parse_f(fields, idx + 2)?,
        );
        control_points.push(p);
        idx += 3;
    }
    Ok(NurbsCurveData {
        degree: m,
        knots,
        control_points,
        weights,
    })
}

fn decode_nurbs_surface(fields: &[String]) -> KernelResult<NurbsSurfaceData> {
    let k1 = parse_u(fields, 1)?;
    let k2 = parse_u(fields, 2)?;
    let m1 = parse_u(fields, 3)?;
    let m2 = parse_u(fields, 4)?;
    let nu = k1 + 1;
    let nv = k2 + 1;
    let mut idx = 10usize;
    let mut knots_u = Vec::with_capacity(nu + m1 + 1);
    for _ in 0..(nu + m1 + 1) {
        knots_u.push(parse_f(fields, idx)?);
        idx += 1;
    }
    let mut knots_v = Vec::with_capacity(nv + m2 + 1);
    for _ in 0..(nv + m2 + 1) {
        knots_v.push(parse_f(fields, idx)?);
        idx += 1;
    }
    let mut weights = vec![vec![1.0; nv]; nu];
    for j in 0..nv {
        for row in &mut weights {
            row[j] = parse_f(fields, idx)?;
            idx += 1;
        }
    }
    let mut control_grid = vec![vec![Point3::ORIGIN; nv]; nu];
    for j in 0..nv {
        for row in &mut control_grid {
            row[j] = Point3::new(
                parse_f(fields, idx)?,
                parse_f(fields, idx + 1)?,
                parse_f(fields, idx + 2)?,
            );
            idx += 3;
        }
    }
    Ok(NurbsSurfaceData {
        degree_u: m1,
        degree_v: m2,
        knots_u,
        knots_v,
        control_grid,
        weights,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use occt_core::{Curve3d, RawNurbsCurve3d, RawNurbsSurface, Surface};

    #[test]
    fn iges_round_trip_line_arc_and_nurbs() {
        let line = IgesCurve::Line {
            start: Point3::new(1.0, 2.0, 3.0),
            end: Point3::new(4.0, -5.0, 6.0),
        };
        let arc = IgesCurve::Arc {
            center: Point3::new(2.0, 3.0, 1.5),
            radius: 4.0,
            start_angle: 0.25,
            end_angle: 1.75,
        };
        let w = std::f64::consts::FRAC_1_SQRT_2;
        let nurbs_c = NurbsCurveData {
            degree: 2,
            knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            control_points: vec![
                Point3::new(2.0, 0.0, 0.0),
                Point3::new(2.0, 2.0, 0.0),
                Point3::new(0.0, 2.0, 0.0),
            ],
            weights: vec![1.0, w, 1.0],
        };
        let nurbs_s = NurbsSurfaceData {
            degree_u: 1,
            degree_v: 1,
            knots_u: vec![0.0, 0.0, 1.0, 1.0],
            knots_v: vec![0.0, 0.0, 1.0, 1.0],
            control_grid: vec![
                vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 2.0, 1.0)],
                vec![Point3::new(3.0, 0.0, 0.5), Point3::new(3.0, 2.0, 2.0)],
            ],
            weights: vec![vec![1.0, 1.2], vec![0.9, 1.0]],
        };

        let iges = write_iges_document(
            &[
                line.clone(),
                arc.clone(),
                IgesCurve::BSpline(nurbs_c.clone()),
            ],
            std::slice::from_ref(&nurbs_s),
        )
        .expect("write iges");
        assert!(iges.lines().all(|l| l.len() == 80));

        let read_c = read_iges_curves(&iges).expect("read curves");
        assert_eq!(read_c.len(), 3);
        assert_eq!(read_c[0], line);
        if let IgesCurve::Arc {
            center,
            radius,
            start_angle,
            end_angle,
        } = read_c[1]
        {
            assert!(center.distance(Point3::new(2.0, 3.0, 1.5)) < 1e-12);
            assert!((radius - 4.0).abs() < 1e-12);
            assert!((start_angle - 0.25).abs() < 1e-12);
            assert!((end_angle - 1.75).abs() < 1e-12);
        } else {
            panic!("expected arc");
        }
        let IgesCurve::BSpline(rc) = &read_c[2] else {
            panic!("expected nurbs curve");
        };
        let c_orig = RawNurbsCurve3d::try_new(nurbs_c).expect("orig c");
        let c_read = RawNurbsCurve3d::try_new(rc.clone()).expect("read c");
        for i in 0..=10 {
            let t = i as f64 / 10.0;
            assert!(c_orig.point(t).distance(c_read.point(t)) < 1e-9);
        }

        let read_s = read_iges_surfaces(&iges).expect("read surfaces");
        assert_eq!(read_s.len(), 1);
        let s_orig = RawNurbsSurface::try_new(nurbs_s).expect("orig s");
        let s_read = RawNurbsSurface::try_new(read_s[0].clone()).expect("read s");
        for iu in 0..=4 {
            for iv in 0..=4 {
                let (u, v) = (iu as f64 / 4.0, iv as f64 / 4.0);
                assert!(s_orig.point(u, v).distance(s_read.point(u, v)) < 1e-9);
            }
        }
    }
}
