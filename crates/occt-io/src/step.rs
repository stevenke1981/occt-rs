//! Native STEP AP214 (ISO 10303-21) faceted B-Rep writer and entity parser.

use std::fmt::Write as _;

use occt_core::{KernelError, KernelResult, TriangleMesh};
use occt_math::Point3;

/// Single parsed ISO 10303-21 DATA entity (`#<id> = <ENTITY_TYPE>(<params>);`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StepEntity {
    pub id: u64,
    pub entity_type: String,
    pub params: String,
}

/// Parsed ISO 10303-21 STEP document.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StepDocument {
    pub header_description: String,
    pub header_name: String,
    pub entities: Vec<StepEntity>,
}

/// Emits a valid ISO-10303-21 STEP AP214 (`AUTOMOTIVE_DESIGN`) faceted B-Rep file from a `TriangleMesh`.
pub fn write_step_from_mesh(mesh: &TriangleMesh, model_name: &str) -> KernelResult<String> {
    let name = if model_name.trim().is_empty() {
        "occt_rs_model".to_owned()
    } else {
        escape_step_string(model_name.trim())
    };
    let mut out = String::new();
    let _ = writeln!(out, "ISO-10303-21;");
    let _ = writeln!(out, "HEADER;");
    let _ = writeln!(
        out,
        "FILE_DESCRIPTION(('occt-rs native Rust STEP export'),'2;1');"
    );
    let _ = writeln!(
        out,
        "FILE_NAME('{name}.stp','2026-12-19T00:00:00',('occt-rs'),('occt-rs'),'occt-rs 0.1','occt-rs','');"
    );
    let _ = writeln!(out, "FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));");
    let _ = writeln!(out, "ENDSEC;");
    let _ = writeln!(out, "DATA;");

    let mut next_id = 1u64;
    let mut point_ids = Vec::with_capacity(mesh.positions.len());
    for p in &mesh.positions {
        let pid = next_id;
        next_id += 1;
        let _ = writeln!(
            out,
            "#{pid} = CARTESIAN_POINT('',({:.8},{:.8},{:.8}));",
            p.x, p.y, p.z
        );
        point_ids.push(pid);
    }

    let mut face_ids = Vec::with_capacity(mesh.indices.len());
    for &[a, b, c] in &mesh.indices {
        let (Some(&pa), Some(&pb), Some(&pc)) = (
            point_ids.get(a as usize),
            point_ids.get(b as usize),
            point_ids.get(c as usize),
        ) else {
            return Err(KernelError::IoFormatError {
                format: "STEP",
                detail: "mesh index out of bounds".to_owned(),
            });
        };
        let loop_id = next_id;
        next_id += 1;
        let _ = writeln!(out, "#{loop_id} = POLY_LOOP('',(#{pa},#{pb},#{pc}));");

        let bound_id = next_id;
        next_id += 1;
        let _ = writeln!(out, "#{bound_id} = FACE_OUTER_BOUND('',#{loop_id},.T.);");

        let face_id = next_id;
        next_id += 1;
        let _ = writeln!(out, "#{face_id} = FACE('',(#{bound_id}));");
        face_ids.push(face_id);
    }

    let shell_id = next_id;
    next_id += 1;
    let face_refs: Vec<String> = face_ids.iter().map(|id| format!("#{id}")).collect();
    let _ = writeln!(
        out,
        "#{shell_id} = CLOSED_SHELL('',({}));",
        face_refs.join(",")
    );

    let brep_id = next_id;
    let _ = writeln!(out, "#{brep_id} = FACETED_BREP('{name}',#{shell_id});");
    let _ = writeln!(out, "ENDSEC;");
    let _ = writeln!(out, "END-ISO-10303-21;");
    Ok(out)
}

/// Parses an ISO-10303-21 STEP file into a [`StepDocument`].
pub fn parse_step(input: &str) -> KernelResult<StepDocument> {
    let trimmed = input.trim();
    if !trimmed.starts_with("ISO-10303-21;") || !trimmed.ends_with("END-ISO-10303-21;") {
        return Err(KernelError::IoFormatError {
            format: "STEP",
            detail: "missing ISO-10303-21; header or END-ISO-10303-21; footer".to_owned(),
        });
    }

    let mut header_description = String::new();
    let mut header_name = String::new();
    let mut entities = Vec::new();
    let mut in_data = false;

    for stmt in split_step_statements(trimmed) {
        let s = stmt.trim();
        if s == "DATA" {
            in_data = true;
            continue;
        }
        if s == "ENDSEC" {
            in_data = false;
            continue;
        }
        if !in_data {
            if s.starts_with("FILE_DESCRIPTION") {
                header_description = s.to_owned();
            } else if s.starts_with("FILE_NAME") {
                header_name = s.to_owned();
            }
            continue;
        }
        if let Some(rest) = s.strip_prefix('#') {
            let Some((id_str, rhs)) = rest.split_once('=') else {
                continue;
            };
            let id = id_str
                .trim()
                .parse::<u64>()
                .map_err(|_| KernelError::IoFormatError {
                    format: "STEP",
                    detail: format!("invalid entity id '#{id_str}'"),
                })?;
            let rhs = rhs.trim();
            let Some(open_paren) = rhs.find('(') else {
                continue;
            };
            let Some(close_paren) = rhs.rfind(')') else {
                continue;
            };
            let entity_type = rhs[..open_paren].trim().to_owned();
            let params = rhs[open_paren + 1..close_paren].trim().to_owned();
            entities.push(StepEntity {
                id,
                entity_type,
                params,
            });
        }
    }

    Ok(StepDocument {
        header_description,
        header_name,
        entities,
    })
}

/// Extracts all `CARTESIAN_POINT` coordinates from a parsed [`StepDocument`].
#[must_use]
pub fn extract_cartesian_points(doc: &StepDocument) -> Vec<Point3> {
    let mut points = Vec::new();
    for ent in &doc.entities {
        if ent.entity_type != "CARTESIAN_POINT" {
            continue;
        }
        if let (Some(open), Some(close)) = (ent.params.rfind('('), ent.params.rfind(')')) {
            if open < close {
                let coords: Vec<f64> = ent.params[open + 1..close]
                    .split(',')
                    .filter_map(|v| v.trim().parse::<f64>().ok())
                    .collect();
                if coords.len() == 3 {
                    points.push(Point3::new(coords[0], coords[1], coords[2]));
                }
            }
        }
    }
    points
}

pub(crate) fn escape_step_string(raw: &str) -> String {
    raw.replace('\'', "''")
}

fn split_step_statements(text: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut in_quote = false;
    let mut in_comment = false;
    let mut chars = text.chars().peekable();
    while let Some(ch) = chars.next() {
        if in_comment {
            if ch == '*' && chars.peek() == Some(&'/') {
                let _ = chars.next();
                in_comment = false;
            }
            continue;
        }
        if !in_quote && ch == '/' && chars.peek() == Some(&'*') {
            let _ = chars.next();
            in_comment = true;
            continue;
        }
        if ch == '\'' {
            in_quote = !in_quote;
            cur.push(ch);
        } else if ch == ';' && !in_quote {
            out.push(std::mem::take(&mut cur));
        } else {
            cur.push(ch);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use occt_math::Vec3;

    #[test]
    fn step_round_trip_extracts_cartesian_points() {
        let mesh = TriangleMesh {
            positions: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(2.0, 0.0, 0.0),
                Point3::new(0.0, 3.0, 1.0),
            ],
            normals: vec![Vec3::Z; 3],
            indices: vec![[0, 1, 2]],
        };
        let step_text = write_step_from_mesh(&mesh, "demo").expect("step write");
        let doc = parse_step(&step_text).expect("step parse");
        let pts = extract_cartesian_points(&doc);
        assert_eq!(pts.len(), 3);
        assert!((pts[2].y - 3.0).abs() < 1e-8);
    }
}
