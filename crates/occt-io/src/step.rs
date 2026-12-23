//! Native STEP (ISO 10303-21) protocol metadata, header helpers, faceted B-Rep
//! writer, and entity parser for AP203, AP214, and AP242.

use std::fmt::Write as _;
use std::str::FromStr;

use occt_core::{KernelError, KernelResult, TriangleMesh};
use occt_math::{Dir3, Point3};

use crate::step_brep::StepEmitter;
use crate::step_units::StepLengthUnit;

/// ISO 10303 application protocol selected for STEP exchange.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum StepProtocol {
    /// ISO 10303-203 configuration controlled 3D designs.
    Ap203,
    /// ISO 10303-214 automotive design.
    Ap214,
    /// ISO 10303-242 managed model based 3D engineering.
    Ap242,
}

impl StepProtocol {
    /// Default protocol used by legacy APIs (AP214).
    pub const DEFAULT: Self = Self::Ap214;

    /// Human-readable protocol label such as `AP203`.
    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::Ap203 => "AP203",
            Self::Ap214 => "AP214",
            Self::Ap242 => "AP242",
        }
    }

    /// Schema identifier written inside `FILE_SCHEMA`.
    #[must_use]
    pub const fn file_schema(self) -> &'static str {
        match self {
            Self::Ap203 => "CONFIG_CONTROL_DESIGN",
            Self::Ap214 => "AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }",
            Self::Ap242 => {
                "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF { 1 0 10303 442 1 1 4 }"
            }
        }
    }

    /// `APPLICATION_CONTEXT` description for the selected protocol.
    #[must_use]
    pub const fn application_context(self) -> &'static str {
        match self {
            Self::Ap203 => "configuration controlled 3d designs of mechanical parts and assemblies",
            Self::Ap214 => "core data for automotive mechanical design processes",
            Self::Ap242 => "Managed model based 3d engineering",
        }
    }

    /// `APPLICATION_PROTOCOL_DEFINITION` name for the selected protocol.
    #[must_use]
    pub const fn application_protocol(self) -> &'static str {
        match self {
            Self::Ap203 => "config_control_design",
            Self::Ap214 => "automotive_design",
            Self::Ap242 => "ap242_managed_model_based_3d_engineering",
        }
    }

    /// Publication year recorded in `APPLICATION_PROTOCOL_DEFINITION`.
    #[must_use]
    pub const fn application_year(self) -> u32 {
        match self {
            Self::Ap203 => 1994,
            Self::Ap214 => 2000,
            Self::Ap242 => 2013,
        }
    }

    /// Detects a protocol from a raw `FILE_SCHEMA` parameter string.
    #[must_use]
    pub fn from_file_schema(raw: &str) -> Option<Self> {
        let upper = raw.to_ascii_uppercase();
        if upper.contains("AP242") || upper.contains("MANAGED_MODEL_BASED_3D_ENGINEERING") {
            Some(Self::Ap242)
        } else if upper.contains("AUTOMOTIVE_DESIGN") {
            Some(Self::Ap214)
        } else if upper.contains("CONFIG_CONTROL_DESIGN") {
            Some(Self::Ap203)
        } else {
            None
        }
    }
}

impl Default for StepProtocol {
    fn default() -> Self {
        Self::DEFAULT
    }
}

impl std::fmt::Display for StepProtocol {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.label())
    }
}

impl FromStr for StepProtocol {
    type Err = String;

    fn from_str(input: &str) -> Result<Self, Self::Err> {
        let normalized = input.trim().to_ascii_uppercase();
        match normalized.as_str() {
            "AP203" | "AP203IS" | "CONFIG_CONTROL_DESIGN" => Ok(Self::Ap203),
            "AP214" | "AP214IS" | "AUTOMOTIVE_DESIGN" => Ok(Self::Ap214),
            "AP242"
            | "AP242DIS"
            | "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING"
            | "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF" => Ok(Self::Ap242),
            _ => Err(format!(
                "unknown STEP protocol '{input}' (expected ap203, ap214, or ap242)"
            )),
        }
    }
}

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
    /// Raw `FILE_SCHEMA` statement captured from the header.
    pub file_schema: String,
    pub entities: Vec<StepEntity>,
}

impl StepDocument {
    /// Returns the recognized application protocol declared by `FILE_SCHEMA`.
    #[must_use]
    pub fn protocol(&self) -> Option<StepProtocol> {
        StepProtocol::from_file_schema(&self.file_schema)
    }
}

/// Writes the standard ISO-10303-21 header through `DATA;`.
/// `escaped_name` must already be STEP-escaped; `description` must not contain quotes.
pub(crate) fn write_step_header(
    out: &mut String,
    escaped_name: &str,
    description: &str,
    protocol: StepProtocol,
) {
    let _ = writeln!(out, "ISO-10303-21;");
    let _ = writeln!(out, "HEADER;");
    let _ = writeln!(out, "FILE_DESCRIPTION(('{description}'),'2;1');");
    let _ = writeln!(
        out,
        "FILE_NAME('{escaped_name}.stp','2026-12-19T00:00:00',('occt-rs'),('occt-rs'),'occt-rs 0.2','occt-rs','');"
    );
    let _ = writeln!(out, "FILE_SCHEMA(('{}'));", protocol.file_schema());
    let _ = writeln!(out, "ENDSEC;");
    let _ = writeln!(out, "DATA;");
}

/// Appends the product structure naming one representation, which lists
/// `items` in a millimetre context. Entities are numbered from `next_id`.
pub(crate) fn write_product(
    out: &mut String,
    next_id: u64,
    escaped_name: &str,
    kind: &str,
    items: &str,
    protocol: StepProtocol,
) {
    let mut emitter = StepEmitter::with_protocol(StepLengthUnit::Millimetre, protocol);
    emitter.resume("", next_id);
    let ctx = emitter.context();
    emitter.product_with_representation(ctx, escaped_name, items, kind, true);
    emitter.product_management();
    out.push_str(&emitter.data);
}

/// Emits a valid ISO-10303-21 STEP AP214 (`AUTOMOTIVE_DESIGN`) faceted B-Rep file from a `TriangleMesh`.
pub fn write_step_from_mesh(mesh: &TriangleMesh, model_name: &str) -> KernelResult<String> {
    write_step_from_mesh_with_protocol(mesh, model_name, StepProtocol::DEFAULT)
}

/// Emits a faceted B-Rep file using the requested STEP application protocol.
pub fn write_step_from_mesh_with_protocol(
    mesh: &TriangleMesh,
    model_name: &str,
    protocol: StepProtocol,
) -> KernelResult<String> {
    let name = if model_name.trim().is_empty() {
        "occt_rs_model".to_owned()
    } else {
        escape_step_string(model_name.trim())
    };
    let mut out = String::new();
    write_step_header(&mut out, &name, "occt-rs native Rust STEP export", protocol);

    let mut next_id = 1u64;
    let mut point_ids = Vec::with_capacity(mesh.positions.len());
    for p in &mesh.positions {
        let pid = next_id;
        next_id += 1;
        let _ = writeln!(
            out,
            "#{pid} = CARTESIAN_POINT('',({:.16E},{:.16E},{:.16E}));",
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

        // Readers build a face from its plane; a triangle without area has
        // none and is written bare.
        let corner = |i: u32| mesh.positions.get(i as usize).copied().unwrap_or_default();
        let along = corner(b) - corner(a);
        let frame =
            Dir3::try_from_vec(along.cross(corner(c) - corner(a))).zip(Dir3::try_from_vec(along));
        let face_id = if let Some((normal, x_dir)) = frame {
            for (offset, d) in [(0, normal.as_vec()), (1, x_dir.as_vec())] {
                let _ = writeln!(
                    out,
                    "#{} = DIRECTION('',({:.16E},{:.16E},{:.16E}));",
                    next_id + offset,
                    d.x,
                    d.y,
                    d.z
                );
            }
            let (axis, plane, face) = (next_id + 2, next_id + 3, next_id + 4);
            let _ = writeln!(
                out,
                "#{axis} = AXIS2_PLACEMENT_3D('',#{pa},#{next_id},#{});",
                next_id + 1
            );
            let _ = writeln!(out, "#{plane} = PLANE('',#{axis});");
            let _ = writeln!(
                out,
                "#{face} = FACE_SURFACE('',(#{bound_id}),#{plane},.T.);"
            );
            next_id += 5;
            face
        } else {
            let face = next_id;
            next_id += 1;
            let _ = writeln!(out, "#{face} = FACE('',(#{bound_id}));");
            face
        };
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
    write_product(
        &mut out,
        brep_id + 1,
        &name,
        "FACETED_BREP_SHAPE_REPRESENTATION",
        &format!("#{brep_id}"),
        protocol,
    );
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
    let mut file_schema = String::new();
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
            } else if s.starts_with("FILE_SCHEMA") {
                file_schema = s.to_owned();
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
            if close_paren < open_paren {
                return Err(KernelError::IoFormatError {
                    format: "STEP",
                    detail: format!("unbalanced parentheses in entity #{id}"),
                });
            }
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
        file_schema,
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
