//! Format detection and loading into one shape set.

use std::ops::Range;
use std::path::Path;

use occt_core::{KernelError, KernelResult};
use occt_math::Trsf;
use occt_topo::{BRepStore, transform_solid};

use super::{Body, Format, Part, ShapeSet, brep, canonical};

/// Largest accepted input file, as in the Forma worker.
pub const MAX_INPUT_BYTES: u64 = 64 * 1024 * 1024;

/// An error for input or requests the kernel cannot handle exactly.
#[must_use]
pub fn unsupported(detail: impl Into<String>) -> KernelError {
    KernelError::UnsupportedOperation {
        detail: detail.into(),
    }
}

fn io_error(detail: impl Into<String>) -> KernelError {
    KernelError::IoFormatError {
        format: "exchange",
        detail: detail.into(),
    }
}

/// Recognises a file by its content, then by its extension.
#[must_use]
pub fn detect_format(data: &[u8], path: Option<&Path>) -> Option<Format> {
    let head = String::from_utf8_lossy(&data[..data.len().min(2048)]);
    let trimmed = head.trim_start_matches('\u{feff}').trim_start();
    if trimmed.starts_with("ISO-10303-21") {
        return Some(Format::Step);
    }
    if trimmed.starts_with("DBRep_DrawableShape") || trimmed.starts_with("CASCADE Topology") {
        return Some(Format::Brep);
    }
    let first = head.lines().next().unwrap_or("").trim_end_matches('\r');
    if first.len() == 80 && first.as_bytes()[72] == b'S' {
        return Some(Format::Iges);
    }
    match path?.extension()?.to_str()?.to_ascii_lowercase().as_str() {
        "step" | "stp" => Some(Format::Step),
        "iges" | "igs" => Some(Format::Iges),
        "brep" | "brp" => Some(Format::Brep),
        _ => None,
    }
}

fn read_limited(path: &Path, limit: u64) -> KernelResult<Vec<u8>> {
    let size = std::fs::metadata(path)
        .map_err(|e| io_error(format!("{}: {e}", path.display())))?
        .len();
    if size == 0 || size > limit {
        return Err(io_error(format!(
            "{}: the file is empty or larger than {} MiB",
            path.display(),
            limit >> 20
        )));
    }
    std::fs::read(path).map_err(|e| io_error(format!("{}: {e}", path.display())))
}

/// Reads a file of at most `limit` bytes.
pub fn load_path(path: &Path, limit: u64) -> KernelResult<ShapeSet> {
    load_bytes(&read_limited(path, limit)?, Some(path))
}

/// Length units named by STEP unit entities.
fn step_units(text: &str) -> Vec<String> {
    let compact: String = text.chars().filter(|c| !c.is_whitespace()).collect();
    let upper = compact.to_ascii_uppercase();
    let mut out: Vec<String> = Vec::new();
    let mut add = |name: &str| {
        if !out.iter().any(|n| n == name) {
            out.push(name.to_owned());
        }
    };
    for (needle, name) in [
        ("SI_UNIT(.MILLI.,.METRE.)", "mm"),
        ("SI_UNIT(.CENTI.,.METRE.)", "cm"),
        ("CONVERSION_BASED_UNIT('INCH'", "inch"),
        ("CONVERSION_BASED_UNIT('FOOT'", "foot"),
    ] {
        if upper.contains(needle) {
            add(name);
        }
    }
    // A bare metre also appears as the base of converted units.
    if upper.contains("SI_UNIT($,.METRE.)") && out.is_empty() {
        out.push("m".to_owned());
    }
    out
}

/// Names of products, used to label parts of a file without a product tree.
fn step_names(doc: &occt_io::StepDocument, kind: &str) -> Vec<String> {
    doc.entities
        .iter()
        .filter(|e| e.entity_type == kind)
        .map(|e| {
            let text = e.params.trim_start();
            text.strip_prefix('\'')
                .and_then(|rest| rest.split_once('\''))
                .map_or_else(String::new, |(name, _)| name.to_owned())
        })
        .collect()
}

fn load_step(text: &str, set: &mut ShapeSet) -> KernelResult<()> {
    set.source_units = step_units(text);
    let doc = occt_io::parse_step(text)?;
    let surface_models = doc
        .entities
        .iter()
        .any(|e| e.entity_type == "SHELL_BASED_SURFACE_MODEL");
    if doc.is_assembly() && !surface_models {
        let assembly = doc.load_assembly(&mut set.store)?;
        for instance in assembly.flatten() {
            let placed = if instance.world_transform == Trsf::IDENTITY {
                instance.solid
            } else {
                transform_solid(&mut set.store, instance.solid, &instance.world_transform)?
            };
            set.parts.push(Part {
                body: Body::Solid(placed),
                name: instance.name,
                color: instance.color,
                placement: instance.world_transform,
            });
        }
        if set.parts.is_empty() {
            return Err(unsupported("the STEP assembly holds no B-Rep solid"));
        }
        return Ok(());
    }
    let shapes = occt_io::read_step_shapes(text, &mut set.store)?;
    let mut names = step_names(&doc, "MANIFOLD_SOLID_BREP");
    if names.len() != shapes.solids.len() || names.iter().all(String::is_empty) {
        names = step_names(&doc, "PRODUCT");
    }
    let count = shapes.solids.len();
    for (index, id) in shapes.solids.into_iter().enumerate() {
        let name = if names.len() == count {
            names[index].clone()
        } else {
            names.first().cloned().unwrap_or_default()
        };
        push(set, Body::Solid(id), name);
    }
    for id in shapes.shells {
        push(set, Body::Shell(id), String::new());
    }
    Ok(())
}

fn push(set: &mut ShapeSet, body: Body, name: String) {
    set.parts.push(Part {
        body,
        name,
        color: None,
        placement: Trsf::IDENTITY,
    });
}

/// Loads `data`; `path` only helps to recognise the format.
pub fn load_bytes(data: &[u8], path: Option<&Path>) -> KernelResult<ShapeSet> {
    let mut set = ShapeSet {
        store: BRepStore::new(),
        parts: Vec::new(),
        format: Format::Step,
        source_units: Vec::new(),
        skipped: 0,
    };
    set.append_bytes(data, path)?;
    Ok(set)
}

impl ShapeSet {
    /// Loads another file into the same store, so that its parts can be
    /// combined with those already present. Returns the new part indices.
    pub fn append_bytes(&mut self, data: &[u8], path: Option<&Path>) -> KernelResult<Range<usize>> {
        let format = detect_format(data, path)
            .ok_or_else(|| unsupported("not a STEP, IGES or BREP file"))?;
        let text = std::str::from_utf8(data)
            .map_err(|_| io_error("the file is not ASCII or UTF-8 text"))?;
        let first = self.parts.len();
        if first == 0 {
            self.format = format;
        }
        match format {
            Format::Step => load_step(text, self)?,
            Format::Iges => {
                // Coordinates are converted to millimetres by the reader.
                let shapes = occt_io::read_iges_shapes(text, &mut self.store)?;
                self.skipped += shapes.skipped.len();
                for id in shapes.solids {
                    push(self, Body::Solid(id), String::new());
                }
                for id in shapes.shells {
                    push(self, Body::Shell(id), String::new());
                }
            }
            Format::Brep => {
                let shapes = brep::read(text, &mut self.store)?;
                self.skipped += shapes.skipped;
                for id in shapes.solids {
                    push(self, Body::Solid(id), String::new());
                }
                for id in shapes.shells {
                    push(self, Body::Shell(id), String::new());
                }
            }
        }
        if self.parts.len() == first {
            return Err(unsupported("the file holds no solid, shell or face"));
        }
        for part in &mut self.parts[first..] {
            if let Body::Solid(id) = part.body {
                part.body = Body::Solid(canonical::close_sphere(&mut self.store, id)?);
            }
        }
        Ok(first..self.parts.len())
    }

    /// As [`ShapeSet::append_bytes`] for a file of at most `limit` bytes.
    pub fn append_path(&mut self, path: &Path, limit: u64) -> KernelResult<Range<usize>> {
        let data = read_limited(path, limit)?;
        self.append_bytes(&data, Some(path))
    }
}
