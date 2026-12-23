//! Format detection and loading into one shape set.

use std::collections::HashMap;
use std::ops::Range;
use std::path::Path;

use occt_core::{KernelError, KernelResult};
use occt_io::{StepInfo, StepLayer};
use occt_math::Trsf;
use occt_topo::BRepStore;

use super::{Body, Format, MeshBody, Part, PartDetails, ShapeSet, brep, canonical, csg};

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

fn load_step(text: &str, set: &mut ShapeSet) -> KernelResult<()> {
    let shapes = occt_io::read_step_shapes(text, &mut set.store)?;
    set.source_units.clone_from(&shapes.length_units);
    set.warnings.extend(shapes.warnings.iter().cloned());
    set.face_colors.extend(&shapes.face_colors);
    let layers = |pick: fn(&StepLayer) -> &Vec<usize>, index: usize| -> Vec<String> {
        shapes
            .layers
            .iter()
            .filter(|(_, layer)| pick(layer).contains(&index))
            .map(|(name, _)| name.clone())
            .collect()
    };
    for (index, (&id, info)) in shapes.solids.iter().zip(&shapes.solid_info).enumerate() {
        let names = layers(|l| &l.solids, index);
        push_described(set, Body::Solid(id), info, names);
    }
    for (index, (&id, info)) in shapes.shells.iter().zip(&shapes.shell_info).enumerate() {
        let names = layers(|l| &l.shells, index);
        push_described(set, Body::Shell(id), info, names);
    }
    for (solid, info) in shapes.csg.iter().zip(&shapes.csg_info) {
        for id in csg::build(&mut set.store, &solid.recipe)? {
            // The declared values describe the file's solid, placed already.
            push_described(set, Body::Solid(id), info, Vec::new());
        }
    }
    for (mesh, info) in shapes.meshes.iter().zip(&shapes.mesh_info) {
        set.meshes.push(MeshBody {
            name: info.name.clone(),
            color: info.color,
            solid: mesh.solid,
            mesh: mesh.mesh.clone(),
        });
    }
    Ok(())
}

fn push_described(set: &mut ShapeSet, body: Body, info: &StepInfo, layers: Vec<String>) {
    let details = PartDetails {
        materials: info.materials.clone(),
        layers,
        validation: info.validation,
    };
    if details != PartDetails::default() {
        set.details.insert(set.parts.len(), details);
    }
    set.parts.push(Part {
        body,
        name: info.name.clone(),
        color: info.color,
        placement: info.placement,
    });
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
        wires: Vec::new(),
        meshes: Vec::new(),
        details: HashMap::new(),
        face_colors: HashMap::new(),
        warnings: Vec::new(),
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
        let meshes = self.meshes.len();
        let wires = self.wires.len();
        if first == 0 {
            self.format = format;
        }
        match format {
            Format::Step => load_step(text, self)?,
            Format::Iges => {
                // Coordinates are converted to millimetres by the reader.
                let shapes = occt_io::read_iges_shapes(text, &mut self.store)?;
                self.skipped += shapes.skipped.len();
                self.wires.extend(shapes.wires);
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
        if (self.parts.len(), self.meshes.len(), self.wires.len()) == (first, meshes, wires) {
            return Err(unsupported("the file holds no solid, shell, face or curve"));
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
