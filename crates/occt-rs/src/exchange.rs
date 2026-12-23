//! Native replacement for an Open CASCADE exchange worker: load STEP, IGES or
//! BREP files into one shape set, report validity and exact measures, mesh faces
//! for display, convert, sew, and combine two shape sets (cut, add, intersect,
//! section). Geometry is in millimetres. Nothing here substitutes a mesh for
//! exact geometry; unsupported input is reported as an error.

mod bbox;
mod boolean;
mod brep;
mod canonical;
mod csg;
mod facemesh;
pub mod json;
mod load;
mod measure;
mod region;
mod repair;
mod report;
mod section;
mod sew;
mod structure;
mod sweeps;
mod write;
mod write_curves;

pub use bbox::{body_bbox, set_bbox};
pub use boolean::{Combined, combine};
pub use facemesh::{DisplayMesh, FaceMesh, MAX_TRIANGLES, MAX_VERTICES, display_mesh};
pub use load::{MAX_INPUT_BYTES, detect_format, load_bytes, load_path, unsupported};
pub use repair::{Boundary, RepairReport, repair};
pub use report::{BodyReport, PropertyCheck, Report, deep_report, report};
pub use section::{Section, SectionCurve, SectionGeometry, section};
pub use sew::{SewReport, sew};
pub use structure::Source;
pub use write::{MAX_OUTPUT_BYTES, write_new_file, write_shapes};
pub use write_curves::write_step_curves;

pub(crate) use sweeps::as_spline as swept_spline;

use std::collections::HashMap;

use occt_core::TriangleMesh;
use occt_io::{StepMaterial, StepValidation};
use occt_topo::{BRepStore, ColorRgb, FaceId, ShellId, SolidId, WireId};

/// Exchange file family.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Format {
    Step,
    Iges,
    Brep,
}

impl Format {
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Step => "step",
            Self::Iges => "iges",
            Self::Brep => "brep",
        }
    }
}

/// Topology of one top-level item.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Body {
    Solid(SolidId),
    /// A surface model or sewn sheet that bounds no solid.
    Shell(ShellId),
}

/// One top-level item of a file, already placed in world coordinates.
#[derive(Debug, Clone)]
pub struct Part {
    pub body: Body,
    pub name: String,
    pub color: Option<ColorRgb>,
    /// Occurrence placement that was applied to the stored geometry.
    pub placement: occt_math::Trsf,
}

/// Everything with faces that one or more files describe.
#[derive(Debug)]
pub struct ShapeSet {
    pub store: BRepStore,
    pub parts: Vec<Part>,
    pub format: Format,
    /// Length units named by the source file; geometry is always millimetres.
    pub source_units: Vec<String>,
    /// Entities of the source that carry no faces and were left out.
    pub skipped: usize,
    /// Free curves of an IGES file. They are not parts.
    pub wires: Vec<WireId>,
    /// Tessellated geometry. It is not exact and takes no part in any operation.
    pub meshes: Vec<MeshBody>,
    /// Materials, layers and declared properties by part index.
    pub details: HashMap<usize, PartDetails>,
    pub face_colors: HashMap<FaceId, ColorRgb>,
    /// Colours of product geometry itself, without occurrence colours.
    pub definition_face_colors: HashMap<FaceId, ColorRgb>,
    /// Layers of single faces.
    pub face_layers: HashMap<FaceId, Vec<String>>,
    /// Attributes of the source that could not be read.
    pub warnings: Vec<String>,
}

/// Triangles read from a tessellated representation.
#[derive(Debug, Clone)]
pub struct MeshBody {
    pub name: String,
    pub color: Option<ColorRgb>,
    /// The source calls it a solid.
    pub solid: bool,
    pub mesh: TriangleMesh,
}

/// What a source file says about a part besides its name and colour.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct PartDetails {
    pub materials: Vec<StepMaterial>,
    pub layers: Vec<String>,
    /// Validation properties declared by the file, in millimetres.
    pub validation: Option<StepValidation>,
    /// The arrangement of a STEP part in its file.
    pub source: Option<Source>,
}

impl ShapeSet {
    #[must_use]
    pub fn solids(&self) -> Vec<SolidId> {
        self.parts
            .iter()
            .filter_map(|p| match p.body {
                Body::Solid(id) => Some(id),
                Body::Shell(_) => None,
            })
            .collect()
    }

    #[must_use]
    pub fn shells(&self) -> Vec<ShellId> {
        self.parts
            .iter()
            .filter_map(|p| match p.body {
                Body::Shell(id) => Some(id),
                Body::Solid(_) => None,
            })
            .collect()
    }
}
