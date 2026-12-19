#![forbid(unsafe_code)]

//! Pure-Rust B-Rep topology data structures, generational arena storage, and
//! Euler/manifold validation replacing Open CASCADE `TKBRep` and `BRepCheck_*`.

pub mod store;
pub mod types;
pub mod validate;

pub use store::BRepStore;
pub use types::{
    Compound, CompoundId, Edge, EdgeId, Face, FaceId, GeometryTag, Orientation, Oriented, Shell,
    ShellId, Solid, SolidId, Vertex, VertexId, Wire, WireId,
};
pub use validate::{TopologyReport, validate_solid};
