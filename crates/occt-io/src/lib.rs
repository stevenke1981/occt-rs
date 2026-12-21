#![forbid(unsafe_code)]

//! Pure-Rust CAD file format readers & writers: ASCII/Binary STL (`StlAPI`),
//! Wavefront OBJ, and native STEP ISO 10303-21 (`STEPControl`).

pub mod dxf;
pub mod gltf;
pub mod iges;
pub mod iges_wire;
pub mod obj;
pub mod ply;
pub mod step;
pub mod step_asm;
pub mod step_brep;
pub mod step_nurbs;
pub mod step_reader;
mod step_trim;
mod step_units;
pub use step_units::StepLengthUnit;
pub mod stl;
pub mod svg;
pub mod threemf;
pub use threemf::write_3mf;

pub use dxf::write_dxf_contours;
pub use gltf::{write_gltf, write_gltf_assembly};
pub use iges::{
    IgesCurve, read_iges_curves, read_iges_surfaces, write_iges_curves, write_iges_document,
    write_iges_surfaces,
};
pub use iges_wire::write_iges_solid_wireframe;
pub use obj::{read_obj, write_obj};
pub use ply::{read_ply, write_ply_ascii, write_ply_binary};
pub use step::{
    StepDocument, StepEntity, extract_cartesian_points, parse_step, write_step_from_mesh,
};
pub use step_asm::{
    write_step_assembly, write_step_assembly_in_unit, write_step_assembly_with_attributes_in_unit,
};
pub use step_brep::{
    read_step_faceted_mesh, write_step_solid, write_step_solids, write_step_solids_in_unit,
};
pub use step_nurbs::{
    read_step_nurbs_curves, read_step_nurbs_surfaces, write_step_nurbs_curve,
    write_step_nurbs_surface,
};
pub use step_reader::{
    LayerItems, StepAssemblyAttributes, StepMaterial, read_step_assembly,
    read_step_assembly_with_attributes, read_step_solid, read_step_solids,
};
pub use step_trim::{
    SewnNurbsSolid, StepNurbsFace, sew_trimmed_nurbs_solid, write_step_trimmed_nurbs,
};
pub use stl::{read_stl_ascii, read_stl_binary, write_stl_ascii, write_stl_binary};
pub use svg::{SvgOptions, ViewDir, render_contours_svg, render_mesh_svg};
