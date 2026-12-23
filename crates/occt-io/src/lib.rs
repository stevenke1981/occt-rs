#![forbid(unsafe_code)]

//! Pure-Rust CAD file format readers & writers: ASCII/Binary STL (`StlAPI`),
//! Wavefront OBJ, and native STEP AP203/AP214/AP242 ISO 10303-21 (`STEPControl`).

mod cdt;
pub mod dxf;
pub mod gltf;
pub mod iges;
pub mod iges_wire;
mod imported;
pub mod obj;
pub mod occt_brep;
pub mod ply;
pub mod step;
pub mod step_asm;
pub mod step_brep;
mod step_model;
pub mod step_nurbs;
pub use step_model::{StepBody, StepModel, StepProduct, StepUse, write_step_model};
mod step_product;
pub mod step_reader;
mod step_shapes_write;
pub use step_shapes_write::{StepItem, StepPart, write_step_parts, write_step_wireframe};
mod step_trim;
mod step_units;
pub use step_units::StepLengthUnit;
pub mod stl;
pub mod svg;
mod swept;
mod trim_layout;
mod trim_mesh;
pub use trim_mesh::{
    has_imported_faces, is_imported_rim_solid, tessellate_trimmed_shell, tessellate_trimmed_solid,
};
mod trim_props;
mod trim_uv;
pub use trim_props::{BrepProperties, shell_properties, solid_centroid, solid_properties};
pub mod threemf;
pub use threemf::write_3mf;

pub use dxf::write_dxf_contours;
pub use gltf::{write_gltf, write_gltf_assembly};
pub use iges::{
    IgesCurve, IgesShapes, IgesWriteMode, read_iges_curves, read_iges_shapes, read_iges_surfaces,
    write_iges_curves, write_iges_document, write_iges_shapes, write_iges_surfaces,
    write_iges_wireframe,
};
pub use iges_wire::write_iges_solid_wireframe;
pub use obj::{read_obj, write_obj};
pub use occt_brep::{BrepImport, read_brep, read_brep_solids, write_brep, write_brep_solids};
pub use ply::{read_ply, write_ply_ascii, write_ply_binary};
pub use step::{
    StepDocument, StepEntity, StepProtocol, extract_cartesian_points, parse_step,
    write_step_from_mesh, write_step_from_mesh_with_protocol,
};
pub use step_asm::{
    write_step_assembly, write_step_assembly_in_unit, write_step_assembly_in_unit_with_protocol,
    write_step_assembly_with_attributes_in_unit,
    write_step_assembly_with_attributes_in_unit_and_protocol, write_step_assembly_with_protocol,
};
pub use step_brep::{
    read_step_faceted_mesh, write_step_solid, write_step_solid_with_protocol, write_step_solids,
    write_step_solids_in_unit, write_step_solids_in_unit_with_protocol,
    write_step_solids_with_protocol,
};
pub use step_nurbs::{
    read_step_nurbs_curves, read_step_nurbs_surfaces, write_step_nurbs_curve,
    write_step_nurbs_curve_with_protocol, write_step_nurbs_surface,
    write_step_nurbs_surface_with_protocol,
};
pub use step_reader::{
    LayerItems, StepAssemblyAttributes, StepBooleanOp, StepCsg, StepCsgSolid, StepInfo, StepLayer,
    StepMaterial, StepMesh, StepOccurrence, StepProfile, StepShapes, StepValidation,
    StepValidationCheck, read_step_assembly, read_step_assembly_with_attributes, read_step_shapes,
    read_step_solid, read_step_solids,
};
pub use step_trim::{
    SewnNurbsSolid, StepNurbsFace, sew_trimmed_nurbs_solid, write_step_trimmed_nurbs,
    write_step_trimmed_nurbs_with_protocol,
};
pub use stl::{read_stl_ascii, read_stl_binary, write_stl_ascii, write_stl_binary};
pub use svg::{SvgOptions, ViewDir, render_contours_svg, render_mesh_svg};
