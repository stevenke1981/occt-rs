//! Multi-part STEP AP214 assembly writer reusing `StepEmitter` with `PRODUCT` metadata,
//! `NEXT_ASSEMBLY_USAGE_OCCURRENCE` hierarchy links, and `COLOUR_RGB` annotations.

use std::fmt::Write as _;

use occt_core::{KernelError, KernelResult};
use occt_topo::{Assembly, BRepStore};

use crate::step::escape_step_string;
use crate::step_brep::StepEmitter;

/// Exports an [`Assembly`] as a multi-solid ISO 10303-21 STEP AP214 document with part names,
/// hierarchical `NEXT_ASSEMBLY_USAGE_OCCURRENCE` links, and optional `COLOUR_RGB` styling.
pub fn write_step_assembly(store: &mut BRepStore, asm: &Assembly) -> KernelResult<String> {
    let (_, placed) = asm.build_compound(store)?;
    if placed.is_empty() {
        return Err(KernelError::InvalidParameter {
            context: "write_step_assembly",
            detail: "assembly contains no solid parts".to_owned(),
        });
    }
    let asm_name = escape_step_string(if asm.name.trim().is_empty() {
        "occt_rs_assembly"
    } else {
        asm.name.trim()
    });
    let mut emitter = StepEmitter::new();
    let root_prod = emitter.emit(&format!("PRODUCT('{asm_name}','{asm_name}','',())"));
    let root_pdf = emitter.emit(&format!("PRODUCT_DEFINITION_FORMATION('','',#{root_prod})"));
    let root_pd = emitter.emit(&format!("PRODUCT_DEFINITION('design','',#{root_pdf},$)"));

    for (idx, inst) in placed.iter().enumerate() {
        let pname = escape_step_string(&inst.name);
        let solid_ent = emitter.emit_solid(store, inst.solid, &pname)?;
        let prod = emitter.emit(&format!("PRODUCT('{pname}','{pname}','',())"));
        let pdf = emitter.emit(&format!("PRODUCT_DEFINITION_FORMATION('','',#{prod})"));
        let pd = emitter.emit(&format!("PRODUCT_DEFINITION('design','',#{pdf},$)"));
        let _ = emitter.emit(&format!(
            "NEXT_ASSEMBLY_USAGE_OCCURRENCE('occ_{idx}','{pname}','',#{root_pd},#{pd},$)"
        ));
        if let Some(c) = inst.color {
            let rgb = emitter.emit(&format!(
                "COLOUR_RGB('{pname}',{:.4},{:.4},{:.4})",
                c.r, c.g, c.b
            ));
            let fill = emitter.emit(&format!("FILL_AREA_STYLE_COLOUR('',#{rgb})"));
            let _ = emitter.emit(&format!("STYLED_ITEM('',(#{fill}),#{solid_ent})"));
        }
    }

    let mut out = String::new();
    let _ = writeln!(out, "ISO-10303-21;");
    let _ = writeln!(out, "HEADER;");
    let _ = writeln!(
        out,
        "FILE_DESCRIPTION(('occt-rs multi-part STEP AP214 assembly'),'2;1');"
    );
    let _ = writeln!(
        out,
        "FILE_NAME('{asm_name}.stp','2026-12-19T00:00:00',('occt-rs'),('occt-rs'),'occt-rs 0.1','occt-rs','');"
    );
    let _ = writeln!(out, "FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));");
    let _ = writeln!(out, "ENDSEC;");
    let _ = writeln!(out, "DATA;");
    out.push_str(&emitter.data);
    let _ = writeln!(out, "ENDSEC;");
    let _ = writeln!(out, "END-ISO-10303-21;");
    Ok(out)
}
