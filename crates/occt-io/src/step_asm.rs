//! AP214 product definitions and rigid occurrence placements for XCAF interchange.
use crate::StepLengthUnit;
use crate::step::escape_step_string;
use crate::step_brep::{Product, StepContext, StepEmitter, finish};
use occt_core::{KernelError, KernelResult};
use occt_math::{Ax3, Tolerance};
use occt_topo::{Assembly, AssemblyNode, BRepStore, ColorRgb, SolidId};
use std::collections::HashMap;

/// Exports an AP214 assembly in millimetres, keeping part geometry local.
/// The mutable argument is retained for source compatibility. No copies are
/// added to the store. Non-rigid placements are rejected.
pub fn write_step_assembly(store: &mut BRepStore, asm: &Assembly) -> KernelResult<String> {
    write_step_assembly_in_unit(store, asm, StepLengthUnit::Millimetre)
}

/// Writes one hierarchy with local translations and geometry in the same unit.
/// Equal solids with equal effective RGB share one product definition.
pub fn write_step_assembly_in_unit(
    store: &BRepStore,
    asm: &Assembly,
    unit: StepLengthUnit,
) -> KernelResult<String> {
    let mut out = StepEmitter::new(unit);
    let ctx = out.context();
    let origin = out.axis2_placement(Ax3::STANDARD);
    let mut writer = Writer {
        store,
        out,
        ctx,
        origin,
        parts: HashMap::new(),
    };
    let name = escape_step_string(if asm.name.trim().is_empty() {
        "occt_rs_assembly"
    } else {
        &asm.name
    });
    writer.group(&name, &asm.roots, None, 0)?;
    Ok(finish(writer.out, &name))
}

type PartKey = (SolidId, Option<[u32; 3]>);
struct Writer<'a> {
    store: &'a BRepStore,
    out: StepEmitter,
    ctx: StepContext,
    origin: u64,
    parts: HashMap<PartKey, Product>,
}

fn invalid(detail: &str) -> KernelError {
    KernelError::InvalidParameter {
        context: "write_step_assembly",
        detail: detail.into(),
    }
}

impl Writer<'_> {
    fn group(
        &mut self,
        name: &str,
        nodes: &[AssemblyNode],
        inherited: Option<ColorRgb>,
        depth: usize,
    ) -> KernelResult<Product> {
        if nodes.is_empty() || depth >= 128 {
            return Err(invalid("empty or excessively nested assembly group"));
        }
        let mut items = format!("#{}", self.origin);
        let mut children = Vec::with_capacity(nodes.len());
        for node in nodes {
            let local = node.local_transform;
            let tol = Tolerance::STANDARD;
            if !local.is_finite() || !local.is_rigid(tol) {
                return Err(invalid(
                    "assembly placement must be a proper rigid transform",
                ));
            }
            let frame = local
                .try_apply_ax3_proper(Ax3::STANDARD, tol)
                .ok_or_else(|| invalid("invalid placement frame"))?;
            let position = self.out.axis2_placement(frame);
            items.push_str(&format!(",#{position}"));
            let title = escape_step_string(&node.name);
            let color = node.color.or(inherited);
            let product = match node.solid {
                Some(solid) if node.children.is_empty() => self.part(&title, solid, color)?,
                Some(_) => return Err(invalid("a part cannot also contain child occurrences")),
                None => self.group(&title, &node.children, color, depth + 1)?,
            };
            children.push((title, product, position));
        }
        let parent = self.out.product(self.ctx, name, &items, false);
        for (title, child, pos) in children {
            let usage = self.out.emit(&format!(
                "NEXT_ASSEMBLY_USAGE_OCCURRENCE('occ_{pos}','{title}','',#{},#{},$)",
                parent.definition, child.definition
            ));
            let link = self.out.emit(&format!(
                "PRODUCT_DEFINITION_SHAPE('Placement','',#{usage})"
            ));
            let tr = self.out.emit(&format!(
                "ITEM_DEFINED_TRANSFORMATION('','',#{},#{pos})",
                self.origin
            ));
            let relation=self.out.emit(&format!("(REPRESENTATION_RELATIONSHIP('','',#{},#{}) REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#{tr}) SHAPE_REPRESENTATION_RELATIONSHIP())",child.rep,parent.rep));
            self.out.emit(&format!(
                "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{relation},#{link})"
            ));
        }
        Ok(parent)
    }

    fn part(
        &mut self,
        name: &str,
        solid: SolidId,
        color: Option<ColorRgb>,
    ) -> KernelResult<Product> {
        let key = (solid, color.map(|c| [c.r, c.g, c.b].map(f32::to_bits)));
        if let Some(&part) = self.parts.get(&key) {
            return Ok(part);
        }
        let shape = self.out.emit_solid(self.store, solid, name)?;
        let part = self
            .out
            .product(self.ctx, name, &format!("#{},#{shape}", self.origin), true);
        if let Some(c) = color {
            if ![c.r, c.g, c.b].iter().all(|v| (0.0..=1.0).contains(v)) {
                return Err(invalid("RGB channels must be in [0,1]"));
            }
            let rgb = self
                .out
                .emit(&format!("COLOUR_RGB('',{:.9},{:.9},{:.9})", c.r, c.g, c.b));
            let fill = self.out.emit(&format!("FILL_AREA_STYLE_COLOUR('',#{rgb})"));
            let style = self.out.emit(&format!("FILL_AREA_STYLE('',(#{fill}))"));
            let area = self.out.emit(&format!("SURFACE_STYLE_FILL_AREA(#{style})"));
            let side = self.out.emit(&format!("SURFACE_SIDE_STYLE('',(#{area}))"));
            let usage = self
                .out
                .emit(&format!("SURFACE_STYLE_USAGE(.BOTH.,#{side})"));
            let assign = self
                .out
                .emit(&format!("PRESENTATION_STYLE_ASSIGNMENT((#{usage}))"));
            let styled = self
                .out
                .emit(&format!("STYLED_ITEM('',(#{assign}),#{shape})"));
            self.out.emit(&format!(
                "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',(#{styled}),#{})",
                self.ctx.context
            ));
        }
        self.parts.insert(key, part);
        Ok(part)
    }
}
