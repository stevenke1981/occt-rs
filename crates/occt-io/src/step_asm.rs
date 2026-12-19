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
/// Equal solids share one product definition; differing occurrence colors are
/// emitted as `CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM` overrides.
pub fn write_step_assembly_in_unit(
    store: &BRepStore,
    asm: &Assembly,
    unit: StepLengthUnit,
) -> KernelResult<String> {
    let mut out = StepEmitter::new(unit);
    let ctx = out.context();
    let origin = out.axis2_placement(Ax3::STANDARD);
    let mut color_states = HashMap::new();
    for node in &asm.roots {
        collect_solid_colors(node, None, &mut color_states);
    }
    let mut writer = Writer {
        store,
        out,
        ctx,
        origin,
        color_states,
        parts: HashMap::new(),
        styled_items: Vec::new(),
    };
    let name = escape_step_string(if asm.name.trim().is_empty() {
        "occt_rs_assembly"
    } else {
        &asm.name
    });
    writer.group(&name, &asm.roots, None, 0)?;
    if !writer.styled_items.is_empty() {
        let refs: Vec<String> = writer
            .styled_items
            .iter()
            .map(|id| format!("#{id}"))
            .collect();
        writer.out.emit(&format!(
            "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',({}),#{})",
            refs.join(","),
            writer.ctx.context
        ));
    }
    Ok(finish(writer.out, &name))
}

#[derive(Clone, Copy)]
enum SolidColorState {
    Uniform(Option<ColorRgb>),
    Mixed,
}

fn color_bits(color: Option<ColorRgb>) -> Option<[u32; 3]> {
    color.map(|c| [c.r, c.g, c.b].map(f32::to_bits))
}

fn collect_solid_colors(
    node: &AssemblyNode,
    inherited: Option<ColorRgb>,
    states: &mut HashMap<SolidId, SolidColorState>,
) {
    let color = node.color.or(inherited);
    if let Some(solid) = node.solid {
        states
            .entry(solid)
            .and_modify(|state| {
                if let SolidColorState::Uniform(prev) = *state
                    && color_bits(prev) != color_bits(color)
                {
                    *state = SolidColorState::Mixed;
                }
            })
            .or_insert(SolidColorState::Uniform(color));
    }
    for child in &node.children {
        collect_solid_colors(child, color, states);
    }
}

#[derive(Clone, Copy)]
struct PartEntry {
    product: Product,
    shape: u64,
    base_styled: Option<u64>,
}

struct Writer<'a> {
    store: &'a BRepStore,
    out: StepEmitter,
    ctx: StepContext,
    origin: u64,
    color_states: HashMap<SolidId, SolidColorState>,
    parts: HashMap<SolidId, PartEntry>,
    styled_items: Vec<u64>,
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
            let (product, override_style) = match node.solid {
                Some(solid) if node.children.is_empty() => {
                    let entry = self.part(&title, solid)?;
                    let ov = entry
                        .base_styled
                        .zip(color)
                        .map(|(base, c)| (entry.shape, base, c));
                    (entry.product, ov)
                }
                Some(_) => return Err(invalid("a part cannot also contain child occurrences")),
                None => (self.group(&title, &node.children, color, depth + 1)?, None),
            };
            children.push((title, product, position, override_style));
        }
        let parent = self.out.product(self.ctx, name, &items, false);
        for (title, child, pos, override_style) in children {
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
            let cds = self.out.emit(&format!(
                "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{relation},#{link})"
            ));
            if let Some((shape, base, c)) = override_style {
                let usage = self.emit_surface_style(c)?;
                let assign = self
                    .out
                    .emit(&format!("PRESENTATION_STYLE_ASSIGNMENT((#{usage}))"));
                let ov = self.out.emit(&format!(
                    "CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM('',(#{assign}),#{shape},#{base},(#{cds}))"
                ));
                self.styled_items.push(ov);

                // STEPCAFControl resolves occurrence colours through a presentation
                // context attached to the placement's product definition shape.
                let context = self.out.emit(&format!(
                    "SHAPE_REPRESENTATION('',(#{pos}),#{})",
                    self.ctx.context
                ));
                self.out.emit(&format!(
                    "SHAPE_DEFINITION_REPRESENTATION(#{link},#{context})"
                ));
                let scoped = self.out.emit(&format!(
                    "PRESENTATION_STYLE_BY_CONTEXT((#{usage}),#{context})"
                ));
                let styled = self
                    .out
                    .emit(&format!("STYLED_ITEM('color',(#{scoped}),#{shape})"));
                self.styled_items.push(styled);
            }
        }
        Ok(parent)
    }

    fn emit_surface_style(&mut self, c: ColorRgb) -> KernelResult<u64> {
        if ![c.r, c.g, c.b]
            .iter()
            .all(|v| v.is_finite() && (0.0..=1.0).contains(v))
        {
            return Err(invalid("RGB channels must be in [0,1]"));
        }
        // ColorRgb stores linear light. STEPCAF exchanges COLOUR_RGB in sRGB.
        let [r, g, b] = [c.r, c.g, c.b].map(|value| {
            let v = f64::from(value);
            if v <= 0.0031308 {
                12.92 * v
            } else {
                1.055 * v.powf(1. / 2.4) - 0.055
            }
        });
        let rgb = self
            .out
            .emit(&format!("COLOUR_RGB('',{r:.16E},{g:.16E},{b:.16E})"));
        let fill = self.out.emit(&format!("FILL_AREA_STYLE_COLOUR('',#{rgb})"));
        let style = self.out.emit(&format!("FILL_AREA_STYLE('',(#{fill}))"));
        let area = self.out.emit(&format!("SURFACE_STYLE_FILL_AREA(#{style})"));
        let side = self.out.emit(&format!("SURFACE_SIDE_STYLE('',(#{area}))"));
        Ok(self
            .out
            .emit(&format!("SURFACE_STYLE_USAGE(.BOTH.,#{side})")))
    }

    fn part(&mut self, name: &str, solid: SolidId) -> KernelResult<PartEntry> {
        if let Some(&entry) = self.parts.get(&solid) {
            return Ok(entry);
        }
        let shape = self.out.emit_solid(self.store, solid, name)?;
        let product = self
            .out
            .product(self.ctx, name, &format!("#{},#{shape}", self.origin), true);
        let state = self
            .color_states
            .get(&solid)
            .copied()
            .unwrap_or(SolidColorState::Uniform(None));
        let base_styled = match state {
            SolidColorState::Uniform(Some(c)) => {
                let usage = self.emit_surface_style(c)?;
                let assign = self
                    .out
                    .emit(&format!("PRESENTATION_STYLE_ASSIGNMENT((#{usage}))"));
                let styled = self
                    .out
                    .emit(&format!("STYLED_ITEM('',(#{assign}),#{shape})"));
                self.styled_items.push(styled);
                None
            }
            SolidColorState::Uniform(None) => None,
            SolidColorState::Mixed => {
                let base = self.out.emit(&format!("STYLED_ITEM('',(),#{shape})"));
                self.styled_items.push(base);
                Some(base)
            }
        };
        let entry = PartEntry {
            product,
            shape,
            base_styled,
        };
        self.parts.insert(solid, entry);
        Ok(entry)
    }
}
