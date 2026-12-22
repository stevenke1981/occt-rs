//! STEP product definitions and rigid occurrence placements for XCAF interchange.
use crate::step::{StepProtocol, escape_step_string};
use crate::step_brep::{Product, StepContext, StepEmitter, finish};
use crate::{StepAssemblyAttributes, StepLengthUnit};
use occt_core::{KernelError, KernelResult};
use occt_math::{Ax3, Tolerance};
use occt_topo::{Assembly, AssemblyNode, BRepStore, ColorRgb, SolidId};
use std::collections::HashMap;

/// Exports an AP214 assembly in millimetres, keeping part geometry local.
/// The mutable argument is retained for source compatibility. No copies are
/// added to the store. Non-rigid placements are rejected.
pub fn write_step_assembly(store: &mut BRepStore, asm: &Assembly) -> KernelResult<String> {
    write_step_assembly_with_protocol(store, asm, StepProtocol::DEFAULT)
}

/// Exports an assembly in millimetres using the requested STEP protocol.
pub fn write_step_assembly_with_protocol(
    store: &mut BRepStore,
    asm: &Assembly,
    protocol: StepProtocol,
) -> KernelResult<String> {
    write_step_assembly_in_unit_with_protocol(store, asm, StepLengthUnit::Millimetre, protocol)
}

/// Writes one hierarchy with local translations and geometry in the same unit.
/// Equal solids share one product definition; differing occurrence colors are
/// emitted as `CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM` overrides.
pub fn write_step_assembly_in_unit(
    store: &BRepStore,
    asm: &Assembly,
    unit: StepLengthUnit,
) -> KernelResult<String> {
    write_step_assembly_in_unit_with_protocol(store, asm, unit, StepProtocol::DEFAULT)
}

/// Writes one hierarchy in the requested unit and STEP protocol.
pub fn write_step_assembly_in_unit_with_protocol(
    store: &BRepStore,
    asm: &Assembly,
    unit: StepLengthUnit,
    protocol: StepProtocol,
) -> KernelResult<String> {
    write_step_assembly_with_attributes_in_unit_and_protocol(
        store,
        asm,
        &StepAssemblyAttributes::default(),
        unit,
        protocol,
    )
}

/// Writes an assembly and its face, occurrence, layer, and material attributes.
pub fn write_step_assembly_with_attributes_in_unit(
    store: &BRepStore,
    asm: &Assembly,
    attrs: &StepAssemblyAttributes,
    unit: StepLengthUnit,
) -> KernelResult<String> {
    write_step_assembly_with_attributes_in_unit_and_protocol(
        store,
        asm,
        attrs,
        unit,
        StepProtocol::DEFAULT,
    )
}

/// Writes a fully attributed assembly in the requested unit and STEP protocol.
pub fn write_step_assembly_with_attributes_in_unit_and_protocol(
    store: &BRepStore,
    asm: &Assembly,
    attrs: &StepAssemblyAttributes,
    unit: StepLengthUnit,
    protocol: StepProtocol,
) -> KernelResult<String> {
    let mut out = StepEmitter::with_protocol(unit, protocol);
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
        attrs,
        instance_index: 0,
    };
    let name = escape_step_string(if asm.name.trim().is_empty() {
        "occt_rs_assembly"
    } else {
        &asm.name
    });
    writer.group(&name, &asm.roots, None, 0)?;
    writer.emit_attributes()?;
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
                if matches!(*state, SolidColorState::Uniform(prev) if color_bits(prev) != color_bits(color))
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
    attrs: &'a StepAssemblyAttributes,
    instance_index: usize,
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
            let (product, override_style, index) = match node.solid {
                Some(solid) if node.children.is_empty() => {
                    let entry = self.part(&title, solid)?;
                    let index = self.instance_index;
                    self.instance_index += 1;
                    let ov = entry
                        .base_styled
                        .zip(color)
                        .map(|(base, c)| (entry.shape, base, c));
                    (entry.product, ov, Some(index))
                }
                Some(_) => return Err(invalid("a part cannot also contain child occurrences")),
                None => (
                    self.group(&title, &node.children, color, depth + 1)?,
                    None,
                    None,
                ),
            };
            children.push((title, product, position, override_style, index));
        }
        let parent = self.out.product(self.ctx, name, &items, false);
        for (title, child, pos, override_style, index) in children {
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
            if let Some(index) = index {
                self.emit_occurrence_faces(index, cds, link, pos)?;
            }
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

    fn emit_occurrence_faces(
        &mut self,
        index: usize,
        cds: u64,
        link: u64,
        pos: u64,
    ) -> KernelResult<()> {
        let colors: Vec<_> = self
            .attrs
            .instance_face_colors
            .iter()
            .filter_map(|(&(i, face), &c)| (i == index).then_some((face, c)))
            .collect();
        if colors.is_empty() {
            return Ok(());
        }
        let context = self.out.emit(&format!(
            "SHAPE_REPRESENTATION('',(#{pos}),#{})",
            self.ctx.context
        ));
        self.out.emit(&format!(
            "SHAPE_DEFINITION_REPRESENTATION(#{link},#{context})"
        ));
        for (face, c) in colors {
            let id = *self
                .out
                .faces
                .get(&face)
                .ok_or_else(|| invalid("instance face is not in the assembly"))?;
            let usage = self.emit_surface_style(c)?;
            let assign = self
                .out
                .emit(&format!("PRESENTATION_STYLE_ASSIGNMENT((#{usage}))"));
            let base = self.out.emit(&format!("STYLED_ITEM('',(),#{id})"));
            let ov = self.out.emit(&format!(
                "CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM('',(#{assign}),#{id},#{base},(#{cds}))"
            ));
            let scoped = self.out.emit(&format!(
                "PRESENTATION_STYLE_BY_CONTEXT((#{usage}),#{context})"
            ));
            let styled = self
                .out
                .emit(&format!("STYLED_ITEM('color',(#{scoped}),#{id})"));
            self.styled_items.extend([base, ov, styled]);
        }
        Ok(())
    }

    fn emit_attributes(&mut self) -> KernelResult<()> {
        for (&face, &color) in &self.attrs.face_colors {
            let id = *self
                .out
                .faces
                .get(&face)
                .ok_or_else(|| invalid("colored face is not in the assembly"))?;
            let usage = self.emit_surface_style(color)?;
            let assign = self
                .out
                .emit(&format!("PRESENTATION_STYLE_ASSIGNMENT((#{usage}))"));
            let styled = self.out.emit(&format!("STYLED_ITEM('',(#{assign}),#{id})"));
            self.styled_items.push(styled);
        }
        for (name, items) in &self.attrs.layers {
            let mut refs = Vec::new();
            for solid in &items.solids {
                refs.push(format!(
                    "#{}",
                    self.parts
                        .get(solid)
                        .ok_or_else(|| invalid("layer solid is not in assembly"))?
                        .shape
                ));
            }
            for face in &items.faces {
                refs.push(format!(
                    "#{}",
                    self.out
                        .faces
                        .get(face)
                        .ok_or_else(|| invalid("layer face is not in assembly"))?
                ));
            }
            if !refs.is_empty() {
                self.out.emit(&format!(
                    "PRESENTATION_LAYER_ASSIGNMENT('{}','',({}))",
                    escape_step_string(name),
                    refs.join(",")
                ));
            }
        }
        let mut all_materials = self.attrs.solid_materials.clone();
        for (&solid, details) in &self.attrs.material_details {
            let names = all_materials.entry(solid).or_default();
            for material in details {
                if !names.contains(&material.name) {
                    names.push(material.name.clone());
                }
            }
        }
        for (solid, materials) in &all_materials {
            let def = self
                .parts
                .get(solid)
                .ok_or_else(|| invalid("material solid is not in assembly"))?
                .product
                .definition;
            let details = self.attrs.material_details.get(solid);
            for name in materials {
                if let Some(material) =
                    details.and_then(|list| list.iter().find(|m| &m.name == name))
                {
                    let name = escape_step_string(&material.name);
                    let description = escape_step_string(&material.description);
                    let item = self.out.emit(&format!(
                        "DESCRIPTIVE_REPRESENTATION_ITEM('{name}','{description}')"
                    ));
                    let rep = self.out.emit(&format!(
                        "REPRESENTATION('material name',(#{item}),#{})",
                        self.ctx.context
                    ));
                    let property = self.out.emit(&format!(
                        "PROPERTY_DEFINITION('material property','material name',#{def})"
                    ));
                    self.out.emit(&format!(
                        "PROPERTY_DEFINITION_REPRESENTATION(#{property},#{rep})"
                    ));
                    if let Some(density) = material.density_g_cm3 {
                        if !density.is_finite() || density < 0. {
                            return Err(invalid("invalid material density"));
                        }
                        let mass = self
                            .out
                            .emit("(MASS_UNIT() NAMED_UNIT(*) SI_UNIT($,.GRAM.))");
                        let volume = self
                            .out
                            .emit("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.CENTI.,.METRE.))");
                        let m = self.out.emit(&format!("DERIVED_UNIT_ELEMENT(#{mass},1.)"));
                        let v = self
                            .out
                            .emit(&format!("DERIVED_UNIT_ELEMENT(#{volume},-3.)"));
                        let unit = self.out.emit(&format!("DERIVED_UNIT((#{m},#{v}))"));
                        let item = self.out.emit(&format!(
                            "MEASURE_REPRESENTATION_ITEM('density',{density:.16E},#{unit})"
                        ));
                        let rep = self.out.emit(&format!(
                            "REPRESENTATION('density',(#{item}),#{})",
                            self.ctx.context
                        ));
                        let property = self.out.emit(&format!(
                            "PROPERTY_DEFINITION('material property','density',#{def})"
                        ));
                        self.out.emit(&format!(
                            "PROPERTY_DEFINITION_REPRESENTATION(#{property},#{rep})"
                        ));
                    }
                } else {
                    self.out.emit(&format!(
                        "MATERIAL_DESIGNATION('{}',(#{def}))",
                        escape_step_string(name)
                    ));
                }
            }
        }
        Ok(())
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
