//! STEP output of a product structure with the attributes the reader returns:
//! names, colours of bodies, faces and occurrences, layers, materials and
//! AP242 validation properties.

use std::collections::{BTreeMap, HashMap};

use occt_core::{KernelError, KernelResult};
use occt_math::{Ax3, Tolerance, Trsf};
use occt_topo::{BRepStore, ColorRgb, FaceId, Oriented, Shell, WireId};

use crate::step::{StepProtocol, escape_step_string};
use crate::step_brep::{Product, StepContext, StepEmitter, finish};
use crate::{StepItem, StepLengthUnit, StepMaterial, StepValidation};

/// One solid, shell or face of a product, in the product's coordinates.
#[derive(Debug, Clone)]
pub struct StepBody {
    pub item: StepItem,
    /// The product name is used where this is empty.
    pub name: String,
    pub color: Option<ColorRgb>,
    pub layers: Vec<String>,
    /// Declared values in the product's coordinates, millimetres.
    pub validation: Option<StepValidation>,
}

/// One occurrence of a product inside an assembly product.
#[derive(Debug, Clone)]
pub struct StepUse {
    pub name: String,
    /// Index into [`StepModel::products`].
    pub product: usize,
    /// A rigid placement in the parent.
    pub placement: Trsf,
    /// Colours this occurrence gives bodies at any depth below it.
    pub colors: Vec<(StepItem, ColorRgb)>,
    /// Colours this occurrence gives faces of the used product.
    pub face_colors: Vec<(FaceId, ColorRgb)>,
}

#[derive(Debug, Clone, Default)]
pub struct StepProduct {
    pub name: String,
    pub materials: Vec<StepMaterial>,
    pub bodies: Vec<StepBody>,
    pub uses: Vec<StepUse>,
}

/// Products and the attributes of their faces.
#[derive(Debug, Clone, Default)]
pub struct StepModel {
    pub products: Vec<StepProduct>,
    /// Products written without a parent, in file order.
    pub roots: Vec<usize>,
    pub face_colors: HashMap<FaceId, ColorRgb>,
    pub face_layers: BTreeMap<String, Vec<FaceId>>,
    /// Free wires, written together as one `EDGE_BASED_WIREFRAME_MODEL`.
    pub wires: Vec<WireId>,
}

fn invalid(detail: impl Into<String>) -> KernelError {
    KernelError::InvalidParameter {
        context: "write_step_model",
        detail: detail.into(),
    }
}

/// Products after all the products they use.
fn order(model: &StepModel) -> KernelResult<Vec<usize>> {
    fn visit(
        model: &StepModel,
        index: usize,
        state: &mut [u8],
        out: &mut Vec<usize>,
        depth: usize,
    ) -> KernelResult<()> {
        let product = model
            .products
            .get(index)
            .ok_or_else(|| invalid("a product index is out of range"))?;
        match state[index] {
            2 => return Ok(()),
            1 => return Err(invalid("the product structure is cyclic")),
            _ => {}
        }
        if depth >= 128 || (product.bodies.is_empty() && product.uses.is_empty()) {
            return Err(invalid("an empty or excessively nested product"));
        }
        state[index] = 1;
        for child in &product.uses {
            visit(model, child.product, state, out, depth + 1)?;
        }
        state[index] = 2;
        out.push(index);
        Ok(())
    }
    let mut state = vec![0; model.products.len()];
    let mut out = Vec::new();
    for &root in &model.roots {
        visit(model, root, &mut state, &mut out, 0)?;
    }
    if out.is_empty() && model.wires.is_empty() {
        return Err(invalid("at least one product is required"));
    }
    Ok(out)
}

struct Writer<'a> {
    store: &'a BRepStore,
    model: &'a StepModel,
    out: StepEmitter,
    ctx: StepContext,
    origin: u64,
    products: HashMap<usize, Product>,
    /// Geometry entity of each written body.
    items: Vec<(StepItem, u64)>,
    /// Presentation style of each colour.
    styles: HashMap<[u32; 3], u64>,
    /// The styled item of a geometry or face entity, which overrides refer to.
    styled: HashMap<u64, u64>,
    presented: Vec<u64>,
    layers: BTreeMap<String, Vec<u64>>,
    /// Millimetre unit of validation properties, made once.
    millimetre: Option<u64>,
}

impl Writer<'_> {
    fn entity(&self, item: StepItem) -> Option<u64> {
        self.items.iter().find(|(i, _)| *i == item).map(|&(_, e)| e)
    }

    fn usage(&mut self, color: ColorRgb) -> KernelResult<u64> {
        let key = [color.r, color.g, color.b].map(f32::to_bits);
        if let Some(&id) = self.styles.get(&key) {
            return Ok(id);
        }
        let id = self.out.surface_style(color)?;
        self.styles.insert(key, id);
        Ok(id)
    }

    /// The styled item of `target`, with its own colour if it has one.
    fn base_style(&mut self, target: u64, color: Option<ColorRgb>) -> KernelResult<u64> {
        if let Some(&id) = self.styled.get(&target) {
            return Ok(id);
        }
        let assign = match color {
            Some(color) => {
                let usage = self.usage(color)?;
                let assign = format!("PRESENTATION_STYLE_ASSIGNMENT((#{usage}))");
                format!("#{}", self.out.emit(&assign))
            }
            None => String::new(),
        };
        let id = self
            .out
            .emit(&format!("STYLED_ITEM('color',({assign}),#{target})"));
        self.styled.insert(target, id);
        self.presented.push(id);
        Ok(id)
    }

    /// Geometry, styles and layer membership of one body.
    fn body(&mut self, body: &StepBody, title: &str) -> KernelResult<(u64, bool)> {
        let (entity, surface) = match body.item {
            StepItem::Solid(id) => (self.out.emit_solid(self.store, id, title)?, false),
            StepItem::Shell(id) => {
                let shell = self.out.shell(self.store, self.store.shell(id)?, false)?;
                (self.surface_model(title, shell), true)
            }
            StepItem::Face(id) => {
                let single = Shell::new(vec![Oriented::forward(id)], false);
                let shell = self.out.shell(self.store, &single, false)?;
                (self.surface_model(title, shell), true)
            }
        };
        self.items.push((body.item, entity));
        if let Some(color) = body.color {
            self.base_style(entity, Some(color))?;
        }
        for layer in &body.layers {
            self.layers.entry(layer.clone()).or_default().push(entity);
        }
        for face in self.faces_of(body.item)? {
            let Some(&color) = self.model.face_colors.get(&face) else {
                continue;
            };
            let id = self.face_entity(face)?;
            self.base_style(id, Some(color))?;
        }
        Ok((entity, surface))
    }

    fn surface_model(&mut self, name: &str, shell: u64) -> u64 {
        self.out
            .emit(&format!("SHELL_BASED_SURFACE_MODEL('{name}',(#{shell}))"))
    }

    fn faces_of(&self, item: StepItem) -> KernelResult<Vec<FaceId>> {
        Ok(match item {
            StepItem::Solid(id) => self.store.solid_faces(id)?.iter().map(|f| f.id).collect(),
            StepItem::Shell(id) => self.store.shell(id)?.faces.iter().map(|f| f.id).collect(),
            StepItem::Face(id) => vec![id],
        })
    }

    fn face_entity(&self, face: FaceId) -> KernelResult<u64> {
        self.out
            .faces
            .get(&face)
            .copied()
            .ok_or_else(|| invalid("a styled face belongs to no body"))
    }

    fn product(&mut self, index: usize) -> KernelResult<()> {
        let product = &self.model.products[index];
        let name = if product.name.trim().is_empty() {
            "shape".to_owned()
        } else {
            escape_step_string(&product.name)
        };
        let mut items = vec![format!("#{}", self.origin)];
        let (mut solids, mut surfaces) = (0, 0);
        let mut written = Vec::with_capacity(product.bodies.len());
        for body in &product.bodies {
            let title = if body.name.is_empty() {
                name.clone()
            } else {
                escape_step_string(&body.name)
            };
            let (entity, surface) = self.body(body, &title)?;
            items.push(format!("#{entity}"));
            written.push(entity);
            if surface {
                surfaces += 1;
            } else {
                solids += 1;
            }
        }
        let mut positions = Vec::with_capacity(product.uses.len());
        for child in &product.uses {
            let tolerance = Tolerance::STANDARD;
            if !child.placement.is_finite() || !child.placement.is_rigid(tolerance) {
                return Err(invalid("a placement must be a proper rigid transform"));
            }
            let frame = child
                .placement
                .try_apply_ax3_proper(Ax3::STANDARD, tolerance)
                .ok_or_else(|| invalid("invalid placement frame"))?;
            let position = self.out.axis2_placement(frame);
            items.push(format!("#{position}"));
            positions.push(position);
        }
        let kind = match (solids, surfaces, product.uses.is_empty()) {
            (_, 0, true) => "ADVANCED_BREP_SHAPE_REPRESENTATION",
            (0, _, true) => "MANIFOLD_SURFACE_SHAPE_REPRESENTATION",
            _ => "SHAPE_REPRESENTATION",
        };
        let entry = self.out.product_with_representation(
            self.ctx,
            &name,
            &items.join(","),
            kind,
            product.uses.is_empty(),
        );
        self.products.insert(index, entry);
        if !product.materials.is_empty() {
            for material in &product.materials {
                self.material(entry.definition, material)?;
            }
        }
        for (body, entity) in product.bodies.iter().zip(written) {
            if let Some(values) = body.validation {
                self.validation(entry, entity, values)?;
            }
        }
        for (child, position) in product.uses.iter().zip(positions) {
            self.occurrence(entry, child, position)?;
        }
        Ok(())
    }

    fn occurrence(&mut self, parent: Product, used: &StepUse, position: u64) -> KernelResult<()> {
        let child = *self
            .products
            .get(&used.product)
            .ok_or_else(|| invalid("a used product was not written"))?;
        let title = escape_step_string(&used.name);
        let usage = self.out.emit(&format!(
            "NEXT_ASSEMBLY_USAGE_OCCURRENCE('occ_{position}','{title}','',#{},#{},$)",
            parent.definition, child.definition
        ));
        self.out.assembly_usage(usage);
        let link = self.out.emit(&format!(
            "PRODUCT_DEFINITION_SHAPE('Placement','',#{usage})"
        ));
        let transform = self.out.emit(&format!(
            "ITEM_DEFINED_TRANSFORMATION('','',#{},#{position})",
            self.origin
        ));
        let relation = self.out.emit(&format!(
            "(REPRESENTATION_RELATIONSHIP('','',#{},#{}) REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#{transform}) SHAPE_REPRESENTATION_RELATIONSHIP())",
            child.rep, parent.rep
        ));
        let cds = self.out.emit(&format!(
            "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{relation},#{link})"
        ));
        if used.colors.is_empty() && used.face_colors.is_empty() {
            return Ok(());
        }
        // Open CASCADE finds occurrence colours through a representation
        // attached to the placement's product definition shape.
        let context = self.out.emit(&format!(
            "SHAPE_REPRESENTATION('',(#{position}),#{})",
            self.ctx.context
        ));
        self.out.emit(&format!(
            "SHAPE_DEFINITION_REPRESENTATION(#{link},#{context})"
        ));
        let mut targets = Vec::new();
        for &(item, color) in &used.colors {
            let entity = self
                .entity(item)
                .ok_or_else(|| invalid("an occurrence colours a body that is not below it"))?;
            targets.push((entity, color));
        }
        for &(face, color) in &used.face_colors {
            targets.push((self.face_entity(face)?, color));
        }
        for (target, color) in targets {
            let base = self.base_style(target, None)?;
            let style = self.usage(color)?;
            let assign = self
                .out
                .emit(&format!("PRESENTATION_STYLE_ASSIGNMENT((#{style}))"));
            let over = self.out.emit(&format!(
                "CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM('',(#{assign}),#{target},#{base},(#{cds}))"
            ));
            let scoped = self.out.emit(&format!(
                "PRESENTATION_STYLE_BY_CONTEXT((#{style}),#{context})"
            ));
            let styled = self
                .out
                .emit(&format!("STYLED_ITEM('color',(#{scoped}),#{target})"));
            self.presented.extend([over, styled]);
        }
        Ok(())
    }

    fn material(&mut self, definition: u64, material: &StepMaterial) -> KernelResult<()> {
        let name = escape_step_string(&material.name);
        let description = escape_step_string(&material.description);
        let item = self.out.emit(&format!(
            "DESCRIPTIVE_REPRESENTATION_ITEM('{name}','{description}')"
        ));
        self.property(definition, "material property", "material name", item);
        let Some(density) = material.density_g_cm3 else {
            return Ok(());
        };
        if !density.is_finite() || density < 0.0 {
            return Err(invalid("invalid material density"));
        }
        let mass = self
            .out
            .emit("(MASS_UNIT() NAMED_UNIT(*) SI_UNIT($,.GRAM.))");
        let length = self
            .out
            .emit("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.CENTI.,.METRE.))");
        let mass = self.out.emit(&format!("DERIVED_UNIT_ELEMENT(#{mass},1.)"));
        let volume = self
            .out
            .emit(&format!("DERIVED_UNIT_ELEMENT(#{length},-3.)"));
        let unit = self.out.emit(&format!("DERIVED_UNIT((#{mass},#{volume}))"));
        let item = self.out.emit(&format!(
            "MEASURE_REPRESENTATION_ITEM('density',{density:.16E},#{unit})"
        ));
        self.property(definition, "material property", "density", item);
        Ok(())
    }

    /// A property definition of `target` whose representation lists `item`.
    fn property(&mut self, target: u64, kind: &str, name: &str, item: u64) {
        let representation = self.out.emit(&format!(
            "REPRESENTATION('{name}',(#{item}),#{})",
            self.ctx.context
        ));
        let property = self
            .out
            .emit(&format!("PROPERTY_DEFINITION('{kind}','{name}',#{target})"));
        self.out.emit(&format!(
            "PROPERTY_DEFINITION_REPRESENTATION(#{property},#{representation})"
        ));
    }

    /// A unit of millimetres to the `power`.
    fn derived_unit(&mut self, power: u8) -> u64 {
        let base = match self.millimetre {
            Some(id) => id,
            None => {
                let id = self
                    .out
                    .emit("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))");
                self.millimetre = Some(id);
                id
            }
        };
        let element = self
            .out
            .emit(&format!("DERIVED_UNIT_ELEMENT(#{base},{power}.)"));
        self.out.emit(&format!("DERIVED_UNIT((#{element}))"))
    }

    /// Geometric validation properties of one item, as Open CASCADE writes
    /// them: on a shape aspect standing for the item.
    fn validation(
        &mut self,
        product: Product,
        item: u64,
        values: StepValidation,
    ) -> KernelResult<()> {
        let finite = [values.volume, values.area]
            .iter()
            .flatten()
            .all(|v| v.is_finite())
            && values
                .centroid
                .is_none_or(|c| c.x.is_finite() && c.y.is_finite() && c.z.is_finite());
        if !finite {
            return Err(invalid("a validation property is not finite"));
        }
        let shape = self.out.emit(&format!(
            "PRODUCT_DEFINITION_SHAPE('','',#{})",
            product.definition
        ));
        let aspect = self.out.emit(&format!("SHAPE_ASPECT('','',#{shape},.F.)"));
        let property = self.out.emit(&format!(
            "PROPERTY_DEFINITION('shape with specific properties','properties for subshape',#{aspect})"
        ));
        let representation = self.out.emit(&format!(
            "SHAPE_REPRESENTATION('',(#{item}),#{})",
            self.ctx.context
        ));
        self.out.emit(&format!(
            "SHAPE_DEFINITION_REPRESENTATION(#{property},#{representation})"
        ));
        let kind = "geometric validation property";
        for (name, measure, value, power) in [
            ("surface area", "AREA_MEASURE", values.area, 2),
            ("volume", "VOLUME_MEASURE", values.volume, 3),
        ] {
            let Some(value) = value else {
                continue;
            };
            let unit = self.derived_unit(power);
            let item = self.out.emit(&format!(
                "MEASURE_REPRESENTATION_ITEM('{name} measure',{measure}({value:.16E}),#{unit})"
            ));
            let representation = self.out.emit(&format!(
                "REPRESENTATION('{name}',(#{item}),#{})",
                self.ctx.context
            ));
            let definition = self
                .out
                .emit(&format!("PROPERTY_DEFINITION('{kind}','{name}',#{aspect})"));
            self.out.emit(&format!(
                "PROPERTY_DEFINITION_REPRESENTATION(#{definition},#{representation})"
            ));
        }
        if let Some(centre) = values.centroid {
            let point = self.out.cartesian_point(centre);
            let representation = self.out.emit(&format!(
                "REPRESENTATION('centroid',(#{point}),#{})",
                self.ctx.context
            ));
            let definition = self.out.emit(&format!(
                "PROPERTY_DEFINITION('{kind}','centroid',#{aspect})"
            ));
            self.out.emit(&format!(
                "PROPERTY_DEFINITION_REPRESENTATION(#{definition},#{representation})"
            ));
        }
        Ok(())
    }

    /// The product holding the free wires, one connected edge set each.
    fn wireframe(&mut self) -> KernelResult<()> {
        if self.model.wires.is_empty() {
            return Ok(());
        }
        let mut sets = Vec::with_capacity(self.model.wires.len());
        for &wire in &self.model.wires {
            let mut edges = Vec::new();
            for oriented in &self.store.wire(wire)?.edges {
                if let Some(edge) = self.out.edge_curve(self.store, oriented.id)? {
                    edges.push(format!("#{edge}"));
                }
            }
            if edges.is_empty() {
                return Err(invalid("a wire has no edge with a curve"));
            }
            let set = self
                .out
                .emit(&format!("CONNECTED_EDGE_SET('',({}))", edges.join(",")));
            sets.push(format!("#{set}"));
        }
        let wireframe = self.out.emit(&format!(
            "EDGE_BASED_WIREFRAME_MODEL('wireframe',({}))",
            sets.join(",")
        ));
        self.out.product_with_representation(
            self.ctx,
            "wireframe",
            &format!("#{},#{wireframe}", self.origin),
            "EDGE_BASED_WIREFRAME_SHAPE_REPRESENTATION",
            true,
        );
        Ok(())
    }

    fn finish(mut self, name: &str) -> KernelResult<String> {
        for (layer, faces) in &self.model.face_layers {
            for &face in faces {
                let id = self.face_entity(face)?;
                self.layers.entry(layer.clone()).or_default().push(id);
            }
        }
        for (layer, items) in &self.layers {
            let refs: Vec<String> = items.iter().map(|id| format!("#{id}")).collect();
            self.out.emit(&format!(
                "PRESENTATION_LAYER_ASSIGNMENT('{}','',({}))",
                escape_step_string(layer),
                refs.join(",")
            ));
        }
        if !self.presented.is_empty() {
            let refs: Vec<String> = self.presented.iter().map(|id| format!("#{id}")).collect();
            self.out.emit(&format!(
                "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',({}),#{})",
                refs.join(","),
                self.ctx.context
            ));
        }
        Ok(finish(self.out, name))
    }
}

/// Writes a product structure. Coordinates are millimetres converted to
/// `unit`; each product is written once however often it is used.
pub fn write_step_model(
    store: &BRepStore,
    model: &StepModel,
    unit: StepLengthUnit,
    protocol: StepProtocol,
) -> KernelResult<String> {
    let order = order(model)?;
    let mut out = StepEmitter::with_protocol(unit, protocol);
    let ctx = out.context();
    let origin = out.axis2_placement(Ax3::STANDARD);
    let name = model
        .roots
        .first()
        .map(|&i| model.products[i].name.trim())
        .filter(|n| !n.is_empty())
        .map_or_else(|| "occt_rs_shapes".to_owned(), escape_step_string);
    let mut writer = Writer {
        store,
        model,
        out,
        ctx,
        origin,
        products: HashMap::new(),
        items: Vec::new(),
        styles: HashMap::new(),
        styled: HashMap::new(),
        presented: Vec::new(),
        layers: BTreeMap::new(),
        millimetre: None,
    };
    for index in order {
        writer.product(index)?;
    }
    writer.wireframe()?;
    writer.finish(&name)
}
