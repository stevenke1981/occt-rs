//! Presentation layers, materials, and face colors extracted from STEP AP214 documents.
use super::{StepEntity, StepLoader, parse_f64, parse_ref, parse_ref_list, split_top_level_args};
use crate::step_units::field;
use occt_core::KernelResult;
use occt_topo::{ColorRgb, FaceId, SolidId};
use std::collections::{BTreeMap, BTreeSet, HashMap};

/// Topology entities assigned to a STEP presentation layer (`PRESENTATION_LAYER_ASSIGNMENT`).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct LayerItems {
    pub solids: Vec<SolidId>,
    pub faces: Vec<FaceId>,
}

/// XCAF material details. Density uses grams per cubic centimetre.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct StepMaterial {
    pub name: String,
    pub description: String,
    pub density_g_cm3: Option<f64>,
}

/// Optional XCAF-style metadata read alongside an [`occt_topo::Assembly`].
#[derive(Debug, Clone, Default, PartialEq)]
pub struct StepAssemblyAttributes {
    /// Per-face RGB colors keyed by kernel `FaceId` from `STYLED_ITEM` on `ADVANCED_FACE`.
    pub face_colors: HashMap<FaceId, ColorRgb>,
    /// Per-occurrence face color overrides keyed by `(flattened_instance_index, FaceId)`.
    pub instance_face_colors: HashMap<(usize, FaceId), ColorRgb>,
    /// Presentation layers keyed by layer name.
    pub layers: BTreeMap<String, LayerItems>,
    /// Material names linked to each loaded solid via `MATERIAL_DESIGNATION`.
    pub solid_materials: HashMap<SolidId, Vec<String>>,
    /// Material descriptions and densities keyed by solid.
    pub material_details: HashMap<SolidId, Vec<StepMaterial>>,
}

pub(super) struct StyleIndex {
    pub(super) items: HashMap<u64, ColorRgb>,
    pub(super) overrides: HashMap<(u64, u64), ColorRgb>,
}

impl StyleIndex {
    pub(super) fn from_loader(
        loader: &StepLoader<'_>,
        entities: &[StepEntity],
    ) -> KernelResult<Self> {
        let contexts = occurrence_styles(loader, entities)?;
        let mut items = HashMap::new();
        let mut overrides = HashMap::new();
        for e in entities {
            match e.entity_type.as_str() {
                "STYLED_ITEM" | "OVER_RIDING_STYLED_ITEM" => {
                    let args = split_top_level_args(&e.params);
                    let item = parse_ref(field(&args, 2)?)?;
                    for assignment in parse_ref_list(field(&args, 1)?)? {
                        let style = loader.entity(assignment)?;
                        let Some(rgb) = color(loader, assignment, 0)? else {
                            continue;
                        };
                        if style.entity_type == "PRESENTATION_STYLE_BY_CONTEXT" {
                            let rep = super::tree::reference(style, 1)?;
                            loader.entity(rep)?;
                            // A scoped colour must never leak onto the part definition.
                            if let Some(&cds) = contexts.get(&rep) {
                                overrides.insert((cds, item), rgb);
                            }
                        } else {
                            items.insert(item, rgb);
                        }
                    }
                }
                "CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM" => {
                    let args = split_top_level_args(&e.params);
                    let item = parse_ref(field(&args, 2)?)?;
                    let contexts = parse_ref_list(field(&args, 4)?)?;
                    if contexts.len() != 1 {
                        continue;
                    }
                    if let Some(rgb) = first_color(loader, field(&args, 1)?)? {
                        overrides.insert((contexts[0], item), rgb);
                    }
                }
                _ => {}
            }
        }
        Ok(Self { items, overrides })
    }

    pub(super) fn color_for(&self, item: u64, context_ids: Option<(u64, u64)>) -> Option<ColorRgb> {
        self.occurrence_color(item, context_ids)
            .or_else(|| self.items.get(&item).copied())
    }

    /// The colour an occurrence gives `item`, if any.
    pub(super) fn occurrence_color(
        &self,
        item: u64,
        context_ids: Option<(u64, u64)>,
    ) -> Option<ColorRgb> {
        context_ids.and_then(|(cds, rel)| {
            self.overrides
                .get(&(cds, item))
                .or_else(|| self.overrides.get(&(rel, item)))
                .copied()
        })
    }
}

// OCCT links the style's representation to the same PRODUCT_DEFINITION_SHAPE
// as the component placement. Neither file order nor axis coordinates identify
// an occurrence (two components may even have the same placement).
fn occurrence_styles(
    loader: &StepLoader<'_>,
    entities: &[StepEntity],
) -> KernelResult<HashMap<u64, u64>> {
    use super::tree::reference;
    if !entities
        .iter()
        .any(|e| e.entity_type == "PRESENTATION_STYLE_BY_CONTEXT")
    {
        return Ok(HashMap::new());
    }
    let mut placements = HashMap::new();
    let mut definitions = Vec::new();
    for e in entities {
        match e.entity_type.as_str() {
            "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION" => {
                placements.insert(reference(e, 1)?, e.id);
            }
            "SHAPE_DEFINITION_REPRESENTATION" => definitions.push(e),
            _ => {}
        }
    }
    let mut contexts = HashMap::new();
    for e in definitions {
        if let Some(&cds) = placements.get(&reference(e, 0)?) {
            let rep = reference(e, 1)?;
            loader.entity(rep)?;
            if contexts.insert(rep, cds).is_some_and(|old| old != cds) {
                return Err(crate::step_units::invalid(
                    "ambiguous occurrence style context",
                ));
            }
        }
    }
    Ok(contexts)
}

fn first_color(loader: &StepLoader<'_>, style_list: &str) -> KernelResult<Option<ColorRgb>> {
    for style in parse_ref_list(style_list)? {
        if let Some(rgb) = color(loader, style, 0)? {
            return Ok(Some(rgb));
        }
    }
    Ok(None)
}

fn color(loader: &StepLoader<'_>, id: u64, depth: usize) -> KernelResult<Option<ColorRgb>> {
    if depth > 12 {
        return Err(crate::step_units::invalid("invalid style chain"));
    }
    let e = loader.entity(id)?;
    let a = split_top_level_args(&e.params);
    let refs = match e.entity_type.as_str() {
        "COLOUR_RGB" => {
            let channel = |i| -> KernelResult<f32> {
                let v = parse_f64(field(&a, i)?, "RGB")?;
                if !(0.0..=1.).contains(&v) {
                    return Err(crate::step_units::invalid("RGB channel outside [0,1]"));
                }
                // Decode STEPCAF sRGB channels into the kernel's linear RGB.
                let linear = if v <= 0.04045 {
                    v / 12.92
                } else {
                    ((v + 0.055) / 1.055).powf(2.4)
                };
                Ok(linear as f32)
            };
            return Ok(Some(ColorRgb::new(channel(1)?, channel(2)?, channel(3)?)));
        }
        "DRAUGHTING_PRE_DEFINED_COLOUR" => {
            let rgb = match unquote(field(&a, 0)?).to_ascii_lowercase().as_str() {
                "black" => [0., 0., 0.],
                "white" => [1., 1., 1.],
                "red" => [1., 0., 0.],
                "green" => [0., 1., 0.],
                "blue" => [0., 0., 1.],
                "yellow" => [1., 1., 0.],
                "cyan" => [0., 1., 1.],
                "magenta" => [1., 0., 1.],
                _ => return Ok(None),
            };
            return Ok(Some(ColorRgb::new(rgb[0], rgb[1], rgb[2])));
        }
        "PRESENTATION_STYLE_ASSIGNMENT" | "PRESENTATION_STYLE_BY_CONTEXT" => {
            parse_ref_list(field(&a, 0)?)?
        }
        "SURFACE_STYLE_USAGE" | "FILL_AREA_STYLE_COLOUR" => vec![parse_ref(field(&a, 1)?)?],
        "SURFACE_SIDE_STYLE" | "FILL_AREA_STYLE" => parse_ref_list(field(&a, 1)?)?,
        "SURFACE_STYLE_FILL_AREA" => vec![parse_ref(field(&a, 0)?)?],
        _ => return Ok(None),
    };
    for r in refs {
        if let Some(rgb) = color(loader, r, depth + 1)? {
            return Ok(Some(rgb));
        }
    }
    Ok(None)
}

pub(super) fn unquote(raw: &str) -> String {
    if raw.starts_with('\'') {
        super::lexer::decode_string(raw)
    } else {
        String::new()
    }
}

pub(super) fn collect_attributes(
    by_id: &HashMap<u64, &StepEntity>,
    entities: &[StepEntity],
    styles: &StyleIndex,
    solids: &HashMap<u64, SolidId>,
    faces: &HashMap<u64, FaceId>,
    product_solids: &HashMap<u64, Vec<SolidId>>,
    instance_contexts: &[Option<(u64, u64)>],
) -> KernelResult<StepAssemblyAttributes> {
    let mut face_colors = HashMap::new();
    for (&step_id, &face_id) in faces {
        if let Some(&rgb) = styles.items.get(&step_id) {
            face_colors.insert(face_id, rgb);
        }
    }
    let mut by_context: HashMap<u64, Vec<(FaceId, ColorRgb)>> = HashMap::new();
    for (&(context, step_face), &rgb) in &styles.overrides {
        if let Some(&face) = faces.get(&step_face) {
            by_context.entry(context).or_default().push((face, rgb));
        }
    }
    let mut instance_face_colors = HashMap::new();
    for (inst_idx, ctx) in instance_contexts.iter().enumerate() {
        if let Some((cds, rel)) = *ctx {
            if let Some(entries) = by_context.get(&rel) {
                for &(face, rgb) in entries {
                    instance_face_colors.insert((inst_idx, face), rgb);
                }
            }
            if let Some(entries) = by_context.get(&cds) {
                for &(face, rgb) in entries {
                    instance_face_colors.insert((inst_idx, face), rgb);
                }
            }
        }
    }
    let layers = collect_layers(entities, solids, faces);
    let material_details = collect_material_details(by_id, entities, Some(product_solids))?;
    let mut solid_materials = collect_materials(by_id, entities, product_solids);
    for (&solid, details) in &material_details {
        let names = solid_materials.entry(solid).or_default();
        for material in details {
            if !names.contains(&material.name) {
                names.push(material.name.clone());
            }
        }
    }
    Ok(StepAssemblyAttributes {
        face_colors,
        instance_face_colors,
        layers,
        solid_materials,
        material_details,
    })
}

fn collect_layers(
    entities: &[StepEntity],
    solids: &HashMap<u64, SolidId>,
    faces: &HashMap<u64, FaceId>,
) -> BTreeMap<String, LayerItems> {
    let mut layers: BTreeMap<String, LayerItems> = BTreeMap::new();
    for e in entities {
        if e.entity_type != "PRESENTATION_LAYER_ASSIGNMENT" {
            continue;
        }
        let args = split_top_level_args(&e.params);
        let Ok(name_raw) = field(&args, 0) else {
            continue;
        };
        let Ok(items_raw) = field(&args, 2) else {
            continue;
        };
        let Ok(refs) = parse_ref_list(items_raw) else {
            continue;
        };
        let entry = layers.entry(unquote(name_raw)).or_default();
        for id in refs {
            if let Some(&sid) = solids.get(&id).filter(|sid| !entry.solids.contains(sid)) {
                entry.solids.push(sid);
            }
            if let Some(&fid) = faces.get(&id).filter(|fid| !entry.faces.contains(fid)) {
                entry.faces.push(fid);
            }
        }
    }
    layers
}

fn collect_materials(
    by_id: &HashMap<u64, &StepEntity>,
    entities: &[StepEntity],
    product_solids: &HashMap<u64, Vec<SolidId>>,
) -> HashMap<SolidId, Vec<String>> {
    let mut mats: HashMap<SolidId, BTreeSet<String>> = HashMap::new();
    for e in entities {
        if e.entity_type != "MATERIAL_DESIGNATION" {
            continue;
        }
        let args = split_top_level_args(&e.params);
        let (Ok(mat_raw), Ok(defs_raw)) = (field(&args, 0), field(&args, 1)) else {
            continue;
        };
        let mat_name = unquote(mat_raw);
        let Ok(refs) = parse_ref_list(defs_raw) else {
            continue;
        };
        for target_id in refs {
            let Some(def_id) = resolve_product_definition(by_id, target_id) else {
                continue;
            };
            if let Some(sids) = product_solids.get(&def_id) {
                for &sid in sids {
                    mats.entry(sid).or_default().insert(mat_name.clone());
                }
            }
        }
    }
    mats.into_iter()
        .map(|(sid, set)| (sid, set.into_iter().collect()))
        .collect()
}

fn resolve_product_definition(by_id: &HashMap<u64, &StepEntity>, id: u64) -> Option<u64> {
    resolve_product_definition_inner(by_id, id, &mut BTreeSet::new())
}

fn resolve_product_definition_inner(
    by_id: &HashMap<u64, &StepEntity>,
    id: u64,
    seen: &mut BTreeSet<u64>,
) -> Option<u64> {
    if !seen.insert(id) {
        return None;
    }
    let ent = by_id.get(&id)?;
    match ent.entity_type.as_str() {
        "PRODUCT_DEFINITION" => Some(ent.id),
        "PRODUCT_DEFINITION_SHAPE" | "PROPERTY_DEFINITION" => {
            let args = split_top_level_args(&ent.params);
            let inner = parse_ref(field(&args, 2).ok()?).ok()?;
            resolve_product_definition_inner(by_id, inner, seen)
        }
        _ => None,
    }
}

/// Materials of each product definition, from material properties and
/// `MATERIAL_DESIGNATION`.
pub(super) fn product_materials(
    by_id: &HashMap<u64, &StepEntity>,
    entities: &[StepEntity],
) -> KernelResult<HashMap<u64, Vec<StepMaterial>>> {
    let mut out: HashMap<u64, Vec<StepMaterial>> = HashMap::new();
    for (def, material) in material_properties(by_id, entities, true)? {
        if !material.name.is_empty() {
            out.entry(def).or_default().push(material);
        }
    }
    for e in entities
        .iter()
        .filter(|e| e.entity_type == "MATERIAL_DESIGNATION")
    {
        let args = split_top_level_args(&e.params);
        let name = unquote(field(&args, 0)?);
        for target in parse_ref_list(field(&args, 1)?)? {
            if let Some(def) = resolve_product_definition(by_id, target) {
                let list = out.entry(def).or_default();
                if !list.iter().any(|m| m.name == name) {
                    list.push(StepMaterial {
                        name: name.clone(),
                        ..StepMaterial::default()
                    });
                }
            }
        }
    }
    Ok(out)
}

pub(super) fn collect_material_details(
    by_id: &HashMap<u64, &StepEntity>,
    entities: &[StepEntity],
    product_solids: Option<&HashMap<u64, Vec<SolidId>>>,
) -> KernelResult<HashMap<SolidId, Vec<StepMaterial>>> {
    let by_product = material_properties(by_id, entities, product_solids.is_some())?;
    let mut result = HashMap::new();
    for (def, material) in by_product {
        if material.name.is_empty() {
            continue;
        }
        if let Some(solids) = product_solids.and_then(|products| products.get(&def)) {
            for &solid in solids {
                result
                    .entry(solid)
                    .or_insert_with(Vec::new)
                    .push(material.clone());
            }
        }
    }
    Ok(result)
}

/// `full` reads names as well as checking density values.
fn material_properties(
    by_id: &HashMap<u64, &StepEntity>,
    entities: &[StepEntity],
    full: bool,
) -> KernelResult<HashMap<u64, StepMaterial>> {
    let mut by_product: HashMap<u64, StepMaterial> = HashMap::new();
    for e in entities
        .iter()
        .filter(|e| e.entity_type == "PROPERTY_DEFINITION_REPRESENTATION")
    {
        let args = split_top_level_args(&e.params);
        let Some((property, rep)) = field(&args, 0)
            .ok()
            .and_then(|x| parse_ref(x).ok())
            .zip(field(&args, 1).ok().and_then(|x| parse_ref(x).ok()))
        else {
            continue;
        };
        let Some(def) = resolve_product_definition(by_id, property) else {
            continue;
        };
        let Some(rep) = by_id.get(&rep) else {
            continue;
        };
        if rep.entity_type != "REPRESENTATION" {
            continue;
        }
        let args = split_top_level_args(&rep.params);
        let Some(items) = field(&args, 1).ok().and_then(|x| parse_ref_list(x).ok()) else {
            continue;
        };
        let kind = field(&args, 0).map(unquote).unwrap_or_default();
        if !full && kind != "density" {
            continue;
        }
        for item in items {
            let Some(item) = by_id.get(&item) else {
                continue;
            };
            let args = split_top_level_args(&item.params);
            if kind == "material name" && item.entity_type == "DESCRIPTIVE_REPRESENTATION_ITEM" {
                let material = by_product.entry(def).or_default();
                material.name = field(&args, 0).map(unquote).unwrap_or_default();
                material.description = field(&args, 1).map(unquote).unwrap_or_default();
            } else if kind == "density" && item.entity_type == "MEASURE_REPRESENTATION_ITEM" {
                // Open CASCADE writes the value typed, as in
                // `POSITIVE_RATIO_MEASURE(7.85)`.
                let value = field(&args, 1)?;
                let value = value
                    .split_once('(')
                    .and_then(|(_, v)| v.strip_suffix(')'))
                    .unwrap_or(value);
                let density = parse_f64(value, "density")?;
                let unit = parse_ref(field(&args, 2)?)?;
                if full {
                    let factor = density_factor(by_id, unit).ok_or_else(|| {
                        crate::step_units::invalid("unsupported material density unit")
                    })?;
                    by_product.entry(def).or_default().density_g_cm3 = Some(density * factor);
                }
            }
        }
    }
    Ok(by_product)
}

// STEPCAF 7.9 emits the historical (gram^3, centimetre^2) signature for
// XCAF density; its value is nevertheless in g/cm^3.
fn density_factor(by_id: &HashMap<u64, &StepEntity>, unit_id: u64) -> Option<f64> {
    let unit = by_id.get(&unit_id)?;
    if unit.entity_type != "DERIVED_UNIT" {
        return None;
    }
    let args = split_top_level_args(&unit.params);
    let elements = parse_ref_list(field(&args, 0).ok()?).ok()?;
    if elements.len() != 2 {
        return None;
    }
    let (mut mass, mut length) = (None, None);
    for id in elements {
        let item = by_id.get(&id)?;
        if item.entity_type != "DERIVED_UNIT_ELEMENT" {
            return None;
        }
        let args = split_top_level_args(&item.params);
        let base = by_id.get(&parse_ref(field(&args, 0).ok()?).ok()?)?;
        let exponent = parse_f64(field(&args, 1).ok()?, "unit exponent").ok()?;
        let text: String = base
            .params
            .chars()
            .filter(|c| !c.is_whitespace())
            .collect::<String>()
            .to_ascii_uppercase();
        if text.contains("MASS_UNIT()") {
            let grams = if text.contains("SI_UNIT($,.GRAM.)") {
                1.
            } else if text.contains("SI_UNIT(.KILO.,.GRAM.)") {
                1000.
            } else {
                return None;
            };
            if mass.replace((grams, exponent)).is_some() {
                return None;
            }
        } else if text.contains("LENGTH_UNIT()") {
            let centimetres = if text.contains("SI_UNIT($,.METRE.)") {
                100.
            } else if text.contains("SI_UNIT(.CENTI.,.METRE.)") {
                1.
            } else {
                return None;
            };
            if length.replace((centimetres, exponent)).is_some() {
                return None;
            }
        } else {
            return None;
        }
    }
    let ((grams, me), (cm, le)) = (mass?, length?);
    if me == 1. && le == -3. {
        Some(grams / (cm * cm * cm))
    } else if me == 3. && le == 2. && grams == 1. && cm == 1. {
        Some(1.)
    } else {
        None
    }
}
