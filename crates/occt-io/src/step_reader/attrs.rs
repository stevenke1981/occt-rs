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
                    if contexts.len() == 1
                        && let Some(rgb) = first_color(loader, field(&args, 1)?)?
                    {
                        overrides.insert((contexts[0], item), rgb);
                    }
                }
                _ => {}
            }
        }
        Ok(Self { items, overrides })
    }

    pub(super) fn color_for(&self, item: u64, context_ids: Option<(u64, u64)>) -> Option<ColorRgb> {
        context_ids
            .and_then(|(cds, rel)| {
                self.overrides
                    .get(&(cds, item))
                    .or_else(|| self.overrides.get(&(rel, item)))
                    .copied()
            })
            .or_else(|| self.items.get(&item).copied())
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
    raw.strip_prefix('\'')
        .and_then(|s| s.strip_suffix('\''))
        .unwrap_or("")
        .replace("''", "'")
}

pub(super) fn collect_attributes(
    entities: &[StepEntity],
    styles: &StyleIndex,
    solids: &HashMap<u64, SolidId>,
    faces: &HashMap<u64, FaceId>,
    product_solids: &HashMap<u64, Vec<SolidId>>,
    instance_contexts: &[Option<(u64, u64)>],
) -> StepAssemblyAttributes {
    let mut face_colors = HashMap::new();
    for (&step_id, &face_id) in faces {
        if let Some(&rgb) = styles.items.get(&step_id) {
            face_colors.insert(face_id, rgb);
        }
    }
    let mut instance_face_colors = HashMap::new();
    for (inst_idx, ctx) in instance_contexts.iter().enumerate() {
        let Some((cds, rel)) = *ctx else {
            continue;
        };
        for (&step_id, &face_id) in faces {
            if let Some(rgb) = styles
                .overrides
                .get(&(cds, step_id))
                .or_else(|| styles.overrides.get(&(rel, step_id)))
            {
                instance_face_colors.insert((inst_idx, face_id), *rgb);
            }
        }
    }
    let layers = collect_layers(entities, solids, faces);
    let solid_materials = collect_materials(entities, product_solids);
    StepAssemblyAttributes {
        face_colors,
        instance_face_colors,
        layers,
        solid_materials,
    }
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
            if let Some(&sid) = solids.get(&id)
                && !entry.solids.contains(&sid)
            {
                entry.solids.push(sid);
            }
            if let Some(&fid) = faces.get(&id)
                && !entry.faces.contains(&fid)
            {
                entry.faces.push(fid);
            }
        }
    }
    layers
}

fn collect_materials(
    entities: &[StepEntity],
    product_solids: &HashMap<u64, Vec<SolidId>>,
) -> HashMap<SolidId, Vec<String>> {
    let by_id: HashMap<u64, &StepEntity> = entities.iter().map(|e| (e.id, e)).collect();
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
            let Some(def_id) = resolve_product_definition(&by_id, target_id) else {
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
    let ent = by_id.get(&id)?;
    match ent.entity_type.as_str() {
        "PRODUCT_DEFINITION" => Some(ent.id),
        "PRODUCT_DEFINITION_SHAPE" | "PROPERTY_DEFINITION" => {
            let args = split_top_level_args(&ent.params);
            let inner = parse_ref(field(&args, 2).ok()?).ok()?;
            resolve_product_definition(by_id, inner)
        }
        _ => None,
    }
}
