//! Resolve product definitions and context-dependent placements into a tree of
//! occurrences. Shared part definitions keep a single local-space SolidId.
use super::{
    BRepStore, KernelResult, SolidId, StepDocument, StepEntity, StepLoader, parse_f64, parse_ref,
    parse_ref_list, parse_step, split_top_level_args,
};
use crate::step_units::{component, field, invalid};
use occt_math::Trsf;
use occt_topo::{Assembly, AssemblyNode, ColorRgb};
use std::collections::{HashMap, HashSet};

/// Reads the product tree. Geometry and local translations are in millimetres.
/// Supports explicit B-Rep representations and rigid item-defined placements.
pub fn read_step_assembly(input: &str, store: &mut BRepStore) -> KernelResult<Assembly> {
    parse_step(input)?.load_assembly(store)
}

fn reference(e: &StepEntity, i: usize) -> KernelResult<u64> {
    parse_ref(field(&split_top_level_args(&e.params), i)?)
}

fn name(raw: &str) -> String {
    raw.strip_prefix('\'')
        .and_then(|s| s.strip_suffix('\''))
        .unwrap_or("")
        .replace("''", "'")
}

struct Product {
    name: String,
    rep: u64,
    solids: Vec<(SolidId, Option<ColorRgb>)>,
    children: Vec<Occurrence>,
}

struct Occurrence {
    name: String,
    child: u64,
    placement: Trsf,
}

impl StepDocument {
    /// Older flattened occt-rs files have usage labels but no product shapes.
    #[must_use]
    pub fn is_assembly(&self) -> bool {
        self.entities
            .iter()
            .any(|e| e.entity_type == "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION")
            || (self
                .entities
                .iter()
                .any(|e| e.entity_type == "NEXT_ASSEMBLY_USAGE_OCCURRENCE")
                && (!self
                    .header_description
                    .contains("occt-rs multi-part STEP AP214 assembly")
                    || self
                        .entities
                        .iter()
                        .any(|e| e.entity_type == "SHAPE_DEFINITION_REPRESENTATION")))
    }

    /// Reads an assembly without re-parsing the STEP text.
    pub fn load_assembly(&self, store: &mut BRepStore) -> KernelResult<Assembly> {
        let mut loader = StepLoader::new(self)?;
        let mut products = HashMap::new();
        let mut order = Vec::new();
        let mut placements = HashMap::new();
        let mut solids = HashMap::new();
        let mut colors = HashMap::new();
        for e in &self.entities {
            if e.entity_type == "STYLED_ITEM" {
                let args = split_top_level_args(&e.params);
                for style in parse_ref_list(field(&args, 1)?)? {
                    if let Some(rgb) = color(&loader, style, 0)? {
                        colors.insert(parse_ref(field(&args, 2)?)?, rgb);
                        break;
                    }
                }
            }
        }
        for e in &self.entities {
            match e.entity_type.as_str() {
                "SHAPE_DEFINITION_REPRESENTATION" => {
                    let shape = loader.entity(reference(e, 0)?)?;
                    if shape.entity_type != "PRODUCT_DEFINITION_SHAPE" {
                        continue;
                    }
                    let def = loader.entity(reference(shape, 2)?)?;
                    if def.entity_type != "PRODUCT_DEFINITION" {
                        continue;
                    }
                    let formation = loader.entity(reference(def, 2)?)?;
                    let prod = loader.entity(reference(formation, 2)?)?;
                    let args = split_top_level_args(&prod.params);
                    let mut title = name(field(&args, 1)?);
                    if title.is_empty() {
                        title = name(field(&args, 0)?);
                    }
                    let rep = loader.entity(reference(e, 1)?)?;
                    let mut parts = Vec::new();
                    for item in parse_ref_list(field(&split_top_level_args(&rep.params), 1)?)? {
                        let ent = loader.entity(item)?;
                        if matches!(
                            ent.entity_type.as_str(),
                            "MANIFOLD_SOLID_BREP" | "BREP_WITH_VOIDS"
                        ) {
                            let id = match solids.get(&item) {
                                Some(&id) => id,
                                None => {
                                    let id = loader.load_solid(ent, store)?;
                                    solids.insert(item, id);
                                    id
                                }
                            };
                            parts.push((id, colors.get(&item).copied()));
                        }
                    }
                    let p = Product {
                        name: title,
                        rep: rep.id,
                        solids: parts,
                        children: Vec::new(),
                    };
                    if products.insert(def.id, p).is_some() {
                        return Err(invalid(
                            "multiple shape representations per product are unsupported",
                        ));
                    }
                    order.push(def.id);
                }
                "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION" => {
                    let shape = loader.entity(reference(e, 1)?)?;
                    let usage = reference(shape, 2)?;
                    if shape.entity_type != "PRODUCT_DEFINITION_SHAPE"
                        || loader.entity(usage)?.entity_type != "NEXT_ASSEMBLY_USAGE_OCCURRENCE"
                    {
                        return Err(invalid(format!("invalid placement occurrence #{usage}")));
                    }
                    if placements.insert(usage, reference(e, 0)?).is_some() {
                        return Err(invalid("duplicate assembly placement"));
                    }
                }
                _ => {}
            }
        }
        if self.entities.iter().any(|e| {
            matches!(
                e.entity_type.as_str(),
                "MANIFOLD_SOLID_BREP" | "BREP_WITH_VOIDS"
            ) && !solids.contains_key(&e.id)
        }) {
            return Err(invalid(
                "assembly has an unreferenced solid or missing product shape",
            ));
        }
        let mut children = HashSet::new();
        for e in self
            .entities
            .iter()
            .filter(|e| e.entity_type == "NEXT_ASSEMBLY_USAGE_OCCURRENCE")
        {
            let args = split_top_level_args(&e.params);
            let parent = parse_ref(field(&args, 3)?)?;
            let child = parse_ref(field(&args, 4)?)?;
            let child_rep = products
                .get(&child)
                .ok_or_else(|| invalid(format!("unknown child product #{child}")))?
                .rep;
            let group = products
                .get_mut(&parent)
                .ok_or_else(|| invalid(format!("unknown parent product #{parent}")))?;
            let rel = *placements
                .get(&e.id)
                .ok_or_else(|| invalid(format!("missing placement for occurrence #{}", e.id)))?;
            let placement = placement(&mut loader, rel, child_rep, group.rep)?;
            group.children.push(Occurrence {
                name: name(field(&args, 1)?),
                child,
                placement,
            });
            children.insert(child);
        }
        let mut seen = HashSet::new();
        let mut budget = 100_000;
        let mut roots = Vec::new();
        for id in order.into_iter().filter(|id| !children.contains(id)) {
            roots.push(expand(
                &products,
                id,
                &mut Vec::new(),
                &mut seen,
                &mut budget,
            )?);
        }
        if seen.len() != products.len() || roots.is_empty() {
            return Err(invalid("missing product roots or cyclic assembly"));
        }
        if roots.len() == 1 && roots[0].solid.is_none() {
            let root = roots.remove(0);
            Ok(Assembly {
                name: root.name,
                roots: root.children,
            })
        } else {
            Ok(Assembly {
                name: "STEP".into(),
                roots,
            })
        }
    }
}

fn placement(loader: &mut StepLoader<'_>, rel: u64, child: u64, parent: u64) -> KernelResult<Trsf> {
    let e = loader.entity(rel)?;
    let args = split_top_level_args(
        component(e, "REPRESENTATION_RELATIONSHIP")
            .ok_or_else(|| invalid("missing representation relationship"))?,
    );
    let first = parse_ref(field(&args, 2)?)?;
    let second = parse_ref(field(&args, 3)?)?;
    let tr = component(e, "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION")
        .ok_or_else(|| invalid("missing placement transform"))?;
    let item = loader.entity(parse_ref(tr)?)?;
    if item.entity_type != "ITEM_DEFINED_TRANSFORMATION" {
        return Err(invalid("expected ITEM_DEFINED_TRANSFORMATION"));
    }
    let mut axis = |rep, index| {
        loader.use_units(loader.contexts.reps.get(&rep).copied().unwrap_or_default());
        loader.load_axis2(reference(item, index)?)
    };
    let from = axis(first, 2)?;
    let to = axis(second, 3)?;
    if (first, second) == (child, parent) {
        Ok(Trsf::from_ax3_to_ax3(from, to))
    } else if (first, second) == (parent, child) {
        Ok(Trsf::from_ax3_to_ax3(to, from))
    } else {
        Err(invalid("placement refers to unrelated representations"))
    }
}

fn expand(
    products: &HashMap<u64, Product>,
    id: u64,
    path: &mut Vec<u64>,
    seen: &mut HashSet<u64>,
    budget: &mut usize,
) -> KernelResult<AssemblyNode> {
    if path.contains(&id) || path.len() >= 128 || *budget == 0 {
        return Err(invalid("cyclic or oversized assembly tree"));
    }
    *budget -= 1;
    path.push(id);
    seen.insert(id);
    let p = &products[&id];
    let mut children = Vec::new();
    for edge in &p.children {
        let mut node = expand(products, edge.child, path, seen, budget)?;
        node.local_transform = edge.placement;
        if !edge.name.is_empty() {
            node.name.clone_from(&edge.name);
        }
        children.push(node);
    }
    path.pop();
    if children.is_empty() && p.solids.is_empty() {
        return Err(invalid(format!(
            "product #{id} has no supported solid representation"
        )));
    }
    if children.is_empty() && p.solids.len() == 1 {
        let mut node = AssemblyNode::part(&p.name, p.solids[0].0, Trsf::IDENTITY);
        node.color = p.solids[0].1;
        return Ok(node);
    }
    *budget = budget
        .checked_sub(p.solids.len())
        .ok_or_else(|| invalid("oversized assembly tree"))?;
    for &(solid, rgb) in &p.solids {
        let mut part = AssemblyNode::part(&p.name, solid, Trsf::IDENTITY);
        part.color = rgb;
        children.push(part);
    }
    Ok(AssemblyNode::group(&p.name, Trsf::IDENTITY, children))
}

fn color(loader: &StepLoader<'_>, id: u64, depth: usize) -> KernelResult<Option<ColorRgb>> {
    if depth > 12 {
        return Err(invalid("invalid style chain"));
    }
    let e = loader.entity(id)?;
    let a = split_top_level_args(&e.params);
    let refs = match e.entity_type.as_str() {
        "COLOUR_RGB" => {
            let channel = |i| parse_f64(field(&a, i)?, "RGB").map(|v| v as f32);
            return Ok(Some(ColorRgb::new(channel(1)?, channel(2)?, channel(3)?)));
        }
        "PRESENTATION_STYLE_ASSIGNMENT" => parse_ref_list(field(&a, 0)?)?,
        "SURFACE_STYLE_USAGE" | "FILL_AREA_STYLE_COLOUR" => vec![reference(e, 1)?],
        "SURFACE_SIDE_STYLE" | "FILL_AREA_STYLE" => parse_ref_list(field(&a, 1)?)?,
        "SURFACE_STYLE_FILL_AREA" => vec![reference(e, 0)?],
        _ => return Ok(None),
    };
    for r in refs {
        if let Some(rgb) = color(loader, r, depth + 1)? {
            return Ok(Some(rgb));
        }
    }
    Ok(None)
}
