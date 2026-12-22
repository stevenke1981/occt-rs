//! Resolve product definitions and context-dependent placements into a tree of
//! occurrences. Shared part definitions keep a single local-space SolidId.
use super::attrs::{StyleIndex, collect_attributes, unquote};
use super::lexer::parse_exchange;
use super::{
    BRepStore, KernelResult, SolidId, StepDocument, StepEntity, StepLoader, parse_ref,
    parse_ref_list, split_top_level_args,
};
use crate::step_units::{component, field, invalid};
use occt_math::Trsf;
use occt_topo::{Assembly, AssemblyNode, ColorRgb, FaceId};
use std::collections::{HashMap, HashSet};

pub use super::attrs::{LayerItems, StepAssemblyAttributes, StepMaterial};

/// Reads the product tree. Geometry and local translations are in millimetres.
/// Supports explicit B-Rep representations and rigid item-defined placements.
pub fn read_step_assembly(input: &str, store: &mut BRepStore) -> KernelResult<Assembly> {
    parse_exchange(input)?.load_assembly(store)
}

/// Reads the product tree along with presentation layers, materials, and face colors.
pub fn read_step_assembly_with_attributes(
    input: &str,
    store: &mut BRepStore,
) -> KernelResult<(Assembly, StepAssemblyAttributes)> {
    parse_exchange(input)?.load_assembly_with_attributes(store)
}

pub(super) fn reference(e: &StepEntity, i: usize) -> KernelResult<u64> {
    parse_ref(field(&split_top_level_args(&e.params), i)?)
}

pub(super) struct GraphProduct {
    pub name: String,
    /// Representations of the product, including plainly related ones.
    pub reps: Vec<u64>,
}

/// Product definitions of a file and where their occurrences are placed.
pub(super) struct Graph {
    /// Product definitions in file order.
    pub order: Vec<u64>,
    pub products: HashMap<u64, GraphProduct>,
    /// Usage occurrence to its context dependent representation and relationship.
    pub placements: HashMap<u64, (u64, u64)>,
}

pub(super) fn product_graph(
    loader: &StepLoader<'_>,
    entities: &[StepEntity],
) -> KernelResult<Graph> {
    let mut products: HashMap<u64, GraphProduct> = HashMap::new();
    let mut order = Vec::new();
    let mut placements: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut owned_reps: HashMap<u64, u64> = HashMap::new();
    let mut extra_links: Vec<(u64, u64)> = Vec::new();
    for e in entities {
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
                let mut title = unquote(field(&args, 1)?);
                if title.is_empty() {
                    title = unquote(field(&args, 0)?);
                }
                let rep_id = reference(e, 1)?;
                owned_reps.insert(rep_id, def.id);
                let entry = products.entry(def.id).or_insert_with(|| {
                    order.push(def.id);
                    GraphProduct {
                        name: title,
                        reps: Vec::new(),
                    }
                });
                if !entry.reps.contains(&rep_id) {
                    entry.reps.push(rep_id);
                }
            }
            "SHAPE_REPRESENTATION_RELATIONSHIP" => {
                extra_links.push((reference(e, 2)?, reference(e, 3)?));
            }
            "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION" => {
                let shape = loader.entity(reference(e, 1)?)?;
                let usage = reference(shape, 2)?;
                if shape.entity_type != "PRODUCT_DEFINITION_SHAPE"
                    || loader.entity(usage)?.entity_type != "NEXT_ASSEMBLY_USAGE_OCCURRENCE"
                {
                    return Err(invalid(format!("invalid placement occurrence #{usage}")));
                }
                if placements.insert(usage, (e.id, reference(e, 0)?)).is_some() {
                    return Err(invalid("duplicate assembly placement"));
                }
            }
            _ => {}
        }
    }
    for (r1, r2) in extra_links {
        let (owner, target) = match (owned_reps.get(&r1), owned_reps.get(&r2)) {
            (Some(&def), None) => (def, r2),
            (None, Some(&def)) => (def, r1),
            _ => continue,
        };
        if let Some(entry) = products.get_mut(&owner) {
            if !entry.reps.contains(&target) {
                entry.reps.push(target);
            }
        }
    }
    Ok(Graph {
        order,
        products,
        placements,
    })
}

struct Product {
    name: String,
    reps: Vec<u64>,
    solid_entities: HashSet<u64>,
    solids: Vec<(u64, SolidId, Option<ColorRgb>)>,
    children: Vec<Occurrence>,
}

struct Occurrence {
    name: String,
    child: u64,
    placement: Trsf,
    context_ids: (u64, u64),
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
        Ok(self.load_assembly_impl(store, false)?.0)
    }

    /// Reads an assembly and associated AP214 layers, materials, and face colors.
    pub fn load_assembly_with_attributes(
        &self,
        store: &mut BRepStore,
    ) -> KernelResult<(Assembly, StepAssemblyAttributes)> {
        self.load_assembly_impl(store, true)
    }

    fn load_assembly_impl(
        &self,
        store: &mut BRepStore,
        strict_attributes: bool,
    ) -> KernelResult<(Assembly, StepAssemblyAttributes)> {
        let mut loader = StepLoader::new(self)?;
        let styles = StyleIndex::from_loader(&loader, &self.entities)?;
        let graph = product_graph(&loader, &self.entities)?;
        let Graph {
            order,
            products: defined,
            placements,
        } = graph;
        let mut products: HashMap<u64, Product> = HashMap::new();
        let mut solids: HashMap<u64, SolidId> = HashMap::new();
        let mut loaded_faces = strict_attributes.then(HashMap::new);
        for id in &order {
            let GraphProduct { name, reps } = &defined[id];
            let mut entry = Product {
                name: name.clone(),
                reps: reps.clone(),
                solid_entities: HashSet::new(),
                solids: Vec::new(),
                children: Vec::new(),
            };
            for &rep in reps {
                append_rep_solids(
                    &mut loader,
                    rep,
                    &styles,
                    store,
                    &mut solids,
                    loaded_faces.as_mut(),
                    &mut entry,
                )?;
            }
            products.insert(*id, entry);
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
            let child_reps = products
                .get(&child)
                .ok_or_else(|| invalid(format!("unknown child product #{child}")))?
                .reps
                .as_slice();
            let group = products
                .get(&parent)
                .ok_or_else(|| invalid(format!("unknown parent product #{parent}")))?;
            let context_ids = *placements
                .get(&e.id)
                .ok_or_else(|| invalid(format!("missing placement for occurrence #{}", e.id)))?;
            let placement = placement(&mut loader, context_ids.1, child_reps, &group.reps)?;
            let group = products
                .get_mut(&parent)
                .ok_or_else(|| invalid("missing parent product"))?;
            group.children.push(Occurrence {
                name: unquote(field(&args, 1)?),
                child,
                placement,
                context_ids,
            });
            children.insert(child);
        }
        let mut seen = HashSet::new();
        let mut budget = 100_000;
        let mut roots = Vec::new();
        let mut instance_contexts = Vec::new();
        for id in order.into_iter().filter(|id| !children.contains(id)) {
            roots.push(expand(
                &products,
                &styles,
                id,
                None,
                &mut Vec::new(),
                &mut seen,
                &mut budget,
                &mut instance_contexts,
            )?);
        }
        if seen.len() != products.len() || roots.is_empty() {
            return Err(invalid("missing product roots or cyclic assembly"));
        }
        let attrs = if let Some(faces) = loaded_faces {
            let product_solids = products
                .iter()
                .map(|(&pid, p)| (pid, p.solids.iter().map(|&(_, sid, _)| sid).collect()))
                .collect();
            collect_attributes(
                &loader.entities,
                &self.entities,
                &styles,
                &solids,
                &faces,
                &product_solids,
                &instance_contexts,
            )?
        } else {
            // The tree-only API has always rejected malformed density values.
            super::attrs::collect_material_details(&loader.entities, &self.entities, None)?;
            StepAssemblyAttributes::default()
        };
        let asm = if roots.len() == 1 && roots[0].solid.is_none() {
            let root = roots.remove(0);
            Assembly {
                name: root.name,
                roots: root.children,
            }
        } else {
            Assembly {
                name: "STEP".into(),
                roots,
            }
        };
        Ok((asm, attrs))
    }
}

fn append_rep_solids(
    loader: &mut StepLoader<'_>,
    rep_id: u64,
    styles: &StyleIndex,
    store: &mut BRepStore,
    solids: &mut HashMap<u64, SolidId>,
    mut loaded_faces: Option<&mut HashMap<u64, FaceId>>,
    entry: &mut Product,
) -> KernelResult<()> {
    let rep = loader.entity(rep_id)?;
    let args = split_top_level_args(&rep.params);
    let Ok(items_raw) = field(&args, 1) else {
        return Ok(());
    };
    for item in parse_ref_list(items_raw)? {
        let ent = loader.entity(item)?;
        if matches!(
            ent.entity_type.as_str(),
            "MANIFOLD_SOLID_BREP" | "BREP_WITH_VOIDS"
        ) && entry.solid_entities.insert(item)
        {
            let id = match solids.get(&item) {
                Some(&id) => id,
                None => {
                    let id = loader.load_solid(ent, store)?;
                    solids.insert(item, id);
                    if let Some(faces) = loaded_faces.as_deref_mut() {
                        faces.extend(loader.face_ids());
                    }
                    id
                }
            };
            entry.solids.push((item, id, styles.color_for(item, None)));
        }
    }
    Ok(())
}

pub(super) fn placement(
    loader: &mut StepLoader<'_>,
    rel: u64,
    child_reps: &[u64],
    parent_reps: &[u64],
) -> KernelResult<Trsf> {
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
    let transform_args = split_top_level_args(&item.params);
    let mut axis = |rep, index| {
        loader.use_units(loader.contexts.reps.get(&rep).copied().unwrap_or_default());
        loader.load_axis2(parse_ref(field(&transform_args, index)?)?)
    };
    let from = axis(first, 2)?;
    let to = axis(second, 3)?;
    if child_reps.contains(&first) && parent_reps.contains(&second) {
        Ok(Trsf::from_ax3_to_ax3(from, to))
    } else if parent_reps.contains(&first) && child_reps.contains(&second) {
        Ok(Trsf::from_ax3_to_ax3(to, from))
    } else {
        Err(invalid("placement refers to unrelated representations"))
    }
}

#[allow(clippy::too_many_arguments)]
fn expand(
    products: &HashMap<u64, Product>,
    styles: &StyleIndex,
    id: u64,
    context_ids: Option<(u64, u64)>,
    path: &mut Vec<u64>,
    seen: &mut HashSet<u64>,
    budget: &mut usize,
    instance_contexts: &mut Vec<Option<(u64, u64)>>,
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
        let mut node = expand(
            products,
            styles,
            edge.child,
            Some(edge.context_ids),
            path,
            seen,
            budget,
            instance_contexts,
        )?;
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
        let (step_id, solid, base_rgb) = p.solids[0];
        let mut node = AssemblyNode::part(&p.name, solid, Trsf::IDENTITY);
        node.color = styles.color_for(step_id, context_ids).or(base_rgb);
        instance_contexts.push(context_ids);
        return Ok(node);
    }
    *budget = budget
        .checked_sub(p.solids.len())
        .ok_or_else(|| invalid("oversized assembly tree"))?;
    for &(step_id, solid, base_rgb) in &p.solids {
        let mut part = AssemblyNode::part(&p.name, solid, Trsf::IDENTITY);
        part.color = styles.color_for(step_id, context_ids).or(base_rgb);
        instance_contexts.push(context_ids);
        children.push(part);
    }
    Ok(AssemblyNode::group(&p.name, Trsf::IDENTITY, children))
}
