//! Whole-file shapes: solids, shell-based surface models and mapped-item instances.

use std::collections::{HashMap, HashSet};

use occt_core::KernelResult;
use occt_math::Trsf;
use occt_topo::{BRepStore, ShellId, SolidId, transform_solid};

use super::args::{Args, parse_ref_list, unsupported};
use super::{StepDocument, StepEntity, StepLoader, is_solid, lexer, no_solids};
use crate::step_units::invalid;

/// Everything with faces that a file describes, in millimetres.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct StepShapes {
    pub solids: Vec<SolidId>,
    /// Shells of `SHELL_BASED_SURFACE_MODEL` items, open or closed.
    pub shells: Vec<ShellId>,
}

/// Loads solids together with surface models. Surface models inside assemblies
/// are not placed yet and are reported as unsupported.
pub fn read_step_shapes(input: &str, store: &mut BRepStore) -> KernelResult<StepShapes> {
    let doc = lexer::parse_exchange(input)?;
    let models: Vec<&StepEntity> = doc
        .entities
        .iter()
        .filter(|e| e.entity_type == "SHELL_BASED_SURFACE_MODEL")
        .collect();
    let has_solids = doc.entities.iter().any(is_solid);
    let mut shapes = StepShapes::default();
    if has_solids || models.is_empty() {
        shapes.solids = doc.load_solids(store)?;
    }
    if let Some(&first) = models.first() {
        if doc.is_assembly() || doc.has_mapped_items() {
            return Err(unsupported("surface model inside an assembly", first));
        }
        let mut loader = StepLoader::new(&doc)?;
        for model in models {
            loader.use_solid_units(model.id);
            for shell in Args::of(model).ids(1)? {
                shapes.shells.push(loader.load_shell(shell, store, 0)?);
            }
        }
    }
    if shapes.solids.is_empty() && shapes.shells.is_empty() {
        return Err(no_solids(&doc));
    }
    Ok(shapes)
}

impl StepDocument {
    pub(super) fn has_mapped_items(&self) -> bool {
        self.entities.iter().any(|e| e.entity_type == "MAPPED_ITEM")
    }
}

/// Representations joined by plain relationships share one set of items.
fn root(parents: &mut HashMap<u64, u64>, mut id: u64) -> u64 {
    while let Some(&up) = parents.get(&id) {
        match parents.get(&up) {
            Some(&over) => {
                parents.insert(id, over);
                id = over;
            }
            None => return up,
        }
    }
    id
}

struct Instances<'a, 'b> {
    loader: StepLoader<'a>,
    /// Items of each representation group.
    groups: HashMap<u64, Vec<(u64, u64)>>,
    parents: HashMap<u64, u64>,
    store: &'b mut BRepStore,
    solids: HashMap<u64, SolidId>,
    placed: Vec<SolidId>,
    budget: usize,
}

impl Instances<'_, '_> {
    fn expand(&mut self, group: u64, placement: Trsf, depth: u8) -> KernelResult<()> {
        if depth > 32 {
            return Err(invalid("cyclic or deeply nested mapped items"));
        }
        for (rep, item) in self.groups.get(&group).cloned().unwrap_or_default() {
            self.budget = self
                .budget
                .checked_sub(1)
                .ok_or_else(|| invalid("oversized mapped item tree"))?;
            let e = self.loader.entity(item)?;
            if is_solid(e) {
                let solid = match self.solids.get(&item) {
                    Some(&solid) => solid,
                    None => {
                        let solid = self.loader.load_solid(e, self.store)?;
                        self.solids.insert(item, solid);
                        solid
                    }
                };
                self.placed.push(if placement == Trsf::IDENTITY {
                    solid
                } else {
                    transform_solid(self.store, solid, &placement)?
                });
            } else if e.entity_type == "MAPPED_ITEM" {
                let args = Args::of(e);
                let map = self.loader.entity(args.id_at(1)?)?;
                if map.entity_type != "REPRESENTATION_MAP" {
                    return Err(unsupported("mapping source", map));
                }
                let map = Args::of(map);
                let source = map.id_at(1)?;
                let from = self.axis(source, map.id_at(0)?)?;
                let to = self.axis(rep, args.id_at(2)?)?;
                let child = root(&mut self.parents, source);
                let local = placement.compose(&Trsf::from_ax3_to_ax3(from, to));
                self.expand(child, local, depth + 1)?;
            }
        }
        Ok(())
    }

    fn axis(&mut self, rep: u64, id: u64) -> KernelResult<occt_math::Ax3> {
        let units = self.loader.contexts.reps.get(&rep).copied();
        self.loader.use_units(units.unwrap_or_default());
        self.loader.load_axis2(id)
    }
}

pub(super) fn mapped_solids(
    doc: &StepDocument,
    store: &mut BRepStore,
) -> KernelResult<Vec<SolidId>> {
    let loader = StepLoader::new(doc)?;
    let mut parents = HashMap::new();
    for e in &doc.entities {
        if e.entity_type == "SHAPE_REPRESENTATION_RELATIONSHIP" {
            let args = Args::of(e);
            let a = root(&mut parents, args.id_at(2)?);
            let b = root(&mut parents, args.id_at(3)?);
            if a != b {
                parents.insert(a, b);
            }
        }
    }
    let mut groups: HashMap<u64, Vec<(u64, u64)>> = HashMap::new();
    let mut order = Vec::new();
    let mut sources = HashSet::new();
    for e in &doc.entities {
        if e.entity_type == "REPRESENTATION_MAP" {
            sources.insert(root(&mut parents, Args::of(e).id_at(1)?));
        }
        if !e.entity_type.ends_with("SHAPE_REPRESENTATION") {
            continue;
        }
        let group = root(&mut parents, e.id);
        if !groups.contains_key(&group) {
            order.push(group);
        }
        let items = parse_ref_list(Args::of(e).raw(1)?)?;
        groups
            .entry(group)
            .or_default()
            .extend(items.into_iter().map(|item| (e.id, item)));
    }
    let mut instances = Instances {
        loader,
        groups,
        parents,
        store,
        solids: HashMap::new(),
        placed: Vec::new(),
        budget: 100_000,
    };
    for group in order.into_iter().filter(|g| !sources.contains(g)) {
        instances.expand(group, Trsf::IDENTITY, 0)?;
    }
    // Solids outside every representation are still part of the file.
    for e in doc.entities.iter().filter(|e| is_solid(e)) {
        if !instances.solids.contains_key(&e.id) {
            let solid = instances.loader.load_solid(e, instances.store)?;
            instances.solids.insert(e.id, solid);
            instances.placed.push(solid);
        }
    }
    Ok(instances.placed)
}
