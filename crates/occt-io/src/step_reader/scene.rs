//! Every geometry item of a file with its placement: product trees, mapped items
//! and items outside any product.

use std::collections::{HashMap, HashSet};
use std::rc::Rc;

use occt_core::KernelResult;
use occt_math::Trsf;

use super::args::{Args, parse_ref_list, unsupported};
use super::attrs::unquote;
use super::tree::{Graph, placement, product_graph, reference};
use super::{StepDocument, StepEntity, StepLoader, split_top_level_args};
use crate::step_units::{field, invalid};

/// Largest number of placed items and of nodes visited while placing them.
const BUDGET: usize = 100_000;

/// One placed occurrence of a geometry item.
pub(super) struct Placed {
    pub item: u64,
    /// The representation listing the item.
    pub rep: Option<u64>,
    pub transform: Trsf,
    /// Occurrence or product name inside a product tree.
    pub occurrence: Option<String>,
    pub product: Option<u64>,
    /// Placement entities of the occurrence, which scope styles.
    pub context: Option<(u64, u64)>,
    pub mapped: Option<u64>,
    /// Occurrences from the root down to the product of the item; empty
    /// outside an assembly.
    pub path: Rc<Vec<Node>>,
}

/// One occurrence on the way to an item.
#[derive(Clone)]
pub(super) struct Node {
    /// Distinct for every placed occurrence of the file.
    pub id: u64,
    pub name: String,
    pub product: String,
    /// The product definition, shared by all its occurrences.
    pub definition: u64,
    /// Placement in the parent.
    pub placement: Trsf,
    pub context: Option<(u64, u64)>,
}

pub(super) fn is_surface_item(e: &StepEntity) -> bool {
    matches!(
        e.entity_type.as_str(),
        "SHELL_BASED_SURFACE_MODEL"
            | "TESSELLATED_SOLID"
            | "TESSELLATED_SHELL"
            | "TESSELLATED_GEOMETRIC_SET"
            | "TRIANGULATED_FACE"
            | "COMPLEX_TRIANGULATED_FACE"
            | "TRIANGULATED_SURFACE_SET"
            | "COMPLEX_TRIANGULATED_SURFACE_SET"
    )
}

pub(super) fn is_csg_item(e: &StepEntity) -> bool {
    matches!(
        e.entity_type.as_str(),
        "CSG_SOLID"
            | "BOOLEAN_RESULT"
            | "EXTRUDED_AREA_SOLID"
            | "REVOLVED_AREA_SOLID"
            | "BLOCK"
            | "RIGHT_CIRCULAR_CYLINDER"
            | "RIGHT_CIRCULAR_CONE"
            | "SPHERE"
            | "TORUS"
    )
}

/// Solid representations that cannot be read; leaving them out would lose parts.
fn is_unsupported_solid(e: &StepEntity) -> bool {
    matches!(
        e.entity_type.as_str(),
        "SOLID_REPLICA"
            | "SWEPT_DISK_SOLID"
            | "SURFACE_CURVE_SWEPT_AREA_SOLID"
            | "EXTRUDED_FACE_SOLID"
            | "REVOLVED_FACE_SOLID"
            | "HALF_SPACE_SOLID"
            | "BOXED_HALF_SPACE"
            | "ECCENTRIC_CONE"
            | "RIGHT_ANGULAR_WEDGE"
            | "ELLIPSOID"
    )
}

fn is_geometry(e: &StepEntity) -> bool {
    super::is_solid(e)
        || is_surface_item(e)
        || is_csg_item(e)
        || is_unsupported_solid(e)
        || super::wire::is_wire_item(e)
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

struct Scene<'s, 'a> {
    loader: &'s mut StepLoader<'a>,
    /// `(representation, item)` pairs of each representation group.
    groups: HashMap<u64, Vec<(u64, u64)>>,
    order: Vec<u64>,
    parents: HashMap<u64, u64>,
    out: Vec<Placed>,
    seen: HashSet<u64>,
    budget: usize,
    occurrences: u64,
}

#[derive(Clone, Default)]
struct Occurrence {
    name: Option<String>,
    product: Option<u64>,
    context: Option<(u64, u64)>,
    mapped: Option<u64>,
    path: Rc<Vec<Node>>,
}

impl Scene<'_, '_> {
    /// `at` extended by an occurrence of `product`.
    fn below(
        &mut self,
        tree: &Tree,
        at: &Occurrence,
        name: String,
        product: u64,
        placement: Trsf,
        context: Option<(u64, u64)>,
    ) -> Occurrence {
        self.occurrences += 1;
        let mut path = at.path.as_ref().clone();
        path.push(Node {
            id: self.occurrences,
            name: name.clone(),
            product: tree.graph.products[&product].name.clone(),
            definition: product,
            placement,
            context,
        });
        Occurrence {
            name: Some(name),
            product: Some(product),
            context,
            mapped: None,
            path: Rc::new(path),
        }
    }

    fn spend(&mut self) -> KernelResult<()> {
        self.budget = self
            .budget
            .checked_sub(1)
            .ok_or_else(|| invalid("oversized assembly or mapped item tree"))?;
        Ok(())
    }

    fn axis(&mut self, rep: u64, id: u64) -> KernelResult<occt_math::Ax3> {
        let units = self.loader.contexts.reps.get(&rep).copied();
        self.loader.use_units(units.unwrap_or_default());
        self.loader.load_axis2(id)
    }

    fn group(
        &mut self,
        group: u64,
        transform: Trsf,
        at: &Occurrence,
        depth: u8,
    ) -> KernelResult<()> {
        if depth > 32 {
            return Err(invalid("cyclic or deeply nested mapped items"));
        }
        let mut listed = HashSet::new();
        for (rep, item) in self.groups.get(&group).cloned().unwrap_or_default() {
            if !listed.insert(item) {
                continue;
            }
            self.spend()?;
            let e = self.loader.entity(item)?;
            if is_geometry(e) {
                self.seen.insert(item);
                self.out.push(Placed {
                    item,
                    rep: Some(rep),
                    transform,
                    occurrence: at.name.clone(),
                    product: at.product,
                    context: at.context,
                    mapped: at.mapped,
                    path: at.path.clone(),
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
                let local = transform.compose(&Trsf::from_ax3_to_ax3(from, to));
                let mut inner = at.clone();
                inner.mapped = Some(item);
                self.group(child, local, &inner, depth + 1)?;
            }
        }
        Ok(())
    }
}

fn representation_groups<'s, 'a>(
    doc: &StepDocument,
    loader: &'s mut StepLoader<'a>,
) -> KernelResult<Scene<'s, 'a>> {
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
    for e in &doc.entities {
        if !e.entity_type.ends_with("SHAPE_REPRESENTATION")
            || e.entity_type == "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION"
        {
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
    Ok(Scene {
        loader,
        groups,
        order,
        parents,
        out: Vec::new(),
        seen: HashSet::new(),
        budget: BUDGET,
        occurrences: 0,
    })
}

struct Child {
    product: u64,
    name: String,
    placement: Trsf,
    context: (u64, u64),
}

struct Tree {
    graph: Graph,
    children: HashMap<u64, Vec<Child>>,
}

impl Scene<'_, '_> {
    fn product(
        &mut self,
        tree: &Tree,
        id: u64,
        transform: Trsf,
        at: &Occurrence,
        path: &mut Vec<u64>,
        seen: &mut HashSet<u64>,
    ) -> KernelResult<()> {
        if path.contains(&id) || path.len() >= 128 {
            return Err(invalid("cyclic or oversized assembly tree"));
        }
        self.spend()?;
        path.push(id);
        seen.insert(id);
        let product = &tree.graph.products[&id];
        let children = tree.children.get(&id).map_or(&[][..], Vec::as_slice);
        for child in children {
            let name = if child.name.is_empty() {
                tree.graph.products[&child.product].name.clone()
            } else {
                child.name.clone()
            };
            let at = self.below(
                tree,
                at,
                name,
                child.product,
                child.placement,
                Some(child.context),
            );
            let placed = transform.compose(&child.placement);
            self.product(tree, child.product, placed, &at, path, seen)?;
        }
        path.pop();
        let before = self.out.len();
        let mut groups = Vec::new();
        for &rep in &product.reps {
            let group = root(&mut self.parents, rep);
            if !groups.contains(&group) {
                groups.push(group);
            }
        }
        for group in groups {
            self.group(group, transform, at, 0)?;
        }
        if children.is_empty() && self.out.len() == before {
            return Err(invalid(format!(
                "product #{id} has no supported solid or surface representation"
            )));
        }
        Ok(())
    }

    fn assembly(&mut self, doc: &StepDocument) -> KernelResult<()> {
        let graph = product_graph(self.loader, &doc.entities)?;
        let mut children: HashMap<u64, Vec<Child>> = HashMap::new();
        let mut nested = HashSet::new();
        for e in doc
            .entities
            .iter()
            .filter(|e| e.entity_type == "NEXT_ASSEMBLY_USAGE_OCCURRENCE")
        {
            let args = split_top_level_args(&e.params);
            let parent = reference(e, 3)?;
            let child = reference(e, 4)?;
            let (Some(below), Some(above)) =
                (graph.products.get(&child), graph.products.get(&parent))
            else {
                return Err(invalid(format!("unknown product in occurrence #{}", e.id)));
            };
            let context = *graph
                .placements
                .get(&e.id)
                .ok_or_else(|| invalid(format!("missing placement for occurrence #{}", e.id)))?;
            let placed = placement(self.loader, context.1, &below.reps, &above.reps)?;
            children.entry(parent).or_default().push(Child {
                product: child,
                name: unquote(field(&args, 1)?),
                placement: placed,
                context,
            });
            nested.insert(child);
        }
        let tree = Tree { graph, children };
        let mut seen = HashSet::new();
        for &id in tree.graph.order.iter().filter(|id| !nested.contains(id)) {
            let name = tree.graph.products[&id].name.clone();
            let top = Occurrence::default();
            let at = self.below(&tree, &top, name, id, Trsf::IDENTITY, None);
            self.product(&tree, id, Trsf::IDENTITY, &at, &mut Vec::new(), &mut seen)?;
        }
        if seen.len() != tree.graph.products.len() || seen.is_empty() {
            return Err(invalid("missing product roots or cyclic assembly"));
        }
        if doc
            .entities
            .iter()
            .any(|e| super::is_solid(e) && !self.seen.contains(&e.id))
        {
            return Err(invalid(
                "assembly has an unreferenced solid or missing product shape",
            ));
        }
        Ok(())
    }

    fn flat(&mut self, doc: &StepDocument) -> KernelResult<()> {
        // Products only name the bodies here, so a broken tree is not fatal.
        let products = product_graph(self.loader, &doc.entities)
            .map(|graph| graph.products)
            .unwrap_or_default();
        let mut owners = HashMap::new();
        for (&id, product) in &products {
            for &rep in &product.reps {
                owners.insert(root(&mut self.parents, rep), id);
            }
        }
        let mut sources = HashSet::new();
        for e in &doc.entities {
            if e.entity_type == "REPRESENTATION_MAP" {
                sources.insert(root(&mut self.parents, Args::of(e).id_at(1)?));
            }
        }
        // Without mapped items a representation listed twice is one body.
        let mapped = doc.has_mapped_items();
        for group in self.order.clone() {
            if sources.contains(&group) {
                continue;
            }
            let at = Occurrence {
                product: owners.get(&group).copied(),
                ..Occurrence::default()
            };
            let before = self.out.len();
            let listed = self.seen.clone();
            self.group(group, Trsf::IDENTITY, &at, 0)?;
            if !mapped {
                let mut index = 0;
                self.out.retain(|p| {
                    index += 1;
                    index <= before || !listed.contains(&p.item)
                });
            }
        }
        Ok(())
    }

    /// Items outside every representation are still part of the file.
    fn orphans(&mut self, doc: &StepDocument) -> KernelResult<()> {
        let mut referenced = None;
        for e in &doc.entities {
            if !is_geometry(e) || self.seen.contains(&e.id) {
                continue;
            }
            let part_of_model = super::is_solid(e)
                || e.entity_type == "SHELL_BASED_SURFACE_MODEL"
                || !referenced
                    .get_or_insert_with(|| references(doc))
                    .contains(&e.id);
            if part_of_model {
                self.spend()?;
                self.out.push(Placed {
                    item: e.id,
                    rep: None,
                    transform: Trsf::IDENTITY,
                    occurrence: None,
                    product: None,
                    context: None,
                    mapped: None,
                    path: Rc::default(),
                });
            }
        }
        Ok(())
    }
}

/// Every instance number some parameter refers to.
fn references(doc: &StepDocument) -> HashSet<u64> {
    let mut out = HashSet::new();
    for e in &doc.entities {
        let mut quoted = false;
        let mut number: Option<u64> = None;
        for c in e.params.chars().chain([' ']) {
            if quoted {
                quoted = c != '\'';
                continue;
            }
            match (c, number) {
                ('#', _) => number = Some(0),
                (_, Some(n)) if c.is_ascii_digit() => {
                    number = n
                        .checked_mul(10)
                        .and_then(|n| n.checked_add(u64::from(c) - u64::from('0')));
                }
                _ => {
                    if let Some(n) = number.take().filter(|&n| n > 0) {
                        out.insert(n);
                    }
                    quoted = c == '\'';
                }
            }
        }
    }
    out
}

/// All placed geometry items in product tree or file order.
pub(super) fn placed_items(
    doc: &StepDocument,
    loader: &mut StepLoader<'_>,
) -> KernelResult<Vec<Placed>> {
    let mut scene = representation_groups(doc, loader)?;
    if doc.is_assembly() {
        scene.assembly(doc)?;
    } else {
        scene.flat(doc)?;
    }
    scene.orphans(doc)?;
    Ok(scene.out)
}
