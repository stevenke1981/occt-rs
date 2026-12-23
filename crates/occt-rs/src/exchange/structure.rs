//! How a STEP file arranged its parts, kept so that they can be written again
//! with the same product structure and attributes.

use std::collections::{BTreeMap, HashMap};

use occt_core::KernelResult;
use occt_io::{
    StepBody, StepItem, StepModel, StepOccurrence, StepProduct, StepUse, StepValidation,
};
use occt_math::{Point3, Trsf};
use occt_topo::{ColorRgb, FaceId, WireId};

use super::facemesh::body_faces;
use super::{Body, ShapeSet, canonical};

/// Where a part of a STEP file came from.
#[derive(Debug, Clone, PartialEq)]
pub struct Source {
    /// Assembly occurrences from the root to the part's product; empty outside
    /// an assembly. Ids are distinct across the files of one set.
    pub path: Vec<StepOccurrence>,
    /// The part's body as loaded. A part given another body is written as a
    /// product of its own.
    pub(super) placed: Body,
    /// The geometry in the product's coordinates, with faces in the order of
    /// `placed`.
    pub(super) definition: Body,
    /// The part colour as loaded.
    pub(super) color: Option<ColorRgb>,
    /// The colour of the geometry item itself, without occurrence colours.
    pub own_color: Option<ColorRgb>,
}

/// The faces of a body in shell order.
fn faces(set: &ShapeSet, body: Body) -> KernelResult<Vec<FaceId>> {
    Ok(body_faces(&set.store, body)?.iter().map(|f| f.id).collect())
}

/// Carries face attributes over to a rebuilt body with the same face order.
pub(super) fn carry_faces(set: &mut ShapeSet, old: Body, new: Body) -> KernelResult<()> {
    let (from, to) = (faces(set, old)?, faces(set, new)?);
    if from.len() != to.len() {
        return Ok(());
    }
    for (a, b) in from.into_iter().zip(to) {
        if let Some(&color) = set.face_colors.get(&a) {
            set.face_colors.insert(b, color);
        }
        if let Some(&color) = set.definition_face_colors.get(&a) {
            set.definition_face_colors.insert(b, color);
        }
        if let Some(layers) = set.face_layers.get(&a).cloned() {
            set.face_layers.insert(b, layers);
        }
    }
    Ok(())
}

/// Replaces a part's body by one of the same geometry.
pub(super) fn replace_body(set: &mut ShapeSet, index: usize, new: Body) -> KernelResult<()> {
    let old = set.parts[index].body;
    carry_faces(set, old, new)?;
    set.parts[index].body = new;
    if let Some(source) = set.details.get_mut(&index).and_then(|d| d.source.as_mut()) {
        if source.placed == old {
            source.placed = new;
        }
    }
    Ok(())
}

/// The canonical form of a body, computed once.
fn canonical_body(
    set: &mut ShapeSet,
    body: Body,
    done: &mut HashMap<Body, Body>,
) -> KernelResult<Body> {
    if let Some(&new) = done.get(&body) {
        return Ok(new);
    }
    let new = match body {
        Body::Solid(id) => match canonical::solid(&mut set.store, id)? {
            Some(copy) => Body::Solid(copy),
            None => body,
        },
        Body::Shell(_) => body,
    };
    if new != body {
        carry_faces(set, body, new)?;
    }
    done.insert(body, new);
    Ok(new)
}

fn item(body: Body) -> StepItem {
    match body {
        Body::Solid(id) => StepItem::Solid(id),
        Body::Shell(id) => StepItem::Shell(id),
    }
}

/// One occurrence of the tree being written.
struct Node {
    step: StepOccurrence,
    children: Vec<usize>,
    bodies: Vec<Leaf>,
}

/// One part under its occurrence.
struct Leaf {
    body: StepBody,
    /// Colours of each occurrence on the path, by depth.
    colors: Vec<Option<ColorRgb>>,
    face_colors: Vec<(FaceId, ColorRgb)>,
    materials: Vec<occt_io::StepMaterial>,
}

#[derive(Default)]
struct Tree {
    nodes: Vec<Node>,
    by_id: HashMap<u64, usize>,
    /// Roots in order of appearance: a node, or a part outside any assembly.
    roots: Vec<Root>,
}

enum Root {
    Node(usize),
    Part(Box<(String, Leaf)>),
}

impl Tree {
    fn add(&mut self, path: &[StepOccurrence], leaf: Leaf) {
        let mut parent: Option<usize> = None;
        for step in path {
            let next = match self.by_id.get(&step.id) {
                Some(&index) => index,
                None => {
                    let index = self.nodes.len();
                    self.nodes.push(Node {
                        step: step.clone(),
                        children: Vec::new(),
                        bodies: Vec::new(),
                    });
                    self.by_id.insert(step.id, index);
                    match parent {
                        Some(parent) => self.nodes[parent].children.push(index),
                        None => self.roots.push(Root::Node(index)),
                    }
                    index
                }
            };
            parent = Some(next);
        }
        if let Some(index) = parent {
            self.nodes[index].bodies.push(leaf);
        }
    }
}

struct Emitted {
    model: StepModel,
    /// Products by everything that distinguishes them.
    known: HashMap<String, usize>,
}

impl Emitted {
    fn add(&mut self, definition: u64, product: StepProduct) -> usize {
        let bodies: Vec<_> = product
            .bodies
            .iter()
            .map(|b| (b.item, &b.name, b.color, &b.layers))
            .collect();
        let uses: Vec<_> = product
            .uses
            .iter()
            .map(|u| (u.product, &u.name, u.placement, &u.colors, &u.face_colors))
            .collect();
        let key = format!(
            "{definition} {:?} {:?} {bodies:?} {uses:?}",
            product.name, product.materials
        );
        *self.known.entry(key).or_insert_with(|| {
            self.model.products.push(product);
            self.model.products.len() - 1
        })
    }

    /// The product of a node, and the bodies below it with their colours by
    /// depth.
    #[allow(clippy::type_complexity)]
    fn node(
        &mut self,
        tree: &Tree,
        index: usize,
        depth: usize,
    ) -> (usize, Vec<(StepItem, Vec<Option<ColorRgb>>)>) {
        let node = &tree.nodes[index];
        let mut product = StepProduct {
            name: node.step.product.clone(),
            ..StepProduct::default()
        };
        let mut below = Vec::new();
        for leaf in &node.bodies {
            if product.materials.is_empty() {
                product.materials.clone_from(&leaf.materials);
            }
            product.bodies.push(leaf.body.clone());
            below.push((leaf.body.item, leaf.colors.clone()));
        }
        for &child in &node.children {
            let (used, bodies) = self.node(tree, child, depth + 1);
            let step = &tree.nodes[child].step;
            let colors = bodies
                .iter()
                .filter_map(|(item, colors)| {
                    colors.get(depth + 1).copied().flatten().map(|c| (*item, c))
                })
                .collect();
            let leaves = &tree.nodes[child].bodies;
            let name = leaves
                .first()
                .map(|leaf| &leaf.body.name)
                .filter(|n| !n.is_empty())
                .unwrap_or(&step.name);
            product.uses.push(StepUse {
                name: name.clone(),
                product: used,
                placement: step.placement,
                colors,
                face_colors: leaves.iter().flat_map(|l| l.face_colors.clone()).collect(),
            });
            below.extend(bodies);
        }
        // A part takes the name of its occurrence; a shared product must not.
        for body in &mut product.bodies {
            body.name.clone_from(&product.name);
        }
        (self.add(node.step.definition, product), below)
    }
}

fn localised(values: StepValidation, placement: Trsf) -> Option<StepValidation> {
    let inverse = placement.try_inverse()?;
    Some(StepValidation {
        centroid: values.centroid.map(|c: Point3| inverse.apply_point(c)),
        ..values
    })
}

/// The STEP model of `parts`, with the structure and attributes they came with.
pub(super) fn model(
    set: &mut ShapeSet,
    parts: std::ops::Range<usize>,
    wires: Vec<WireId>,
) -> KernelResult<StepModel> {
    let mut tree = Tree::default();
    let mut face_colors = HashMap::new();
    let mut face_layers: BTreeMap<String, Vec<FaceId>> = BTreeMap::new();
    let mut rebuilt = HashMap::new();
    let count = parts.len();
    for (number, index) in parts.enumerate() {
        let part = set.parts[index].clone();
        let details = set.details.get(&index).cloned().unwrap_or_default();
        // A part whose body was replaced keeps nothing tied to the geometry.
        let intact = details.source.as_ref().filter(|s| s.placed == part.body);
        let stale = details.source.is_some() && intact.is_none();
        let path = intact.map_or(&[][..], |s| &s.path[..]);
        let geometry = match intact {
            Some(source) if !path.is_empty() => {
                canonical_body(set, source.definition, &mut rebuilt)?
            }
            _ => part.body,
        };
        let placed = faces(set, part.body)?;
        let local = faces(set, geometry)?;
        let nested = path.len() > 1;
        let mut overrides = Vec::new();
        for (&from, &to) in placed.iter().zip(&local) {
            let effective = set.face_colors.get(&from).copied();
            let own = set.definition_face_colors.get(&to).copied();
            match (nested, effective) {
                (true, Some(color)) if own != Some(color) => {
                    if let Some(own) = own {
                        face_colors.insert(to, own);
                    }
                    overrides.push((to, color));
                }
                (_, Some(color)) => {
                    face_colors.insert(to, color);
                }
                _ => {}
            }
            for layer in set.face_layers.get(&from).into_iter().flatten() {
                let list = face_layers.entry(layer.clone()).or_default();
                if !list.contains(&to) {
                    list.push(to);
                }
            }
        }
        let loaded = intact.is_some_and(|s| s.color == part.color);
        let (color, colors) = match intact {
            Some(source) if nested && loaded => (
                source.own_color,
                source.path.iter().map(|o| o.color).collect(),
            ),
            Some(source) if nested => {
                let mut colors = vec![None; path.len()];
                colors[path.len() - 1] = part.color;
                (source.own_color, colors)
            }
            _ => (part.color, Vec::new()),
        };
        let validation = match details.validation {
            Some(_) if stale => None,
            Some(values) if !path.is_empty() => localised(values, part.placement),
            values => values,
        };
        let name = if part.name.is_empty() && count > 1 {
            format!("part {}", number + 1)
        } else {
            part.name.clone()
        };
        let leaf = Leaf {
            body: StepBody {
                item: item(geometry),
                name: name.clone(),
                color,
                layers: details.layers,
                validation,
            },
            colors,
            face_colors: overrides,
            materials: details.materials,
        };
        if path.is_empty() {
            tree.roots.push(Root::Part(Box::new((name, leaf))));
        } else {
            tree.add(path, leaf);
        }
    }
    let mut out = Emitted {
        model: StepModel {
            face_colors,
            face_layers,
            wires,
            ..StepModel::default()
        },
        known: HashMap::new(),
    };
    for root in &tree.roots {
        let index = match root {
            Root::Node(node) => out.node(&tree, *node, 0).0,
            Root::Part(part) => {
                let (name, leaf) = part.as_ref();
                out.model.products.push(StepProduct {
                    name: name.clone(),
                    materials: leaf.materials.clone(),
                    bodies: vec![leaf.body.clone()],
                    uses: Vec::new(),
                });
                out.model.products.len() - 1
            }
        };
        if !out.model.roots.contains(&index) {
            out.model.roots.push(index);
        }
    }
    Ok(out.model)
}
