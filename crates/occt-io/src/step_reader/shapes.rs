//! Whole-file shapes: placed solids, surface models, tessellations and CSG
//! descriptions together with their names, colours, layers and materials.

use std::collections::{BTreeMap, HashMap};

use occt_core::{KernelResult, TriangleMesh};
use occt_math::{Point3, Trsf};
use occt_topo::{BRepStore, ColorRgb, FaceId, ShellId, Solid, SolidId, WireId, transform_solid};

use super::args::{Args, parse_ref_list, unsupported};
use super::attrs::{StepMaterial, StyleIndex, product_materials, unquote};
use super::csg::StepCsg;
use super::meta::{StepValidation, Target, entity_label, unit_names, validation_properties};
use super::scene::{Placed, is_csg_item, is_surface_item, placed_items};
use super::wire::{is_wire_item, moved_wire};
use super::{StepDocument, StepEntity, StepLoader, is_solid, lexer, no_solids};
use crate::step_units::invalid;

/// Triangles of a tessellated item. Never exact geometry.
#[derive(Debug, Clone, PartialEq)]
pub struct StepMesh {
    pub mesh: TriangleMesh,
    /// A `TESSELLATED_SOLID`, which claims to bound a volume.
    pub solid: bool,
}

/// A CSG or swept solid left to the caller to build.
#[derive(Debug, Clone, PartialEq)]
pub struct StepCsgSolid {
    pub recipe: StepCsg,
}

/// One product occurrence above a body of an assembly file.
#[derive(Debug, Clone, PartialEq)]
pub struct StepOccurrence {
    /// Distinct for every placed occurrence of one file.
    pub id: u64,
    pub name: String,
    pub product: String,
    /// Equal for all occurrences of one product.
    pub definition: u64,
    /// Placement in the parent occurrence.
    pub placement: Trsf,
    /// Colour this occurrence gives the body, over the body's own.
    pub color: Option<ColorRgb>,
}

/// What a file says about one solid, shell, mesh or CSG solid.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct StepInfo {
    pub name: String,
    pub color: Option<ColorRgb>,
    pub materials: Vec<StepMaterial>,
    /// Occurrence placement already applied to the geometry.
    pub placement: Trsf,
    /// Declared validation properties, placed like the geometry.
    pub validation: Option<StepValidation>,
    /// The colour of the item itself, without any occurrence colour.
    pub own_color: Option<ColorRgb>,
    /// The assembly occurrences from the root down to the body's product.
    pub path: Vec<StepOccurrence>,
}

/// Indices into the lists of [`StepShapes`] assigned to a presentation layer.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct StepLayer {
    pub solids: Vec<usize>,
    pub shells: Vec<usize>,
    pub meshes: Vec<usize>,
    pub faces: Vec<FaceId>,
}

/// Everything with faces that a file describes, in millimetres.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct StepShapes {
    pub solids: Vec<SolidId>,
    /// Shells of `SHELL_BASED_SURFACE_MODEL` items, open or closed.
    pub shells: Vec<ShellId>,
    /// AP242 tessellated geometry, which is not exact.
    pub meshes: Vec<StepMesh>,
    pub csg: Vec<StepCsgSolid>,
    /// Wires of curve sets and wireframe models.
    pub wires: Vec<WireId>,
    pub wire_info: Vec<StepInfo>,
    /// Parallel to `solids`, `shells`, `meshes` and `csg`.
    pub solid_info: Vec<StepInfo>,
    pub shell_info: Vec<StepInfo>,
    pub mesh_info: Vec<StepInfo>,
    pub csg_info: Vec<StepInfo>,
    pub face_colors: HashMap<FaceId, ColorRgb>,
    /// `solids` and `shells` before placement, shared between occurrences.
    /// Their faces are in the order of the placed ones.
    pub solid_definitions: Vec<SolidId>,
    pub shell_definitions: Vec<ShellId>,
    /// Colours of definition faces themselves, without occurrence colours.
    pub definition_face_colors: HashMap<FaceId, ColorRgb>,
    pub layers: BTreeMap<String, StepLayer>,
    /// Length and plane angle units named by the file.
    pub length_units: Vec<String>,
    pub angle_units: Vec<String>,
    /// Names, colours, layers or properties that could not be read. They never
    /// affect the geometry.
    pub warnings: Vec<String>,
}

/// One declared validation value beside the value of the loaded geometry.
#[derive(Debug, Clone, PartialEq)]
pub struct StepValidationCheck {
    /// Index into `solids`, or into `shells` for an area of a surface model.
    pub index: usize,
    pub solid: bool,
    pub quantity: &'static str,
    pub declared: f64,
    pub computed: f64,
    /// For the centroid, the distance over the cube root of the volume.
    pub relative_error: f64,
}

fn check(
    index: usize,
    solid: bool,
    quantity: &'static str,
    declared: f64,
    computed: f64,
) -> StepValidationCheck {
    StepValidationCheck {
        index,
        solid,
        quantity,
        declared,
        computed,
        relative_error: (computed - declared).abs() / declared.abs().max(1e-300),
    }
}

impl StepShapes {
    /// Compares declared validation properties with exact values of the loaded
    /// geometry.
    pub fn check_validation(&self, store: &BRepStore) -> KernelResult<Vec<StepValidationCheck>> {
        let mut out = Vec::new();
        for (index, (&id, info)) in self.solids.iter().zip(&self.solid_info).enumerate() {
            let Some(declared) = info.validation else {
                continue;
            };
            let found = crate::trim_props::solid_properties(store, id)?;
            if let Some(v) = declared.volume {
                out.push(check(index, true, "volume", v, found.volume));
            }
            if let Some(a) = declared.area {
                out.push(check(index, true, "area", a, found.area));
            }
            if let Some(c) = declared.centroid {
                let centre: Point3 = crate::trim_props::solid_centroid(store, id)?;
                let distance = centre.distance(c);
                out.push(StepValidationCheck {
                    index,
                    solid: true,
                    quantity: "centroid",
                    declared: 0.0,
                    computed: distance,
                    relative_error: distance / found.volume.abs().cbrt().max(1e-12),
                });
            }
        }
        for (index, (&id, info)) in self.shells.iter().zip(&self.shell_info).enumerate() {
            if let Some(a) = info.validation.and_then(|v| v.area) {
                let found = crate::trim_props::shell_properties(store, id)?;
                out.push(check(index, false, "area", a, found.area));
            }
        }
        Ok(out)
    }
}

/// The faces of a loaded item with the STEP instances they came from.
type Faces = Vec<(FaceId, u64)>;

/// One loaded item, before placement.
enum Loaded {
    Solid(SolidId, Faces),
    Shells(Vec<(ShellId, u64, Faces)>),
    Mesh(StepMesh),
    Csg(StepCsg),
    Wires(Vec<WireId>),
}

struct Builder<'a, 's> {
    loader: StepLoader<'a>,
    store: &'s mut BRepStore,
    styles: StyleIndex,
    cache: HashMap<u64, Loaded>,
    shapes: StepShapes,
    /// Step items and faces to their places in the result, for layers.
    solid_items: HashMap<u64, Vec<usize>>,
    shell_items: HashMap<u64, Vec<usize>>,
    mesh_items: HashMap<u64, Vec<usize>>,
    face_items: HashMap<u64, Vec<FaceId>>,
    /// The first curve set that could not be read.
    wire_error: Option<occt_core::KernelError>,
}

impl Builder<'_, '_> {
    /// The faces of shells with the STEP instances they came from.
    fn faces(&self, shells: &[ShellId]) -> KernelResult<Vec<(FaceId, u64)>> {
        let known: HashMap<FaceId, u64> = self.loader.face_ids().map(|(s, f)| (f, s)).collect();
        let mut out = Vec::new();
        for &shell in shells {
            for face in &self.store.shell(shell)?.faces {
                out.push((face.id, known.get(&face.id).copied().unwrap_or(0)));
            }
        }
        Ok(out)
    }

    fn load(&mut self, placed: &Placed) -> KernelResult<()> {
        if self.cache.contains_key(&placed.item) {
            return Ok(());
        }
        let e = self.loader.entity(placed.item)?;
        let units = placed
            .rep
            .and_then(|rep| self.loader.contexts.reps.get(&rep).copied())
            .or(self.loader.contexts.fallback)
            .unwrap_or_default();
        let loaded = if is_solid(e) {
            let id = self.loader.load_solid(e, self.store)?;
            let solid = self.store.solid(id)?;
            let mut shells = vec![solid.outer_shell];
            shells.extend_from_slice(&solid.inner_shells);
            Loaded::Solid(id, self.faces(&shells)?)
        } else if e.entity_type == "SHELL_BASED_SURFACE_MODEL" {
            self.loader.use_solid_units(e.id);
            let mut shells = Vec::new();
            for shell in Args::of(e).ids(1)? {
                let id = self.loader.load_shell(shell, self.store, 0)?;
                shells.push((id, shell, self.faces(&[id])?));
            }
            Loaded::Shells(shells)
        } else if is_surface_item(e) {
            self.loader.use_units(units);
            Loaded::Mesh(StepMesh {
                mesh: self.loader.tessellation(e.id)?,
                solid: e.entity_type == "TESSELLATED_SOLID",
            })
        } else if is_csg_item(e) {
            self.loader.use_units(units);
            Loaded::Csg(self.loader.csg(e.id, self.store, 0)?)
        } else if is_wire_item(e) {
            self.loader.use_units(units);
            // Supplemental curves must not lose the bodies of the file.
            match self.loader.wire_item(e, self.store) {
                Ok(wires) => Loaded::Wires(wires),
                Err(error) => {
                    self.shapes
                        .warnings
                        .push(format!("curves of #{}: {error}", e.id));
                    self.wire_error.get_or_insert(error);
                    Loaded::Wires(Vec::new())
                }
            }
        } else {
            return Err(unsupported("solid", e));
        };
        self.cache.insert(placed.item, loaded);
        Ok(())
    }

    fn info(&self, placed: &Placed, e: &StepEntity, fallback: &str) -> StepInfo {
        let name = placed.occurrence.clone().unwrap_or_else(|| {
            let own = entity_label(e);
            if own.is_empty() {
                fallback.to_owned()
            } else {
                own
            }
        });
        let mapped = placed
            .mapped
            .and_then(|m| self.styles.items.get(&m).copied());
        let own_color = self.styles.items.get(&e.id).copied();
        let path: Vec<StepOccurrence> = placed
            .path
            .iter()
            .map(|node| StepOccurrence {
                id: node.id,
                name: node.name.clone(),
                product: node.product.clone(),
                definition: node.definition,
                placement: node.placement,
                color: self.styles.occurrence_color(e.id, node.context),
            })
            .collect();
        // The nearest occurrence colour, then the item's, then an outer one.
        let color = mapped
            .or_else(|| self.styles.color_for(e.id, placed.context))
            .or_else(|| path.iter().rev().find_map(|node| node.color));
        StepInfo {
            name,
            color,
            materials: Vec::new(),
            placement: placed.transform,
            validation: None,
            own_color: mapped.or(own_color),
            path,
        }
    }

    fn color_faces(&mut self, placed: &Placed, from: &[(FaceId, u64)], to: &[FaceId]) {
        for (&(_, step), &face) in from.iter().zip(to) {
            if let Some(color) = self.styles.color_for(step, placed.context) {
                self.shapes.face_colors.insert(face, color);
            }
            let listed = self.face_items.entry(step).or_default();
            if !listed.contains(&face) {
                listed.push(face);
            }
        }
    }

    fn placed_solid(&mut self, id: SolidId, t: &Trsf) -> KernelResult<SolidId> {
        if *t == Trsf::IDENTITY {
            Ok(id)
        } else {
            transform_solid(self.store, id, t)
        }
    }

    /// Records the colours of definition faces, which every occurrence shares.
    fn color_definition(&mut self, faces: &[(FaceId, u64)]) {
        for &(face, step) in faces {
            if let Some(&color) = self.styles.items.get(&step) {
                self.shapes.definition_face_colors.insert(face, color);
            }
        }
    }

    /// Adds one occurrence; returns where it went.
    fn emit(&mut self, placed: &Placed, product_name: &str) -> KernelResult<()> {
        self.load(placed)?;
        let e = self.loader.entity(placed.item)?;
        let info = self.info(placed, e, product_name);
        let Some(loaded) = self.cache.remove(&placed.item) else {
            return Err(invalid("internal: item was not loaded"));
        };
        match &loaded {
            Loaded::Solid(id, faces) => {
                let solid = self.placed_solid(*id, &placed.transform)?;
                let mut to: Vec<FaceId> = Vec::with_capacity(faces.len());
                let body = self.store.solid(solid)?;
                for shell in std::iter::once(&body.outer_shell).chain(&body.inner_shells) {
                    to.extend(self.store.shell(*shell)?.faces.iter().map(|f| f.id));
                }
                self.color_faces(placed, faces, &to);
                self.color_definition(faces);
                self.shapes.solid_definitions.push(*id);
                let index = self.shapes.solids.len();
                self.solid_items.entry(placed.item).or_default().push(index);
                self.shapes.solids.push(solid);
                self.shapes.solid_info.push(info);
            }
            Loaded::Shells(shells) => {
                for (id, step_shell, faces) in shells {
                    let shell = if placed.transform == Trsf::IDENTITY {
                        *id
                    } else {
                        let holder = self.store.add_solid(Solid::new(*id, Vec::new()));
                        let moved = transform_solid(self.store, holder, &placed.transform)?;
                        self.store.solid(moved)?.outer_shell
                    };
                    let to: Vec<FaceId> = self
                        .store
                        .shell(shell)?
                        .faces
                        .iter()
                        .map(|f| f.id)
                        .collect();
                    self.color_faces(placed, faces, &to);
                    self.color_definition(faces);
                    self.shapes.shell_definitions.push(*id);
                    let mut info = info.clone();
                    info.color = info
                        .color
                        .or_else(|| self.styles.color_for(*step_shell, placed.context));
                    info.own_color = info
                        .own_color
                        .or_else(|| self.styles.items.get(step_shell).copied());
                    let index = self.shapes.shells.len();
                    self.shell_items.entry(placed.item).or_default().push(index);
                    self.shapes.shells.push(shell);
                    self.shapes.shell_info.push(info);
                }
            }
            Loaded::Mesh(mesh) => {
                let mut mesh = mesh.clone();
                let t = placed.transform;
                for p in &mut mesh.mesh.positions {
                    *p = t.apply_point(*p);
                }
                for n in &mut mesh.mesh.normals {
                    *n = t.apply_vec(*n);
                }
                let index = self.shapes.meshes.len();
                self.mesh_items.entry(placed.item).or_default().push(index);
                self.shapes.meshes.push(mesh);
                self.shapes.mesh_info.push(info);
            }
            Loaded::Csg(recipe) => {
                let recipe = if placed.transform == Trsf::IDENTITY {
                    recipe.clone()
                } else {
                    recipe.moved(&placed.transform).ok_or_else(|| {
                        unsupported("placement of a CSG solid with B-Rep operands", e)
                    })?
                };
                self.shapes.csg.push(StepCsgSolid { recipe });
                self.shapes.csg_info.push(info);
            }
            Loaded::Wires(wires) => {
                for &wire in wires {
                    let wire = if placed.transform == Trsf::IDENTITY {
                        wire
                    } else {
                        moved_wire(self.store, wire, placed.transform)?
                    };
                    self.shapes.wires.push(wire);
                    self.shapes.wire_info.push(info.clone());
                }
            }
        }
        self.cache.insert(placed.item, loaded);
        Ok(())
    }

    fn layers(&mut self, doc: &StepDocument) -> KernelResult<()> {
        for e in doc
            .entities
            .iter()
            .filter(|e| e.entity_type == "PRESENTATION_LAYER_ASSIGNMENT")
        {
            let args = Args::of(e);
            let layer = self.shapes.layers.entry(unquote(args.raw(0)?)).or_default();
            for id in parse_ref_list(args.raw(2)?)? {
                let add = |into: &mut Vec<usize>, from: &HashMap<u64, Vec<usize>>| {
                    for &i in from.get(&id).into_iter().flatten() {
                        if !into.contains(&i) {
                            into.push(i);
                        }
                    }
                };
                add(&mut layer.solids, &self.solid_items);
                add(&mut layer.shells, &self.shell_items);
                add(&mut layer.meshes, &self.mesh_items);
                for &face in self.face_items.get(&id).into_iter().flatten() {
                    if !layer.faces.contains(&face) {
                        layer.faces.push(face);
                    }
                }
            }
        }
        Ok(())
    }

    /// Materials and validation properties, by item and product definition.
    fn properties(&mut self, doc: &StepDocument, placed: &[Placed]) {
        // One unreadable kind of property must not hide the other.
        let materials =
            product_materials(&self.loader.entities, &doc.entities).unwrap_or_else(|error| {
                self.shapes.warnings.push(format!("materials: {error}"));
                HashMap::new()
            });
        let validation =
            validation_properties(&self.loader, &doc.entities).unwrap_or_else(|error| {
                self.shapes
                    .warnings
                    .push(format!("validation properties: {error}"));
                Vec::new()
            });
        let mut bodies: HashMap<u64, Vec<u64>> = HashMap::new();
        for p in placed {
            if let Some(product) = p.product {
                let items = bodies.entry(product).or_default();
                if !items.contains(&p.item) {
                    items.push(p.item);
                }
            }
        }
        let mut described: HashMap<u64, StepValidation> = HashMap::new();
        for (target, values) in validation {
            let item = match target {
                Target::Item(item) => item,
                // A product value describes its single body, if it has one.
                Target::Product(product) => match bodies.get(&product).map(Vec::as_slice) {
                    Some([item]) => *item,
                    _ => continue,
                },
            };
            described.entry(item).or_insert(values);
        }
        let mut solid = 0;
        let mut shell = 0;
        let mut mesh = 0;
        let mut csg = 0;
        for p in placed {
            let found = p
                .product
                .and_then(|d| materials.get(&d))
                .cloned()
                .unwrap_or_default();
            let declared = described.get(&p.item).map(|v| StepValidation {
                centroid: v.centroid.map(|c| p.transform.apply_point(c)),
                ..*v
            });
            let (list, next, count) = match self.cache.get(&p.item) {
                Some(Loaded::Solid(..)) => (&mut self.shapes.solid_info, &mut solid, 1),
                Some(Loaded::Shells(s)) => (&mut self.shapes.shell_info, &mut shell, s.len()),
                Some(Loaded::Mesh(_)) => (&mut self.shapes.mesh_info, &mut mesh, 1),
                Some(Loaded::Csg(_)) => (&mut self.shapes.csg_info, &mut csg, 1),
                Some(Loaded::Wires(_)) | None => continue,
            };
            for info in list.iter_mut().skip(*next).take(count) {
                info.materials.clone_from(&found);
                info.validation = declared;
            }
            *next += count;
        }
    }
}

impl StepDocument {
    /// As [`read_step_shapes`], reusing a parsed document.
    pub fn load_shapes(&self, store: &mut BRepStore) -> KernelResult<StepShapes> {
        let mut loader = StepLoader::new(self)?;
        let mut warnings = Vec::new();
        let styles = StyleIndex::from_loader(&loader, &self.entities).unwrap_or_else(|error| {
            warnings.push(format!("colours: {error}"));
            StyleIndex {
                items: HashMap::new(),
                overrides: HashMap::new(),
            }
        });
        let placed = placed_items(self, &mut loader)?;
        // Name each product through the definitions that place nothing.
        let names = super::tree::product_graph(&loader, &self.entities)
            .map(|graph| graph.products)
            .unwrap_or_else(|error| {
                warnings.push(format!("product names: {error}"));
                HashMap::new()
            });
        let (length_units, angle_units) = unit_names(&loader.contexts);
        let mut builder = Builder {
            loader,
            store,
            styles,
            cache: HashMap::new(),
            shapes: StepShapes {
                length_units,
                angle_units,
                warnings,
                ..StepShapes::default()
            },
            solid_items: HashMap::new(),
            shell_items: HashMap::new(),
            mesh_items: HashMap::new(),
            face_items: HashMap::new(),
            wire_error: None,
        };
        for p in &placed {
            let name = p
                .product
                .and_then(|d| names.get(&d))
                .map_or("", |d| d.name.as_str());
            builder.emit(p, name)?;
        }
        builder.properties(self, &placed);
        if let Err(error) = builder.layers(self) {
            builder.shapes.warnings.push(format!("layers: {error}"));
        }
        let shapes = builder.shapes;
        if shapes.wires.is_empty()
            && shapes.solids.is_empty()
            && shapes.shells.is_empty()
            && shapes.meshes.is_empty()
            && shapes.csg.is_empty()
        {
            return Err(builder.wire_error.unwrap_or_else(|| no_solids(self)));
        }
        Ok(shapes)
    }

    pub(super) fn has_mapped_items(&self) -> bool {
        self.entities.iter().any(|e| e.entity_type == "MAPPED_ITEM")
    }
}

/// Loads solids, surface models, tessellations and CSG descriptions, placed by
/// their product tree or mapped items.
pub fn read_step_shapes(input: &str, store: &mut BRepStore) -> KernelResult<StepShapes> {
    lexer::parse_exchange(input)?.load_shapes(store)
}

/// The solids of a mapped-item file, or of an assembly that also holds surfaces.
pub(super) fn placed_solids(
    doc: &StepDocument,
    store: &mut BRepStore,
) -> KernelResult<Vec<SolidId>> {
    Ok(doc.load_shapes(store)?.solids)
}
