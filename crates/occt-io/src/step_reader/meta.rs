//! Names, product links, units and AP242 validation properties.

use std::collections::{HashMap, HashSet};
use std::f64::consts::PI;

use occt_core::KernelResult;
use occt_math::Point3;

use super::args::{Args, parse_ref_list};
use super::attrs::unquote;
use super::tree::reference;
use super::{StepEntity, StepLoader, parse_f64, parse_ref, split_top_level_args};
use crate::step_units::{Contexts, Units, component, field, invalid, scale};

/// Volume, area and centre of volume a file declares for a shape, in millimetres.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct StepValidation {
    pub volume: Option<f64>,
    pub area: Option<f64>,
    pub centroid: Option<Point3>,
}

impl StepValidation {
    fn merge(&mut self, other: Self) {
        self.volume = other.volume.or(self.volume);
        self.area = other.area.or(self.area);
        self.centroid = other.centroid.or(self.centroid);
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(super) enum Target {
    Item(u64),
    Product(u64),
}

/// The first name of an entity, or nothing.
pub(super) fn entity_label(e: &StepEntity) -> String {
    split_top_level_args(&e.params)
        .first()
        .map_or_else(String::new, |s| unquote(s))
}

/// Length unit names of the representation contexts.
pub(super) fn unit_names(contexts: &Contexts) -> (Vec<String>, Vec<String>) {
    let mut all: Vec<(u64, Units)> = contexts.reps.iter().map(|(&k, &v)| (k, v)).collect();
    all.sort_by_key(|&(id, _)| id);
    let mut units: Vec<Units> = all.into_iter().map(|(_, u)| u).collect();
    units.extend(contexts.fallback);
    let (mut lengths, mut angles) = (Vec::new(), Vec::new());
    for u in units {
        let length = [
            (1.0, "mm"),
            (10.0, "cm"),
            (1000.0, "m"),
            (25.4, "inch"),
            (304.8, "foot"),
        ]
        .iter()
        .find(|(mm, _)| (u.mm - mm).abs() <= 1e-9 * mm)
        .map_or_else(|| format!("{} mm", u.mm), |(_, n)| (*n).to_owned());
        let angle = if (u.rad - 1.0).abs() <= 1e-12 {
            "radian".to_owned()
        } else if (u.rad - PI / 180.0).abs() <= 1e-9 {
            "degree".to_owned()
        } else {
            format!("{} rad", u.rad)
        };
        if !lengths.contains(&length) {
            lengths.push(length);
        }
        if !angles.contains(&angle) {
            angles.push(angle);
        }
    }
    (lengths, angles)
}

/// The product definition behind a property's definition entity.
fn product_of(loader: &StepLoader<'_>, id: u64) -> Option<u64> {
    let e = loader.entity(id).ok()?;
    match e.entity_type.as_str() {
        "PRODUCT_DEFINITION" => Some(id),
        "PRODUCT_DEFINITION_SHAPE" => {
            let inner = reference(e, 2).ok()?;
            let inner = loader.entity(inner).ok()?;
            (inner.entity_type == "PRODUCT_DEFINITION").then_some(inner.id)
        }
        _ => None,
    }
}

/// Representation items a shape aspect stands for, from its own representation.
fn aspect_items(
    loader: &StepLoader<'_>,
    entities: &[StepEntity],
) -> KernelResult<HashMap<u64, Vec<u64>>> {
    let mut represented: HashMap<u64, u64> = HashMap::new();
    for e in entities {
        if e.entity_type == "SHAPE_DEFINITION_REPRESENTATION" {
            represented.insert(reference(e, 0)?, reference(e, 1)?);
        }
    }
    let mut out: HashMap<u64, Vec<u64>> = HashMap::new();
    for e in entities
        .iter()
        .filter(|e| e.entity_type == "PROPERTY_DEFINITION")
    {
        let Some(&rep) = represented.get(&e.id) else {
            continue;
        };
        let definition = reference(e, 2)?;
        if loader.entity(definition)?.entity_type != "SHAPE_ASPECT" {
            continue;
        }
        let items = parse_ref_list(Args::of(loader.entity(rep)?).raw(1)?)?;
        out.entry(definition).or_default().extend(items);
    }
    // AP242 names the item of an aspect directly.
    for e in entities.iter().filter(|e| {
        matches!(
            e.entity_type.as_str(),
            "GEOMETRIC_ITEM_SPECIFIC_USAGE" | "ITEM_IDENTIFIED_REPRESENTATION_USAGE"
        )
    }) {
        let args = Args::of(e);
        if let (Ok(aspect), Ok(item)) = (args.id_at(2), args.id_at(4)) {
            out.entry(aspect).or_default().push(item);
        }
    }
    Ok(out)
}

/// The factor turning a value in `unit` into millimetres to the `power`.
fn measure_factor(
    loader: &StepLoader<'_>,
    unit: u64,
    power: i32,
    context_mm: f64,
) -> KernelResult<f64> {
    let e = loader.entity(unit)?;
    if e.entity_type != "DERIVED_UNIT" {
        return Ok(context_mm.powi(power));
    }
    let mut factor = 1.0;
    for element in parse_ref_list(Args::of(e).raw(0)?)? {
        let element = Args::of(loader.entity(element)?);
        let base = loader.entity(element.id_at(0)?)?;
        if component(base, "LENGTH_UNIT").is_none() {
            return Err(invalid("validation property with a non-length unit"));
        }
        let mm = scale(&loader.entities, base, true, 0)?;
        factor *= mm.powf(element.number(1)?);
    }
    Ok(factor)
}

fn representation_values(
    loader: &StepLoader<'_>,
    rep: &StepEntity,
) -> KernelResult<StepValidation> {
    let args = Args::of(rep);
    let context = loader.contexts.fallback.unwrap_or_default();
    let units = loader
        .contexts
        .reps
        .get(&rep.id)
        .copied()
        .unwrap_or_else(|| representation_units(loader, &args).unwrap_or(context));
    let mut out = StepValidation::default();
    for item in args.ids(1)? {
        let item = loader.entity(item)?;
        match item.entity_type.as_str() {
            "MEASURE_REPRESENTATION_ITEM" => {
                let args = Args::of(item);
                let typed = args.raw(1)?;
                let Some((kind, value)) = typed.split_once('(') else {
                    continue;
                };
                let power = match kind.trim() {
                    "VOLUME_MEASURE" => 3,
                    "AREA_MEASURE" => 2,
                    _ => continue,
                };
                let value = parse_f64(value.trim_end_matches(')'), "validation property")?;
                let value = value * measure_factor(loader, args.id_at(2)?, power, units.mm)?;
                if power == 3 {
                    out.volume = Some(value);
                } else {
                    out.area = Some(value);
                }
            }
            "CARTESIAN_POINT" => {
                let t = super::args::parse_vec3_tuple(&item.params)?;
                out.centroid = Some(Point3::new(
                    t[0] * units.mm,
                    t[1] * units.mm,
                    t[2] * units.mm,
                ));
            }
            _ => {}
        }
    }
    Ok(out)
}

/// Units of a representation that is not a shape representation: those of a
/// shape representation sharing its context.
fn representation_units(loader: &StepLoader<'_>, args: &Args<'_>) -> Option<Units> {
    let context = args.id_at(2).ok()?;
    loader
        .contexts
        .reps
        .iter()
        .find(|&(&rep, _)| {
            loader
                .entity(rep)
                .ok()
                .and_then(|e| Args::of(e).id_at(2).ok())
                == Some(context)
        })
        .map(|(_, &u)| u)
}

/// Geometric validation properties by the item or product they describe.
pub(super) fn validation_properties(
    loader: &StepLoader<'_>,
    entities: &[StepEntity],
) -> KernelResult<Vec<(Target, StepValidation)>> {
    let mut links = Vec::new();
    for e in entities
        .iter()
        .filter(|e| e.entity_type == "PROPERTY_DEFINITION_REPRESENTATION")
    {
        let args = split_top_level_args(&e.params);
        let (Ok(property), Ok(rep)) = (parse_ref(field(&args, 0)?), parse_ref(field(&args, 1)?))
        else {
            continue;
        };
        let property = loader.entity(property)?;
        if property.entity_type == "PROPERTY_DEFINITION"
            && entity_label(property).eq_ignore_ascii_case("geometric validation property")
        {
            links.push((reference(property, 2)?, rep));
        }
    }
    if links.is_empty() {
        return Ok(Vec::new());
    }
    let aspects = aspect_items(loader, entities)?;
    let mut order = Vec::new();
    let mut found: HashMap<Target, StepValidation> = HashMap::new();
    for (definition, rep) in links {
        let values = representation_values(loader, loader.entity(rep)?)?;
        let entity = loader.entity(definition)?;
        let targets: Vec<Target> = if entity.entity_type == "SHAPE_ASPECT" {
            match aspects.get(&definition) {
                Some(items) => items.iter().map(|&i| Target::Item(i)).collect(),
                None => product_of(loader, reference(entity, 2)?)
                    .into_iter()
                    .map(Target::Product)
                    .collect(),
            }
        } else {
            product_of(loader, definition)
                .into_iter()
                .map(Target::Product)
                .collect()
        };
        let mut done = HashSet::new();
        for target in targets {
            if done.insert(target) {
                if !found.contains_key(&target) {
                    order.push(target);
                }
                found.entry(target).or_default().merge(values);
            }
        }
    }
    Ok(order.into_iter().map(|t| (t, found[&t])).collect())
}
