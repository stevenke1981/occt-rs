//! STEP representation contexts. Kernel coordinates use millimetres and radians.
use crate::step::{StepDocument, StepEntity};
use crate::step_reader::{parse_f64, parse_ref, parse_ref_list, split_top_level_args};
use occt_core::{KernelError, KernelResult};
use std::collections::HashMap;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum StepLengthUnit {
    #[default]
    Millimetre,
    Centimetre,
    Metre,
    Inch,
    Foot,
}

impl StepLengthUnit {
    #[must_use]
    pub const fn millimetres(self) -> f64 {
        match self {
            Self::Millimetre => 1.,
            Self::Centimetre => 10.,
            Self::Metre => 1000.,
            Self::Inch => 25.4,
            Self::Foot => 304.8,
        }
    }
}

pub(crate) fn invalid(detail: impl Into<String>) -> KernelError {
    KernelError::IoFormatError {
        format: "STEP",
        detail: detail.into(),
    }
}

pub(crate) fn field<'a>(args: &[&'a str], index: usize) -> KernelResult<&'a str> {
    args.get(index)
        .copied()
        .ok_or_else(|| invalid(format!("missing STEP parameter {}", index + 1)))
}

// Complex STEP entities consist of typed components inside an outer pair of
// parentheses. Match complete identifiers outside strings, including line wraps.
pub(crate) fn component<'a>(e: &'a StepEntity, key: &str) -> Option<&'a str> {
    if e.entity_type == key {
        return Some(&e.params);
    }
    if !e.entity_type.is_empty() {
        return None;
    }
    let mut rest = e.params.trim_start();
    while !rest.is_empty() {
        let open = rest.find('(')?;
        let name = rest[..open].trim();
        let mut depth = 0usize;
        let mut quoted = false;
        let mut end = None;
        for (i, c) in rest[open..].char_indices() {
            match c {
                '\'' => quoted = !quoted,
                '(' if !quoted => depth += 1,
                ')' if !quoted => {
                    depth = depth.checked_sub(1)?;
                    if depth == 0 {
                        end = Some(open + i);
                        break;
                    }
                }
                _ => {}
            }
        }
        let end = end?;
        if name == key {
            return Some(&rest[open + 1..end]);
        }
        rest = rest[end + 1..].trim_start();
    }
    None
}

const CONFUSION: f64 = 1e-7;
/// Larger declared uncertainties would make vertex matching meaningless.
const MAX_TOLERANCE: f64 = 0.1;

#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Units {
    pub mm: f64,
    pub rad: f64,
    /// Modelling tolerance in millimetres from the uncertainty measure.
    pub tol: f64,
}
impl Default for Units {
    fn default() -> Self {
        Self {
            mm: 1.,
            rad: 1.,
            tol: CONFUSION,
        }
    }
}

#[derive(Default)]
pub(crate) struct Contexts {
    pub reps: HashMap<u64, Units>,
    pub solids: HashMap<u64, Units>,
    pub fallback: Option<Units>,
}

type Index<'a> = HashMap<u64, &'a StepEntity>;

pub(crate) fn scale(
    index: &Index<'_>,
    unit: &StepEntity,
    length: bool,
    depth: u8,
) -> KernelResult<f64> {
    if depth > 12 {
        return Err(invalid("cyclic or excessively nested unit conversion"));
    }
    let kind = if length {
        "LENGTH_UNIT"
    } else {
        "PLANE_ANGLE_UNIT"
    };
    if component(unit, kind).is_none() {
        return Err(invalid("incompatible unit dimensions"));
    }
    if let Some(raw) = component(unit, "SI_UNIT") {
        let a = split_top_level_args(raw);
        let base = match (length, field(&a, 1)?) {
            (true, ".METRE.") => 1000.,
            (false, ".RADIAN.") => 1.,
            _ => return Err(invalid("unsupported SI base unit")),
        };
        let prefix = match field(&a, 0)? {
            "$" => 1.,
            ".MILLI." => 1e-3,
            ".CENTI." => 1e-2,
            ".DECI." => 1e-1,
            ".MICRO." => 1e-6,
            ".NANO." => 1e-9,
            ".KILO." => 1e3,
            ".HECTO." => 1e2,
            ".DECA." => 10.,
            ".MEGA." => 1e6,
            p => return Err(invalid(format!("unsupported SI prefix {p}"))),
        };
        return Ok(base * prefix);
    }
    let raw = component(unit, "CONVERSION_BASED_UNIT")
        .ok_or_else(|| invalid("unsupported unit definition"))?;
    let get = |raw: &str| -> KernelResult<&StepEntity> {
        let id = parse_ref(raw)?;
        index
            .get(&id)
            .copied()
            .ok_or_else(|| invalid(format!("unresolved unit reference #{id}")))
    };
    let measure = get(field(&split_top_level_args(raw), 1)?)?;
    let args = split_top_level_args(&measure.params);
    let value = field(&args, 0)?;
    let value = value
        .split_once('(')
        .and_then(|(_, v)| v.strip_suffix(')'))
        .unwrap_or(value);
    let factor =
        parse_f64(value, "unit factor")? * scale(index, get(field(&args, 1)?)?, length, depth + 1)?;
    if !factor.is_finite() || factor <= 0. {
        return Err(invalid("unit factor must be positive and finite"));
    }
    Ok(factor)
}

/// Declared length uncertainty of a context in millimetres.
fn uncertainty(index: &Index<'_>, context: &StepEntity, mm: f64) -> KernelResult<f64> {
    let Some(raw) = component(context, "GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT") else {
        return Ok(CONFUSION);
    };
    let mut tolerance = CONFUSION;
    for id in parse_ref_list(raw)? {
        let measure = index
            .get(&id)
            .ok_or_else(|| invalid(format!("missing uncertainty #{id}")))?;
        let args = split_top_level_args(&measure.params);
        let value = field(&args, 0)?;
        let Some(value) = value
            .strip_prefix("LENGTH_MEASURE(")
            .and_then(|v| v.strip_suffix(')'))
        else {
            continue;
        };
        let value = parse_f64(value, "uncertainty")? * mm;
        tolerance = tolerance.max(value.clamp(0.0, MAX_TOLERANCE));
    }
    Ok(tolerance)
}

impl Contexts {
    pub fn resolve(doc: &StepDocument, index: &Index<'_>) -> KernelResult<Self> {
        let mut by_context = HashMap::new();
        for e in &doc.entities {
            let Some(raw) = component(e, "GLOBAL_UNIT_ASSIGNED_CONTEXT") else {
                continue;
            };
            let mut units = Units::default();
            let mut length = false;
            let mut angle = false;
            for id in parse_ref_list(raw)? {
                let u = index
                    .get(&id)
                    .ok_or_else(|| invalid(format!("missing unit #{id}")))?;
                if component(u, "LENGTH_UNIT").is_some() {
                    if length {
                        return Err(invalid("multiple length units in one context"));
                    }
                    units.mm = scale(index, u, true, 0)?;
                    length = true;
                } else if component(u, "PLANE_ANGLE_UNIT").is_some() {
                    if angle {
                        return Err(invalid("multiple plane angle units in one context"));
                    }
                    units.rad = scale(index, u, false, 0)?;
                    angle = true;
                }
            }
            if !length {
                return Err(invalid(format!("missing length unit in context #{}", e.id)));
            }
            units.tol = uncertainty(index, e, units.mm)?;
            by_context.insert(e.id, units);
        }
        let mut out = Self::default();
        let mut values = by_context.values().copied();
        out.fallback = values.next().filter(|first| values.all(|v| v == *first));
        for e in &doc.entities {
            if !matches!(
                e.entity_type.as_str(),
                "ADVANCED_BREP_SHAPE_REPRESENTATION"
                    | "SHAPE_REPRESENTATION"
                    | "MANIFOLD_SURFACE_SHAPE_REPRESENTATION"
                    | "FACETED_BREP_SHAPE_REPRESENTATION"
                    | "TESSELLATED_SHAPE_REPRESENTATION"
                    | "CSG_SHAPE_REPRESENTATION"
            ) {
                continue;
            }
            let args = split_top_level_args(&e.params);
            let ctx = parse_ref(field(&args, 2)?)?;
            let context = index
                .get(&ctx)
                .ok_or_else(|| invalid(format!("unresolved representation context #{ctx}")))?;
            if component(context, "REPRESENTATION_CONTEXT").is_none()
                && !by_context.contains_key(&ctx)
            {
                return Err(invalid(format!("invalid representation context #{ctx}")));
            }
            let units = by_context.get(&ctx).copied().unwrap_or_default();
            out.reps.insert(e.id, units);
            for id in parse_ref_list(field(&args, 1)?)? {
                if index.get(&id).is_some_and(|item| {
                    matches!(
                        item.entity_type.as_str(),
                        "MANIFOLD_SOLID_BREP"
                            | "BREP_WITH_VOIDS"
                            | "FACETED_BREP"
                            | "SHELL_BASED_SURFACE_MODEL"
                    )
                }) && out.solids.insert(id, units).is_some_and(|old| old != units)
                {
                    return Err(invalid(format!(
                        "solid #{id} has conflicting unit contexts"
                    )));
                }
            }
        }
        Ok(out)
    }
}
