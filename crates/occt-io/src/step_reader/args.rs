//! Parameter-list helpers shared by the STEP reader modules.

use super::{StepEntity, StepLoader};
use crate::step_units::{component, field, invalid};
use occt_core::{KernelError, KernelResult};

pub(crate) fn split_top_level_args(s: &str) -> Vec<&str> {
    let mut out = Vec::new();
    let mut depth = 0usize;
    let mut in_quote = false;
    let mut start = 0usize;
    for (i, ch) in s.char_indices() {
        match ch {
            '\'' => in_quote = !in_quote,
            '(' if !in_quote => depth += 1,
            ')' if !in_quote => depth = depth.saturating_sub(1),
            ',' if !in_quote && depth == 0 => {
                out.push(s[start..i].trim());
                start = i + 1;
            }
            _ => {}
        }
    }
    let tail = s[start..].trim();
    if !tail.is_empty() {
        out.push(tail);
    }
    out
}

pub(crate) fn parse_ref(s: &str) -> KernelResult<u64> {
    let t = s.trim();
    let num = t
        .strip_prefix('#')
        .ok_or_else(|| KernelError::IoFormatError {
            format: "STEP",
            detail: format!("expected entity ref '#id', got '{t}'"),
        })?;
    num.trim()
        .parse::<u64>()
        .map_err(|_| KernelError::IoFormatError {
            format: "STEP",
            detail: format!("invalid entity ref '{t}'"),
        })
}

pub(crate) fn parse_ref_list(s: &str) -> KernelResult<Vec<u64>> {
    let t = s.trim();
    let inner = t
        .strip_prefix('(')
        .and_then(|r| r.strip_suffix(')'))
        .ok_or_else(|| KernelError::IoFormatError {
            format: "STEP",
            detail: format!("expected reference list '(...)', got '{t}'"),
        })?;
    if inner.trim().is_empty() {
        return Ok(Vec::new());
    }
    inner.split(',').map(parse_ref).collect()
}

pub(crate) fn parse_vec3_tuple(params: &str) -> KernelResult<[f64; 3]> {
    // Anonymous placement points and directions dominate assembly imports.
    // Named items still need the quote-aware parser (names can contain commas).
    let tuple = if let Some(rest) = params.strip_prefix("'',") {
        rest.trim()
    } else {
        split_top_level_args(params)
            .get(1)
            .copied()
            .ok_or_else(|| KernelError::IoFormatError {
                format: "STEP",
                detail: format!("missing coordinate tuple in '{params}'"),
            })?
    };
    let invalid_tuple = || KernelError::IoFormatError {
        format: "STEP",
        detail: format!("expected 3 finite coordinates in '{tuple}'"),
    };
    let inner = tuple
        .strip_prefix('(')
        .and_then(|s| s.strip_suffix(')'))
        .ok_or_else(invalid_tuple)?;
    let mut fields = inner.split(',');
    let mut values = [0.; 3];
    for v in &mut values {
        *v = parse_f64(fields.next().ok_or_else(invalid_tuple)?, "STEP float list")?;
    }
    if fields.next().is_some() {
        return Err(invalid_tuple());
    }
    Ok(values)
}

pub(crate) fn parse_f64_list(s: &str) -> KernelResult<Vec<f64>> {
    let t = s.trim();
    let inner = t
        .strip_prefix('(')
        .and_then(|r| r.strip_suffix(')'))
        .ok_or_else(|| KernelError::IoFormatError {
            format: "STEP",
            detail: format!("expected numeric list '(...)', got '{t}'"),
        })?;
    if inner.trim().is_empty() {
        return Ok(Vec::new());
    }
    inner
        .split(',')
        .map(|tok| parse_f64(tok, "STEP float list"))
        .collect()
}

pub(crate) fn parse_f64(s: &str, ctx: &str) -> KernelResult<f64> {
    let v = s
        .trim()
        .parse::<f64>()
        .map_err(|_| KernelError::IoFormatError {
            format: "STEP",
            detail: format!("invalid float '{s}' in {ctx}"),
        })?;
    if !v.is_finite() {
        return Err(KernelError::IoFormatError {
            format: "STEP",
            detail: format!("non-finite float in {ctx}"),
        });
    }
    Ok(v)
}

pub(super) fn parse_bool(s: &str) -> bool {
    matches!(s.trim(), ".T." | "T" | "true")
}

pub(super) fn expected_err(expected: &str, actual: &str, id: u64) -> KernelError {
    KernelError::IoFormatError {
        format: "STEP",
        detail: format!("expected {expected} for #{id}, got {actual}"),
    }
}

/// A short name for an instance, including the parts of a complex one.
pub(super) fn entity_name(e: &StepEntity) -> String {
    if !e.entity_type.is_empty() {
        return e.entity_type.clone();
    }
    let names: Vec<&str> = e
        .params
        .split('(')
        .filter_map(|part| part.rsplit([')', ' ']).next())
        .filter(|name| name.starts_with(|c: char| c.is_ascii_uppercase()))
        .take(6)
        .collect();
    format!("({})", names.join(" "))
}

pub(super) fn unsupported(what: &str, e: &StepEntity) -> KernelError {
    KernelError::UnsupportedOperation {
        detail: format!("unsupported STEP {what} '{}' (#{})", entity_name(e), e.id),
    }
}

/// One instance's fields, with accessors that name the entity on failure.
pub(super) struct Args<'a> {
    pub id: u64,
    items: Vec<&'a str>,
}

impl<'a> Args<'a> {
    pub fn of(e: &'a StepEntity) -> Self {
        Self {
            id: e.id,
            items: split_top_level_args(&e.params),
        }
    }

    /// Fields of one part of a complex instance (or of a simple instance of that type).
    pub fn part(e: &'a StepEntity, key: &str) -> Option<Self> {
        Some(Self {
            id: e.id,
            items: split_top_level_args(component(e, key)?),
        })
    }

    pub fn raw(&self, i: usize) -> KernelResult<&'a str> {
        field(&self.items, i)
            .map_err(|_| invalid(format!("missing parameter {} of #{}", i + 1, self.id)))
    }

    pub fn id_at(&self, i: usize) -> KernelResult<u64> {
        parse_ref(self.raw(i)?)
    }

    pub fn ids(&self, i: usize) -> KernelResult<Vec<u64>> {
        parse_ref_list(self.raw(i)?)
    }

    pub fn number(&self, i: usize) -> KernelResult<f64> {
        parse_f64(self.raw(i)?, "STEP entity")
    }

    pub fn flag(&self, i: usize) -> bool {
        self.items.get(i).is_none_or(|s| parse_bool(s))
    }
}

impl StepLoader<'_> {
    /// A length parameter converted to millimetres.
    pub(super) fn length(&self, args: &Args<'_>, i: usize) -> KernelResult<f64> {
        let value = args.number(i)? * self.units.mm;
        if value.is_finite() {
            Ok(value)
        } else {
            Err(invalid(format!("non-finite length in #{}", args.id)))
        }
    }

    pub(super) fn radius(&self, args: &Args<'_>, i: usize) -> KernelResult<f64> {
        let value = self.length(args, i)?;
        if value > 0.0 {
            Ok(value)
        } else {
            Err(invalid(format!("radius must be positive in #{}", args.id)))
        }
    }
}
