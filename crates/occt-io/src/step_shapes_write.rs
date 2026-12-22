//! STEP output of solids, open or closed shells and loose faces in world
//! coordinates, each as its own product.

use occt_core::{KernelError, KernelResult};
use occt_math::Ax3;
use occt_topo::{BRepStore, ColorRgb, FaceId, Oriented, Shell, ShellId, SolidId};

use crate::StepLengthUnit;
use crate::step::{StepProtocol, escape_step_string};
use crate::step_brep::{StepEmitter, finish};

/// Geometry of one written product.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StepItem {
    /// `MANIFOLD_SOLID_BREP` or `BREP_WITH_VOIDS`.
    Solid(SolidId),
    /// A `SHELL_BASED_SURFACE_MODEL` of one open or closed shell.
    Shell(ShellId),
    /// A face on its own, written as a surface model of a one-face open shell.
    Face(FaceId),
}

/// One product with its optional colour.
#[derive(Debug, Clone)]
pub struct StepPart {
    pub item: StepItem,
    /// The model name is used where this is empty.
    pub name: String,
    pub color: Option<ColorRgb>,
}

impl From<StepItem> for StepPart {
    fn from(item: StepItem) -> Self {
        Self {
            item,
            name: String::new(),
            color: None,
        }
    }
}

/// Writes solids (`ADVANCED_BREP_SHAPE_REPRESENTATION`) and surface models
/// (`MANIFOLD_SURFACE_SHAPE_REPRESENTATION`). Coordinates are millimetres
/// converted to `unit`.
pub fn write_step_parts(
    store: &BRepStore,
    parts: &[StepPart],
    model_name: &str,
    unit: StepLengthUnit,
    protocol: StepProtocol,
) -> KernelResult<String> {
    if parts.is_empty() {
        return Err(KernelError::InvalidParameter {
            context: "write_step_parts",
            detail: "at least one shape is required".into(),
        });
    }
    let fallback = if model_name.trim().is_empty() {
        "occt_rs_shapes"
    } else {
        model_name.trim()
    };
    let name = escape_step_string(fallback);
    let mut out = StepEmitter::with_protocol(unit, protocol);
    let context = out.context();
    let mut styled = Vec::new();
    for part in parts {
        let title = if part.name.is_empty() {
            name.clone()
        } else {
            escape_step_string(&part.name)
        };
        let (item, surface) = match part.item {
            StepItem::Solid(id) => (out.emit_solid(store, id, &title)?, false),
            StepItem::Shell(id) => {
                let shell = out.shell(store, store.shell(id)?, false)?;
                (surface_model(&mut out, &title, shell), true)
            }
            StepItem::Face(id) => {
                let single = Shell::new(vec![Oriented::forward(id)], false);
                let shell = out.shell(store, &single, false)?;
                (surface_model(&mut out, &title, shell), true)
            }
        };
        let origin = out.axis2_placement(Ax3::STANDARD);
        let items = format!("#{origin},#{item}");
        if surface {
            out.surface_product(context, &title, &items);
        } else {
            out.product(context, &title, &items, true);
        }
        if let Some(color) = part.color {
            let usage = out.surface_style(color)?;
            let assign = out.emit(&format!("PRESENTATION_STYLE_ASSIGNMENT((#{usage}))"));
            styled.push(out.emit(&format!("STYLED_ITEM('color',(#{assign}),#{item})")));
        }
    }
    if !styled.is_empty() {
        let refs: Vec<String> = styled.iter().map(|id| format!("#{id}")).collect();
        out.emit(&format!(
            "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',({}),#{})",
            refs.join(","),
            context.context
        ));
    }
    Ok(finish(out, &name))
}

fn surface_model(out: &mut StepEmitter, name: &str, shell: u64) -> u64 {
    out.emit(&format!("SHELL_BASED_SURFACE_MODEL('{name}',(#{shell}))"))
}

/// Wraps curve entities in a wireframe product. `entities` are numbered from 1
/// to `next_id - 1` and `set` is their `GEOMETRIC_CURVE_SET`; coordinates are
/// millimetres and angles radians.
pub fn write_step_wireframe(
    entities: &str,
    next_id: u64,
    set: u64,
    model_name: &str,
    protocol: StepProtocol,
) -> String {
    let name = escape_step_string(model_name);
    let mut out = StepEmitter::with_protocol(StepLengthUnit::Millimetre, protocol);
    out.resume(entities, next_id);
    let context = out.context();
    out.product_with_representation(
        context,
        &name,
        &format!("#{set}"),
        "GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION",
        true,
    );
    finish(out, &name)
}
