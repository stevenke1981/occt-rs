//! Exact clipping of a rectangular spline height field by an axis-aligned box.
mod graph;
mod mesh;
pub use mesh::tessellate_height_field;

use super::{BooleanOp, disjoint, round, unsupported};
use graph::HeightField;
use occt_core::{KernelError, KernelResult, ParamRange, Surface, UvRange};
use occt_math::{BBox3, Tolerance};
use occt_topo::{BRepStore, SolidId};

pub(super) fn apply(
    store: &mut BRepStore,
    a: SolidId,
    b: SolidId,
    op: BooleanOp,
    tol: Tolerance,
) -> KernelResult<Option<Vec<SolidId>>> {
    let eps = tol.confusion;
    for (field, cutter) in [(a, b), (b, a)] {
        let Ok(tool) = round::box_bounds(store, cutter, eps) else {
            continue;
        };
        if let Some(graph) = HeightField::read(store, field, eps)? {
            return apply_box(store, field, cutter, &graph, tool, op, field == a, eps).map(Some);
        }
    }
    Ok(None)
}

#[allow(clippy::too_many_arguments)]
fn apply_box(
    store: &mut BRepStore,
    field: SolidId,
    cutter: SolidId,
    graph: &HeightField,
    tool: BBox3,
    op: BooleanOp,
    field_first: bool,
    eps: f64,
) -> KernelResult<Vec<SolidId>> {
    let (a, b) = if field_first {
        (field, cutter)
    } else {
        (cutter, field)
    };
    let [x0, y0] = graph.min;
    let [x1, y1] = graph.max;
    let lo = [tool.min.x.max(x0), tool.min.y.max(y0)];
    let hi = [tool.max.x.min(x1), tool.max.y.min(y1)];
    let depth = graph.floor;
    let full_xy = tool.min.x <= x0 + eps
        && tool.max.x >= x1 - eps
        && tool.min.y <= y0 + eps
        && tool.max.y >= y1 - eps;
    let inside_xy = tool.min.x >= x0 - eps
        && tool.max.x <= x1 + eps
        && tool.min.y >= y0 - eps
        && tool.max.y <= y1 + eps;
    let strictly_separated = hi[0] < lo[0] - eps
        || hi[1] < lo[1] - eps
        || tool.max.z < depth - eps
        || tool.min.z > graph.high + eps;
    let no_volume = hi[0] <= lo[0] + eps
        || hi[1] <= lo[1] + eps
        || tool.max.z <= depth + eps
        || tool.min.z >= graph.high - eps;
    if strictly_separated || (op != BooleanOp::Fuse && no_volume) {
        return Ok(disjoint(a, b, op));
    }
    let through = tool.min.z <= depth + eps && tool.max.z >= graph.high - eps;
    if full_xy && through {
        return Ok(match op {
            BooleanOp::Common => vec![field],
            BooleanOp::Fuse => vec![cutter],
            BooleanOp::Cut if field_first => vec![],
            BooleanOp::Cut => {
                return Err(limit("subtracting the height field from its enclosing box"));
            }
        });
    }
    let contained = inside_xy && tool.min.z >= depth - eps && tool.max.z <= graph.low + eps;
    if contained {
        return Ok(match op {
            BooleanOp::Common => vec![cutter],
            BooleanOp::Fuse => vec![field],
            BooleanOp::Cut if !field_first => vec![],
            BooleanOp::Cut => return Err(limit("interior cavities under the spline roof")),
        });
    }
    if op == BooleanOp::Fuse {
        if full_xy
            && inside_xy
            && tool.min.z < depth - eps
            && tool.max.z >= depth - eps
            && tool.max.z <= graph.low + eps
        {
            return Ok(vec![graph::build(
                store,
                graph.roof.clone(),
                tool.min.z,
                eps,
            )?]);
        }
        return Err(limit(
            "union requires separation, containment or a box extending the full base",
        ));
    }
    if !through {
        return Err(limit(
            "the cutter must pass through the complete spline height range",
        ));
    }
    if op == BooleanOp::Common {
        return piece(store, graph, lo, hi, eps).map(|id| vec![id]);
    }
    if !field_first {
        return Err(limit("cut requires the spline solid as the first operand"));
    }
    let axis = if lo[1] <= y0 + eps && hi[1] >= y1 - eps {
        0
    } else if lo[0] <= x0 + eps && hi[0] >= x1 - eps {
        1
    } else {
        return Err(limit("a through-cut must span the full X or Y extent"));
    };
    let mut pieces = Vec::new();
    if lo[axis] > graph.min[axis] + eps {
        let mut end = graph.max;
        end[axis] = lo[axis];
        pieces.push(piece(store, graph, graph.min, end, eps)?);
    }
    if hi[axis] < graph.max[axis] - eps {
        let mut start = graph.min;
        start[axis] = hi[axis];
        pieces.push(piece(store, graph, start, graph.max, eps)?);
    }
    Ok(pieces)
}

fn piece(
    store: &mut BRepStore,
    graph: &HeightField,
    lo: [f64; 2],
    hi: [f64; 2],
    eps: f64,
) -> KernelResult<SolidId> {
    let uv = graph.roof.domain();
    let range = |axis: usize, domain: ParamRange| {
        let param = |x: f64| {
            domain
                .lerp(((x - graph.min[axis]) / (graph.max[axis] - graph.min[axis])).clamp(0.0, 1.0))
        };
        ParamRange::try_new(param(lo[axis]), param(hi[axis]))
    };
    let clipped = graph
        .roof
        .trim_rectangle(UvRange::new(range(0, uv.u)?, range(1, uv.v)?))?;
    graph::build(store, clipped, graph.floor, eps)
}

fn limit(detail: &str) -> KernelError {
    unsupported(&format!("spline height field: {detail}"))
}
