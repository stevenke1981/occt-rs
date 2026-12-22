//! B-spline, Bezier and (quasi-)uniform curve and surface instances, simple or complex.

use super::args::{Args, parse_f64_list, parse_ref_list, split_top_level_args};
use super::{StepEntity, StepLoader};
use crate::step_units::{component, invalid};
use occt_core::{KernelResult, NurbsCurveData, NurbsSurfaceData, decode_knot_multiplicities};
use occt_math::Point3;

const MAX_DEGREE: usize = 25;
const MAX_POLES: usize = 100_000;

#[derive(Clone, Copy)]
enum Knots {
    Given,
    Bezier,
    Uniform,
    QuasiUniform,
}

const KINDS: [(&str, Knots); 4] = [
    ("B_SPLINE_{}_WITH_KNOTS", Knots::Given),
    ("BEZIER_{}", Knots::Bezier),
    ("UNIFORM_{}", Knots::Uniform),
    ("QUASI_UNIFORM_{}", Knots::QuasiUniform),
];

fn kind(e: &StepEntity, shape: &str) -> Option<(String, Knots)> {
    KINDS.iter().find_map(|&(pattern, knots)| {
        let name = pattern.replace("{}", shape);
        component(e, &name).map(|_| (name, knots))
    })
}

fn integer(s: &str, id: u64) -> KernelResult<usize> {
    s.trim()
        .parse()
        .map_err(|_| invalid(format!("invalid integer '{s}' in #{id}")))
}

fn integers(s: &str, id: u64) -> KernelResult<Vec<usize>> {
    s.trim()
        .strip_prefix('(')
        .and_then(|s| s.strip_suffix(')'))
        .ok_or_else(|| invalid(format!("expected integer list in #{id}")))?
        .split(',')
        .map(|item| integer(item, id))
        .collect()
}

/// Full knot vector of one parametric direction with `poles` control points.
fn knot_vector(
    knots: Knots,
    given: Option<(&str, &str)>,
    degree: usize,
    poles: usize,
    id: u64,
) -> KernelResult<Vec<f64>> {
    if !(1..=MAX_DEGREE).contains(&degree) || poles <= degree || poles > MAX_POLES {
        return Err(invalid(format!(
            "invalid B-spline degree {degree} with {poles} poles in #{id}"
        )));
    }
    let count = poles + degree + 1;
    let out: Vec<f64> = match knots {
        Knots::Given => {
            let (mults, values) =
                given.ok_or_else(|| invalid(format!("missing knots in #{id}")))?;
            let mults = integers(mults, id)?;
            // Bound each multiplicity before expanding the vector.
            if mults.iter().any(|&m| m == 0 || m > degree + 1)
                || mults.iter().try_fold(0usize, |a, &m| a.checked_add(m)) != Some(count)
            {
                return Err(invalid(format!("invalid knot multiplicities in #{id}")));
            }
            decode_knot_multiplicities(&parse_f64_list(values)?, &mults)?
        }
        Knots::Uniform => (0..count).map(|i| i as f64 - degree as f64).collect(),
        Knots::Bezier | Knots::QuasiUniform => {
            let step = if matches!(knots, Knots::Bezier) {
                degree
            } else {
                1
            };
            if (poles - 1 - degree) % step != 0 {
                return Err(invalid(format!("invalid pole count in #{id}")));
            }
            let spans = (poles - 1 - degree) / step + 1;
            let mut out = vec![0.0; degree + 1];
            for span in 1..spans {
                out.extend(std::iter::repeat_n(span as f64, step));
            }
            out.extend(std::iter::repeat_n(spans as f64, degree + 1));
            out
        }
    };
    occt_core::validate_nurbs_knots(&out, poles, degree, "STEP B-spline")?;
    Ok(out)
}

fn check_weights(weights: &[f64], poles: usize, id: u64) -> KernelResult<()> {
    if weights.len() != poles || weights.iter().any(|&w| w <= 0.0) {
        return Err(invalid(format!("invalid B-spline weights in #{id}")));
    }
    Ok(())
}

impl StepLoader<'_> {
    fn poles(&self, ids: &[u64]) -> KernelResult<Vec<Point3>> {
        if ids.len() > MAX_POLES {
            return Err(invalid("too many B-spline poles"));
        }
        ids.iter().map(|&id| self.load_point(id)).collect()
    }

    pub(super) fn spline_curve(&self, e: &StepEntity) -> KernelResult<Option<NurbsCurveData>> {
        let Some((name, knots)) = kind(e, "CURVE") else {
            return Ok(None);
        };
        let id = e.id;
        // Simple instances list name, degree, poles...; complex ones split them.
        let (head, offset, own, own_offset) = if e.entity_type.is_empty() {
            let head = Args::part(e, "B_SPLINE_CURVE")
                .ok_or_else(|| invalid(format!("missing B_SPLINE_CURVE in #{id}")))?;
            let own = Args::part(e, &name);
            (head, 0, own, 0)
        } else {
            (Args::of(e), 1, Some(Args::of(e)), 6)
        };
        let degree = integer(head.raw(offset)?, id)?;
        let points = self.poles(&head.ids(offset + 1)?)?;
        let given = match (knots, &own) {
            (Knots::Given, Some(own)) => Some((own.raw(own_offset)?, own.raw(own_offset + 1)?)),
            _ => None,
        };
        let knots = knot_vector(knots, given, degree, points.len(), id)?;
        let weights = match Args::part(e, "RATIONAL_B_SPLINE_CURVE") {
            Some(part) => parse_f64_list(part.raw(0)?)?,
            None => vec![1.0; points.len()],
        };
        check_weights(&weights, points.len(), id)?;
        Ok(Some(NurbsCurveData {
            degree,
            knots,
            control_points: points,
            weights,
        }))
    }

    pub(super) fn spline_surface(&self, e: &StepEntity) -> KernelResult<Option<NurbsSurfaceData>> {
        let Some((name, knots)) = kind(e, "SURFACE") else {
            return Ok(None);
        };
        let id = e.id;
        let (head, offset, own, own_offset) = if e.entity_type.is_empty() {
            let head = Args::part(e, "B_SPLINE_SURFACE")
                .ok_or_else(|| invalid(format!("missing B_SPLINE_SURFACE in #{id}")))?;
            let own = Args::part(e, &name);
            (head, 0, own, 0)
        } else {
            (Args::of(e), 1, Some(Args::of(e)), 8)
        };
        let degree_u = integer(head.raw(offset)?, id)?;
        let degree_v = integer(head.raw(offset + 1)?, id)?;
        let rows = head
            .raw(offset + 2)?
            .strip_prefix('(')
            .and_then(|s| s.strip_suffix(')'))
            .ok_or_else(|| invalid(format!("expected pole grid in #{id}")))?;
        let mut grid = Vec::new();
        let mut total = 0usize;
        for row in split_top_level_args(rows) {
            let ids = parse_ref_list(row)?;
            total += ids.len();
            if total > MAX_POLES {
                return Err(invalid("too many B-spline poles"));
            }
            grid.push(self.poles(&ids)?);
        }
        let width = grid.first().map_or(0, Vec::len);
        if grid.iter().any(|row| row.len() != width) {
            return Err(invalid(format!("ragged pole grid in #{id}")));
        }
        let (mu, mv, ku, kv) = match (knots, &own) {
            (Knots::Given, Some(own)) => (
                Some(own.raw(own_offset)?),
                Some(own.raw(own_offset + 1)?),
                Some(own.raw(own_offset + 2)?),
                Some(own.raw(own_offset + 3)?),
            ),
            _ => (None, None, None, None),
        };
        let knots_u = knot_vector(knots, mu.zip(ku), degree_u, grid.len(), id)?;
        let knots_v = knot_vector(knots, mv.zip(kv), degree_v, width, id)?;
        let weights: Vec<Vec<f64>> = match Args::part(e, "RATIONAL_B_SPLINE_SURFACE") {
            Some(part) => {
                let rows = part
                    .raw(0)?
                    .strip_prefix('(')
                    .and_then(|s| s.strip_suffix(')'))
                    .ok_or_else(|| invalid(format!("expected weight grid in #{id}")))?;
                split_top_level_args(rows)
                    .into_iter()
                    .map(parse_f64_list)
                    .collect::<KernelResult<_>>()?
            }
            None => vec![vec![1.0; width]; grid.len()],
        };
        if weights.len() != grid.len() {
            return Err(invalid(format!("invalid B-spline weights in #{id}")));
        }
        for row in &weights {
            check_weights(row, width, id)?;
        }
        Ok(Some(NurbsSurfaceData {
            degree_u,
            degree_v,
            knots_u,
            knots_v,
            control_grid: grid,
            weights,
        }))
    }
}
