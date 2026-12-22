//! Sampling stored 2D curves.

use occt_core::KernelResult;

use super::geom::CurveDef;
use super::lex::unsupported;
use super::spline::flatten;

/// Samples `curve` over `[first, last]`; straight lines need no interior detail.
pub(super) fn sample(curve: &CurveDef, first: f64, last: f64) -> KernelResult<Vec<[f64; 2]>> {
    let count = if matches!(curve, CurveDef::Line { .. }) {
        2
    } else {
        32
    };
    let flat = match curve {
        CurveDef::Spline(def) => Some(flatten(def, first, last)?),
        CurveDef::Unsupported(name) => {
            return Err(unsupported(format!("unsupported geometry: {name}")));
        }
        _ => None,
    };
    let at = |t: f64| -> [f64; 2] {
        if let Some(flat) = &flat {
            let p = flat.eval(t);
            return [p.x, p.y];
        }
        let (frame, x, y) = match *curve {
            CurveDef::Line { origin, dir } => {
                return [origin.x + dir.x * t, origin.y + dir.y * t];
            }
            CurveDef::Circle { frame, radius } => (frame, radius * t.cos(), radius * t.sin()),
            CurveDef::Ellipse {
                frame,
                major,
                minor,
            } => (frame, major * t.cos(), minor * t.sin()),
            CurveDef::Parabola { frame, focal } => (frame, t * t / (4.0 * focal), t),
            CurveDef::Hyperbola {
                frame,
                major,
                minor,
            } => (frame, major * t.cosh(), minor * t.sinh()),
            _ => return [f64::NAN; 2],
        };
        let p = frame.origin + frame.x_dir * x + frame.y_dir * y;
        [p.x, p.y]
    };
    let out: Vec<[f64; 2]> = (0..=count)
        .map(|i| {
            let s = i as f64 / f64::from(count);
            at(first + (last - first) * s)
        })
        .collect();
    if out.iter().flatten().any(|v| !v.is_finite()) {
        return Err(super::lex::bad("p-curve evaluates to a non-finite point"));
    }
    Ok(out)
}
