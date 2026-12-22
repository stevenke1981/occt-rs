//! Parameter-space facts needed to mesh or integrate a face bounded by arbitrary edge loops.

use crate::UvRange;

/// Describes the whole underlying surface of a trimmed face. A [`Surface`](crate::Surface)
/// that returns this asks consumers to honour its wires rather than its `domain()` rectangle.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TrimDomain {
    /// Full parameter rectangle of the surface (one period in periodic directions).
    pub natural: UvRange,
    pub u_period: Option<f64>,
    pub v_period: Option<f64>,
    /// `v` value at which the lower boundary collapses to a point.
    pub lower_pole: Option<f64>,
    /// `v` value at which the upper boundary collapses to a point.
    pub upper_pole: Option<f64>,
}
