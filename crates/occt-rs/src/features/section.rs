//! Plane geometry of a blend cross section. A face meets the section in a
//! line or a circle; the rolling ball is found on their offsets.

pub(super) type V = [f64; 2];

pub(super) fn add(a: V, b: V) -> V {
    [a[0] + b[0], a[1] + b[1]]
}

pub(super) fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1]]
}

pub(super) fn mul(a: V, s: f64) -> V {
    [a[0] * s, a[1] * s]
}

pub(super) fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

pub(super) fn length(a: V) -> f64 {
    a[0].hypot(a[1])
}

pub(super) fn unit(a: V) -> Option<V> {
    let n = length(a);
    (n > 1e-12).then(|| mul(a, 1.0 / n))
}

/// Trace of a face in the section plane with its outward normal.
#[derive(Debug, Clone, Copy)]
pub(super) enum Trace {
    Line {
        point: V,
        normal: V,
    },
    /// Outward normal is `sign` times the radial direction.
    Circle {
        centre: V,
        radius: f64,
        sign: f64,
    },
}

impl Trace {
    /// The trace moved by `distance` along its outward normal.
    pub fn offset(self, distance: f64) -> Option<Self> {
        Some(match self {
            Self::Line { point, normal } => Self::Line {
                point: add(point, mul(normal, distance)),
                normal,
            },
            Self::Circle {
                centre,
                radius,
                sign,
            } => {
                let radius = radius + sign * distance;
                if radius <= 1e-9 {
                    return None;
                }
                Self::Circle {
                    centre,
                    radius,
                    sign,
                }
            }
        })
    }

    /// Closest point of the trace to `p`.
    pub fn foot(self, p: V) -> Option<V> {
        match self {
            Self::Line { point, normal } => Some(sub(p, mul(normal, dot(sub(p, point), normal)))),
            Self::Circle { centre, radius, .. } => {
                unit(sub(p, centre)).map(|d| add(centre, mul(d, radius)))
            }
        }
    }
}

fn line_circle(point: V, normal: V, centre: V, radius: f64) -> Vec<V> {
    let h = dot(sub(centre, point), normal);
    let square = radius * radius - h * h;
    if square < -1e-12 {
        return Vec::new();
    }
    let base = sub(centre, mul(normal, h));
    let along = [-normal[1], normal[0]];
    let w = square.max(0.0).sqrt();
    vec![add(base, mul(along, w)), sub(base, mul(along, w))]
}

/// Common points of two traces.
pub(super) fn meet(a: Trace, b: Trace) -> Vec<V> {
    match (a, b) {
        (
            Trace::Line {
                point: p,
                normal: n,
            },
            Trace::Line {
                point: q,
                normal: m,
            },
        ) => {
            let det = n[0] * m[1] - n[1] * m[0];
            if det.abs() < 1e-9 {
                return Vec::new();
            }
            let (c, d) = (dot(p, n), dot(q, m));
            vec![[(c * m[1] - d * n[1]) / det, (n[0] * d - m[0] * c) / det]]
        }
        (Trace::Line { point, normal }, Trace::Circle { centre, radius, .. })
        | (Trace::Circle { centre, radius, .. }, Trace::Line { point, normal }) => {
            line_circle(point, normal, centre, radius)
        }
        (
            Trace::Circle {
                centre: c,
                radius: r,
                ..
            },
            Trace::Circle {
                centre: d,
                radius: s,
                ..
            },
        ) => {
            let delta = sub(d, c);
            let Some(axis) = unit(delta) else {
                return Vec::new();
            };
            let h = (length(delta).powi(2) + r * r - s * s) / (2.0 * length(delta));
            line_circle(add(c, mul(axis, h)), axis, c, r)
        }
    }
}
