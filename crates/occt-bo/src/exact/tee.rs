//! Unequal-radius cylinders (`R > r + |offset|`) whose axes cross orthogonally, obliquely, or skew.
//! The intersection consists of two disjoint smooth closed saddle loops represented
//! as paired clamped cubic B-spline half-curves (`B_SPLINE_CURVE_WITH_KNOTS` in STEP).
use super::{
    BooleanOp,
    blind::linear_edge,
    steinmetz::{axes, solid, tube, unit},
    unsupported,
};
use occt_core::{KernelResult, ParamRange, UvRange, eval_basis_ders, find_knot_span};
use occt_geom::{BSplineCurve3d, Circle3d, Cylinder, Plane};
use occt_math::{Ax3, Dir3, Point3, Tolerance, solve_linear_nxn};
use occt_topo::{BRepStore, Edge, EdgeId, Face, Orientation, Oriented, SolidId, VertexId, Wire};
use std::{
    f64::consts::{PI, TAU},
    sync::Arc,
};

const SADDLE_SAMPLES: usize = 128;

type VertexGrid = [[VertexId; 2]; 2];

struct Tee {
    center: Point3,
    u: Dir3,
    v: Dir3,
    e_x: Dir3,
    n: Dir3,
    r_big: f64,
    r_small: f64,
    offset_n: f64,
    along_a: f64,
    top_a: f64,
    along_b: f64,
    top_b: f64,
    /// `[sigma_idx][half_idx]`: `sigma_idx=0` is `+e_x`, `1` is `-e_x`;
    /// `half_idx=0` is `theta in [0, PI]`, `1` is `theta in [PI, TAU]`.
    arcs: [[EdgeId; 2]; 2],
    /// `[sigma_idx][end_idx]`: `end_idx=0` is `theta=0 (+n)`, `1` is `theta=PI (-n)`.
    poles: [[VertexId; 2]; 2],
    eps: f64,
}

fn interpolate_uniform_cubic(points: &[Point3]) -> KernelResult<BSplineCurve3d> {
    let count = points.len();
    let p = 3usize;
    let params: Vec<f64> = (0..count).map(|i| i as f64 / (count - 1) as f64).collect();
    let mut knots = Vec::with_capacity(count + p + 1);
    knots.extend(std::iter::repeat_n(0.0, p + 1));
    for j in 1..=(count - p - 1) {
        let avg = (params[j] + params[j + 1] + params[j + 2]) / 3.0;
        knots.push(avg);
    }
    knots.extend(std::iter::repeat_n(1.0, p + 1));
    let mut mat = vec![vec![0.0_f64; count]; count];
    for (row, &t) in params.iter().enumerate() {
        let span = find_knot_span(count, p, t, &knots);
        let basis = eval_basis_ders(span, t, p, 0, &knots);
        for (j, &val) in basis[0].iter().enumerate().take(p + 1) {
            mat[row][span - p + j] = val;
        }
    }
    let rx: Vec<f64> = points.iter().map(|pt| pt.x).collect();
    let ry: Vec<f64> = points.iter().map(|pt| pt.y).collect();
    let rz: Vec<f64> = points.iter().map(|pt| pt.z).collect();
    let xs = solve_linear_nxn(&mat, &rx).ok_or_else(|| unsupported("singular saddle spline"))?;
    let ys = solve_linear_nxn(&mat, &ry).ok_or_else(|| unsupported("singular saddle spline"))?;
    let zs = solve_linear_nxn(&mat, &rz).ok_or_else(|| unsupported("singular saddle spline"))?;
    let cps = (0..count)
        .map(|i| Point3::new(xs[i], ys[i], zs[i]))
        .collect();
    BSplineCurve3d::new(p, knots, cps, vec![1.0; count])
}

#[derive(Clone, Copy)]
struct SaddleFrame {
    center: Point3,
    v: Dir3,
    n: Dir3,
    w: Dir3,
    r_big: f64,
    r_small: f64,
    offset_n: f64,
    cos_a: f64,
    sin_a: f64,
}

impl SaddleFrame {
    fn eval(&self, sigma: f64, theta: f64) -> Point3 {
        let (sin_t, cos_t) = theta.sin_cos();
        let y = self.offset_n + self.r_small * cos_t;
        let rad_sq = (self.r_big * self.r_big - y * y).max(0.0);
        let s = (self.r_small * self.cos_a * sin_t + sigma * rad_sq.sqrt()) / self.sin_a;
        self.center + self.v * s + self.n * y + self.w * (self.r_small * sin_t)
    }
}

fn make_saddle_arc(
    s: &mut BRepStore,
    sf: SaddleFrame,
    sigma: f64,
    start_theta: f64,
    v_start: VertexId,
    v_end: VertexId,
    eps: f64,
) -> KernelResult<EdgeId> {
    let mut pts = Vec::with_capacity(SADDLE_SAMPLES + 1);
    for i in 0..=SADDLE_SAMPLES {
        let t = start_theta + PI * (i as f64 / SADDLE_SAMPLES as f64);
        pts.push(sf.eval(sigma, t));
    }
    let curve = interpolate_uniform_cubic(&pts)?;
    let range = ParamRange::try_new(0.0, 1.0)?;
    Ok(s.add_edge(Edge {
        start: v_start,
        end: v_end,
        curve: Some(Arc::new(curve)),
        range,
        tolerance: eps,
        is_degenerated: false,
    }))
}

impl Tee {
    fn patch(
        &self,
        s: &mut BRepStore,
        frame: Ax3,
        radius: f64,
        u_range: ParamRange,
        edges: Vec<Oriented<Edge>>,
        reversed: bool,
    ) -> KernelResult<Oriented<Face>> {
        let mut low = f64::INFINITY;
        let mut high = f64::NEG_INFINITY;
        for oe in &edges {
            let edge = s.edge(oe.id)?;
            if let Some(c) = edge.curve.as_ref() {
                for f in [0.0, 0.25, 0.5, 0.75, 1.0] {
                    let (_, _, z) = frame.to_local_coords(c.point(edge.range.lerp(f)));
                    low = low.min(z);
                    high = high.max(z);
                }
            }
        }
        let domain = UvRange::new(u_range, ParamRange::try_new(low, high)?);
        let outer_wire = s.add_wire(Wire::new(edges, true));
        let face = s.add_face(Face {
            surface: Arc::new(Cylinder::new(frame, radius, domain)?),
            outer_wire,
            inner_wires: vec![],
            orientation: if reversed {
                Orientation::Reversed
            } else {
                Orientation::Forward
            },
            tolerance: self.eps,
        });
        Ok(Oriented::forward(face))
    }

    fn cap(
        &self,
        s: &mut BRepStore,
        frame: Ax3,
        radius: f64,
        edges: Vec<Oriented<Edge>>,
        reversed: bool,
    ) -> KernelResult<Oriented<Face>> {
        let range = ParamRange::try_new(-radius, radius)?;
        let outer_wire = s.add_wire(Wire::new(edges, true));
        let face = s.add_face(Face {
            surface: Arc::new(Plane::new(frame, UvRange::new(range, range))),
            outer_wire,
            inner_wires: vec![],
            orientation: if reversed {
                Orientation::Reversed
            } else {
                Orientation::Forward
            },
            tolerance: self.eps,
        });
        Ok(Oriented::forward(face))
    }

    fn big_frame(&self) -> KernelResult<Ax3> {
        axes(self.center, self.u, self.e_x)
    }

    fn small_center(&self) -> Point3 {
        self.center + self.n * self.offset_n
    }

    fn phi_bounds(&self) -> (f64, f64) {
        let phi_pos = ((self.offset_n + self.r_small) / self.r_big)
            .clamp(-1.0, 1.0)
            .asin();
        let phi_neg = ((self.offset_n - self.r_small) / self.r_big)
            .clamp(-1.0, 1.0)
            .asin();
        (phi_neg, phi_pos)
    }

    fn small_frame(&self) -> KernelResult<Ax3> {
        axes(self.small_center(), self.v, self.n)
    }

    fn window_face(
        &self,
        s: &mut BRepStore,
        plus: bool,
        reversed: bool,
    ) -> KernelResult<Oriented<Face>> {
        let (phi_neg, phi_pos) = self.phi_bounds();
        let (u_range, wire) = if plus {
            (
                ParamRange::try_new(phi_neg, phi_pos)?,
                vec![
                    Oriented::forward(self.arcs[0][1]),
                    Oriented::forward(self.arcs[0][0]),
                ],
            )
        } else {
            (
                ParamRange::try_new(PI - phi_pos, PI - phi_neg)?,
                vec![
                    Oriented::reversed(self.arcs[1][0]),
                    Oriented::reversed(self.arcs[1][1]),
                ],
            )
        };
        self.patch(s, self.big_frame()?, self.r_big, u_range, wire, reversed)
    }

    fn small_middle(&self, s: &mut BRepStore, reversed: bool) -> KernelResult<Vec<Oriented<Face>>> {
        let fb = self.small_frame()?;
        let g0 = Oriented::forward(linear_edge(
            s,
            self.poles[0][0],
            self.poles[1][0],
            self.eps,
        )?);
        let g1 = Oriented::forward(linear_edge(
            s,
            self.poles[1][1],
            self.poles[0][1],
            self.eps,
        )?);
        let w0 = vec![
            Oriented::forward(self.arcs[1][0]),
            g1,
            Oriented::reversed(self.arcs[0][0]),
            g0,
        ];
        let w1 = vec![
            Oriented::forward(self.arcs[1][1]),
            g0.flipped(),
            Oriented::reversed(self.arcs[0][1]),
            g1.flipped(),
        ];
        Ok(vec![
            self.patch(
                s,
                fb,
                self.r_small,
                ParamRange::try_new(0.0, PI)?,
                w0,
                reversed,
            )?,
            self.patch(
                s,
                fb,
                self.r_small,
                ParamRange::try_new(PI, TAU)?,
                w1,
                reversed,
            )?,
        ])
    }

    fn small_end(&self, s: &mut BRepStore, plus: bool) -> KernelResult<Vec<Oriented<Face>>> {
        let (sigma_i, offset) = if plus {
            (0, self.top_b)
        } else {
            (1, -self.along_b)
        };
        let fb = self.small_frame()?;
        let small_origin = self.small_center();
        let cap_frame = axes(small_origin + self.v * offset, self.v, self.n)?;
        let v0 = s.add_vertex(
            small_origin + self.v * offset + self.n * self.r_small,
            self.eps,
        );
        let v1 = s.add_vertex(
            small_origin + self.v * offset - self.n * self.r_small,
            self.eps,
        );
        let vs = [v0, v1];
        let g = [
            if plus {
                Oriented::forward(linear_edge(s, self.poles[sigma_i][0], vs[0], self.eps)?)
            } else {
                Oriented::forward(linear_edge(s, vs[0], self.poles[sigma_i][0], self.eps)?)
            },
            if plus {
                Oriented::forward(linear_edge(s, self.poles[sigma_i][1], vs[1], self.eps)?)
            } else {
                Oriented::forward(linear_edge(s, vs[1], self.poles[sigma_i][1], self.eps)?)
            },
        ];
        let mut faces = Vec::with_capacity(3);
        let mut rim = Vec::with_capacity(2);
        for j in 0..2 {
            let range = ParamRange::try_new(j as f64 * PI, (j + 1) as f64 * PI)?;
            let e = Oriented::forward(s.add_edge(Edge {
                start: vs[j],
                end: vs[1 - j],
                curve: Some(Arc::new(Circle3d::new(cap_frame, self.r_small, range)?)),
                range,
                tolerance: self.eps,
                is_degenerated: false,
            }));
            rim.push(e);
            let wire = if plus {
                vec![
                    Oriented::forward(self.arcs[sigma_i][j]),
                    g[1 - j],
                    e.flipped(),
                    g[j].flipped(),
                ]
            } else {
                vec![
                    e,
                    g[1 - j],
                    Oriented::reversed(self.arcs[sigma_i][j]),
                    g[j].flipped(),
                ]
            };
            faces.push(self.patch(s, fb, self.r_small, range, wire, false)?);
        }
        faces.push(self.cap(s, cap_frame, self.r_small, rim, !plus)?);
        Ok(faces)
    }

    fn big_shell_with_windows(&self, s: &mut BRepStore) -> KernelResult<Vec<Oriented<Face>>> {
        let fa = self.big_frame()?;
        let (phi_neg, phi_pos) = self.phi_bounds();
        let top_frame = axes(self.center + self.u * self.top_a, self.u, self.e_x)?;
        let bot_frame = axes(self.center - self.u * self.along_a, self.u, self.e_x)?;
        let (vt, vb) = self.build_big_cap_vertices(s)?;
        let top_order = [vt[0][1], vt[0][0], vt[1][0], vt[1][1]];
        let bot_order = [vb[0][1], vb[0][0], vb[1][0], vb[1][1]];
        let spans = [
            (phi_neg, phi_pos),
            (phi_pos, PI - phi_pos),
            (PI - phi_pos, PI - phi_neg),
            (PI - phi_neg, TAU + phi_neg),
        ];
        let mut top_arcs = Vec::with_capacity(4);
        let mut bot_arcs = Vec::with_capacity(4);
        for (i, &(a0, a1)) in spans.iter().enumerate() {
            let range = ParamRange::try_new(a0, a1)?;
            top_arcs.push(Oriented::forward(s.add_edge(Edge {
                start: top_order[i],
                end: top_order[(i + 1) % 4],
                curve: Some(Arc::new(Circle3d::new(top_frame, self.r_big, range)?)),
                range,
                tolerance: self.eps,
                is_degenerated: false,
            })));
            bot_arcs.push(Oriented::forward(s.add_edge(Edge {
                start: bot_order[i],
                end: bot_order[(i + 1) % 4],
                curve: Some(Arc::new(Circle3d::new(bot_frame, self.r_big, range)?)),
                range,
                tolerance: self.eps,
                is_degenerated: false,
            })));
        }
        let mut gt = [[Oriented::forward(top_arcs[0].id); 2]; 2];
        let mut gb = [[Oriented::forward(bot_arcs[0].id); 2]; 2];
        for i in 0..2 {
            for j in 0..2 {
                gt[i][j] = Oriented::forward(linear_edge(s, self.poles[i][j], vt[i][j], self.eps)?);
                gb[i][j] = Oriented::forward(linear_edge(s, vb[i][j], self.poles[i][j], self.eps)?);
            }
        }
        let faces = vec![
            self.patch(
                s,
                fa,
                self.r_big,
                ParamRange::try_new(phi_neg, phi_pos)?,
                vec![
                    Oriented::reversed(self.arcs[0][0]),
                    gt[0][0],
                    top_arcs[0].flipped(),
                    gt[0][1].flipped(),
                ],
                false,
            )?,
            self.patch(
                s,
                fa,
                self.r_big,
                ParamRange::try_new(phi_neg, phi_pos)?,
                vec![
                    bot_arcs[0],
                    gb[0][0],
                    Oriented::reversed(self.arcs[0][1]),
                    gb[0][1].flipped(),
                ],
                false,
            )?,
            self.patch(
                s,
                fa,
                self.r_big,
                ParamRange::try_new(PI - phi_pos, PI - phi_neg)?,
                vec![
                    Oriented::forward(self.arcs[1][0]),
                    gt[1][1],
                    top_arcs[2].flipped(),
                    gt[1][0].flipped(),
                ],
                false,
            )?,
            self.patch(
                s,
                fa,
                self.r_big,
                ParamRange::try_new(PI - phi_pos, PI - phi_neg)?,
                vec![
                    bot_arcs[2],
                    gb[1][1],
                    Oriented::forward(self.arcs[1][1]),
                    gb[1][0].flipped(),
                ],
                false,
            )?,
            self.patch(
                s,
                fa,
                self.r_big,
                ParamRange::try_new(phi_pos, PI - phi_pos)?,
                vec![
                    bot_arcs[1],
                    gb[1][0],
                    gt[1][0],
                    top_arcs[1].flipped(),
                    gt[0][0].flipped(),
                    gb[0][0].flipped(),
                ],
                false,
            )?,
            self.patch(
                s,
                fa,
                self.r_big,
                ParamRange::try_new(PI - phi_neg, TAU + phi_neg)?,
                vec![
                    bot_arcs[3],
                    gb[0][1],
                    gt[0][1],
                    top_arcs[3].flipped(),
                    gt[1][1].flipped(),
                    gb[1][1].flipped(),
                ],
                false,
            )?,
            self.cap(s, top_frame, self.r_big, top_arcs, false)?,
            self.cap(s, bot_frame, self.r_big, bot_arcs, true)?,
        ];
        Ok(faces)
    }

    fn build_big_cap_vertices(&self, s: &mut BRepStore) -> KernelResult<(VertexGrid, VertexGrid)> {
        let mut vt = [[self.poles[0][0]; 2]; 2];
        let mut vb = [[self.poles[0][0]; 2]; 2];
        for i in 0..2 {
            for j in 0..2 {
                let pt = s.vertex(self.poles[i][j])?.point;
                let z = (pt - self.center).dot(self.u.as_vec());
                vt[i][j] = s.add_vertex(pt + self.u * (self.top_a - z), self.eps);
                vb[i][j] = s.add_vertex(pt - self.u * (self.along_a + z), self.eps);
            }
        }
        Ok((vt, vb))
    }
}

pub(super) fn apply(
    s: &mut BRepStore,
    a: SolidId,
    b: SolidId,
    op: BooleanOp,
    tol: Tolerance,
) -> KernelResult<Option<Vec<SolidId>>> {
    let eps = tol.confusion;
    let (Some(ta), Some(tb)) = (tube(s, a, eps)?, tube(s, b, eps)?) else {
        return Ok(None);
    };
    let (swapped, big, small) = if ta.radius >= tb.radius {
        (false, ta, tb)
    } else {
        (true, tb, ta)
    };
    if (big.radius - small.radius).abs() <= eps {
        return Ok(None);
    }
    let (u, v) = (big.axis, small.axis);
    let cross = u.cross(v);
    let sin_a = cross.norm();
    if sin_a <= 1e-12 {
        return Ok(None);
    }
    let n = unit(cross)?;
    let delta = small.base - big.base;
    let offset_n = delta.dot(n.as_vec());
    if offset_n.abs() + small.radius >= big.radius - eps {
        return Ok(None);
    }
    let cos_a = u.dot(v);
    let along_a = delta.cross(v.as_vec()).dot(n.as_vec()) / sin_a;
    let along_b = delta.cross(u.as_vec()).dot(n.as_vec()) / sin_a;
    let max_z = (small.radius + big.radius * cos_a.abs()) / sin_a;
    let max_s = (small.radius * cos_a.abs() + big.radius) / sin_a;
    if [
        along_a - max_z,
        big.height - along_a - max_z,
        along_b - max_s,
        small.height - along_b - max_s,
    ]
    .iter()
    .any(|&gap| gap <= eps)
    {
        return Err(unsupported("cylinder ends intersect the saddle region"));
    }
    let center = big.base + u * along_a;
    let e_x = unit(n.cross(u))?;
    let w = unit(v.cross(n))?;
    let sf = SaddleFrame {
        center,
        v,
        n,
        w,
        r_big: big.radius,
        r_small: small.radius,
        offset_n,
        cos_a,
        sin_a,
    };
    let poles = [
        [
            s.add_vertex(sf.eval(1.0, 0.0), eps),
            s.add_vertex(sf.eval(1.0, PI), eps),
        ],
        [
            s.add_vertex(sf.eval(-1.0, 0.0), eps),
            s.add_vertex(sf.eval(-1.0, PI), eps),
        ],
    ];
    let arcs = [
        [
            make_saddle_arc(s, sf, 1.0, 0.0, poles[0][0], poles[0][1], eps)?,
            make_saddle_arc(s, sf, 1.0, PI, poles[0][1], poles[0][0], eps)?,
        ],
        [
            make_saddle_arc(s, sf, -1.0, 0.0, poles[1][0], poles[1][1], eps)?,
            make_saddle_arc(s, sf, -1.0, PI, poles[1][1], poles[1][0], eps)?,
        ],
    ];
    let tee = Tee {
        center,
        u,
        v,
        e_x,
        n,
        r_big: big.radius,
        r_small: small.radius,
        offset_n,
        along_a,
        top_a: big.height - along_a,
        along_b,
        top_b: small.height - along_b,
        arcs,
        poles,
        eps,
    };
    let ids = match (op, swapped) {
        (BooleanOp::Common, _) => {
            let mut faces = vec![
                tee.window_face(s, true, false)?,
                tee.window_face(s, false, false)?,
            ];
            faces.extend(tee.small_middle(s, false)?);
            vec![solid(s, faces)]
        }
        (BooleanOp::Cut, false) => {
            let mut faces = tee.big_shell_with_windows(s)?;
            faces.extend(tee.small_middle(s, true)?);
            vec![solid(s, faces)]
        }
        (BooleanOp::Cut, true) => {
            let mut pos = tee.small_end(s, true)?;
            pos.push(tee.window_face(s, true, true)?);
            let mut neg = tee.small_end(s, false)?;
            neg.push(tee.window_face(s, false, true)?);
            vec![solid(s, pos), solid(s, neg)]
        }
        (BooleanOp::Fuse, _) => {
            let mut faces = tee.big_shell_with_windows(s)?;
            faces.extend(tee.small_end(s, true)?);
            faces.extend(tee.small_end(s, false)?);
            vec![solid(s, faces)]
        }
    };
    Ok(Some(ids))
}
