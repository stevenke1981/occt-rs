//! Swept and CSG solids as plain descriptions. This crate has no primitive
//! builders or booleans; `occt_rs::exchange` evaluates the descriptions.

use occt_core::KernelResult;
use occt_math::{Ax3, Dir3, Point3, Trsf};

use super::args::{Args, unsupported};
use super::{StepEntity, StepLoader};
use crate::step_units::invalid;

const MAX_DEPTH: u8 = 32;

/// A closed planar boundary.
#[derive(Debug, Clone, PartialEq)]
pub enum StepProfile {
    /// Corners in order, without repeating the first.
    Polygon(Vec<Point3>),
    Circle {
        frame: Ax3,
        radius: f64,
    },
}

/// The operator of a `BOOLEAN_RESULT`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StepBooleanOp {
    Union,
    Intersection,
    Difference,
}

/// A solid described by primitives, sweeps and set operations, in millimetres
/// and radians.
#[derive(Debug, Clone, PartialEq)]
pub enum StepCsg {
    /// One corner at the frame origin, extending along its axes.
    Block {
        frame: Ax3,
        size: [f64; 3],
    },
    /// Base centre at the frame origin, axis along its z.
    Cylinder {
        frame: Ax3,
        radius: f64,
        height: f64,
    },
    Cone {
        frame: Ax3,
        base_radius: f64,
        top_radius: f64,
        height: f64,
    },
    Sphere {
        center: Point3,
        radius: f64,
    },
    Torus {
        frame: Ax3,
        major_radius: f64,
        minor_radius: f64,
    },
    Extrusion {
        outer: StepProfile,
        holes: Vec<StepProfile>,
        direction: Dir3,
        depth: f64,
    },
    Revolution {
        outer: StepProfile,
        holes: Vec<StepProfile>,
        origin: Point3,
        axis: Dir3,
        angle: f64,
    },
    Boolean {
        op: StepBooleanOp,
        left: Box<StepCsg>,
        right: Box<StepCsg>,
    },
    /// An operand given as a boundary representation.
    Brep(occt_topo::SolidId),
}

impl StepCsg {
    /// The description moved by a rigid placement. `Brep` operands are not
    /// moved; callers place those through their solid.
    #[must_use]
    pub fn moved(&self, t: &Trsf) -> Option<Self> {
        let frame = |f: Ax3| t.try_apply_ax3_proper(f, occt_math::Tolerance::STANDARD);
        let profile = |p: &StepProfile| {
            Some(match p {
                StepProfile::Polygon(points) => {
                    StepProfile::Polygon(points.iter().map(|&p| t.apply_point(p)).collect())
                }
                StepProfile::Circle { frame: f, radius } => StepProfile::Circle {
                    frame: frame(*f)?,
                    radius: *radius,
                },
            })
        };
        let profiles = |all: &[StepProfile]| all.iter().map(&profile).collect::<Option<Vec<_>>>();
        Some(match self {
            Self::Block { frame: f, size } => Self::Block {
                frame: frame(*f)?,
                size: *size,
            },
            Self::Cylinder {
                frame: f,
                radius,
                height,
            } => Self::Cylinder {
                frame: frame(*f)?,
                radius: *radius,
                height: *height,
            },
            Self::Cone {
                frame: f,
                base_radius,
                top_radius,
                height,
            } => Self::Cone {
                frame: frame(*f)?,
                base_radius: *base_radius,
                top_radius: *top_radius,
                height: *height,
            },
            Self::Sphere { center, radius } => Self::Sphere {
                center: t.apply_point(*center),
                radius: *radius,
            },
            Self::Torus {
                frame: f,
                major_radius,
                minor_radius,
            } => Self::Torus {
                frame: frame(*f)?,
                major_radius: *major_radius,
                minor_radius: *minor_radius,
            },
            Self::Extrusion {
                outer,
                holes,
                direction,
                depth,
            } => Self::Extrusion {
                outer: profile(outer)?,
                holes: profiles(holes)?,
                direction: t.try_apply_dir(*direction)?,
                depth: *depth,
            },
            Self::Revolution {
                outer,
                holes,
                origin,
                axis,
                angle,
            } => Self::Revolution {
                outer: profile(outer)?,
                holes: profiles(holes)?,
                origin: t.apply_point(*origin),
                axis: t.try_apply_dir(*axis)?,
                angle: *angle,
            },
            Self::Boolean { op, left, right } => Self::Boolean {
                op: *op,
                left: Box::new(left.moved(t)?),
                right: Box::new(right.moved(t)?),
            },
            Self::Brep(_) => return None,
        })
    }
}

impl StepLoader<'_> {
    /// `AXIS1_PLACEMENT` as origin and direction.
    fn axis1(&self, id: u64) -> KernelResult<(Point3, Dir3)> {
        let e = self.entity(id)?;
        if e.entity_type != "AXIS1_PLACEMENT" {
            return Err(unsupported("axis placement", e));
        }
        let args = Args::of(e);
        let origin = self.load_point(args.id_at(1)?)?;
        let axis = match args.raw(2)? {
            "$" => Dir3::Z,
            _ => self.load_dir(args.id_at(2)?)?,
        };
        Ok((origin, axis))
    }

    fn axis_frame(&self, id: u64) -> KernelResult<Ax3> {
        let (origin, axis) = self.axis1(id)?;
        Ok(Ax3::from_origin_and_z(origin, axis))
    }

    /// The description of a CSG or swept solid.
    pub(super) fn csg(
        &mut self,
        id: u64,
        store: &mut super::BRepStore,
        depth: u8,
    ) -> KernelResult<StepCsg> {
        if depth > MAX_DEPTH {
            return Err(invalid("cyclic or deeply nested CSG solid"));
        }
        let e = self.entity(id)?;
        let args = Args::of(e);
        Ok(match e.entity_type.as_str() {
            "CSG_SOLID" => self.csg(args.id_at(1)?, store, depth + 1)?,
            "MANIFOLD_SOLID_BREP" | "BREP_WITH_VOIDS" => StepCsg::Brep(self.load_solid(e, store)?),
            "BOOLEAN_RESULT" => {
                let op = match args.raw(1)? {
                    ".UNION." => StepBooleanOp::Union,
                    ".INTERSECTION." => StepBooleanOp::Intersection,
                    ".DIFFERENCE." => StepBooleanOp::Difference,
                    other => return Err(invalid(format!("unknown boolean operator {other}"))),
                };
                let left = Box::new(self.csg(args.id_at(2)?, store, depth + 1)?);
                let right = Box::new(self.csg(args.id_at(3)?, store, depth + 1)?);
                StepCsg::Boolean { op, left, right }
            }
            "BLOCK" => StepCsg::Block {
                frame: self.load_axis2(args.id_at(1)?)?,
                size: [
                    self.radius(&args, 2)?,
                    self.radius(&args, 3)?,
                    self.radius(&args, 4)?,
                ],
            },
            "RIGHT_CIRCULAR_CYLINDER" => StepCsg::Cylinder {
                frame: self.axis_frame(args.id_at(1)?)?,
                height: self.radius(&args, 2)?,
                radius: self.radius(&args, 3)?,
            },
            "RIGHT_CIRCULAR_CONE" => {
                let height = self.radius(&args, 2)?;
                let base_radius = self.length(&args, 3)?;
                let angle = args.number(4)? * self.units.rad;
                if !(base_radius >= 0.0 && angle > 0.0 && angle < std::f64::consts::FRAC_PI_2) {
                    return Err(invalid(format!("invalid cone #{id}")));
                }
                StepCsg::Cone {
                    frame: self.axis_frame(args.id_at(1)?)?,
                    base_radius,
                    top_radius: base_radius + height * angle.tan(),
                    height,
                }
            }
            "SPHERE" => StepCsg::Sphere {
                radius: self.radius(&args, 1)?,
                center: self.load_point(args.id_at(2)?)?,
            },
            "TORUS" => StepCsg::Torus {
                frame: self.axis_frame(args.id_at(1)?)?,
                major_radius: self.radius(&args, 2)?,
                minor_radius: self.radius(&args, 3)?,
            },
            "EXTRUDED_AREA_SOLID" => {
                let (outer, holes) = self.swept_area(args.id_at(1)?)?;
                StepCsg::Extrusion {
                    outer,
                    holes,
                    direction: self.load_dir(args.id_at(2)?)?,
                    depth: self.radius(&args, 3)?,
                }
            }
            "REVOLVED_AREA_SOLID" => {
                let (outer, holes) = self.swept_area(args.id_at(1)?)?;
                let (origin, axis) = self.axis1(args.id_at(2)?)?;
                StepCsg::Revolution {
                    outer,
                    holes,
                    origin,
                    axis,
                    angle: args.number(3)? * self.units.rad,
                }
            }
            _ => return Err(unsupported("solid", e)),
        })
    }

    /// Outer and inner boundaries of a planar swept area.
    fn swept_area(&self, id: u64) -> KernelResult<(StepProfile, Vec<StepProfile>)> {
        let e = self.entity(id)?;
        let args = Args::of(e);
        let mut outer = None;
        let mut holes = Vec::new();
        match e.entity_type.as_str() {
            "CURVE_BOUNDED_SURFACE" => {
                self.require_plane(args.id_at(1)?)?;
                for boundary in args.ids(2)? {
                    let entity = self.entity(boundary)?;
                    let profile = self.boundary_profile(boundary)?;
                    if entity.entity_type == "OUTER_BOUNDARY_CURVE" && outer.is_none() {
                        outer = Some(profile);
                    } else {
                        holes.push(profile);
                    }
                }
            }
            "ADVANCED_FACE" | "FACE_SURFACE" => {
                self.require_plane(args.id_at(2)?)?;
                for bound in args.ids(1)? {
                    let entity = self.entity(bound)?;
                    let profile = self.loop_profile(Args::of(entity).id_at(1)?)?;
                    if entity.entity_type == "FACE_OUTER_BOUND" && outer.is_none() {
                        outer = Some(profile);
                    } else {
                        holes.push(profile);
                    }
                }
            }
            _ => return Err(unsupported("swept area", e)),
        }
        let outer = match outer {
            Some(outer) => outer,
            None if !holes.is_empty() => holes.remove(0),
            None => return Err(invalid(format!("swept area #{id} has no boundary"))),
        };
        Ok((outer, holes))
    }

    fn require_plane(&self, id: u64) -> KernelResult<()> {
        let e = self.entity(id)?;
        if e.entity_type == "PLANE" {
            Ok(())
        } else {
            Err(unsupported("swept area surface", e))
        }
    }

    fn circle_profile(&self, e: &StepEntity) -> KernelResult<StepProfile> {
        let args = Args::of(e);
        Ok(StepProfile::Circle {
            frame: self.load_axis2(args.id_at(1)?)?,
            radius: self.radius(&args, 2)?,
        })
    }

    /// Corners collected from consecutive straight pieces.
    fn polygon(&self, mut points: Vec<Point3>) -> KernelResult<StepProfile> {
        let tol = 1000.0 * self.units.tol;
        points.dedup_by(|a, b| a.distance(*b) <= tol);
        if points.len() > 1 && points[0].distance(points[points.len() - 1]) <= tol {
            points.pop();
        }
        if points.len() < 3 {
            return Err(invalid("a profile needs at least three corners"));
        }
        Ok(StepProfile::Polygon(points))
    }

    /// A composite curve of straight pieces, a polyline or one full circle.
    fn boundary_profile(&self, id: u64) -> KernelResult<StepProfile> {
        let e = self.entity(id)?;
        match e.entity_type.as_str() {
            "CIRCLE" => self.circle_profile(e),
            "POLYLINE" => {
                let mut points = Vec::new();
                for p in Args::of(e).ids(1)? {
                    points.push(self.load_point(p)?);
                }
                self.polygon(points)
            }
            "OUTER_BOUNDARY_CURVE" | "BOUNDARY_CURVE" | "COMPOSITE_CURVE" => {
                let segments = Args::of(e).ids(1)?;
                let mut points = Vec::new();
                for &segment in &segments {
                    let segment = Args::of(self.entity(segment)?);
                    let forward = segment.flag(1);
                    let curve = self.entity(segment.id_at(2)?)?;
                    let mut piece = match curve.entity_type.as_str() {
                        "CIRCLE" if segments.len() == 1 => return self.circle_profile(curve),
                        "POLYLINE" => {
                            let mut points = Vec::new();
                            for p in Args::of(curve).ids(1)? {
                                points.push(self.load_point(p)?);
                            }
                            points
                        }
                        "TRIMMED_CURVE" => self.straight_piece(curve)?,
                        _ => return Err(unsupported("profile curve", curve)),
                    };
                    if !forward {
                        piece.reverse();
                    }
                    let tol = 1000.0 * self.units.tol;
                    if points
                        .last()
                        .is_some_and(|last: &Point3| last.distance(piece[0]) > tol)
                    {
                        return Err(invalid(format!("profile #{id} is not connected")));
                    }
                    points.extend(piece);
                }
                self.polygon(points)
            }
            _ => Err(unsupported("profile curve", e)),
        }
    }

    /// End points of a line trimmed at two points, in the sense of the curve.
    fn straight_piece(&self, e: &StepEntity) -> KernelResult<Vec<Point3>> {
        let args = Args::of(e);
        let basis = self.entity(args.id_at(1)?)?;
        if basis.entity_type != "LINE" {
            return Err(unsupported("profile curve", basis));
        }
        let line = Args::of(basis);
        let origin = self.load_point(line.id_at(1)?)?;
        let vector = Args::of(self.entity(line.id_at(2)?)?);
        let direction = self.load_dir(vector.id_at(1)?)?.as_vec() * self.length(&vector, 2)?;
        let end = |i: usize| -> KernelResult<Point3> {
            let raw = args.raw(i)?;
            let items = raw
                .strip_prefix('(')
                .and_then(|s| s.strip_suffix(')'))
                .map(super::split_top_level_args)
                .ok_or_else(|| invalid("invalid trim"))?;
            for item in &items {
                if let Some(value) = item
                    .strip_prefix("PARAMETER_VALUE(")
                    .and_then(|s| s.strip_suffix(')'))
                {
                    return Ok(origin + direction * super::parse_f64(value, "trim")?);
                }
            }
            let point = items
                .first()
                .ok_or_else(|| invalid("empty trim"))
                .and_then(|s| super::parse_ref(s))?;
            self.load_point(point)
        };
        // A trimmed curve runs from its first trim to its second.
        Ok(vec![end(2)?, end(3)?])
    }

    fn loop_profile(&self, id: u64) -> KernelResult<StepProfile> {
        let e = self.entity(id)?;
        let args = Args::of(e);
        let mut points = Vec::new();
        match e.entity_type.as_str() {
            "POLY_LOOP" => {
                for p in args.ids(1)? {
                    points.push(self.load_point(p)?);
                }
            }
            "EDGE_LOOP" => {
                let edges = args.ids(1)?;
                for &edge in &edges {
                    let oriented = Args::of(self.entity(edge)?);
                    let curve = Args::of(self.entity(oriented.id_at(3)?)?);
                    let geometry = self.entity(curve.id_at(3)?)?;
                    if geometry.entity_type == "CIRCLE" && edges.len() == 1 {
                        return self.circle_profile(geometry);
                    }
                    if geometry.entity_type != "LINE" {
                        return Err(unsupported("profile curve", geometry));
                    }
                    let at = if oriented.flag(4) { 1 } else { 2 };
                    let vertex = Args::of(self.entity(curve.id_at(at)?)?);
                    points.push(self.load_point(vertex.id_at(1)?)?);
                }
            }
            _ => return Err(unsupported("profile loop", e)),
        }
        self.polygon(points)
    }
}
