//! Builds the CSG and swept solids of a STEP file with the exact primitives and
//! booleans. Anything they cannot express exactly is an error.

use std::f64::consts::TAU;

use occt_bo::{BooleanOp, boolean_solids_exact};
use occt_core::{KernelError, KernelResult};
use occt_io::{StepBooleanOp, StepCsg, StepProfile};
use occt_math::{Ax3, Dir3, Point3, Tolerance, Trsf, Vec3};
use occt_prim::{MakeBox, MakeCone, MakeCylinder, MakePrism, MakeRevol, MakeSphere, MakeTorus};
use occt_topo::{BRepStore, SolidId, transform_solid};

use super::load::unsupported;

fn single(store: &mut BRepStore, recipe: &StepCsg) -> KernelResult<SolidId> {
    match build(store, recipe)?.as_slice() {
        [solid] => Ok(*solid),
        _ => Err(unsupported("a CSG operand falls apart into several solids")),
    }
}

fn combine(
    store: &mut BRepStore,
    a: SolidId,
    b: SolidId,
    op: BooleanOp,
) -> KernelResult<Vec<SolidId>> {
    let found = boolean_solids_exact(store, a, b, op, Tolerance::STANDARD)?;
    if found.is_empty() {
        return Err(unsupported("a CSG boolean result is empty"));
    }
    Ok(found)
}

/// The solids of one description.
pub(super) fn build(store: &mut BRepStore, recipe: &StepCsg) -> KernelResult<Vec<SolidId>> {
    let solid = match recipe {
        StepCsg::Block { frame, size } => {
            let [x, y, z] = *size;
            let local = MakeBox::new(Point3::ORIGIN, x, y, z).build(store)?;
            transform_solid(store, local, &Trsf::from_ax3_to_world(*frame))?
        }
        &StepCsg::Cylinder {
            frame,
            radius,
            height,
        } => MakeCylinder::new(frame, radius, height).build(store)?,
        &StepCsg::Cone {
            frame,
            base_radius,
            top_radius,
            height,
        } => MakeCone::new(frame, base_radius, top_radius, height).build(store)?,
        &StepCsg::Sphere { center, radius } => MakeSphere::new(center, radius).build(store)?,
        &StepCsg::Torus {
            frame,
            major_radius,
            minor_radius,
        } => {
            if minor_radius >= major_radius {
                return Err(unsupported("a self-intersecting torus"));
            }
            MakeTorus::new(frame, major_radius, minor_radius).build(store)?
        }
        StepCsg::Extrusion {
            outer,
            holes,
            direction,
            depth,
        } => return extrusion(store, outer, holes, *direction, *depth),
        StepCsg::Revolution {
            outer,
            holes,
            origin,
            axis,
            angle,
        } => {
            if (angle.abs() - TAU).abs() > 1e-9 {
                return Err(unsupported("a partial revolution"));
            }
            let mut solid = revolved(store, outer, *origin, *axis)?;
            for hole in holes {
                let tool = revolved(store, hole, *origin, *axis)?;
                let found = combine(store, solid, tool, BooleanOp::Cut)?;
                let [only] = found[..] else {
                    return Err(unsupported("a revolved area whose hole splits it"));
                };
                solid = only;
            }
            solid
        }
        StepCsg::Boolean { op, left, right } => {
            let a = single(store, left)?;
            let b = single(store, right)?;
            let op = match op {
                StepBooleanOp::Union => BooleanOp::Fuse,
                StepBooleanOp::Intersection => BooleanOp::Common,
                StepBooleanOp::Difference => BooleanOp::Cut,
            };
            return combine(store, a, b, op);
        }
        StepCsg::Brep(solid) => *solid,
    };
    Ok(vec![solid])
}

/// The normal of a polygon by Newell's method.
fn normal(points: &[Point3]) -> KernelResult<Dir3> {
    let mut sum = Vec3::ZERO;
    for (i, &p) in points.iter().enumerate() {
        let q = points[(i + 1) % points.len()];
        sum = sum + (p - points[0]).cross(q - points[0]);
    }
    let n = Dir3::try_from_vec(sum).ok_or_else(|| unsupported("a profile without area"))?;
    let flat = points
        .iter()
        .all(|&p| (p - points[0]).dot(n.as_vec()).abs() <= 1e-6);
    if flat {
        Ok(n)
    } else {
        Err(unsupported("a profile that is not planar"))
    }
}

fn round(
    store: &mut BRepStore,
    frame: Ax3,
    radius: f64,
    direction: Dir3,
    start: f64,
    length: f64,
) -> KernelResult<SolidId> {
    if frame.z_dir.cross(direction).norm() > 1e-9 {
        return Err(unsupported("an oblique extrusion of a circle"));
    }
    let origin = frame.origin + direction.as_vec() * start;
    MakeCylinder::new(Ax3::from_origin_and_z(origin, direction), radius, length).build(store)
}

fn extrusion(
    store: &mut BRepStore,
    outer: &StepProfile,
    holes: &[StepProfile],
    direction: Dir3,
    depth: f64,
) -> KernelResult<Vec<SolidId>> {
    let sweep = direction.as_vec() * depth;
    let (mut solid, plane) = match outer {
        StepProfile::Circle { frame, radius } => (
            round(store, *frame, *radius, direction, 0.0, depth)?,
            frame.z_dir,
        ),
        StepProfile::Polygon(points) => {
            let plane = normal(points)?;
            if plane.as_vec().dot(direction.as_vec()).abs() <= 1e-9 {
                return Err(unsupported("an extrusion within the profile plane"));
            }
            let polygons: Vec<Vec<Point3>> = holes
                .iter()
                .filter_map(|h| match h {
                    StepProfile::Polygon(points) => Some(points.clone()),
                    StepProfile::Circle { .. } => None,
                })
                .collect();
            let prism = MakePrism::extrude_polygon_with_holes(points, &polygons, sweep);
            (prism.build(store)?, plane)
        }
    };
    let through_polygon = matches!(outer, StepProfile::Polygon(_));
    for hole in holes {
        let tool = match hole {
            StepProfile::Circle { frame, radius } => {
                // A longer tool cuts the same hole and leaves no coincident caps.
                if plane.cross(frame.z_dir).norm() > 1e-9 {
                    return Err(unsupported("a hole outside the profile plane"));
                }
                round(store, *frame, *radius, direction, -depth, 3.0 * depth)?
            }
            StepProfile::Polygon(_) if through_polygon => continue,
            StepProfile::Polygon(points) => {
                let long = direction.as_vec() * depth;
                let below: Vec<Point3> = points.iter().map(|&p| p - long).collect();
                MakePrism::extrude_polygon(&below, long * 3.0).build(store)?
            }
        };
        let found = combine(store, solid, tool, BooleanOp::Cut)?;
        let [only] = found[..] else {
            return Err(unsupported("a swept area whose hole splits it"));
        };
        solid = only;
    }
    Ok(vec![solid])
}

/// A full turn of a profile lying in a half plane through the axis.
fn revolved(
    store: &mut BRepStore,
    profile: &StepProfile,
    origin: Point3,
    axis: Dir3,
) -> KernelResult<SolidId> {
    let a = axis.as_vec();
    let split = |p: Point3| {
        let z = (p - origin).dot(a);
        (p - origin - a * z, z)
    };
    let bad = || KernelError::UnsupportedOperation {
        detail: "a revolved profile must lie in one half plane through the axis".into(),
    };
    match profile {
        StepProfile::Polygon(points) => {
            let x = points
                .iter()
                .map(|&p| split(p).0)
                .max_by(|u, v| u.norm().total_cmp(&v.norm()))
                .and_then(Dir3::try_from_vec)
                .ok_or_else(bad)?;
            let mut rz = Vec::with_capacity(points.len());
            for &p in points {
                let (radial, z) = split(p);
                let r = radial.dot(x.as_vec());
                if r < -1e-7 || (radial - x.as_vec() * r).norm() > 1e-6 {
                    return Err(bad());
                }
                rz.push([r.max(0.0), z]);
            }
            let frame = Ax3::try_from_origin_z_x(origin, axis, x).ok_or_else(bad)?;
            MakeRevol::new(frame, &rz).build(store)
        }
        StepProfile::Circle { frame, radius } => {
            let (radial, z) = split(frame.origin);
            let major = radial.norm();
            let x = Dir3::try_from_vec(radial).ok_or_else(bad)?;
            // The circle plane must contain the axis.
            if frame.z_dir.as_vec().dot(a).abs() > 1e-9
                || frame.z_dir.as_vec().dot(x.as_vec()).abs() > 1e-9
                || *radius >= major
            {
                return Err(bad());
            }
            let ring = Ax3::try_from_origin_z_x(origin + a * z, axis, x).ok_or_else(bad)?;
            MakeTorus::new(ring, major, *radius).build(store)
        }
    }
}
