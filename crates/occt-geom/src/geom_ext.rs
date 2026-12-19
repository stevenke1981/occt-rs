//! Differential geometry (curvature, Frenet frame) and analytic surface-surface intersections.

use occt_core::{Curve3d, ParamRange};
use occt_math::{Ax3, Dir3, Point3, Tolerance};

use crate::{Circle3d, Line3d, Plane, Sphere};

/// Scalar curvature `|C' x C''| / |C'|^3` at parameter `t`, or `None` at a stationary point.
#[must_use]
pub fn curve_curvature(curve: &dyn Curve3d, t: f64) -> Option<f64> {
    let d1 = curve.d1(t);
    let d2 = curve.d2(t);
    let speed = d1.norm();
    if !speed.is_finite() || speed <= Tolerance::STANDARD.angular {
        return None;
    }
    Some(d1.cross(d2).norm() / (speed * speed * speed))
}

/// Orthonormal Frenet-Serret frame `(origin = C(t), x = N, y = B, z = T)`, or `None` at inflection points.
#[must_use]
pub fn curve_frenet_frame(curve: &dyn Curve3d, t: f64) -> Option<Ax3> {
    let p = curve.point(t);
    let d1 = curve.d1(t);
    let d2 = curve.d2(t);
    let tangent = Dir3::try_from_vec(d1)?;
    let binormal = Dir3::try_from_vec(d1.cross(d2))?;
    let normal = Dir3::try_from_vec(binormal.cross(tangent))?;
    Ax3::try_from_origin_z_x(p, tangent, normal)
}

/// Intersects two infinite planes, returning the 3D intersection line parameterized over `[-1, 1]`.
#[must_use]
pub fn intersect_plane_plane(p1: &Plane, p2: &Plane, tol: Tolerance) -> Option<Line3d> {
    let n1 = p1.frame().z_dir.as_vec();
    let n2 = p2.frame().z_dir.as_vec();
    let dir_vec = n1.cross(n2);
    let dir = Dir3::try_from_vec(dir_vec)?;
    if dir_vec.norm() <= tol.angular {
        return None;
    }
    let d1 = n1.dot(p1.frame().origin - Point3::ORIGIN);
    let d2 = n2.dot(p2.frame().origin - Point3::ORIGIN);
    let denom = dir_vec.norm_squared();
    let origin_vec = (dir_vec.cross(n1) * d2 + n2.cross(dir_vec) * d1) / denom;
    let range = ParamRange::try_new(-1.0, 1.0).ok()?;
    Some(Line3d::new(
        Point3::new(origin_vec.x, origin_vec.y, origin_vec.z),
        dir,
        range,
    ))
}

/// Intersects an infinite plane with a sphere, returning the intersection circle when non-tangent.
#[must_use]
pub fn intersect_plane_sphere(plane: &Plane, sphere: &Sphere, tol: Tolerance) -> Option<Circle3d> {
    let n = plane.frame().z_dir;
    let center = sphere.frame().origin;
    let signed_dist = (center - plane.frame().origin).dot(n.as_vec());
    let r = sphere.radius();
    let r2_sq = r * r - signed_dist * signed_dist;
    if r2_sq <= tol.confusion * tol.confusion {
        return None;
    }
    let circle_origin = center - n * signed_dist;
    let circle_frame = Ax3::from_origin_and_z(circle_origin, n);
    Circle3d::full(circle_frame, r2_sq.sqrt()).ok()
}
