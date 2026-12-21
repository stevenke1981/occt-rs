#![forbid(unsafe_code)]

//! Core 2D/3D geometric primitives, coordinate frames, transforms, bounding boxes,
//! and precision tolerances mirroring OCCT's `gp_*`, `Bnd_Box`, and `Precision`.

pub mod bbox;
pub mod mat;
pub mod solver;
mod triangle;
pub mod trsf;

pub use bbox::{BBox2, BBox3};
pub use mat::{Mat3, Quaternion};
pub use solver::{brent_root, golden_section_min, solve_linear_nxn};
pub use triangle::closest_points_between_triangles;
pub use trsf::Trsf;

use std::ops::{Add, Div, Mul, Neg, Sub};

/// Standard geometric tolerances matching Open CASCADE `Precision` conventions.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Tolerance {
    /// Spatial point coincidence tolerance (default `1e-7`).
    pub confusion: f64,
    /// Angular coincidence tolerance in radians (default `1e-12`).
    pub angular: f64,
    /// Parametric domain tolerance (default `1e-9`).
    pub parametric: f64,
}

impl Default for Tolerance {
    fn default() -> Self {
        Self::STANDARD
    }
}

impl Tolerance {
    pub const STANDARD: Self = Self {
        confusion: 1e-7,
        angular: 1e-12,
        parametric: 1e-9,
    };

    #[must_use]
    pub fn with_confusion(mut self, confusion: f64) -> Self {
        self.confusion = confusion.abs();
        self
    }

    #[must_use]
    pub fn approx_eq(&self, a: f64, b: f64) -> bool {
        (a - b).abs() <= self.confusion
    }

    #[must_use]
    pub fn approx_zero(&self, v: f64) -> bool {
        v.abs() <= self.confusion
    }
}

/// 2D Cartesian point (`gp_Pnt2d`).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Point2 {
    pub x: f64,
    pub y: f64,
}

impl Point2 {
    pub const ORIGIN: Self = Self { x: 0.0, y: 0.0 };

    #[must_use]
    pub const fn new(x: f64, y: f64) -> Self {
        Self { x, y }
    }

    #[must_use]
    pub fn distance(self, other: Self) -> f64 {
        (other - self).norm()
    }

    #[must_use]
    pub fn is_finite(self) -> bool {
        self.x.is_finite() && self.y.is_finite()
    }
}

/// 2D vector (`gp_Vec2d`).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Vec2 {
    pub x: f64,
    pub y: f64,
}

impl Vec2 {
    pub const ZERO: Self = Self { x: 0.0, y: 0.0 };

    #[must_use]
    pub const fn new(x: f64, y: f64) -> Self {
        Self { x, y }
    }

    #[must_use]
    pub fn dot(self, other: Self) -> f64 {
        self.x * other.x + self.y * other.y
    }

    #[must_use]
    pub fn cross(self, other: Self) -> f64 {
        self.x * other.y - self.y * other.x
    }

    #[must_use]
    pub fn norm_squared(self) -> f64 {
        self.dot(self)
    }

    #[must_use]
    pub fn norm(self) -> f64 {
        self.norm_squared().sqrt()
    }
}

impl Sub for Point2 {
    type Output = Vec2;
    fn sub(self, rhs: Self) -> Vec2 {
        Vec2::new(self.x - rhs.x, self.y - rhs.y)
    }
}

impl Add<Vec2> for Point2 {
    type Output = Point2;
    fn add(self, rhs: Vec2) -> Point2 {
        Point2::new(self.x + rhs.x, self.y + rhs.y)
    }
}

impl Add for Vec2 {
    type Output = Vec2;
    fn add(self, rhs: Self) -> Self {
        Self::new(self.x + rhs.x, self.y + rhs.y)
    }
}

impl Sub for Vec2 {
    type Output = Vec2;
    fn sub(self, rhs: Self) -> Self {
        Self::new(self.x - rhs.x, self.y - rhs.y)
    }
}

impl Mul<f64> for Vec2 {
    type Output = Vec2;
    fn mul(self, rhs: f64) -> Self {
        Self::new(self.x * rhs, self.y * rhs)
    }
}

/// 3D Cartesian point (`gp_Pnt`).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Point3 {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Point3 {
    pub const ORIGIN: Self = Self {
        x: 0.0,
        y: 0.0,
        z: 0.0,
    };

    #[must_use]
    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }

    #[must_use]
    pub const fn to_array(self) -> [f64; 3] {
        [self.x, self.y, self.z]
    }

    #[must_use]
    pub fn distance_squared(self, other: Self) -> f64 {
        (other - self).norm_squared()
    }

    #[must_use]
    pub fn distance(self, other: Self) -> f64 {
        self.distance_squared(other).sqrt()
    }

    #[must_use]
    pub fn is_equal(self, other: Self, tol: Tolerance) -> bool {
        self.distance_squared(other) <= tol.confusion * tol.confusion
    }

    #[must_use]
    pub fn midpoint(self, other: Self) -> Self {
        Self::new(
            0.5 * (self.x + other.x),
            0.5 * (self.y + other.y),
            0.5 * (self.z + other.z),
        )
    }

    #[must_use]
    pub fn is_finite(self) -> bool {
        self.x.is_finite() && self.y.is_finite() && self.z.is_finite()
    }
}

/// 3D vector (`gp_Vec`).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Vec3 {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Vec3 {
    pub const ZERO: Self = Self {
        x: 0.0,
        y: 0.0,
        z: 0.0,
    };
    pub const X: Self = Self {
        x: 1.0,
        y: 0.0,
        z: 0.0,
    };
    pub const Y: Self = Self {
        x: 0.0,
        y: 1.0,
        z: 0.0,
    };
    pub const Z: Self = Self {
        x: 0.0,
        y: 0.0,
        z: 1.0,
    };

    #[must_use]
    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }

    #[must_use]
    pub const fn to_array(self) -> [f64; 3] {
        [self.x, self.y, self.z]
    }

    #[must_use]
    pub fn dot(self, other: Self) -> f64 {
        self.x * other.x + self.y * other.y + self.z * other.z
    }

    #[must_use]
    pub fn cross(self, other: Self) -> Self {
        Self::new(
            self.y * other.z - self.z * other.y,
            self.z * other.x - self.x * other.z,
            self.x * other.y - self.y * other.x,
        )
    }

    #[must_use]
    pub fn norm_squared(self) -> f64 {
        self.dot(self)
    }

    #[must_use]
    pub fn norm(self) -> f64 {
        self.norm_squared().sqrt()
    }

    #[must_use]
    pub fn try_normalize(self) -> Option<Dir3> {
        Dir3::try_from_vec(self)
    }

    #[must_use]
    pub fn is_finite(self) -> bool {
        self.x.is_finite() && self.y.is_finite() && self.z.is_finite()
    }
}

impl Sub for Point3 {
    type Output = Vec3;
    fn sub(self, rhs: Self) -> Vec3 {
        Vec3::new(self.x - rhs.x, self.y - rhs.y, self.z - rhs.z)
    }
}

impl Add<Vec3> for Point3 {
    type Output = Point3;
    fn add(self, rhs: Vec3) -> Point3 {
        Point3::new(self.x + rhs.x, self.y + rhs.y, self.z + rhs.z)
    }
}

impl Sub<Vec3> for Point3 {
    type Output = Point3;
    fn sub(self, rhs: Vec3) -> Point3 {
        Point3::new(self.x - rhs.x, self.y - rhs.y, self.z - rhs.z)
    }
}

impl Add for Vec3 {
    type Output = Vec3;
    fn add(self, rhs: Self) -> Self {
        Self::new(self.x + rhs.x, self.y + rhs.y, self.z + rhs.z)
    }
}

impl Sub for Vec3 {
    type Output = Vec3;
    fn sub(self, rhs: Self) -> Self {
        Self::new(self.x - rhs.x, self.y - rhs.y, self.z - rhs.z)
    }
}

impl Neg for Vec3 {
    type Output = Vec3;
    fn neg(self) -> Self {
        Self::new(-self.x, -self.y, -self.z)
    }
}

impl Mul<f64> for Vec3 {
    type Output = Vec3;
    fn mul(self, rhs: f64) -> Self {
        Self::new(self.x * rhs, self.y * rhs, self.z * rhs)
    }
}

impl Mul<Vec3> for f64 {
    type Output = Vec3;
    fn mul(self, rhs: Vec3) -> Vec3 {
        rhs * self
    }
}

impl Div<f64> for Vec3 {
    type Output = Vec3;
    fn div(self, rhs: f64) -> Self {
        Self::new(self.x / rhs, self.y / rhs, self.z / rhs)
    }
}

/// Guaranteed unit-length 3D direction (`gp_Dir`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Dir3 {
    vec: Vec3,
}

impl Dir3 {
    pub const X: Self = Self { vec: Vec3::X };
    pub const Y: Self = Self { vec: Vec3::Y };
    pub const Z: Self = Self { vec: Vec3::Z };
    pub const NEG_X: Self = Self {
        vec: Vec3::new(-1.0, 0.0, 0.0),
    };
    pub const NEG_Y: Self = Self {
        vec: Vec3::new(0.0, -1.0, 0.0),
    };
    pub const NEG_Z: Self = Self {
        vec: Vec3::new(0.0, 0.0, -1.0),
    };

    /// Creates a normalized `Dir3`, returning `None` for zero-length or non-finite vectors.
    #[must_use]
    pub fn try_from_vec(v: Vec3) -> Option<Self> {
        if !v.is_finite() {
            return None;
        }
        let n = v.norm();
        if n <= Tolerance::STANDARD.angular {
            return None;
        }
        Some(Self { vec: v / n })
    }

    #[must_use]
    pub fn try_new(x: f64, y: f64, z: f64) -> Option<Self> {
        Self::try_from_vec(Vec3::new(x, y, z))
    }

    #[must_use]
    pub const fn as_vec(self) -> Vec3 {
        self.vec
    }

    #[must_use]
    pub fn dot(self, other: Self) -> f64 {
        self.vec.dot(other.vec)
    }

    #[must_use]
    pub fn cross(self, other: Self) -> Vec3 {
        self.vec.cross(other.vec)
    }

    /// Returns any deterministic unit vector orthogonal to `self`.
    #[must_use]
    pub fn any_orthogonal(self) -> Self {
        let candidate = if self.vec.x.abs() < 0.9 {
            Vec3::X
        } else {
            Vec3::Y
        };
        let ortho = self.vec.cross(candidate);
        Self::try_from_vec(ortho).unwrap_or(Self::Z)
    }
}

impl Neg for Dir3 {
    type Output = Self;
    fn neg(self) -> Self {
        Self { vec: -self.vec }
    }
}

impl Mul<f64> for Dir3 {
    type Output = Vec3;
    fn mul(self, rhs: f64) -> Vec3 {
        self.vec * rhs
    }
}

/// 3D axis defined by origin and unit direction (`gp_Ax1`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ax1 {
    pub origin: Point3,
    pub direction: Dir3,
}

impl Ax1 {
    pub const OX: Self = Self {
        origin: Point3::ORIGIN,
        direction: Dir3::X,
    };
    pub const OY: Self = Self {
        origin: Point3::ORIGIN,
        direction: Dir3::Y,
    };
    pub const OZ: Self = Self {
        origin: Point3::ORIGIN,
        direction: Dir3::Z,
    };

    #[must_use]
    pub const fn new(origin: Point3, direction: Dir3) -> Self {
        Self { origin, direction }
    }
}

/// Right-handed local 3D coordinate system (`gp_Ax2` / `gp_Ax3`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ax3 {
    pub origin: Point3,
    pub x_dir: Dir3,
    pub y_dir: Dir3,
    pub z_dir: Dir3,
}

impl Default for Ax3 {
    fn default() -> Self {
        Self::STANDARD
    }
}

impl Ax3 {
    pub const STANDARD: Self = Self {
        origin: Point3::ORIGIN,
        x_dir: Dir3::X,
        y_dir: Dir3::Y,
        z_dir: Dir3::Z,
    };

    /// Builds a right-handed frame from origin and Z axis using a deterministic X axis.
    #[must_use]
    pub fn from_origin_and_z(origin: Point3, z_dir: Dir3) -> Self {
        let x_dir = z_dir.any_orthogonal();
        let y_dir = Dir3::try_from_vec(z_dir.cross(x_dir)).unwrap_or(Dir3::Y);
        Self {
            origin,
            x_dir,
            y_dir,
            z_dir,
        }
    }

    /// Builds a right-handed frame from origin, Z axis, and reference X direction.
    /// Returns `None` if `z_dir` and `x_ref` are collinear.
    #[must_use]
    pub fn try_from_origin_z_x(origin: Point3, z_dir: Dir3, x_ref: Dir3) -> Option<Self> {
        let y_dir = Dir3::try_from_vec(z_dir.cross(x_ref))?;
        let x_dir = Dir3::try_from_vec(y_dir.cross(z_dir))?;
        Some(Self {
            origin,
            x_dir,
            y_dir,
            z_dir,
        })
    }

    /// Converts local coordinates `(x, y, z)` to world `Point3`.
    #[must_use]
    pub fn to_world_point(&self, x: f64, y: f64, z: f64) -> Point3 {
        self.origin + self.x_dir * x + self.y_dir * y + self.z_dir * z
    }

    /// Converts a world `Point3` to local `(x, y, z)` coordinates.
    #[must_use]
    pub fn to_local_coords(&self, p: Point3) -> (f64, f64, f64) {
        let d = p - self.origin;
        (
            d.dot(self.x_dir.as_vec()),
            d.dot(self.y_dir.as_vec()),
            d.dot(self.z_dir.as_vec()),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::FRAC_PI_2;

    #[test]
    fn dir3_rejects_zero_and_normalizes() {
        assert!(Dir3::try_new(0.0, 0.0, 0.0).is_none());
        assert!(Dir3::try_new(f64::NAN, 1.0, 0.0).is_none());
        let d = Dir3::try_new(3.0, 4.0, 0.0).expect("invariant: non-zero vector");
        assert!((d.as_vec().norm() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn trsf_rotation_90_deg_around_z() {
        let rot = Trsf::rotation(Ax1::OZ, FRAC_PI_2);
        let p = rot.apply_point(Point3::new(1.0, 0.0, 2.0));
        assert!(p.is_equal(Point3::new(0.0, 1.0, 2.0), Tolerance::STANDARD));
        assert!(rot.is_rigid(Tolerance::STANDARD));
    }

    #[test]
    fn trsf_inverse_mirror_and_normal_transform() {
        let t = Trsf::translation(Vec3::new(3.0, -2.0, 5.0))
            .compose(&Trsf::rotation(Ax1::OY, 0.7))
            .compose(&Trsf::uniform_scale(2.5));
        let inv = t.try_inverse().expect("invertible similarity");
        let p = Point3::new(1.2, -3.4, 0.8);
        assert!(
            inv.apply_point(t.apply_point(p))
                .is_equal(p, Tolerance::STANDARD)
        );
        assert!((t.similarity_scale(Tolerance::STANDARD).expect("sim") - 2.5).abs() < 1e-12);
        assert!(!t.is_rigid(Tolerance::STANDARD));

        let mirror = Trsf::mirror_plane(Point3::new(0.0, 0.0, 1.0), Dir3::Z);
        assert!((mirror.determinant() + 1.0).abs() < 1e-12);
        assert!(
            mirror
                .apply_point(Point3::new(2.0, 3.0, 4.0))
                .is_equal(Point3::new(2.0, 3.0, -2.0), Tolerance::STANDARD)
        );

        let singular = Trsf::non_uniform_scale(1.0, 0.0, 1.0);
        assert!(singular.try_inverse().is_none());

        let squash = Trsf::non_uniform_scale(2.0, 1.0, 1.0);
        let n = Dir3::try_new(1.0, 1.0, 0.0).expect("normal");
        let nt = squash.try_apply_normal(n).expect("transformed normal");
        let tangent = squash.apply_vec(Vec3::new(1.0, -1.0, 0.0));
        assert!(nt.as_vec().dot(tangent).abs() < 1e-12);
    }

    #[test]
    fn ax3_round_trip_local_world() {
        let z = Dir3::try_new(0.0, 1.0, 1.0).expect("invariant: non-zero");
        let frame = Ax3::from_origin_and_z(Point3::new(1.0, 2.0, 3.0), z);
        let world = frame.to_world_point(2.5, -1.0, 4.0);
        let (lx, ly, lz) = frame.to_local_coords(world);
        assert!((lx - 2.5).abs() < 1e-12);
        assert!((ly + 1.0).abs() < 1e-12);
        assert!((lz - 4.0).abs() < 1e-12);
    }

    #[test]
    fn bbox_overlaps_contains_and_size() {
        let a = BBox3::from_points([Point3::ORIGIN, Point3::new(2.0, 3.0, 4.0)])
            .expect("invariant: non-empty");
        let b = BBox3::from_points([Point3::new(2.0, 0.0, 0.0), Point3::new(5.0, 1.0, 1.0)])
            .expect("invariant: non-empty");
        assert!(a.overlaps(&b, 1e-7));
        assert!(a.contains_point(Point3::new(1.0, 1.0, 1.0), 1e-7));
        assert!(!a.contains_point(Point3::new(3.0, 1.0, 1.0), 1e-7));
        assert_eq!(a.size(), Vec3::new(2.0, 3.0, 4.0));

        let b2 = BBox2::from_points([Point2::ORIGIN, Point2::new(3.0, 4.0)]).expect("non-empty");
        assert!(b2.contains_point(Point2::new(1.5, 2.0), 1e-7));
        assert_eq!(b2.center(), Point2::new(1.5, 2.0));
    }
}
