//! 3D affine/rigid transformation represented as row-major 3x4 matrix (`gp_Trsf`).

use crate::{Ax1, Ax3, Dir3, Point3, Tolerance, Vec3};

/// 3D affine/rigid transformation represented as row-major 3x4 matrix (`gp_Trsf`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Trsf {
    /// Row-major 3x4 matrix: `[r00, r01, r02, tx; r10, r11, r12, ty; r20, r21, r22, tz]`.
    pub m: [[f64; 4]; 3],
}

impl Default for Trsf {
    fn default() -> Self {
        Self::IDENTITY
    }
}

impl Trsf {
    pub const IDENTITY: Self = Self {
        m: [
            [1.0, 0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0],
        ],
    };

    #[must_use]
    pub const fn translation(v: Vec3) -> Self {
        Self {
            m: [
                [1.0, 0.0, 0.0, v.x],
                [0.0, 1.0, 0.0, v.y],
                [0.0, 0.0, 1.0, v.z],
            ],
        }
    }

    #[must_use]
    pub const fn uniform_scale(s: f64) -> Self {
        Self {
            m: [[s, 0.0, 0.0, 0.0], [0.0, s, 0.0, 0.0], [0.0, 0.0, s, 0.0]],
        }
    }

    /// Non-uniform scaling about the origin.
    #[must_use]
    pub const fn non_uniform_scale(sx: f64, sy: f64, sz: f64) -> Self {
        Self {
            m: [
                [sx, 0.0, 0.0, 0.0],
                [0.0, sy, 0.0, 0.0],
                [0.0, 0.0, sz, 0.0],
            ],
        }
    }

    /// Uniform scaling centered at `center`.
    #[must_use]
    pub fn scale_about(center: Point3, factor: f64) -> Self {
        let t = 1.0 - factor;
        Self {
            m: [
                [factor, 0.0, 0.0, t * center.x],
                [0.0, factor, 0.0, t * center.y],
                [0.0, 0.0, factor, t * center.z],
            ],
        }
    }

    /// Reflection across the plane defined by `origin` and unit `normal`.
    #[must_use]
    pub fn mirror_plane(origin: Point3, normal: Dir3) -> Self {
        let n = normal.as_vec();
        let d = n.x * origin.x + n.y * origin.y + n.z * origin.z;
        Self {
            m: [
                [
                    1.0 - 2.0 * n.x * n.x,
                    -2.0 * n.x * n.y,
                    -2.0 * n.x * n.z,
                    2.0 * d * n.x,
                ],
                [
                    -2.0 * n.y * n.x,
                    1.0 - 2.0 * n.y * n.y,
                    -2.0 * n.y * n.z,
                    2.0 * d * n.y,
                ],
                [
                    -2.0 * n.z * n.x,
                    -2.0 * n.z * n.y,
                    1.0 - 2.0 * n.z * n.z,
                    2.0 * d * n.z,
                ],
            ],
        }
    }

    /// Rodrigues rotation around an arbitrary 3D axis by `angle_rad`.
    #[must_use]
    pub fn rotation(axis: Ax1, angle_rad: f64) -> Self {
        let k = axis.direction.as_vec();
        let (s, c) = angle_rad.sin_cos();
        let t = 1.0 - c;
        let r00 = c + k.x * k.x * t;
        let r01 = k.x * k.y * t - k.z * s;
        let r02 = k.x * k.z * t + k.y * s;
        let r10 = k.y * k.x * t + k.z * s;
        let r11 = c + k.y * k.y * t;
        let r12 = k.y * k.z * t - k.x * s;
        let r20 = k.z * k.x * t - k.y * s;
        let r21 = k.z * k.y * t + k.x * s;
        let r22 = c + k.z * k.z * t;

        let o = axis.origin;
        let tx = o.x - (r00 * o.x + r01 * o.y + r02 * o.z);
        let ty = o.y - (r10 * o.x + r11 * o.y + r12 * o.z);
        let tz = o.z - (r20 * o.x + r21 * o.y + r22 * o.z);

        Self {
            m: [
                [r00, r01, r02, tx],
                [r10, r11, r12, ty],
                [r20, r21, r22, tz],
            ],
        }
    }

    /// Determinant of the linear 3x3 submatrix.
    #[must_use]
    pub fn determinant(&self) -> f64 {
        let m = &self.m;
        let c00 = m[1][1] * m[2][2] - m[1][2] * m[2][1];
        let c01 = m[1][2] * m[2][0] - m[1][0] * m[2][2];
        let c02 = m[1][0] * m[2][1] - m[1][1] * m[2][0];
        m[0][0] * c00 + m[0][1] * c01 + m[0][2] * c02
    }

    /// Returns the inverse affine transform, or `None` if the linear part is singular or non-finite.
    #[must_use]
    pub fn try_inverse(&self) -> Option<Self> {
        let det = self.determinant();
        if !det.is_finite() || det.abs() <= 1e-15 {
            return None;
        }
        let inv_det = 1.0 / det;
        let m = &self.m;
        let r = [
            [
                (m[1][1] * m[2][2] - m[1][2] * m[2][1]) * inv_det,
                (m[0][2] * m[2][1] - m[0][1] * m[2][2]) * inv_det,
                (m[0][1] * m[1][2] - m[0][2] * m[1][1]) * inv_det,
            ],
            [
                (m[1][2] * m[2][0] - m[1][0] * m[2][2]) * inv_det,
                (m[0][0] * m[2][2] - m[0][2] * m[2][0]) * inv_det,
                (m[0][2] * m[1][0] - m[0][0] * m[1][2]) * inv_det,
            ],
            [
                (m[1][0] * m[2][1] - m[1][1] * m[2][0]) * inv_det,
                (m[0][1] * m[2][0] - m[0][0] * m[2][1]) * inv_det,
                (m[0][0] * m[1][1] - m[0][1] * m[1][0]) * inv_det,
            ],
        ];
        let t = [m[0][3], m[1][3], m[2][3]];
        let out = [
            [
                r[0][0],
                r[0][1],
                r[0][2],
                -(r[0][0] * t[0] + r[0][1] * t[1] + r[0][2] * t[2]),
            ],
            [
                r[1][0],
                r[1][1],
                r[1][2],
                -(r[1][0] * t[0] + r[1][1] * t[1] + r[1][2] * t[2]),
            ],
            [
                r[2][0],
                r[2][1],
                r[2][2],
                -(r[2][0] * t[0] + r[2][1] * t[1] + r[2][2] * t[2]),
            ],
        ];
        out.iter()
            .flatten()
            .all(|v| v.is_finite())
            .then_some(Self { m: out })
    }

    /// Returns the uniform positive scale factor if the linear part is a similarity
    /// (orthogonal columns of equal non-zero length), otherwise `None`.
    #[must_use]
    pub fn similarity_scale(&self, tol: Tolerance) -> Option<f64> {
        let cx = self.apply_vec(Vec3::X);
        let cy = self.apply_vec(Vec3::Y);
        let cz = self.apply_vec(Vec3::Z);
        let (sx, sy, sz) = (cx.norm(), cy.norm(), cz.norm());
        if !sx.is_finite() || !sy.is_finite() || !sz.is_finite() || sx <= tol.confusion {
            return None;
        }
        let scale_eps = tol.confusion.max(1e-9) * sx.max(1.0);
        if (sx - sy).abs() > scale_eps || (sx - sz).abs() > scale_eps {
            return None;
        }
        let ortho_eps = tol.confusion.max(1e-9) * sx * sx;
        if cx.dot(cy).abs() > ortho_eps
            || cy.dot(cz).abs() > ortho_eps
            || cz.dot(cx).abs() > ortho_eps
        {
            return None;
        }
        Some(sx)
    }

    /// Returns `true` if `self` is a proper rigid transform (rotation + translation, `det = +1`).
    #[must_use]
    pub fn is_rigid(&self, tol: Tolerance) -> bool {
        let eps = tol.confusion.max(1e-9);
        self.similarity_scale(tol)
            .is_some_and(|s| (s - 1.0).abs() <= eps && (self.determinant() - 1.0).abs() <= eps)
    }

    /// Returns `true` if every entry is finite.
    #[must_use]
    pub fn is_finite(&self) -> bool {
        self.m.iter().flatten().all(|v| v.is_finite())
    }

    #[must_use]
    pub fn apply_point(&self, p: Point3) -> Point3 {
        Point3::new(
            self.m[0][0] * p.x + self.m[0][1] * p.y + self.m[0][2] * p.z + self.m[0][3],
            self.m[1][0] * p.x + self.m[1][1] * p.y + self.m[1][2] * p.z + self.m[1][3],
            self.m[2][0] * p.x + self.m[2][1] * p.y + self.m[2][2] * p.z + self.m[2][3],
        )
    }

    #[must_use]
    pub fn apply_vec(&self, v: Vec3) -> Vec3 {
        Vec3::new(
            self.m[0][0] * v.x + self.m[0][1] * v.y + self.m[0][2] * v.z,
            self.m[1][0] * v.x + self.m[1][1] * v.y + self.m[1][2] * v.z,
            self.m[2][0] * v.x + self.m[2][1] * v.y + self.m[2][2] * v.z,
        )
    }

    /// Transforms a unit direction by the linear 3x3 matrix and re-normalizes.
    #[must_use]
    pub fn try_apply_dir(&self, d: Dir3) -> Option<Dir3> {
        Dir3::try_from_vec(self.apply_vec(d.as_vec()))
    }

    /// Transforms a surface normal using the inverse-transpose of the linear 3x3 matrix.
    #[must_use]
    pub fn try_apply_normal(&self, n: Dir3) -> Option<Dir3> {
        let inv = self.try_inverse()?;
        let v = n.as_vec();
        let im = &inv.m;
        Dir3::try_from_vec(Vec3::new(
            im[0][0] * v.x + im[1][0] * v.y + im[2][0] * v.z,
            im[0][1] * v.x + im[1][1] * v.y + im[2][1] * v.z,
            im[0][2] * v.x + im[1][2] * v.y + im[2][2] * v.z,
        ))
    }

    /// Transforms a right-handed `Ax3` frame if `self` is a proper (positive-det) similarity.
    #[must_use]
    pub fn try_apply_ax3_proper(&self, frame: Ax3, tol: Tolerance) -> Option<Ax3> {
        let _scale = self.similarity_scale(tol)?;
        if self.determinant() <= 0.0 {
            return None;
        }
        let origin = self.apply_point(frame.origin);
        let z_dir = self.try_apply_dir(frame.z_dir)?;
        let x_ref = self.try_apply_dir(frame.x_dir)?;
        Ax3::try_from_origin_z_x(origin, z_dir, x_ref)
    }

    /// Rigid transform mapping coordinates expressed in `from` directly into `to`
    /// (`gp_Trsf::SetDisplacement`).
    #[must_use]
    pub fn from_ax3_to_ax3(from: Ax3, to: Ax3) -> Self {
        let to_world = Self::from_ax3_to_world(to);
        let from_local = Self::from_world_to_ax3(from);
        to_world.compose(&from_local)
    }

    /// Rigid transform mapping local coordinates of `frame` into world coordinates.
    #[must_use]
    pub fn from_ax3_to_world(frame: Ax3) -> Self {
        let (x, y, z, o) = (
            frame.x_dir.as_vec(),
            frame.y_dir.as_vec(),
            frame.z_dir.as_vec(),
            frame.origin,
        );
        Self {
            m: [
                [x.x, y.x, z.x, o.x],
                [x.y, y.y, z.y, o.y],
                [x.z, y.z, z.z, o.z],
            ],
        }
    }

    /// Rigid transform mapping world coordinates into local coordinates of `frame`.
    #[must_use]
    pub fn from_world_to_ax3(frame: Ax3) -> Self {
        let (x, y, z) = (
            frame.x_dir.as_vec(),
            frame.y_dir.as_vec(),
            frame.z_dir.as_vec(),
        );
        let ov = Vec3::new(frame.origin.x, frame.origin.y, frame.origin.z);
        Self {
            m: [
                [x.x, x.y, x.z, -x.dot(ov)],
                [y.x, y.y, y.z, -y.dot(ov)],
                [z.x, z.y, z.z, -z.dot(ov)],
            ],
        }
    }

    /// Builds a proper similarity transform `T * R * S` from translation, rotation quaternion,
    /// and uniform scale.
    #[must_use]
    pub fn from_trs(translation: Vec3, rotation: crate::Quaternion, scale: f64) -> Self {
        let mut t = rotation.to_trsf();
        for row in &mut t.m {
            row[0] *= scale;
            row[1] *= scale;
            row[2] *= scale;
        }
        t.m[0][3] = translation.x;
        t.m[1][3] = translation.y;
        t.m[2][3] = translation.z;
        t
    }

    /// Decomposes a proper (`det > 0`) similarity transform into `(translation, rotation, scale)`.
    #[must_use]
    pub fn decompose_trs(&self, tol: Tolerance) -> Option<(Vec3, crate::Quaternion, f64)> {
        let scale = self.similarity_scale(tol)?;
        if self.determinant() <= 0.0 || scale <= 1e-15 {
            return None;
        }
        let inv = 1.0 / scale;
        let mat = crate::Mat3::new([
            [self.m[0][0] * inv, self.m[0][1] * inv, self.m[0][2] * inv],
            [self.m[1][0] * inv, self.m[1][1] * inv, self.m[1][2] * inv],
            [self.m[2][0] * inv, self.m[2][1] * inv, self.m[2][2] * inv],
        ]);
        let translation = Vec3::new(self.m[0][3], self.m[1][3], self.m[2][3]);
        Some((translation, crate::Quaternion::from_mat3(&mat), scale))
    }

    /// Composes `self * rhs` (applies `rhs` first, then `self`).
    #[must_use]
    pub fn compose(&self, rhs: &Self) -> Self {
        let mut out = [[0.0; 4]; 3];
        for (r, out_row) in out.iter_mut().enumerate() {
            for (c, cell) in out_row.iter_mut().enumerate().take(3) {
                *cell = self.m[r][0] * rhs.m[0][c]
                    + self.m[r][1] * rhs.m[1][c]
                    + self.m[r][2] * rhs.m[2][c];
            }
            out_row[3] = self.m[r][0] * rhs.m[0][3]
                + self.m[r][1] * rhs.m[1][3]
                + self.m[r][2] * rhs.m[2][3]
                + self.m[r][3];
        }
        Self { m: out }
    }
}
