//! 3x3 matrices with symmetric Jacobi eigendecomposition (`gp_Mat`) and unit quaternions
//! (`gp_Quaternion`) for rotations, interpolation, and principal inertia axes.

use crate::{Ax1, Dir3, Trsf, Vec3};

/// Unit/general quaternion `(w, x, y, z)` mirroring OCCT `gp_Quaternion`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Quaternion {
    pub w: f64,
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Default for Quaternion {
    fn default() -> Self {
        Self::IDENTITY
    }
}

impl Quaternion {
    pub const IDENTITY: Self = Self {
        w: 1.0,
        x: 0.0,
        y: 0.0,
        z: 0.0,
    };

    #[must_use]
    pub const fn new(w: f64, x: f64, y: f64, z: f64) -> Self {
        Self { w, x, y, z }
    }

    /// Builds a unit rotation quaternion from an axis direction and angle in radians.
    #[must_use]
    pub fn from_axis_angle(axis: Dir3, angle_rad: f64) -> Self {
        let (s, c) = (0.5 * angle_rad).sin_cos();
        let v = axis.as_vec();
        Self {
            w: c,
            x: v.x * s,
            y: v.y * s,
            z: v.z * s,
        }
    }

    #[must_use]
    pub fn from_ax1_angle(axis: Ax1, angle_rad: f64) -> Self {
        Self::from_axis_angle(axis.direction, angle_rad)
    }

    #[must_use]
    pub fn norm_squared(self) -> f64 {
        self.w * self.w + self.x * self.x + self.y * self.y + self.z * self.z
    }

    #[must_use]
    pub fn norm(self) -> f64 {
        self.norm_squared().sqrt()
    }

    #[must_use]
    pub fn try_normalize(self) -> Option<Self> {
        let n = self.norm();
        if !n.is_finite() || n <= 1e-15 {
            return None;
        }
        Some(Self::new(self.w / n, self.x / n, self.y / n, self.z / n))
    }

    #[must_use]
    pub const fn conjugate(self) -> Self {
        Self::new(self.w, -self.x, -self.y, -self.z)
    }

    #[must_use]
    pub fn try_inverse(self) -> Option<Self> {
        let n2 = self.norm_squared();
        if !n2.is_finite() || n2 <= 1e-30 {
            return None;
        }
        Some(Self::new(
            self.w / n2,
            -self.x / n2,
            -self.y / n2,
            -self.z / n2,
        ))
    }

    /// Hamilton product `self * rhs`.
    #[must_use]
    pub fn compose(self, rhs: Self) -> Self {
        Self {
            w: self.w * rhs.w - self.x * rhs.x - self.y * rhs.y - self.z * rhs.z,
            x: self.w * rhs.x + self.x * rhs.w + self.y * rhs.z - self.z * rhs.y,
            y: self.w * rhs.y - self.x * rhs.z + self.y * rhs.w + self.z * rhs.x,
            z: self.w * rhs.z + self.x * rhs.y - self.y * rhs.x + self.z * rhs.w,
        }
    }

    #[must_use]
    pub fn dot(self, rhs: Self) -> f64 {
        self.w * rhs.w + self.x * rhs.x + self.y * rhs.y + self.z * rhs.z
    }

    /// Rotates `v` by this quaternion (normalized internally if needed).
    #[must_use]
    pub fn rotate_vec(self, v: Vec3) -> Vec3 {
        let q = self.try_normalize().unwrap_or(Self::IDENTITY);
        let qv = Vec3::new(q.x, q.y, q.z);
        let t = 2.0 * qv.cross(v);
        v + t * q.w + qv.cross(t)
    }

    /// Spherical linear interpolation between two unit quaternions along the shortest arc.
    #[must_use]
    pub fn slerp(self, other: Self, t: f64) -> Self {
        let a = self.try_normalize().unwrap_or(Self::IDENTITY);
        let mut b = other.try_normalize().unwrap_or(Self::IDENTITY);
        let mut d = a.dot(b);
        if d < 0.0 {
            d = -d;
            b = Self::new(-b.w, -b.x, -b.y, -b.z);
        }
        if d > 0.999_995 {
            return Self::new(
                a.w + t * (b.w - a.w),
                a.x + t * (b.x - a.x),
                a.y + t * (b.y - a.y),
                a.z + t * (b.z - a.z),
            )
            .try_normalize()
            .unwrap_or(Self::IDENTITY);
        }
        let theta = d.clamp(-1.0, 1.0).acos();
        let sin_t = theta.sin();
        let wa = ((1.0 - t) * theta).sin() / sin_t;
        let wb = (t * theta).sin() / sin_t;
        Self::new(
            wa * a.w + wb * b.w,
            wa * a.x + wb * b.x,
            wa * a.y + wb * b.y,
            wa * a.z + wb * b.z,
        )
    }

    /// Converts this rotation quaternion into a rigid `Trsf`.
    #[must_use]
    pub fn to_trsf(self) -> Trsf {
        let q = self.try_normalize().unwrap_or(Self::IDENTITY);
        let (xx, yy, zz) = (q.x * q.x, q.y * q.y, q.z * q.z);
        let (xy, xz, yz) = (q.x * q.y, q.x * q.z, q.y * q.z);
        let (wx, wy, wz) = (q.w * q.x, q.w * q.y, q.w * q.z);
        Trsf {
            m: [
                [1.0 - 2.0 * (yy + zz), 2.0 * (xy - wz), 2.0 * (xz + wy), 0.0],
                [2.0 * (xy + wz), 1.0 - 2.0 * (xx + zz), 2.0 * (yz - wx), 0.0],
                [2.0 * (xz - wy), 2.0 * (yz + wx), 1.0 - 2.0 * (xx + yy), 0.0],
            ],
        }
    }

    #[must_use]
    pub fn to_mat3(self) -> Mat3 {
        let t = self.to_trsf().m;
        Mat3::new([
            [t[0][0], t[0][1], t[0][2]],
            [t[1][0], t[1][1], t[1][2]],
            [t[2][0], t[2][1], t[2][2]],
        ])
    }

    /// Converts a proper orthonormal 3x3 rotation matrix to a unit quaternion (`gp_Quaternion::SetMatrix`).
    #[must_use]
    pub fn from_mat3(mat: &Mat3) -> Self {
        let m = &mat.m;
        let trace = m[0][0] + m[1][1] + m[2][2];
        let q = if trace > 0.0 {
            let s = 2.0 * (trace + 1.0).sqrt();
            Self::new(
                0.25 * s,
                (m[2][1] - m[1][2]) / s,
                (m[0][2] - m[2][0]) / s,
                (m[1][0] - m[0][1]) / s,
            )
        } else if m[0][0] > m[1][1] && m[0][0] > m[2][2] {
            let s = 2.0 * (1.0 + m[0][0] - m[1][1] - m[2][2]).sqrt();
            Self::new(
                (m[2][1] - m[1][2]) / s,
                0.25 * s,
                (m[0][1] + m[1][0]) / s,
                (m[0][2] + m[2][0]) / s,
            )
        } else if m[1][1] > m[2][2] {
            let s = 2.0 * (1.0 + m[1][1] - m[0][0] - m[2][2]).sqrt();
            Self::new(
                (m[0][2] - m[2][0]) / s,
                (m[0][1] + m[1][0]) / s,
                0.25 * s,
                (m[1][2] + m[2][1]) / s,
            )
        } else {
            let s = 2.0 * (1.0 + m[2][2] - m[0][0] - m[1][1]).sqrt();
            Self::new(
                (m[1][0] - m[0][1]) / s,
                (m[0][2] + m[2][0]) / s,
                (m[1][2] + m[2][1]) / s,
                0.25 * s,
            )
        };
        q.try_normalize().unwrap_or(Self::IDENTITY)
    }

    /// Builds a quaternion from intrinsic XYZ (roll `rx`, pitch `ry`, yaw `rz`) Euler angles.
    #[must_use]
    pub fn from_euler_xyz(rx: f64, ry: f64, rz: f64) -> Self {
        let qx = Self::from_axis_angle(Dir3::X, rx);
        let qy = Self::from_axis_angle(Dir3::Y, ry);
        let qz = Self::from_axis_angle(Dir3::Z, rz);
        qz.compose(qy).compose(qx)
    }

    /// Extracts `(rx, ry, rz)` intrinsic XYZ Euler angles in radians.
    #[must_use]
    pub fn to_euler_xyz(self) -> (f64, f64, f64) {
        let q = self.try_normalize().unwrap_or(Self::IDENTITY);
        let sinr_cosp = 2.0 * (q.w * q.x + q.y * q.z);
        let cosr_cosp = 1.0 - 2.0 * (q.x * q.x + q.y * q.y);
        let rx = sinr_cosp.atan2(cosr_cosp);
        let sinp = (2.0 * (q.w * q.y - q.z * q.x)).clamp(-1.0, 1.0);
        let ry = sinp.asin();
        let siny_cosp = 2.0 * (q.w * q.z + q.x * q.y);
        let cosy_cosp = 1.0 - 2.0 * (q.y * q.y + q.z * q.z);
        let rz = siny_cosp.atan2(cosy_cosp);
        (rx, ry, rz)
    }
}

/// Row-major 3x3 real matrix (`gp_Mat`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Mat3 {
    pub m: [[f64; 3]; 3],
}

impl Default for Mat3 {
    fn default() -> Self {
        Self::IDENTITY
    }
}

impl Mat3 {
    pub const IDENTITY: Self = Self {
        m: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
    };

    #[must_use]
    pub const fn new(m: [[f64; 3]; 3]) -> Self {
        Self { m }
    }

    #[must_use]
    pub fn mul_vec(&self, v: Vec3) -> Vec3 {
        Vec3::new(
            self.m[0][0] * v.x + self.m[0][1] * v.y + self.m[0][2] * v.z,
            self.m[1][0] * v.x + self.m[1][1] * v.y + self.m[1][2] * v.z,
            self.m[2][0] * v.x + self.m[2][1] * v.y + self.m[2][2] * v.z,
        )
    }

    #[must_use]
    pub fn transpose(&self) -> Self {
        Self {
            m: [
                [self.m[0][0], self.m[1][0], self.m[2][0]],
                [self.m[0][1], self.m[1][1], self.m[2][1]],
                [self.m[0][2], self.m[1][2], self.m[2][2]],
            ],
        }
    }

    #[must_use]
    pub fn mul(&self, rhs: &Self) -> Self {
        let mut out = [[0.0; 3]; 3];
        for (i, row) in out.iter_mut().enumerate() {
            for (j, cell) in row.iter_mut().enumerate() {
                *cell = self.m[i][0] * rhs.m[0][j]
                    + self.m[i][1] * rhs.m[1][j]
                    + self.m[i][2] * rhs.m[2][j];
            }
        }
        Self { m: out }
    }

    #[must_use]
    pub fn determinant(&self) -> f64 {
        let a = &self.m;
        a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
            - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
    }

    #[must_use]
    pub fn try_inverse(&self) -> Option<Self> {
        let det = self.determinant();
        if !det.is_finite() || det.abs() <= 1e-18 {
            return None;
        }
        let inv = 1.0 / det;
        let a = &self.m;
        Some(Self {
            m: [
                [
                    (a[1][1] * a[2][2] - a[1][2] * a[2][1]) * inv,
                    (a[0][2] * a[2][1] - a[0][1] * a[2][2]) * inv,
                    (a[0][1] * a[1][2] - a[0][2] * a[1][1]) * inv,
                ],
                [
                    (a[1][2] * a[2][0] - a[1][0] * a[2][2]) * inv,
                    (a[0][0] * a[2][2] - a[0][2] * a[2][0]) * inv,
                    (a[0][2] * a[1][0] - a[0][0] * a[1][2]) * inv,
                ],
                [
                    (a[1][0] * a[2][1] - a[1][1] * a[2][0]) * inv,
                    (a[0][1] * a[2][0] - a[0][0] * a[2][1]) * inv,
                    (a[0][0] * a[1][1] - a[0][1] * a[1][0]) * inv,
                ],
            ],
        })
    }

    /// Computes eigenvalues and orthonormal right-handed eigenvectors of a symmetric 3x3 matrix
    /// via Jacobi rotations, sorted in ascending order of eigenvalue.
    #[must_use]
    pub fn eigen_symmetric(&self) -> ([f64; 3], [Dir3; 3]) {
        let mut a = self.m;
        // Symmetrize explicitly.
        a[0][1] = 0.5 * (a[0][1] + a[1][0]);
        a[1][0] = a[0][1];
        a[0][2] = 0.5 * (a[0][2] + a[2][0]);
        a[2][0] = a[0][2];
        a[1][2] = 0.5 * (a[1][2] + a[2][1]);
        a[2][1] = a[1][2];

        let mut v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        for _ in 0..50 {
            let (p, q) = largest_off_diag(&a);
            if a[p][q].abs() <= 1e-15 {
                break;
            }
            let diff = a[q][q] - a[p][p];
            let phi = if diff.abs() <= 1e-30 {
                std::f64::consts::FRAC_PI_4
            } else {
                0.5 * (2.0 * a[p][q]).atan2(diff)
            };
            let (s, c) = phi.sin_cos();
            let app = a[p][p];
            let aqq = a[q][q];
            let apq = a[p][q];
            a[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
            a[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
            a[p][q] = 0.0;
            a[q][p] = 0.0;
            let r = 3 - p - q;
            let arp = a[r][p];
            let arq = a[r][q];
            a[r][p] = c * arp - s * arq;
            a[p][r] = a[r][p];
            a[r][q] = s * arp + c * arq;
            a[q][r] = a[r][q];
            for row in &mut v {
                let vrp = row[p];
                let vrq = row[q];
                row[p] = c * vrp - s * vrq;
                row[q] = s * vrp + c * vrq;
            }
        }

        let mut pairs = [
            (a[0][0], Vec3::new(v[0][0], v[1][0], v[2][0])),
            (a[1][1], Vec3::new(v[0][1], v[1][1], v[2][1])),
            (a[2][2], Vec3::new(v[0][2], v[1][2], v[2][2])),
        ];
        pairs.sort_by(|l, r| l.0.total_cmp(&r.0));
        let d0 = Dir3::try_from_vec(pairs[0].1).unwrap_or(Dir3::X);
        let d1 = Dir3::try_from_vec(pairs[1].1).unwrap_or_else(|| d0.any_orthogonal());
        let mut d2 = Dir3::try_from_vec(pairs[2].1).unwrap_or(Dir3::Z);
        if d0.cross(d1).dot(d2.as_vec()) < 0.0 {
            d2 = -d2;
        }
        ([pairs[0].0, pairs[1].0, pairs[2].0], [d0, d1, d2])
    }
}

fn largest_off_diag(a: &[[f64; 3]; 3]) -> (usize, usize) {
    let mut best = (0usize, 1usize);
    let mut max_val = a[0][1].abs();
    if a[0][2].abs() > max_val {
        best = (0, 2);
        max_val = a[0][2].abs();
    }
    if a[1][2].abs() > max_val {
        best = (1, 2);
    }
    best
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::FRAC_PI_2;

    #[test]
    fn quaternion_rotation_slerp_and_trsf_match() {
        let qz = Quaternion::from_axis_angle(Dir3::Z, FRAC_PI_2);
        let p = qz.rotate_vec(Vec3::X);
        assert!((p - Vec3::Y).norm() < 1e-12);

        let trsf = qz.to_trsf();
        let tp = trsf.apply_vec(Vec3::X);
        assert!((tp - Vec3::Y).norm() < 1e-12);

        let mid = Quaternion::IDENTITY.slerp(qz, 0.5);
        let pm = mid.rotate_vec(Vec3::X);
        let s = std::f64::consts::FRAC_1_SQRT_2;
        assert!((pm - Vec3::new(s, s, 0.0)).norm() < 1e-12);
        assert!((qz.compose(qz.try_inverse().expect("inv")).w - 1.0).abs() < 1e-12);

        let e = Quaternion::from_euler_xyz(0.3, -0.4, 0.9);
        let rt = Quaternion::from_mat3(&e.to_mat3());
        assert!(e.dot(rt).abs() > 1.0 - 1e-12);
        let (rx, ry, rz) = e.to_euler_xyz();
        assert!((rx - 0.3).abs() < 1e-11 && (ry + 0.4).abs() < 1e-11 && (rz - 0.9).abs() < 1e-11);

        let full = Trsf::from_trs(Vec3::new(3.0, -4.0, 5.0), e, 2.5);
        let (tr, rot, sc) = full.decompose_trs(crate::Tolerance::STANDARD).expect("trs");
        assert!((tr - Vec3::new(3.0, -4.0, 5.0)).norm() < 1e-12);
        assert!(rot.dot(e).abs() > 1.0 - 1e-12);
        assert!((sc - 2.5).abs() < 1e-12);
    }

    #[test]
    fn mat3_eigen_symmetric_and_inverse() {
        let rot = Quaternion::from_axis_angle(Dir3::try_new(1.0, 2.0, 3.0).expect("axis"), 0.85)
            .to_mat3();
        let diag = Mat3::new([[2.0, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 9.0]]);
        let sym = rot.mul(&diag).mul(&rot.transpose());
        let (vals, vecs) = sym.eigen_symmetric();
        assert!((vals[0] - 2.0).abs() < 1e-10);
        assert!((vals[1] - 5.0).abs() < 1e-10);
        assert!((vals[2] - 9.0).abs() < 1e-10);
        for (&val, &dir) in vals.iter().zip(&vecs) {
            let av = sym.mul_vec(dir.as_vec());
            assert!((av - dir * val).norm() < 1e-10);
        }
        assert!((vecs[0].cross(vecs[1]).dot(vecs[2].as_vec()) - 1.0).abs() < 1e-10);

        let inv = sym.try_inverse().expect("inv");
        let id = sym.mul(&inv);
        for (i, row) in id.m.iter().enumerate() {
            for (j, &val) in row.iter().enumerate() {
                let target = if i == j { 1.0 } else { 0.0 };
                assert!((val - target).abs() < 1e-10);
            }
        }
    }
}
