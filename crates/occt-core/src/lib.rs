#![forbid(unsafe_code)]

//! Shared kernel contracts: typed error enum, generational arena storage,
//! `Curve3d`/`Curve2d`/`Surface` trait contracts, and `TriangleMesh` output model.

pub mod descriptors;
pub mod nurbs_data;
pub mod trim_domain;
pub mod uv_polygon;

pub use descriptors::{
    CurveDescriptor, DescriptorCurve, DescriptorSurface, SurfaceDescriptor, TransformedCurve3d,
    TransformedSurface,
};
pub use nurbs_data::{
    NurbsCurveData, NurbsSurfaceData, RawNurbsCurve3d, RawNurbsSurface, decode_knot_multiplicities,
    encode_knot_multiplicities, eval_basis_ders, extruded_nurbs_surface_data, find_knot_span,
    revolved_nurbs_surface_data, validate_nurbs_knots,
};
pub use trim_domain::TrimDomain;

use occt_math::{BBox3, Dir3, Point2, Point3, Tolerance, Vec2, Vec3};
use std::fmt;
use std::hash::{Hash, Hasher};
use std::marker::PhantomData;

/// Unified kernel error type across all `occt-rs` crates.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum KernelError {
    InvalidParameter {
        context: &'static str,
        detail: String,
    },
    DegenerateGeometry {
        context: &'static str,
    },
    InvalidTopology {
        detail: String,
    },
    EntityNotFound {
        kind: &'static str,
        index: u32,
    },
    ConvergenceFailure {
        context: &'static str,
        iterations: usize,
    },
    IoFormatError {
        format: &'static str,
        detail: String,
    },
    UnsupportedOperation {
        detail: String,
    },
}

impl fmt::Display for KernelError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidParameter { context, detail } => {
                write!(f, "invalid parameter in {context}: {detail}")
            }
            Self::DegenerateGeometry { context } => {
                write!(f, "degenerate geometry in {context}")
            }
            Self::InvalidTopology { detail } => write!(f, "invalid topology: {detail}"),
            Self::EntityNotFound { kind, index } => {
                write!(f, "{kind} handle at index {index} not found or stale")
            }
            Self::ConvergenceFailure {
                context,
                iterations,
            } => write!(
                f,
                "numerical solver failed to converge in {context} after {iterations} iterations"
            ),
            Self::IoFormatError { format, detail } => {
                write!(f, "{format} format error: {detail}")
            }
            Self::UnsupportedOperation { detail } => write!(f, "unsupported operation: {detail}"),
        }
    }
}

impl std::error::Error for KernelError {}

pub type KernelResult<T> = Result<T, KernelError>;

/// Generational strongly-typed handle into an [`Arena<T>`].
pub struct Id<T> {
    index: u32,
    generation: u32,
    _marker: PhantomData<fn() -> T>,
}

impl<T> Id<T> {
    #[must_use]
    pub const fn new(index: u32, generation: u32) -> Self {
        Self {
            index,
            generation,
            _marker: PhantomData,
        }
    }

    #[must_use]
    pub const fn index(self) -> u32 {
        self.index
    }

    #[must_use]
    pub const fn generation(self) -> u32 {
        self.generation
    }
}

impl<T> Clone for Id<T> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<T> Copy for Id<T> {}

impl<T> PartialEq for Id<T> {
    fn eq(&self, other: &Self) -> bool {
        self.index == other.index && self.generation == other.generation
    }
}

impl<T> Eq for Id<T> {}

impl<T> Hash for Id<T> {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.index.hash(state);
        self.generation.hash(state);
    }
}

impl<T> fmt::Debug for Id<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "Id({}:g{})", self.index, self.generation)
    }
}

#[derive(Debug, Clone)]
enum Slot<T> {
    Occupied { generation: u32, value: T },
    Vacant { generation: u32 },
}

/// Safe, cycle-free generational arena replacing OCCT's reference-counted handles.
#[derive(Debug, Clone)]
pub struct Arena<T> {
    slots: Vec<Slot<T>>,
    free_list: Vec<u32>,
    len: usize,
}

impl<T> Default for Arena<T> {
    fn default() -> Self {
        Self::new()
    }
}

impl<T> Arena<T> {
    #[must_use]
    pub const fn new() -> Self {
        Self {
            slots: Vec::new(),
            free_list: Vec::new(),
            len: 0,
        }
    }

    #[must_use]
    pub const fn len(&self) -> usize {
        self.len
    }

    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.len == 0
    }

    pub fn insert(&mut self, value: T) -> Id<T> {
        self.len += 1;
        if let Some(index) = self.free_list.pop() {
            let slot_idx = index as usize;
            let next_gen = match self.slots[slot_idx] {
                Slot::Vacant { generation } => generation.wrapping_add(1),
                Slot::Occupied { generation, .. } => generation.wrapping_add(1),
            };
            self.slots[slot_idx] = Slot::Occupied {
                generation: next_gen,
                value,
            };
            Id::new(index, next_gen)
        } else {
            assert!(
                self.slots.len() < u32::MAX as usize,
                "arena capacity overflow"
            );
            let index = self.slots.len() as u32;
            self.slots.push(Slot::Occupied {
                generation: 0,
                value,
            });
            Id::new(index, 0)
        }
    }

    #[must_use]
    pub fn get(&self, id: Id<T>) -> Option<&T> {
        match self.slots.get(id.index as usize)? {
            Slot::Occupied { generation, value } if *generation == id.generation => Some(value),
            _ => None,
        }
    }

    #[must_use]
    pub fn get_mut(&mut self, id: Id<T>) -> Option<&mut T> {
        match self.slots.get_mut(id.index as usize)? {
            Slot::Occupied { generation, value } if *generation == id.generation => Some(value),
            _ => None,
        }
    }

    pub fn remove(&mut self, id: Id<T>) -> Option<T> {
        let slot = self.slots.get_mut(id.index as usize)?;
        match slot {
            Slot::Occupied { generation, .. } if *generation == id.generation => {
                let slot_gen = *generation;
                let prev = std::mem::replace(
                    slot,
                    Slot::Vacant {
                        generation: slot_gen,
                    },
                );
                self.free_list.push(id.index);
                self.len -= 1;
                match prev {
                    Slot::Occupied { value, .. } => Some(value),
                    Slot::Vacant { .. } => None,
                }
            }
            _ => None,
        }
    }

    pub fn iter(&self) -> impl Iterator<Item = (Id<T>, &T)> {
        self.slots
            .iter()
            .enumerate()
            .filter_map(|(idx, slot)| match slot {
                Slot::Occupied { generation, value } => {
                    let index = u32::try_from(idx).ok()?;
                    Some((Id::new(index, *generation), value))
                }
                Slot::Vacant { .. } => None,
            })
    }
}

/// Closed parametric interval `[start, end]`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ParamRange {
    pub start: f64,
    pub end: f64,
}

impl ParamRange {
    pub fn try_new(start: f64, end: f64) -> KernelResult<Self> {
        if !start.is_finite() || !end.is_finite() || end < start {
            return Err(KernelError::InvalidParameter {
                context: "ParamRange::try_new",
                detail: format!("invalid range [{start}, {end}]"),
            });
        }
        Ok(Self { start, end })
    }

    #[must_use]
    pub fn length(self) -> f64 {
        self.end - self.start
    }

    #[must_use]
    pub fn lerp(self, alpha: f64) -> f64 {
        self.start + (self.end - self.start) * alpha
    }

    #[must_use]
    pub fn clamp(self, t: f64) -> f64 {
        t.clamp(self.start, self.end)
    }
}

/// Closed 2D parametric UV domain `[u_min, u_max] x [v_min, v_max]`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct UvRange {
    pub u: ParamRange,
    pub v: ParamRange,
}

impl UvRange {
    #[must_use]
    pub const fn new(u: ParamRange, v: ParamRange) -> Self {
        Self { u, v }
    }
}

/// Core 3D parametric curve trait (`Geom_Curve`).
pub trait Curve3d: fmt::Debug + Send + Sync {
    /// Parametric domain `[t_min, t_max]`.
    fn domain(&self) -> ParamRange;
    /// Evaluates point `C(t)`.
    fn point(&self, t: f64) -> Point3;
    /// Evaluates first derivative `C'(t)`.
    fn d1(&self, t: f64) -> Vec3;
    /// Evaluates second derivative `C''(t)`.
    fn d2(&self, t: f64) -> Vec3;
    /// Returns `true` if the curve is periodic/closed.
    fn is_closed(&self) -> bool {
        let r = self.domain();
        self.point(r.start)
            .is_equal(self.point(r.end), Tolerance::STANDARD)
    }
    /// Approximate bounding box sampled over the domain.
    fn approx_bbox(&self, samples: usize) -> BBox3 {
        let n = samples.max(2);
        let r = self.domain();
        let mut bbox = BBox3::from_point(self.point(r.start));
        for i in 1..=n {
            let alpha = i as f64 / n as f64;
            bbox.expand_point(self.point(r.lerp(alpha)));
        }
        bbox
    }
    /// Optional analytic curve descriptor for STEP export and exact solvers.
    fn descriptor(&self) -> Option<CurveDescriptor> {
        None
    }
    /// Optional rational NURBS curve data for STEP AP214 export and affine transforms.
    fn nurbs_curve_data(&self) -> Option<NurbsCurveData> {
        None
    }
}

/// Core 2D parametric curve trait (`Geom2d_Curve`, e.g. p-curves on surfaces).
pub trait Curve2d: fmt::Debug + Send + Sync {
    fn domain(&self) -> ParamRange;
    fn point(&self, t: f64) -> Point2;
    fn d1(&self, t: f64) -> Vec2;
}

/// Core 3D parametric surface trait (`Geom_Surface`).
pub trait Surface: fmt::Debug + Send + Sync {
    /// Parametric UV domain.
    fn domain(&self) -> UvRange;
    /// Evaluates point `S(u, v)`.
    fn point(&self, u: f64, v: f64) -> Point3;
    /// Evaluates partial derivatives `(dS/du, dS/dv)`.
    fn d1(&self, u: f64, v: f64) -> (Vec3, Vec3);
    /// Unit surface normal `normalize(dS/du x dS/dv)`, or `None` at a pole/singularity.
    fn normal(&self, u: f64, v: f64) -> Option<Dir3> {
        let (du, dv) = self.d1(u, v);
        Dir3::try_from_vec(du.cross(dv))
    }
    /// Whether U parameter is periodic (e.g. cylinder/sphere azimuth).
    fn is_u_periodic(&self) -> bool {
        false
    }
    /// Whether V parameter is periodic (e.g. torus minor angle).
    fn is_v_periodic(&self) -> bool {
        false
    }
    /// Optional analytic surface descriptor for STEP export and exact seam matching.
    fn descriptor(&self) -> Option<SurfaceDescriptor> {
        None
    }
    /// Optional rational NURBS surface data for STEP AP214 export and affine transforms.
    fn nurbs_surface_data(&self) -> Option<NurbsSurfaceData> {
        None
    }
    /// A rational B-spline covering the same points, whose parameters need not
    /// agree with [`Surface::point`]. For writers that emit no p-curves and for
    /// Booleans, which parameterise the spline themselves.
    fn spline_form(&self) -> Option<NurbsSurfaceData> {
        self.nurbs_surface_data()
    }
    /// `Some` for faces whose wires, not `domain()`, bound the material.
    fn trim_domain(&self) -> Option<TrimDomain> {
        None
    }
    /// Parameters of a point on (or nearest to) the surface, for trimmed surfaces.
    fn parameters_of(&self, _point: Point3, _hint: Option<(f64, f64)>) -> Option<(f64, f64)> {
        None
    }
}

/// Tessellation quality controls mirroring `BRepMesh_IncrementalMesh`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TessellationParams {
    /// Maximum chordal deflection in model units.
    pub linear_deflection: f64,
    /// Maximum angular deviation in radians.
    pub angular_deflection: f64,
    /// Minimum grid subdivisions per parametric axis.
    pub min_subdivisions: usize,
    /// Maximum grid subdivisions per parametric axis.
    pub max_subdivisions: usize,
}

impl Default for TessellationParams {
    fn default() -> Self {
        Self {
            linear_deflection: 0.05,
            angular_deflection: 0.25,
            min_subdivisions: 1,
            max_subdivisions: 128,
        }
    }
}

/// Indexed triangle mesh produced by `occt-mesh` and consumed by `occt-io`.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct TriangleMesh {
    pub positions: Vec<Point3>,
    pub normals: Vec<Vec3>,
    pub indices: Vec<[u32; 3]>,
}

impl TriangleMesh {
    #[must_use]
    pub const fn new() -> Self {
        Self {
            positions: Vec::new(),
            normals: Vec::new(),
            indices: Vec::new(),
        }
    }

    #[must_use]
    pub fn triangle_count(&self) -> usize {
        self.indices.len()
    }

    #[must_use]
    pub fn vertex_count(&self) -> usize {
        self.positions.len()
    }

    /// Merges another mesh into `self`, offsetting triangle indices cleanly.
    pub fn append(&mut self, other: &Self) -> KernelResult<()> {
        let base =
            u32::try_from(self.positions.len()).map_err(|_| KernelError::InvalidParameter {
                context: "TriangleMesh::append",
                detail: "vertex count exceeds u32::MAX".to_owned(),
            })?;
        self.positions.extend_from_slice(&other.positions);
        self.normals.extend_from_slice(&other.normals);
        for &[a, b, c] in &other.indices {
            let na = base
                .checked_add(a)
                .ok_or_else(|| KernelError::InvalidParameter {
                    context: "TriangleMesh::append",
                    detail: "index overflow".to_owned(),
                })?;
            let nb = base
                .checked_add(b)
                .ok_or_else(|| KernelError::InvalidParameter {
                    context: "TriangleMesh::append",
                    detail: "index overflow".to_owned(),
                })?;
            let nc = base
                .checked_add(c)
                .ok_or_else(|| KernelError::InvalidParameter {
                    context: "TriangleMesh::append",
                    detail: "index overflow".to_owned(),
                })?;
            self.indices.push([na, nb, nc]);
        }
        Ok(())
    }

    /// Computes axis-aligned bounding box of all mesh vertices.
    #[must_use]
    pub fn bbox(&self) -> Option<BBox3> {
        BBox3::from_points(self.positions.iter().copied())
    }

    /// Signed volume of a closed, consistently oriented triangle mesh.
    #[must_use]
    pub fn signed_volume(&self) -> f64 {
        let mut vol6 = 0.0;
        for &[i0, i1, i2] in &self.indices {
            let (Some(&p0), Some(&p1), Some(&p2)) = (
                self.positions.get(i0 as usize),
                self.positions.get(i1 as usize),
                self.positions.get(i2 as usize),
            ) else {
                continue;
            };
            let v0 = Vec3::new(p0.x, p0.y, p0.z);
            let v1 = Vec3::new(p1.x, p1.y, p1.z);
            let v2 = Vec3::new(p2.x, p2.y, p2.z);
            vol6 += v0.dot(v1.cross(v2));
        }
        vol6 / 6.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn arena_generational_safety() {
        let mut arena = Arena::new();
        let id1 = arena.insert(42_u32);
        assert_eq!(arena.get(id1), Some(&42));
        assert_eq!(arena.remove(id1), Some(42));
        assert_eq!(arena.get(id1), None);

        let id2 = arena.insert(99_u32);
        assert_eq!(id2.index(), id1.index());
        assert_ne!(id2.generation(), id1.generation());
        assert_eq!(arena.get(id1), None);
        assert_eq!(arena.get(id2), Some(&99));
    }

    #[test]
    fn mesh_append_and_volume() {
        let mut m = TriangleMesh::new();
        // Unit tetrahedron with vertices (0,0,0), (1,0,0), (0,1,0), (0,0,1)
        m.positions = vec![
            Point3::ORIGIN,
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(0.0, 0.0, 1.0),
        ];
        m.normals = vec![Vec3::Z; 4];
        m.indices = vec![[0, 2, 1], [0, 1, 3], [1, 2, 3], [0, 3, 2]];
        assert!((m.signed_volume() - (1.0 / 6.0)).abs() < 1e-12);
    }
}
