//! Core B-Rep topological entity types and orientation wrappers.

use std::fmt;
use std::sync::Arc;

use occt_core::{Curve3d, Id, ParamRange, Surface};
use occt_math::Point3;

/// Metadata tag describing the analytic kind of an underlying curve or surface.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum GeometryTag {
    Plane,
    Cylinder,
    Sphere,
    Cone,
    Line,
    Circle,
    Custom,
}

/// Topological orientation of a sub-shape reference (`TopAbs_Orientation`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum Orientation {
    #[default]
    Forward,
    Reversed,
}

impl Orientation {
    #[must_use]
    pub const fn flip(self) -> Self {
        match self {
            Self::Forward => Self::Reversed,
            Self::Reversed => Self::Forward,
        }
    }

    #[must_use]
    pub const fn compose(self, other: Self) -> Self {
        match (self, other) {
            (Self::Forward, Self::Forward) | (Self::Reversed, Self::Reversed) => Self::Forward,
            (Self::Forward, Self::Reversed) | (Self::Reversed, Self::Forward) => Self::Reversed,
        }
    }

    #[must_use]
    pub const fn is_forward(self) -> bool {
        matches!(self, Self::Forward)
    }

    #[must_use]
    pub const fn is_reversed(self) -> bool {
        matches!(self, Self::Reversed)
    }
}

/// Arena identifier paired with a topological [`Orientation`].
pub struct Oriented<T> {
    pub id: Id<T>,
    pub orientation: Orientation,
}

impl<T> Clone for Oriented<T> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<T> Copy for Oriented<T> {}

impl<T> PartialEq for Oriented<T> {
    fn eq(&self, other: &Self) -> bool {
        self.id == other.id && self.orientation == other.orientation
    }
}

impl<T> Eq for Oriented<T> {}

impl<T> std::hash::Hash for Oriented<T> {
    fn hash<H: std::hash::Hasher>(&self, state: &mut H) {
        self.id.hash(state);
        self.orientation.hash(state);
    }
}

impl<T> fmt::Debug for Oriented<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Oriented")
            .field("id", &self.id)
            .field("orientation", &self.orientation)
            .finish()
    }
}

impl<T> Oriented<T> {
    #[must_use]
    pub const fn new(id: Id<T>, orientation: Orientation) -> Self {
        Self { id, orientation }
    }

    #[must_use]
    pub const fn forward(id: Id<T>) -> Self {
        Self {
            id,
            orientation: Orientation::Forward,
        }
    }

    #[must_use]
    pub const fn reversed(id: Id<T>) -> Self {
        Self {
            id,
            orientation: Orientation::Reversed,
        }
    }

    #[must_use]
    pub const fn flipped(self) -> Self {
        Self {
            id: self.id,
            orientation: self.orientation.flip(),
        }
    }
}

/// 0D B-Rep vertex (`TopoDS_Vertex`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Vertex {
    pub point: Point3,
    pub tolerance: f64,
}

impl Vertex {
    #[must_use]
    pub const fn new(point: Point3, tolerance: f64) -> Self {
        Self { point, tolerance }
    }
}

/// 1D B-Rep edge (`TopoDS_Edge`).
#[derive(Clone)]
pub struct Edge {
    pub start: Id<Vertex>,
    pub end: Id<Vertex>,
    pub curve: Option<Arc<dyn Curve3d>>,
    pub range: ParamRange,
    pub tolerance: f64,
    pub is_degenerated: bool,
}

impl Edge {
    #[must_use]
    pub const fn oriented_start(&self, orientation: Orientation) -> Id<Vertex> {
        match orientation {
            Orientation::Forward => self.start,
            Orientation::Reversed => self.end,
        }
    }

    #[must_use]
    pub const fn oriented_end(&self, orientation: Orientation) -> Id<Vertex> {
        match orientation {
            Orientation::Forward => self.end,
            Orientation::Reversed => self.start,
        }
    }
}

impl fmt::Debug for Edge {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Edge")
            .field("start", &self.start)
            .field("end", &self.end)
            .field("has_curve", &self.curve.is_some())
            .field("range", &self.range)
            .field("tolerance", &self.tolerance)
            .field("is_degenerated", &self.is_degenerated)
            .finish()
    }
}

/// 1D connected loop of oriented edges (`TopoDS_Wire`).
#[derive(Clone, Debug)]
pub struct Wire {
    pub edges: Vec<Oriented<Edge>>,
    pub is_closed: bool,
}

impl Wire {
    #[must_use]
    pub const fn new(edges: Vec<Oriented<Edge>>, is_closed: bool) -> Self {
        Self { edges, is_closed }
    }
}

/// 2D B-Rep face (`TopoDS_Face`).
#[derive(Clone)]
pub struct Face {
    pub surface: Arc<dyn Surface>,
    pub outer_wire: Id<Wire>,
    pub inner_wires: Vec<Id<Wire>>,
    pub orientation: Orientation,
    pub tolerance: f64,
}

impl fmt::Debug for Face {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Face")
            .field("surface", &self.surface)
            .field("outer_wire", &self.outer_wire)
            .field("inner_wires", &self.inner_wires)
            .field("orientation", &self.orientation)
            .field("tolerance", &self.tolerance)
            .finish()
    }
}

/// 2D collection of connected oriented faces (`TopoDS_Shell`).
#[derive(Clone, Debug)]
pub struct Shell {
    pub faces: Vec<Oriented<Face>>,
    pub is_closed: bool,
}

impl Shell {
    #[must_use]
    pub const fn new(faces: Vec<Oriented<Face>>, is_closed: bool) -> Self {
        Self { faces, is_closed }
    }
}

/// 3D B-Rep solid (`TopoDS_Solid`).
#[derive(Clone, Debug)]
pub struct Solid {
    pub outer_shell: Id<Shell>,
    pub inner_shells: Vec<Id<Shell>>,
}

impl Solid {
    #[must_use]
    pub const fn new(outer_shell: Id<Shell>, inner_shells: Vec<Id<Shell>>) -> Self {
        Self {
            outer_shell,
            inner_shells,
        }
    }
}

/// Heterogeneous topological container (`TopoDS_Compound`).
#[derive(Clone, Debug, Default)]
pub struct Compound {
    pub solids: Vec<Id<Solid>>,
    pub shells: Vec<Id<Shell>>,
    pub faces: Vec<Id<Face>>,
}

pub type VertexId = Id<Vertex>;
pub type EdgeId = Id<Edge>;
pub type WireId = Id<Wire>;
pub type FaceId = Id<Face>;
pub type ShellId = Id<Shell>;
pub type SolidId = Id<Solid>;
pub type CompoundId = Id<Compound>;
