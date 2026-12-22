#![forbid(unsafe_code)]

//! Pure-Rust 3D analytic and NURBS geometry engine replacing Open CASCADE `TKG3d` / `Geom_*`.

pub mod bounds;
pub mod conics;
pub mod continuity;
pub mod curves;
pub mod curves2d;
pub mod geom_ext;
pub mod helix;
pub mod interp;
pub mod intersection_curve;
pub mod nurbs;
pub mod nurbs_ops;
pub mod offsets;
pub mod projection;
pub mod ssi;
mod surface_distance;
pub mod surface_intersect;
pub mod surfaces;
pub mod swept;
pub mod trimmed;

pub use bounds::{Ellipse2d, curve_bbox, curve2d_bbox, surface_area_quadrature, surface_bbox};
pub use conics::{Hyperbola3d, Parabola3d, fit_bspline_curve_least_squares};
pub use continuity::{Continuity, check_curve_continuity, param_at_arc_length};
pub use curves::{Circle3d, Ellipse3d, Line3d, TrimmedCurve3d};
pub use curves2d::{BSplineCurve2d, Circle2d, Line2d};
pub use geom_ext::{
    CylinderPlaneIntersection, curve_curvature, curve_frenet_frame, intersect_cylinder_plane,
    intersect_plane_plane, intersect_plane_sphere, intersect_sphere_sphere,
};
pub use helix::{HelixCurve3d, SurfaceCurvature, surface_principal_curvatures};
pub use interp::{extrema_curve_curve, interpolate_bspline_curve, uniform_abscissa};
pub use intersection_curve::{
    SurfaceIntersectionFit, SurfaceIntersectionFitOptions, SurfaceIntersectionFullFit,
    SurfacePcurveFit, fit_intersection_branch, fit_intersection_branch_with_pcurves,
    fit_intersection_pcurve, resample_intersection_branch,
};
pub use nurbs::{BSplineCurve3d, BSplineSurface};
pub use offsets::{OffsetCurve3d, OffsetSurface, interpolate_bspline_surface};
pub use projection::{
    intersect_line_cylinder, intersect_line_plane, intersect_line_sphere, project_point_on_curve,
    project_point_on_surface,
};
pub use ssi::{
    BranchEnd, BranchKind, ContactKind, ContactPoint, IntersectionStatus, OverlapRegion,
    SurfaceSample, SurfaceTraceOptions, TracedBranch, TracedIntersection,
    intersect_surfaces_traced, intersect_surfaces_traced_with_options,
};
pub use surface_distance::{
    BezierFace, BezierTrim, BoundedSurfaceClosestPair, SurfaceClosestPair, closest_bezier_faces,
    closest_bspline_surfaces, closest_trimmed_bezier_surfaces,
};
pub use surface_intersect::{
    SurfaceIntersectionBranch, SurfaceIntersectionOptions, intersect_surfaces_all,
    intersect_surfaces_all_with_options,
};
pub use surfaces::{Cone, Cylinder, Plane, Sphere, Torus};
pub use swept::{SurfaceOfLinearExtrusion, SurfaceOfRevolution};
pub use trimmed::{RectangularTrimmedSurface, intersect_surfaces_march};

#[inline]
pub(crate) fn frame_vec(frame: &occt_math::Ax3, lx: f64, ly: f64, lz: f64) -> occt_math::Vec3 {
    frame.x_dir * lx + frame.y_dir * ly + frame.z_dir * lz
}
