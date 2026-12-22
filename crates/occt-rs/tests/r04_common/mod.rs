//! Solids bounded by NURBS faces, built by swapping the carrier of a primitive
//! face for an exactly or deliberately free-form B-spline surface.
use std::sync::Arc;

use occt_rs::{
    core::{KernelResult, Surface, SurfaceDescriptor},
    geom::BSplineSurface,
    math::{Ax3, Point3},
    prim::{MakeBox, MakeCylinder, MakeSphere},
    topo::{BRepStore, Face, Orientation, Oriented, Shell, Solid, SolidId},
};

/// Rebuilds `solid`, replacing the surface of every face `pick` returns one for.
fn replace(
    s: &mut BRepStore,
    solid: SolidId,
    pick: impl Fn(&Face) -> KernelResult<Option<Arc<dyn Surface>>>,
) -> KernelResult<SolidId> {
    let mut refs = Vec::new();
    for oriented in s.solid_faces(solid)? {
        let mut face = s.face(oriented.id)?.clone();
        if let Some(surface) = pick(&face)? {
            face.surface = surface;
            face.orientation = Orientation::Forward;
            refs.push(Oriented::forward(s.add_face(face)));
        } else {
            refs.push(oriented);
        }
    }
    let shell = s.add_shell(Shell::new(refs, true));
    Ok(s.add_solid(Solid::new(shell, vec![])))
}

/// Rational quadratic circle: unit control directions and weights.
const CIRCLE: [(f64, f64); 9] = [
    (1., 0.),
    (1., 1.),
    (0., 1.),
    (-1., 1.),
    (-1., 0.),
    (-1., -1.),
    (0., -1.),
    (1., -1.),
    (1., 0.),
];

fn weight(i: usize) -> f64 {
    if i % 2 == 0 {
        1.0
    } else {
        std::f64::consts::FRAC_1_SQRT_2
    }
}

fn circle_knots() -> Vec<f64> {
    vec![0., 0., 0., 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1., 1., 1.]
}

pub fn nurbs_cylinder(s: &mut BRepStore, frame: Ax3, r: f64, h: f64) -> KernelResult<SolidId> {
    let base = MakeCylinder::new(frame, r, h).build(s)?;
    let mut grid = Vec::new();
    let mut weights = Vec::new();
    for (i, &(x, y)) in CIRCLE.iter().enumerate() {
        grid.push(
            [0., h]
                .iter()
                .map(|&z| frame.to_world_point(r * x, r * y, z))
                .collect(),
        );
        weights.push(vec![weight(i); 2]);
    }
    let side: Arc<dyn Surface> = Arc::new(BSplineSurface::new(
        2,
        1,
        circle_knots(),
        vec![0., 0., 1., 1.],
        grid,
        weights,
    )?);
    replace(s, base, |f| {
        Ok(matches!(
            f.surface.descriptor(),
            Some(SurfaceDescriptor::Cylinder { .. })
        )
        .then(|| side.clone()))
    })
}

pub fn nurbs_sphere(s: &mut BRepStore, center: Point3, r: f64) -> KernelResult<SolidId> {
    let base = MakeSphere::new(center, r).build(s)?;
    let meridian = [(0., -1.), (1., -1.), (1., 0.), (1., 1.), (0., 1.)];
    let mut grid = Vec::new();
    let mut weights = Vec::new();
    for (i, &(x, y)) in CIRCLE.iter().enumerate() {
        grid.push(
            meridian
                .iter()
                .map(|&(rho, z)| {
                    Point3::new(
                        center.x + r * rho * x,
                        center.y + r * rho * y,
                        center.z + r * z,
                    )
                })
                .collect(),
        );
        weights.push((0..5).map(|j| weight(i) * weight(j)).collect());
    }
    let surface: Arc<dyn Surface> = Arc::new(BSplineSurface::new(
        2,
        2,
        circle_knots(),
        vec![0., 0., 0., 0.5, 0.5, 1., 1., 1.],
        grid,
        weights,
    )?);
    replace(s, base, |_| Ok(Some(surface.clone())))
}

/// A 10 x 10 x 8 block whose lid is a bicubic surface with straight borders.
pub fn wavy_box(s: &mut BRepStore, rational: bool) -> KernelResult<SolidId> {
    let base = MakeBox::new(Point3::ORIGIN, 10., 10., 8.).build(s)?;
    let n = 5;
    let at = |i: usize| 10.0 * i as f64 / (n - 1) as f64;
    let mut grid = Vec::new();
    let mut weights = Vec::new();
    for i in 0..n {
        let mut row = Vec::new();
        let mut row_weights = Vec::new();
        for j in 0..n {
            let inner = i > 0 && j > 0 && i + 1 < n && j + 1 < n;
            let lift = if inner {
                [1.5, -1.0, 0.8, -1.2, 2.0, 0.5, 1.0, -0.7, 1.2][(i - 1) * 3 + j - 1]
            } else {
                0.0
            };
            row.push(Point3::new(at(i), at(j), 8.0 + lift));
            row_weights.push(if rational && inner && (i + j) % 2 == 0 {
                1.6
            } else {
                1.0
            });
        }
        grid.push(row);
        weights.push(row_weights);
    }
    let knots = vec![0., 0., 0., 0., 0.5, 1., 1., 1., 1.];
    let lid: Arc<dyn Surface> = Arc::new(BSplineSurface::new(
        3,
        3,
        knots.clone(),
        knots,
        grid,
        weights,
    )?);
    replace(s, base, |f| {
        let top = matches!(
            f.surface.descriptor(),
            Some(SurfaceDescriptor::Plane { frame })
                if frame.z_dir.as_vec().z.abs() > 0.5 && frame.origin.z > 4.0
        );
        Ok(top.then(|| lid.clone()))
    })
}
