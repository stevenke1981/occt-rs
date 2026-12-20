//! 2D ellipses (`Geom2d_Ellipse`), curve/surface bounding boxes (`BndLib_Add3dCurve`,
//! `BndLib_AddSurface`), and composite Gauss-Legendre surface area quadrature.

use std::f64::consts::TAU;

use occt_core::{
    Curve2d, Curve3d, CurveDescriptor, KernelError, KernelResult, ParamRange, Surface,
    SurfaceDescriptor,
};
use occt_math::{BBox2, BBox3, Point2, Vec2};

const GL4_NODES: [f64; 4] = [
    -0.861_136_311_594_052_6,
    -0.339_981_043_584_856_3,
    0.339_981_043_584_856_3,
    0.861_136_311_594_052_6,
];
const GL4_WEIGHTS: [f64; 4] = [
    0.347_854_845_137_453_8,
    0.652_145_154_862_546_1,
    0.652_145_154_862_546_1,
    0.347_854_845_137_453_8,
];

/// 2D ellipse centered at `center`, rotated by `angle_rad` (`Geom2d_Ellipse`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ellipse2d {
    center: Point2,
    major_radius: f64,
    minor_radius: f64,
    angle_rad: f64,
    range: ParamRange,
}

impl Ellipse2d {
    pub fn new(
        center: Point2,
        major_radius: f64,
        minor_radius: f64,
        angle_rad: f64,
        range: ParamRange,
    ) -> KernelResult<Self> {
        if !center.is_finite()
            || !major_radius.is_finite()
            || !minor_radius.is_finite()
            || !angle_rad.is_finite()
            || minor_radius <= 0.0
            || major_radius < minor_radius
        {
            return Err(KernelError::InvalidParameter {
                context: "Ellipse2d::new",
                detail: "require finite center/angle and major >= minor > 0".to_owned(),
            });
        }
        Ok(Self {
            center,
            major_radius,
            minor_radius,
            angle_rad,
            range,
        })
    }

    pub fn full(center: Point2, major: f64, minor: f64, angle_rad: f64) -> KernelResult<Self> {
        Self::new(
            center,
            major,
            minor,
            angle_rad,
            ParamRange::try_new(0.0, TAU)?,
        )
    }
}

impl Curve2d for Ellipse2d {
    fn domain(&self) -> ParamRange {
        self.range
    }

    fn point(&self, t: f64) -> Point2 {
        let (st, ct) = t.sin_cos();
        let (sa, ca) = self.angle_rad.sin_cos();
        let lx = self.major_radius * ct;
        let ly = self.minor_radius * st;
        Point2::new(
            self.center.x + lx * ca - ly * sa,
            self.center.y + lx * sa + ly * ca,
        )
    }

    fn d1(&self, t: f64) -> Vec2 {
        let (st, ct) = t.sin_cos();
        let (sa, ca) = self.angle_rad.sin_cos();
        let dx = -self.major_radius * st;
        let dy = self.minor_radius * ct;
        Vec2::new(dx * ca - dy * sa, dx * sa + dy * ca)
    }
}

/// Computes a tight axis-aligned bounding box for a 3D curve (`BndLib_Add3dCurve`).
pub fn curve_bbox(curve: &dyn Curve3d, samples: usize) -> KernelResult<BBox3> {
    let dom = curve.domain();
    if matches!(curve.descriptor(), Some(CurveDescriptor::Line { .. })) {
        let p0 = curve.point(dom.start);
        let p1 = curve.point(dom.end);
        return BBox3::from_points([p0, p1]).ok_or(KernelError::DegenerateGeometry {
            context: "curve_bbox(line)",
        });
    }
    let n = samples.max(16);
    let mut bbox = BBox3::from_point(curve.point(dom.start));
    for i in 1..=n {
        let p = curve.point(dom.lerp(i as f64 / n as f64));
        if !p.is_finite() {
            return Err(KernelError::DegenerateGeometry {
                context: "curve_bbox(non-finite)",
            });
        }
        bbox.expand_point(p);
    }
    Ok(bbox)
}

/// Computes a tight 2D bounding box for a planar curve (`BndLib_Add2dCurve`).
pub fn curve2d_bbox(curve: &dyn Curve2d, samples: usize) -> KernelResult<BBox2> {
    let dom = curve.domain();
    let n = samples.max(16);
    let mut bbox = BBox2::from_point(curve.point(dom.start));
    for i in 1..=n {
        let p = curve.point(dom.lerp(i as f64 / n as f64));
        if !p.is_finite() {
            return Err(KernelError::DegenerateGeometry {
                context: "curve2d_bbox(non-finite)",
            });
        }
        bbox.expand_point(p);
    }
    Ok(bbox)
}

/// Computes a tight axis-aligned bounding box for a parametric surface (`BndLib_AddSurface`).
pub fn surface_bbox(
    surface: &dyn Surface,
    samples_u: usize,
    samples_v: usize,
) -> KernelResult<BBox3> {
    let dom = surface.domain();
    let full_sphere = (dom.u.length() - TAU).abs() <= 1e-6
        && (dom.v.length() - std::f64::consts::PI).abs() <= 1e-6;
    if let Some(SurfaceDescriptor::Sphere { frame, radius }) =
        surface.descriptor().filter(|_| full_sphere)
    {
        let r = occt_math::Vec3::new(radius, radius, radius);
        return Ok(BBox3 {
            min: frame.origin - r,
            max: frame.origin + r,
        });
    }
    let nu = samples_u.max(8);
    let nv = samples_v.max(8);
    let mut bbox = BBox3::from_point(surface.point(dom.u.start, dom.v.start));
    for j in 0..=nv {
        let v = dom.v.lerp(j as f64 / nv as f64);
        for i in 0..=nu {
            let u = dom.u.lerp(i as f64 / nu as f64);
            let p = surface.point(u, v);
            if !p.is_finite() {
                return Err(KernelError::DegenerateGeometry {
                    context: "surface_bbox(non-finite)",
                });
            }
            bbox.expand_point(p);
        }
    }
    Ok(bbox)
}

/// Integrates surface area `∬ ||S_u × S_v|| du dv` using composite 4x4 Gauss-Legendre quadrature.
pub fn surface_area_quadrature(
    surface: &dyn Surface,
    panels_u: usize,
    panels_v: usize,
) -> KernelResult<f64> {
    let pu = panels_u.max(1);
    let pv = panels_v.max(1);
    let dom = surface.domain();
    let hu = dom.u.length() / pu as f64;
    let hv = dom.v.length() / pv as f64;
    let jac = 0.25 * hu * hv;
    let mut total = 0.0;

    for j in 0..pv {
        let v_mid = dom.v.start + (j as f64 + 0.5) * hv;
        for i in 0..pu {
            let u_mid = dom.u.start + (i as f64 + 0.5) * hu;
            for (&nu, &wu) in GL4_NODES.iter().zip(&GL4_WEIGHTS) {
                let u = u_mid + 0.5 * hu * nu;
                for (&nv, &wv) in GL4_NODES.iter().zip(&GL4_WEIGHTS) {
                    let v = v_mid + 0.5 * hv * nv;
                    let (du, dv) = surface.d1(u, v);
                    let elem = du.cross(dv).norm();
                    if !elem.is_finite() {
                        return Err(KernelError::DegenerateGeometry {
                            context: "surface_area_quadrature",
                        });
                    }
                    total += wu * wv * elem;
                }
            }
        }
    }
    Ok(total * jac)
}
