//! Geometry sections: 2D/3D curves and surfaces as written by `GeomTools`.

use occt_core::{KernelResult, SurfaceDescriptor};
use occt_math::{Ax3, Dir3, Point3, Vec3};

use super::lex::{Lexer, bad};

/// Trimmed, offset and swept geometry may nest; the format gives no limit.
const MAX_NESTING: usize = 8;
const MAX_DEGREE: usize = 25;

/// One direction of a B-spline: distinct knots with multiplicities.
#[derive(Clone, Debug)]
pub(super) struct KnotsDef {
    pub degree: usize,
    pub periodic: bool,
    pub knots: Vec<f64>,
    pub mults: Vec<usize>,
}

/// Homogeneous pole `(x w, y w, z w, w)`.
pub(super) type Pole = [f64; 4];

#[derive(Clone, Debug)]
pub(super) struct SplineDef {
    pub basis: KnotsDef,
    pub poles: Vec<Pole>,
}

#[derive(Clone, Debug)]
pub(super) struct SplineSurfaceDef {
    pub u: KnotsDef,
    pub v: KnotsDef,
    /// `poles[i][j]` with `i` along U.
    pub poles: Vec<Vec<Pole>>,
}

/// A 2D or 3D curve; 2D geometry lives in the XY plane.
#[derive(Clone, Debug)]
pub(super) enum CurveDef {
    Line { origin: Point3, dir: Vec3 },
    Circle { frame: Ax3, radius: f64 },
    Ellipse { frame: Ax3, major: f64, minor: f64 },
    Parabola { frame: Ax3, focal: f64 },
    Hyperbola { frame: Ax3, major: f64, minor: f64 },
    Spline(SplineDef),
    Unsupported(&'static str),
}

#[derive(Clone, Debug)]
pub(super) enum SurfaceDef {
    Analytic(SurfaceDescriptor),
    Spline(SplineSurfaceDef),
    Extrusion {
        dir: Dir3,
        basis: CurveDef,
    },
    Revolution {
        origin: Point3,
        dir: Dir3,
        basis: CurveDef,
    },
    Unsupported(&'static str),
}

fn point(lex: &mut Lexer<'_>, dim: usize) -> KernelResult<Point3> {
    let x = lex.real()?;
    let y = lex.real()?;
    let z = if dim == 3 { lex.real()? } else { 0.0 };
    Ok(Point3::new(x, y, z))
}

fn vector(lex: &mut Lexer<'_>, dim: usize) -> KernelResult<Vec3> {
    let p = point(lex, dim)?;
    Ok(Vec3::new(p.x, p.y, p.z))
}

fn dir(lex: &mut Lexer<'_>, dim: usize) -> KernelResult<Dir3> {
    Dir3::try_from_vec(vector(lex, dim)?).ok_or_else(|| bad("zero direction"))
}

/// Conic placement: 3D stores origin, normal, X, Y; 2D stores origin, X, Y.
fn placement(lex: &mut Lexer<'_>, dim: usize) -> KernelResult<Ax3> {
    let origin = point(lex, dim)?;
    let normal = if dim == 3 { Some(dir(lex, 3)?) } else { None };
    let x_dir = dir(lex, dim)?;
    let y_dir = dir(lex, dim)?;
    if x_dir.dot(y_dir).abs() > 1e-6 {
        return Err(bad("placement axes are not orthogonal"));
    }
    let z_dir = normal.unwrap_or(Dir3::Z);
    Ok(Ax3 {
        origin,
        x_dir,
        y_dir,
        z_dir,
    })
}

fn positive(v: f64) -> KernelResult<f64> {
    if v > 0.0 {
        Ok(v)
    } else {
        Err(bad("radius must be positive"))
    }
}

fn knot_header(periodic: bool, degree: usize) -> KernelResult<KnotsDef> {
    if degree == 0 || degree > MAX_DEGREE {
        return Err(bad("B-spline degree out of range"));
    }
    Ok(KnotsDef {
        degree,
        periodic,
        knots: Vec::new(),
        mults: Vec::new(),
    })
}

fn pole(lex: &mut Lexer<'_>, dim: usize, rational: bool) -> KernelResult<Pole> {
    let p = point(lex, dim)?;
    let w = if rational {
        positive(lex.real()?)?
    } else {
        1.0
    };
    Ok([p.x * w, p.y * w, p.z * w, w])
}

fn read_knots(lex: &mut Lexer<'_>, def: &mut KnotsDef, count: usize) -> KernelResult<()> {
    let count = lex.check_count(count, 2)?;
    for _ in 0..count {
        let knot = lex.real()?;
        let mult = lex.index()?;
        if def.knots.last().is_some_and(|&k| knot <= k) || mult == 0 || mult > def.degree + 1 {
            return Err(bad("invalid B-spline knots"));
        }
        def.knots.push(knot);
        def.mults.push(mult);
    }
    Ok(())
}

/// Checks `poles = sum(mults) - degree - 1`, or the periodic equivalent.
fn check_knots(def: &KnotsDef, poles: usize) -> KernelResult<()> {
    let total: usize = def.mults.iter().sum();
    let ok = def.knots.len() >= 2
        && if def.periodic {
            let last = def.mults[def.mults.len() - 1];
            def.mults[0] == last && last <= def.degree && total - last == poles && poles > 1
        } else {
            total == poles + def.degree + 1 && poles > def.degree
        };
    if ok {
        Ok(())
    } else {
        Err(bad("B-spline knots do not match the poles"))
    }
}

fn bezier_knots(degree: usize) -> KernelResult<KnotsDef> {
    let mut def = knot_header(false, degree)?;
    def.knots = vec![0.0, 1.0];
    def.mults = vec![degree + 1; 2];
    Ok(def)
}

/// One curve record; `dim` selects `Geom` (3) or `Geom2d` (2) field layouts.
pub(super) fn curve(lex: &mut Lexer<'_>, dim: usize, depth: usize) -> KernelResult<CurveDef> {
    if depth > MAX_NESTING {
        return Err(bad("curve nesting too deep"));
    }
    Ok(match lex.int()? {
        1 => CurveDef::Line {
            origin: point(lex, dim)?,
            dir: dir(lex, dim)?.as_vec(),
        },
        2 => CurveDef::Circle {
            frame: placement(lex, dim)?,
            radius: positive(lex.real()?)?,
        },
        3 => CurveDef::Ellipse {
            frame: placement(lex, dim)?,
            major: positive(lex.real()?)?,
            minor: positive(lex.real()?)?,
        },
        4 => CurveDef::Parabola {
            frame: placement(lex, dim)?,
            focal: positive(lex.real()?)?,
        },
        5 => CurveDef::Hyperbola {
            frame: placement(lex, dim)?,
            major: positive(lex.real()?)?,
            minor: positive(lex.real()?)?,
        },
        6 => {
            let rational = lex.flag()?;
            let basis = bezier_knots(lex.index()?)?;
            let mut poles = Vec::new();
            for _ in 0..=basis.degree {
                poles.push(pole(lex, dim, rational)?);
            }
            CurveDef::Spline(SplineDef { basis, poles })
        }
        7 => {
            let rational = lex.flag()?;
            let periodic = lex.flag()?;
            let mut basis = knot_header(periodic, lex.index()?)?;
            let n = lex.count(dim)?;
            let nk = lex.count(2)?;
            let mut poles = Vec::with_capacity(n);
            for _ in 0..n {
                poles.push(pole(lex, dim, rational)?);
            }
            read_knots(lex, &mut basis, nk)?;
            check_knots(&basis, n)?;
            CurveDef::Spline(SplineDef { basis, poles })
        }
        8 => {
            // Edge ranges are parameters of the basis curve, so the trim is redundant.
            let _: [f64; 2] = lex.reals()?;
            curve(lex, dim, depth + 1)?
        }
        9 => {
            lex.skip(if dim == 3 { 4 } else { 1 })?;
            curve(lex, dim, depth + 1)?;
            CurveDef::Unsupported(if dim == 3 {
                "offset curve"
            } else {
                "2D offset curve"
            })
        }
        other => return Err(bad(format!("unknown curve type {other}"))),
    })
}

pub(super) fn surface(lex: &mut Lexer<'_>, depth: usize) -> KernelResult<SurfaceDef> {
    if depth > MAX_NESTING {
        return Err(bad("surface nesting too deep"));
    }
    let kind = lex.int()?;
    let analytic = |d| Ok(SurfaceDef::Analytic(d));
    match kind {
        1 => analytic(SurfaceDescriptor::Plane {
            frame: placement(lex, 3)?,
        }),
        2 => analytic(SurfaceDescriptor::Cylinder {
            frame: placement(lex, 3)?,
            radius: positive(lex.real()?)?,
        }),
        3 => {
            let frame = placement(lex, 3)?;
            let ref_radius = lex.real()?;
            let semi_angle = lex.real()?;
            if ref_radius < 0.0 || !(1e-9..std::f64::consts::FRAC_PI_2).contains(&semi_angle.abs())
            {
                return Err(bad("invalid cone parameters"));
            }
            analytic(SurfaceDescriptor::Cone {
                frame,
                ref_radius,
                semi_angle,
            })
        }
        4 => analytic(SurfaceDescriptor::Sphere {
            frame: placement(lex, 3)?,
            radius: positive(lex.real()?)?,
        }),
        5 => analytic(SurfaceDescriptor::Torus {
            frame: placement(lex, 3)?,
            major_radius: positive(lex.real()?)?,
            minor_radius: positive(lex.real()?)?,
        }),
        6 => Ok(SurfaceDef::Extrusion {
            dir: dir(lex, 3)?,
            basis: curve(lex, 3, depth + 1)?,
        }),
        7 => Ok(SurfaceDef::Revolution {
            origin: point(lex, 3)?,
            dir: dir(lex, 3)?,
            basis: curve(lex, 3, depth + 1)?,
        }),
        8 => {
            let urat = lex.flag()?;
            let vrat = lex.flag()?;
            let u = bezier_knots(lex.index()?)?;
            let v = bezier_knots(lex.index()?)?;
            let poles = pole_grid(lex, u.degree + 1, v.degree + 1, urat || vrat)?;
            Ok(SurfaceDef::Spline(SplineSurfaceDef { u, v, poles }))
        }
        9 => {
            let urat = lex.flag()?;
            let vrat = lex.flag()?;
            let uper = lex.flag()?;
            let vper = lex.flag()?;
            let mut u = knot_header(uper, lex.index()?)?;
            let mut v = knot_header(vper, lex.index()?)?;
            let nu = lex.count(3)?;
            let nv = lex.count(3)?;
            let nuk = lex.count(2)?;
            let nvk = lex.count(2)?;
            let poles = pole_grid(lex, nu, nv, urat || vrat)?;
            read_knots(lex, &mut u, nuk)?;
            read_knots(lex, &mut v, nvk)?;
            check_knots(&u, nu)?;
            check_knots(&v, nv)?;
            Ok(SurfaceDef::Spline(SplineSurfaceDef { u, v, poles }))
        }
        10 => {
            // The face bounds itself by p-curves, so only the basis surface matters.
            let _: [f64; 4] = lex.reals()?;
            surface(lex, depth + 1)
        }
        11 => {
            lex.real()?;
            surface(lex, depth + 1)?;
            Ok(SurfaceDef::Unsupported("offset surface"))
        }
        other => Err(bad(format!("unknown surface type {other}"))),
    }
}

fn pole_grid(
    lex: &mut Lexer<'_>,
    nu: usize,
    nv: usize,
    rational: bool,
) -> KernelResult<Vec<Vec<Pole>>> {
    lex.check_count(nu.saturating_mul(nv), 3)?;
    let mut grid = Vec::with_capacity(nu);
    for _ in 0..nu {
        let mut row = Vec::with_capacity(nv);
        for _ in 0..nv {
            row.push(pole(lex, 3, rational)?);
        }
        grid.push(row);
    }
    Ok(grid)
}
