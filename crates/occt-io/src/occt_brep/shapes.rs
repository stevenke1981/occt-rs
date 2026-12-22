//! File header, geometry tables, mesh sections (skipped) and the shape table.

use occt_core::KernelResult;
use occt_math::Point3;

use super::geom::{CurveDef, SurfaceDef, curve, surface};
use super::lex::{Lexer, bad};
use super::loc::Locations;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Kind {
    Vertex,
    Edge,
    Wire,
    Face,
    Shell,
    Solid,
    CompSolid,
    Compound,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(super) enum Orient {
    Forward,
    Reversed,
    Internal,
    External,
}

impl Orient {
    /// `TopAbs::Compose`: the parent orientation applied to a child.
    pub fn under(self, parent: Self) -> Self {
        match parent {
            Self::Forward => self,
            Self::Reversed => match self {
                Self::Forward => Self::Reversed,
                Self::Reversed => Self::Forward,
                other => other,
            },
            other => other,
        }
    }

    pub fn is_boundary(self) -> bool {
        matches!(self, Self::Forward | Self::Reversed)
    }
}

#[derive(Clone, Copy, Debug)]
pub(super) struct SubRef {
    pub orient: Orient,
    /// Position in the shape table; always smaller than the parent's.
    pub shape: usize,
    pub loc: usize,
}

#[derive(Clone, Copy, Debug)]
pub(super) struct CurveRep {
    pub curve: usize,
    pub loc: usize,
    pub first: f64,
    pub last: f64,
}

#[derive(Clone, Copy, Debug)]
pub(super) struct PCurveRep {
    pub pcurve: usize,
    /// Second p-curve of a seam edge, used for the reversed edge.
    pub closed: Option<usize>,
    pub surface: usize,
    pub loc: usize,
    pub first: f64,
    pub last: f64,
}

#[derive(Debug)]
pub(super) enum Data {
    Vertex {
        tolerance: f64,
        point: Point3,
    },
    Edge {
        tolerance: f64,
        degenerated: bool,
        curve: Option<CurveRep>,
        pcurves: Vec<PCurveRep>,
    },
    Face {
        tolerance: f64,
        natural: bool,
        surface: usize,
        loc: usize,
    },
    Other,
}

#[derive(Debug)]
pub(super) struct Record {
    pub kind: Kind,
    pub data: Data,
    pub subs: Vec<SubRef>,
}

#[derive(Debug)]
pub(super) struct Tables {
    pub curves2d: Vec<CurveDef>,
    pub curves: Vec<CurveDef>,
    pub surfaces: Vec<SurfaceDef>,
    pub records: Vec<Record>,
}

/// Looks up a 1-based table index.
pub(super) fn item<'a, T>(table: &'a [T], index: usize, name: &str) -> KernelResult<&'a T> {
    index
        .checked_sub(1)
        .and_then(|i| table.get(i))
        .ok_or_else(|| bad(format!("{name} index {index} out of range")))
}

pub(super) fn parse(input: &str) -> KernelResult<(Tables, Locations, Option<SubRef>)> {
    let (version, body) = header(input)?;
    let mut lex = Lexer::new(body);
    let locations = Locations::read(&mut lex)?;

    let n = lex.section("Curve2ds", 4)?;
    let mut curves2d = Vec::new();
    for _ in 0..n {
        curves2d.push(curve(&mut lex, 2, 0)?);
    }
    let n = lex.section("Curves", 4)?;
    let mut curves = Vec::new();
    for _ in 0..n {
        curves.push(curve(&mut lex, 3, 0)?);
    }
    skip_polygon3d(&mut lex)?;
    skip_polygons_on_triangulation(&mut lex)?;
    let n = lex.section("Surfaces", 4)?;
    let mut surfaces = Vec::new();
    for _ in 0..n {
        surfaces.push(surface(&mut lex, 0)?);
    }
    skip_triangulations(&mut lex, version)?;

    let total = lex.section("TShapes", 3)?;
    let mut records = Vec::new();
    for _ in 0..total {
        let record = shape(&mut lex, version, total, &records)?;
        records.push(record);
    }
    let root = match lex.peek() {
        None | Some("*") => None,
        Some(_) => Some(sub_ref(&mut lex, total, total)?),
    };
    Ok((
        Tables {
            curves2d,
            curves,
            surfaces,
            records,
        },
        locations,
        root,
    ))
}

fn header(input: &str) -> KernelResult<(u8, &str)> {
    let mut rest = input;
    while !rest.is_empty() {
        let (line, tail) = rest.split_once('\n').unwrap_or((rest, ""));
        if let Some(v) = line.trim().strip_prefix("CASCADE Topology V") {
            let version = match v.split(',').next().map(str::trim) {
                Some("1") => 1,
                Some("2") => 2,
                Some("3") => 3,
                _ => return Err(bad("unsupported format version")),
            };
            return Ok((version, tail));
        }
        rest = tail;
    }
    Err(bad("missing 'CASCADE Topology' header"))
}

fn skip_polygon3d(lex: &mut Lexer<'_>) -> KernelResult<()> {
    let n = lex.section("Polygon3D", 3)?;
    for _ in 0..n {
        let nodes = lex.count(3)?;
        let params = lex.flag()?;
        lex.skip(1 + nodes * (3 + usize::from(params)))?;
    }
    Ok(())
}

fn skip_polygons_on_triangulation(lex: &mut Lexer<'_>) -> KernelResult<()> {
    let n = lex.section("PolygonOnTriangulations", 3)?;
    for _ in 0..n {
        let nodes = lex.count(1)?;
        lex.skip(nodes)?;
        lex.expect("p")?;
        lex.real()?;
        if lex.flag()? {
            lex.skip(nodes)?;
        }
    }
    Ok(())
}

fn skip_triangulations(lex: &mut Lexer<'_>, version: u8) -> KernelResult<()> {
    let n = lex.section("Triangulations", 4)?;
    for _ in 0..n {
        let nodes = lex.count(3)?;
        let triangles = lex.count(3)?;
        let uv = lex.flag()?;
        let normals = version >= 3 && lex.flag()?;
        lex.real()?;
        let per_node = 3 + if uv { 2 } else { 0 } + if normals { 3 } else { 0 };
        lex.skip(nodes * per_node + triangles * 3)?;
    }
    Ok(())
}

fn sub_ref(lex: &mut Lexer<'_>, total: usize, limit: usize) -> KernelResult<SubRef> {
    let token = lex.token()?;
    let mut chars = token.chars();
    let orient = match chars.next() {
        Some('+') => Orient::Forward,
        Some('-') => Orient::Reversed,
        Some('i') => Orient::Internal,
        Some('e') => Orient::External,
        _ => return Err(bad("expected a sub-shape reference")),
    };
    let number: usize = chars
        .as_str()
        .parse()
        .map_err(|_| bad("invalid shape number"))?;
    // Shapes are numbered from the end of the table; requiring an earlier entry
    // makes reference cycles impossible.
    let shape = total
        .checked_sub(number)
        .filter(|&s| number > 0 && s < limit)
        .ok_or_else(|| bad("shape reference is out of range or cyclic"))?;
    Ok(SubRef {
        orient,
        shape,
        loc: lex.index()?,
    })
}

fn shape(lex: &mut Lexer<'_>, version: u8, total: usize, done: &[Record]) -> KernelResult<Record> {
    let (kind, data) = match lex.token()? {
        "Ve" => (Kind::Vertex, vertex(lex)?),
        "Ed" => (Kind::Edge, edge(lex, version)?),
        "Wi" => (Kind::Wire, Data::Other),
        "Fa" => (Kind::Face, face(lex)?),
        "Sh" => (Kind::Shell, Data::Other),
        "So" => (Kind::Solid, Data::Other),
        "CS" => (Kind::CompSolid, Data::Other),
        "Co" => (Kind::Compound, Data::Other),
        _ => return Err(bad("unknown shape type")),
    };
    let flags = lex.token()?;
    if flags.len() != 7 || !flags.bytes().all(|b| matches!(b, b'0' | b'1')) {
        return Err(bad("invalid shape flags"));
    }
    let mut subs = Vec::new();
    while lex.peek() != Some("*") {
        let sub = sub_ref(lex, total, done.len())?;
        let child = done[sub.shape].kind;
        let allowed = match kind {
            Kind::Vertex => false,
            Kind::Edge => child == Kind::Vertex,
            Kind::Wire => child == Kind::Edge,
            Kind::Face => matches!(child, Kind::Wire | Kind::Vertex | Kind::Edge),
            Kind::Shell => child == Kind::Face,
            Kind::Solid => matches!(child, Kind::Shell | Kind::Vertex | Kind::Edge),
            Kind::CompSolid => child == Kind::Solid,
            Kind::Compound => true,
        };
        if !allowed {
            return Err(bad(format!("{kind:?} cannot contain {child:?}")));
        }
        subs.push(sub);
    }
    lex.expect("*")?;
    Ok(Record { kind, data, subs })
}

fn tolerance(lex: &mut Lexer<'_>) -> KernelResult<f64> {
    let t = lex.real()?;
    if t < 0.0 {
        return Err(bad("negative tolerance"));
    }
    Ok(t)
}

fn vertex(lex: &mut Lexer<'_>) -> KernelResult<Data> {
    let tolerance = tolerance(lex)?;
    let [x, y, z] = lex.reals()?;
    loop {
        lex.real()?;
        let kind = lex.index()?;
        // Parameter representations of the vertex; the point is authoritative.
        match kind {
            0 => break,
            1 => lex.skip(2)?,
            2 => lex.skip(3)?,
            3 => lex.skip(3)?,
            _ => return Err(bad("unknown vertex representation")),
        }
    }
    Ok(Data::Vertex {
        tolerance,
        point: Point3::new(x, y, z),
    })
}

fn edge(lex: &mut Lexer<'_>, version: u8) -> KernelResult<Data> {
    let tolerance = tolerance(lex)?;
    let _same_parameter = lex.flag()?;
    let _same_range = lex.flag()?;
    let degenerated = lex.flag()?;
    let mut curve = None;
    let mut pcurves = Vec::new();
    loop {
        match lex.index()? {
            0 => break,
            1 => {
                let rep = CurveRep {
                    curve: lex.index()?,
                    loc: lex.index()?,
                    first: lex.real()?,
                    last: lex.real()?,
                };
                if rep.curve != 0 {
                    curve = Some(rep);
                }
            }
            kind @ (2 | 3) => {
                let pcurve = lex.index()?;
                let closed = if kind == 3 {
                    Some(lex.index_with_suffix()?)
                } else {
                    None
                };
                pcurves.push(PCurveRep {
                    pcurve,
                    closed,
                    surface: lex.index()?,
                    loc: lex.index()?,
                    first: lex.real()?,
                    last: lex.real()?,
                });
                if version == 2 {
                    lex.skip(4)?;
                }
            }
            // Regularity and mesh representations carry no geometry we keep.
            4 => lex.skip(5)?,
            5 => lex.skip(2)?,
            6 => lex.skip(3)?,
            7 => lex.skip(4)?,
            _ => return Err(bad("unknown edge representation")),
        }
    }
    Ok(Data::Edge {
        tolerance,
        degenerated,
        curve,
        pcurves,
    })
}

fn face(lex: &mut Lexer<'_>) -> KernelResult<Data> {
    let natural = lex.flag()?;
    let tolerance = tolerance(lex)?;
    let surface = lex.index()?;
    let loc = lex.index()?;
    if lex.peek() == Some("2") {
        lex.skip(2)?;
    }
    Ok(Data::Face {
        tolerance,
        natural,
        surface,
        loc,
    })
}
