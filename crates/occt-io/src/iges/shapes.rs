//! Whole files: independent solids and surfaces, subfigure instances, and the
//! sewing of surface-only files into shells and solids.

use std::collections::HashSet;

use occt_core::KernelResult;
use occt_math::{Tolerance, Trsf, Vec3};
use occt_topo::{
    BRepStore, FaceId, FixOptions, Oriented, ShellId, Solid, SolidId, VertexId, Wire, WireId,
    fix_shape,
};

use super::curve::{MAX_DEPTH, Source};
use super::parse::{self, Entry, Model, bad};
use super::solid::{SolidLoader, oriented_outward};
use super::surface::{is_surface, surface};
use super::topology::{Orient, Tolerances, add_edge, add_face, loop_wire};

/// Subfigure instances may multiply a file into at most this many shapes.
const MAX_INSTANCES: usize = 100_000;

/// Everything with faces that a file describes, in millimetres.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct IgesShapes {
    /// Type 186 solids and the closed bodies sewn from surfaces.
    pub solids: Vec<SolidId>,
    /// Shells that bound no solid: open ones, cavities and type 514 sheets.
    pub shells: Vec<ShellId>,
    /// Independent curves, one wire for each entity.
    pub wires: Vec<WireId>,
    /// The model space scale of the global section. Coordinates are not divided
    /// by it, matching Open CASCADE.
    pub model_scale: f64,
    /// Independent entities without faces, as `(type, directory entry)`.
    pub skipped: Vec<(u32, usize)>,
}

/// Directory entries that other surface or topology entities own.
fn referenced(model: &Model) -> KernelResult<HashSet<usize>> {
    let mut out = HashSet::new();
    for e in &model.entries {
        let positions: Vec<usize> = match e.etype {
            108 => vec![5],
            118 => vec![1, 2],
            120 => vec![1, 2],
            122 => vec![1],
            140 => vec![5],
            141 => vec![3],
            142 => vec![2],
            143 => {
                let n = e.count(3, 1)?;
                std::iter::once(2).chain(4..4 + n).collect()
            }
            144 => {
                let n = e.count(3, 1)?;
                [1, 4].into_iter().chain(5..5 + n).collect()
            }
            186 => {
                let n = e.count(3, 2)?;
                std::iter::once(1)
                    .chain((0..n).map(|i| 4 + 2 * i))
                    .collect()
            }
            308 => {
                let n = e.count(3, 1)?;
                (4..4 + n).collect()
            }
            510 => vec![1],
            514 => {
                let n = e.count(1, 2)?;
                (0..n).map(|i| 2 + 2 * i).collect()
            }
            _ => continue,
        };
        for i in positions {
            let pointer = e.pointer(i)?;
            if pointer != 0 {
                out.insert(pointer);
            }
        }
    }
    Ok(out)
}

struct Reader<'a, 's> {
    src: &'s Source<'a>,
    store: &'s mut BRepStore,
    tol: Tolerances,
    shapes: IgesShapes,
    instances: usize,
    /// Why the first unreadable independent curve was left out.
    curve_error: Option<occt_core::KernelError>,
}

impl Reader<'_, '_> {
    /// Curves of a boundary entity: a 142 or any curve.
    fn boundary(&mut self, pointer: usize, m: &Trsf) -> KernelResult<Option<occt_topo::WireId>> {
        let pieces = self.src.curve(pointer, m)?;
        loop_wire(self.store, &pieces, self.tol.weld)
    }

    /// One face from a trimmed, bounded or untrimmed surface entity.
    fn face(&mut self, e: &Entry, outer: &Trsf) -> KernelResult<FaceId> {
        let m = self.src.placed(e, outer)?;
        let mut outer_first = true;
        let (surf, wires) = match e.etype {
            144 => {
                let surf = surface(self.src, e.pointer(1)?, &m)?;
                let n = e.count(3, 1)?;
                let mut wires = Vec::with_capacity(n + 1);
                if e.int(2)? == 0 {
                    if !surf.boundary.is_empty() {
                        wires.extend(loop_wire(self.store, &surf.boundary, self.tol.weld)?);
                    } else {
                        return Err(e.unsupported("outer boundary of an unbounded surface"));
                    }
                } else {
                    wires.extend(self.boundary(e.pointer(4)?, &m)?);
                }
                for i in 0..n {
                    wires.extend(self.boundary(e.pointer(5 + i)?, &m)?);
                }
                (surf, wires)
            }
            143 => {
                let surf = surface(self.src, e.pointer(2)?, &m)?;
                let n = e.count(3, 1)?;
                let mut wires = Vec::with_capacity(n);
                for i in 0..n {
                    wires.extend(self.bounded_loop(e.pointer(4 + i)?, &m)?);
                }
                outer_first = false;
                (surf, wires)
            }
            108 => {
                let surf = super::surface::plane(e, &m)?;
                let wire = self.boundary(e.pointer(5)?, &m)?;
                (surf, wire.into_iter().collect())
            }
            _ => {
                let surf = surface(self.src, e.de, outer)?;
                if surf.boundary.is_empty() {
                    return Err(e.unsupported("unbounded surface without a boundary"));
                }
                let wire = loop_wire(self.store, &surf.boundary, self.tol.weld)?;
                (surf, wire.into_iter().collect())
            }
        };
        add_face(
            self.store,
            &surf,
            wires,
            Orient::Parameters { outer_first },
            self.tol,
        )
        .map_err(|error| e.error(error))
    }

    /// The model space curves of a type 141 boundary.
    fn bounded_loop(
        &mut self,
        pointer: usize,
        m: &Trsf,
    ) -> KernelResult<Option<occt_topo::WireId>> {
        let e = self.src.typed(pointer, 141)?;
        let m = self.src.placed(e, m)?;
        let n = e.count(4, 3)?;
        let mut pieces = Vec::new();
        let mut at = 5;
        for _ in 0..n {
            let mut part = self.src.curve(e.pointer(at)?, &m)?;
            if e.int(at + 1)? == 2 {
                part.reverse();
                part = part.iter().map(|g| g.reversed()).collect();
            }
            at += 3 + e.count(at + 2, 1)?;
            pieces.append(&mut part);
        }
        loop_wire(self.store, &pieces, self.tol.weld)
    }

    /// One independent curve as a wire, open or closed. Its pieces must be
    /// given head to tail.
    fn path(&mut self, e: &Entry, m: &Trsf) -> KernelResult<Option<WireId>> {
        let pieces = self.src.curve(e.de, m)?;
        let mut edges = Vec::with_capacity(pieces.len());
        let mut ends: Option<(VertexId, VertexId)> = None;
        for geo in &pieces {
            if geo.is_point(self.tol.weld)? {
                continue;
            }
            let (start, end) = (geo.start()?, geo.end()?);
            let from = match ends {
                Some((_, last)) => {
                    let gap = self.store.vertex(last)?.point.distance(start);
                    if gap > self.tol.weld {
                        return Err(e.error(bad(format!("curve has a gap of {gap:.3e} mm"))));
                    }
                    last
                }
                None => self.store.add_vertex(start, 1e-7),
            };
            let first = ends.map_or(from, |(first, _)| first);
            let to = if self.store.vertex(first)?.point.distance(end) <= self.tol.weld {
                first
            } else {
                self.store.add_vertex(end, 1e-7)
            };
            edges.push(Oriented::forward(add_edge(self.store, geo, from, to)?));
            ends = Some((first, to));
        }
        Ok(ends.map(|(first, last)| self.store.add_wire(Wire::new(edges, first == last))))
    }

    /// Loads independent entities under one placement; the faces among them are
    /// sewn together.
    fn group(&mut self, members: &[usize], placement: &Trsf, depth: u8) -> KernelResult<()> {
        let mut faces = Vec::new();
        for &pointer in members {
            self.instances += 1;
            if self.instances > MAX_INSTANCES {
                return Err(bad("subfigures expand beyond the supported size"));
            }
            let e = self.src.entry(pointer)?;
            match e.etype {
                186 => {
                    let mut loader = SolidLoader::new(self.src, self.store, self.tol);
                    let solid = loader.solid(e, placement)?;
                    self.shapes.solids.push(solid);
                }
                514 => {
                    let mut loader = SolidLoader::new(self.src, self.store, self.tol);
                    let shell = loader.shell(pointer, placement)?;
                    self.shapes.shells.push(shell);
                }
                308 => {}
                408 => self.instance(e, placement, depth)?,
                143 | 144 => faces.push(self.face(e, placement)?),
                108 if e.form != 0 => faces.push(self.face(e, placement)?),
                510 => {
                    let mut loader = SolidLoader::new(self.src, self.store, self.tol);
                    faces.push(loader.face(pointer, true, false, placement)?);
                }
                // A curve that cannot be built must not lose the surfaces.
                100 | 102 | 104 | 106 | 110 | 112 | 126 => match self.path(e, placement) {
                    Ok(Some(wire)) => self.shapes.wires.push(wire),
                    Ok(None) => self.shapes.skipped.push((e.etype, e.de)),
                    Err(error) => {
                        self.curve_error.get_or_insert(error);
                        self.shapes.skipped.push((e.etype, e.de));
                    }
                },
                // An unbounded plane on its own is construction geometry.
                108 | 190 => self.shapes.skipped.push((e.etype, e.de)),
                t if is_surface(t) => faces.push(self.face(e, placement)?),
                // Wireframe, annotation, structure and property entities.
                0
                | 116
                | 123..=125
                | 132
                | 141
                | 142
                | 202..=230
                | 302..=322
                | 402..=406
                | 410..=416
                | 502..=508 => {
                    self.shapes.skipped.push((e.etype, e.de));
                }
                _ => return Err(e.unsupported("not supported")),
            }
        }
        if faces.is_empty() {
            return Ok(());
        }
        let fixed = fix_shape(
            self.store,
            &faces,
            &FixOptions {
                tolerance: Tolerance {
                    confusion: self.tol.sew,
                    ..Tolerance::STANDARD
                },
                remove_sliver_faces: false,
                remove_duplicate_faces: false,
                ..FixOptions::default()
            },
        )?;
        for shell in fixed.shells {
            let outward = (shell.is_closed && !shell.is_nested)
                .then(|| oriented_outward(self.store, shell.shell).ok())
                .flatten();
            match (outward, shell.solid) {
                (Some(outer), _) => {
                    let solid = Solid::new(outer, Vec::new());
                    self.shapes.solids.push(self.store.add_solid(solid));
                }
                (None, Some(solid)) => self.shapes.solids.push(solid),
                (None, None) => self.shapes.shells.push(shell.shell),
            }
        }
        Ok(())
    }

    /// Type 408: a subfigure definition scaled and moved.
    fn instance(&mut self, e: &Entry, outer: &Trsf, depth: u8) -> KernelResult<()> {
        if depth >= MAX_DEPTH {
            return Err(e.error("cyclic or deeply nested subfigure"));
        }
        let offset = e.point(2)?;
        let scale = match e.real(5)? {
            0.0 => 1.0,
            s if s > 0.0 => s,
            _ => return Err(e.error("negative subfigure scale")),
        };
        let local = Trsf::translation(Vec3::new(offset.x, offset.y, offset.z))
            .compose(&Trsf::uniform_scale(scale));
        let m = self.src.placed(e, outer)?.compose(&local);
        let definition = self.src.typed(e.pointer(1)?, 308)?;
        let m = self.src.placed(definition, &m)?;
        let n = definition.count(3, 1)?;
        let members = (0..n)
            .map(|i| definition.pointer(4 + i))
            .collect::<KernelResult<Vec<_>>>()?;
        self.group(&members, &m, depth + 1)
    }
}

/// Reads every solid, surface and independent curve of an IGES file into
/// `store`, in millimetres. Surfaces are sewn into solids where they close
/// within tolerance. On an error the store may contain entities created before
/// it.
pub fn read_iges_shapes(input: &str, store: &mut BRepStore) -> KernelResult<IgesShapes> {
    let model = parse::parse(input)?;
    let owned = referenced(&model)?;
    let roots: Vec<usize> = model
        .entries
        .iter()
        .filter(|e| !owned.contains(&e.de))
        // Physically dependent entities are parts of some other entity. Open
        // CASCADE marks the face or shell it was asked to write that way too.
        .filter(|e| matches!(e.etype, 186 | 408 | 510 | 514) || !matches!(e.subordinate, 1 | 3))
        .map(|e| e.de)
        .collect();
    let resolution = model.resolution * model.unit_mm;
    let sew = (2.0 * resolution).clamp(1e-4, 0.05);
    let tol = Tolerances {
        weld: sew.max(1e-3),
        sew,
    };
    let src = Source::new(&model);
    let mut reader = Reader {
        src: &src,
        store,
        tol,
        shapes: IgesShapes {
            model_scale: model.scale,
            ..IgesShapes::default()
        },
        instances: 0,
        curve_error: None,
    };
    reader.group(&roots, &Trsf::uniform_scale(model.unit_mm), 0)?;
    let shapes = reader.shapes;
    if shapes.solids.is_empty() && shapes.shells.is_empty() && shapes.wires.is_empty() {
        return Err(reader
            .curve_error
            .unwrap_or_else(|| bad("file has no surfaces, solids or curves")));
    }
    Ok(shapes)
}
