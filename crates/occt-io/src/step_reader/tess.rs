//! AP242 tessellated geometry. It is returned as triangle meshes and never
//! becomes part of an exact model.

use std::collections::HashMap;

use occt_core::{KernelResult, TriangleMesh};
use occt_math::{Point3, Vec3};

use super::args::{Args, unsupported};
use super::{StepEntity, StepLoader, parse_f64, split_top_level_args};
use crate::step_units::invalid;

/// Largest number of triangles of one item.
const MAX_TRIANGLES: usize = 4_000_000;

/// The items of a parenthesised list.
fn list(raw: &str) -> KernelResult<Vec<&str>> {
    raw.trim()
        .strip_prefix('(')
        .and_then(|s| s.strip_suffix(')'))
        .map(split_top_level_args)
        .ok_or_else(|| invalid(format!("expected a list, got '{raw}'")))
}

fn triple(raw: &str, what: &str) -> KernelResult<[f64; 3]> {
    let items = list(raw)?;
    let [x, y, z] = items[..] else {
        return Err(invalid(format!("expected three values in {what}")));
    };
    Ok([
        parse_f64(x, what)?,
        parse_f64(y, what)?,
        parse_f64(z, what)?,
    ])
}

fn indices(raw: &str) -> KernelResult<Vec<usize>> {
    list(raw)?
        .into_iter()
        .map(|s| {
            s.parse()
                .map_err(|_| invalid(format!("invalid index '{s}'")))
        })
        .collect()
}

struct Builder<'a> {
    points: Vec<Point3>,
    normals: Vec<Vec3>,
    /// One based indices into `points`; empty means the identity.
    numbering: Vec<usize>,
    mesh: &'a mut TriangleMesh,
    /// Local point number to mesh vertex.
    used: HashMap<usize, u32>,
}

impl Builder<'_> {
    fn vertex(&mut self, number: usize) -> KernelResult<u32> {
        if let Some(&index) = self.used.get(&number) {
            return Ok(index);
        }
        let point = if self.numbering.is_empty() {
            number.checked_sub(1)
        } else {
            number
                .checked_sub(1)
                .and_then(|i| self.numbering.get(i))
                .and_then(|p| p.checked_sub(1))
        };
        let position = point
            .and_then(|i| self.points.get(i))
            .copied()
            .ok_or_else(|| invalid("tessellation index out of range"))?;
        let index = u32::try_from(self.mesh.positions.len())
            .map_err(|_| invalid("tessellation has too many vertices"))?;
        let normal = match self.normals.len() {
            1 => Some(self.normals[0]),
            _ => number
                .checked_sub(1)
                .and_then(|i| self.normals.get(i))
                .copied(),
        };
        self.mesh.positions.push(position);
        self.mesh.normals.push(normal.unwrap_or(Vec3::ZERO));
        self.used.insert(number, index);
        Ok(index)
    }

    fn triangle(&mut self, corners: [usize; 3]) -> KernelResult<()> {
        // Strips repeat points to turn around.
        if corners[0] == corners[1] || corners[1] == corners[2] || corners[0] == corners[2] {
            return Ok(());
        }
        if self.mesh.indices.len() >= MAX_TRIANGLES {
            return Err(invalid("tessellation has too many triangles"));
        }
        let triangle = [
            self.vertex(corners[0])?,
            self.vertex(corners[1])?,
            self.vertex(corners[2])?,
        ];
        self.mesh.indices.push(triangle);
        Ok(())
    }
}

impl StepLoader<'_> {
    fn coordinates(&self, id: u64) -> KernelResult<Vec<Point3>> {
        let e = self.entity(id)?;
        if e.entity_type != "COORDINATES_LIST" {
            return Err(unsupported("tessellation coordinates", e));
        }
        list(Args::of(e).raw(2)?)?
            .into_iter()
            .map(|row| {
                let p = triple(row, "COORDINATES_LIST")?;
                let mm = self.units.mm;
                Ok(Point3::new(p[0] * mm, p[1] * mm, p[2] * mm))
            })
            .collect()
    }

    /// Appends one face or surface set.
    fn triangles(&self, e: &StepEntity, mesh: &mut TriangleMesh) -> KernelResult<()> {
        let args = Args::of(e);
        let complex = e.entity_type.starts_with("COMPLEX_");
        let face = e.entity_type.ends_with("_FACE");
        // Faces carry a link to the exact geometry before their numbering.
        let at = if face { 5 } else { 4 };
        let points = self.coordinates(args.id_at(1)?)?;
        let mut normals = Vec::new();
        for row in list(args.raw(3)?)? {
            let n = triple(row, "tessellation normal")?;
            normals.push(Vec3::new(n[0], n[1], n[2]));
        }
        let mut builder = Builder {
            points,
            normals,
            numbering: indices(args.raw(at)?)?,
            mesh,
            used: HashMap::new(),
        };
        if !complex {
            for row in list(args.raw(at + 1)?)? {
                let [a, b, c] = indices(row)?[..] else {
                    return Err(invalid("a triangle needs three indices"));
                };
                builder.triangle([a, b, c])?;
            }
            return Ok(());
        }
        for strip in list(args.raw(at + 1)?)? {
            for (i, w) in indices(strip)?.windows(3).enumerate() {
                // Every other triangle of a strip is turned back.
                if i % 2 == 0 {
                    builder.triangle([w[0], w[1], w[2]])?;
                } else {
                    builder.triangle([w[1], w[0], w[2]])?;
                }
            }
        }
        for fan in list(args.raw(at + 2)?)? {
            let fan = indices(fan)?;
            for w in fan.windows(2).skip(1) {
                builder.triangle([fan[0], w[0], w[1]])?;
            }
        }
        Ok(())
    }

    /// The triangles of a tessellated item in millimetres.
    pub(super) fn tessellation(&self, id: u64) -> KernelResult<TriangleMesh> {
        let e = self.entity(id)?;
        let mut mesh = TriangleMesh {
            positions: Vec::new(),
            normals: Vec::new(),
            indices: Vec::new(),
        };
        match e.entity_type.as_str() {
            "TESSELLATED_SOLID" | "TESSELLATED_SHELL" | "TESSELLATED_GEOMETRIC_SET" => {
                for item in Args::of(e).ids(1)? {
                    let item = self.entity(item)?;
                    match item.entity_type.as_str() {
                        "TRIANGULATED_FACE"
                        | "COMPLEX_TRIANGULATED_FACE"
                        | "TRIANGULATED_SURFACE_SET"
                        | "COMPLEX_TRIANGULATED_SURFACE_SET" => {
                            self.triangles(item, &mut mesh)?;
                        }
                        // Polylines and markers have no area.
                        "TESSELLATED_CURVE_SET" | "TESSELLATED_POINT_SET" => {}
                        _ => return Err(unsupported("tessellated item", item)),
                    }
                }
            }
            _ => self.triangles(e, &mut mesh)?,
        }
        Ok(mesh)
    }
}
