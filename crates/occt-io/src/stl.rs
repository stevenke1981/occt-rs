//! ASCII and Binary STL reader/writer (`StlAPI_Reader` / `StlAPI_Writer`).

use std::fmt::Write as _;

use occt_core::{KernelError, KernelResult, TriangleMesh};
use occt_math::{Dir3, Point3, Vec3};

fn triangle_normal(p0: Point3, p1: Point3, p2: Point3) -> Vec3 {
    Dir3::try_from_vec((p1 - p0).cross(p2 - p0))
        .map(Dir3::as_vec)
        .unwrap_or(Vec3::Z)
}

/// Writes a `TriangleMesh` as ASCII STL.
pub fn write_stl_ascii(mesh: &TriangleMesh, solid_name: &str) -> KernelResult<String> {
    let mut out = String::new();
    let name = if solid_name.trim().is_empty() {
        "occt_rs_solid"
    } else {
        solid_name.trim()
    };
    let _ = writeln!(out, "solid {name}");
    for &[i0, i1, i2] in &mesh.indices {
        let (Some(&p0), Some(&p1), Some(&p2)) = (
            mesh.positions.get(i0 as usize),
            mesh.positions.get(i1 as usize),
            mesh.positions.get(i2 as usize),
        ) else {
            return Err(KernelError::IoFormatError {
                format: "STL-ASCII",
                detail: "triangle index out of bounds".to_owned(),
            });
        };
        let n = triangle_normal(p0, p1, p2);
        let _ = writeln!(out, "  facet normal {:.6e} {:.6e} {:.6e}", n.x, n.y, n.z);
        let _ = writeln!(out, "    outer loop");
        let _ = writeln!(out, "      vertex {:.6e} {:.6e} {:.6e}", p0.x, p0.y, p0.z);
        let _ = writeln!(out, "      vertex {:.6e} {:.6e} {:.6e}", p1.x, p1.y, p1.z);
        let _ = writeln!(out, "      vertex {:.6e} {:.6e} {:.6e}", p2.x, p2.y, p2.z);
        let _ = writeln!(out, "    endloop");
        let _ = writeln!(out, "  endfacet");
    }
    let _ = writeln!(out, "endsolid {name}");
    Ok(out)
}

/// Parses an ASCII STL document into a `TriangleMesh`.
pub fn read_stl_ascii(input: &str) -> KernelResult<TriangleMesh> {
    let mut positions = Vec::new();
    let mut normals = Vec::new();
    let mut indices = Vec::new();
    let mut current_normal = Vec3::Z;
    let mut facet_verts: Vec<Point3> = Vec::with_capacity(3);

    for raw_line in input.lines() {
        let line = raw_line.trim();
        if let Some(rest) = line.strip_prefix("facet normal") {
            let nums: Vec<f64> = rest
                .split_whitespace()
                .filter_map(|s| s.parse::<f64>().ok())
                .collect();
            if nums.len() == 3 {
                current_normal = Vec3::new(nums[0], nums[1], nums[2]);
            }
            facet_verts.clear();
        } else if let Some(rest) = line.strip_prefix("vertex") {
            let nums: Vec<f64> = rest
                .split_whitespace()
                .filter_map(|s| s.parse::<f64>().ok())
                .collect();
            if nums.len() != 3 || nums.iter().any(|v| !v.is_finite()) {
                return Err(KernelError::IoFormatError {
                    format: "STL-ASCII",
                    detail: format!("malformed vertex line: '{line}'"),
                });
            }
            facet_verts.push(Point3::new(nums[0], nums[1], nums[2]));
        } else if line.starts_with("endfacet") {
            if facet_verts.len() != 3 {
                return Err(KernelError::IoFormatError {
                    format: "STL-ASCII",
                    detail: format!("facet had {} vertices, expected 3", facet_verts.len()),
                });
            }
            let base = u32::try_from(positions.len()).map_err(|_| KernelError::IoFormatError {
                format: "STL-ASCII",
                detail: "vertex count exceeds u32::MAX".to_owned(),
            })?;
            for &p in &facet_verts {
                positions.push(p);
                normals.push(current_normal);
            }
            indices.push([base, base + 1, base + 2]);
            facet_verts.clear();
        }
    }

    Ok(TriangleMesh {
        positions,
        normals,
        indices,
    })
}

/// Writes a `TriangleMesh` as little-endian Binary STL (80-byte header + u32 count + 50B/tri).
pub fn write_stl_binary(mesh: &TriangleMesh, header_text: &str) -> KernelResult<Vec<u8>> {
    let tri_count = u32::try_from(mesh.indices.len()).map_err(|_| KernelError::IoFormatError {
        format: "STL-Binary",
        detail: "triangle count exceeds u32::MAX".to_owned(),
    })?;
    let mut bytes = Vec::with_capacity(84 + mesh.indices.len() * 50);
    let mut header = [0u8; 80];
    let src = header_text.as_bytes();
    let copy_len = src.len().min(80);
    header[..copy_len].copy_from_slice(&src[..copy_len]);
    bytes.extend_from_slice(&header);
    bytes.extend_from_slice(&tri_count.to_le_bytes());

    for &[i0, i1, i2] in &mesh.indices {
        let (Some(&p0), Some(&p1), Some(&p2)) = (
            mesh.positions.get(i0 as usize),
            mesh.positions.get(i1 as usize),
            mesh.positions.get(i2 as usize),
        ) else {
            return Err(KernelError::IoFormatError {
                format: "STL-Binary",
                detail: "triangle index out of bounds".to_owned(),
            });
        };
        let n = triangle_normal(p0, p1, p2);
        for val in [
            n.x, n.y, n.z, p0.x, p0.y, p0.z, p1.x, p1.y, p1.z, p2.x, p2.y, p2.z,
        ] {
            bytes.extend_from_slice(&(val as f32).to_le_bytes());
        }
        bytes.extend_from_slice(&0u16.to_le_bytes());
    }
    Ok(bytes)
}

/// Parses little-endian Binary STL bytes with strict bounds checking.
pub fn read_stl_binary(bytes: &[u8]) -> KernelResult<TriangleMesh> {
    if bytes.len() < 84 {
        return Err(KernelError::IoFormatError {
            format: "STL-Binary",
            detail: format!("truncated binary STL: {} bytes < 84", bytes.len()),
        });
    }
    let count = u32::from_le_bytes([bytes[80], bytes[81], bytes[82], bytes[83]]) as usize;
    let expected = 84usize
        .checked_add(
            count
                .checked_mul(50)
                .ok_or_else(|| KernelError::IoFormatError {
                    format: "STL-Binary",
                    detail: "triangle count overflow".to_owned(),
                })?,
        )
        .ok_or_else(|| KernelError::IoFormatError {
            format: "STL-Binary",
            detail: "byte length overflow".to_owned(),
        })?;
    if bytes.len() != expected {
        return Err(KernelError::IoFormatError {
            format: "STL-Binary",
            detail: format!(
                "length mismatch: got {} bytes, expected {expected}",
                bytes.len()
            ),
        });
    }

    let read_f32 = |offset: usize| -> f64 {
        f32::from_le_bytes([
            bytes[offset],
            bytes[offset + 1],
            bytes[offset + 2],
            bytes[offset + 3],
        ]) as f64
    };

    let mut positions = Vec::with_capacity(count * 3);
    let mut normals = Vec::with_capacity(count * 3);
    let mut indices = Vec::with_capacity(count);

    for t in 0..count {
        let base_off = 84 + t * 50;
        let n = Vec3::new(
            read_f32(base_off),
            read_f32(base_off + 4),
            read_f32(base_off + 8),
        );
        let p0 = Point3::new(
            read_f32(base_off + 12),
            read_f32(base_off + 16),
            read_f32(base_off + 20),
        );
        let p1 = Point3::new(
            read_f32(base_off + 24),
            read_f32(base_off + 28),
            read_f32(base_off + 32),
        );
        let p2 = Point3::new(
            read_f32(base_off + 36),
            read_f32(base_off + 40),
            read_f32(base_off + 44),
        );
        let vbase = (t * 3) as u32;
        positions.extend_from_slice(&[p0, p1, p2]);
        normals.extend_from_slice(&[n, n, n]);
        indices.push([vbase, vbase + 1, vbase + 2]);
    }

    Ok(TriangleMesh {
        positions,
        normals,
        indices,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stl_ascii_and_binary_round_trip() {
        let mesh = TriangleMesh {
            positions: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
            ],
            normals: vec![Vec3::Z; 3],
            indices: vec![[0, 1, 2]],
        };
        let ascii = write_stl_ascii(&mesh, "tri").expect("ascii");
        let parsed_a = read_stl_ascii(&ascii).expect("parse ascii");
        assert_eq!(parsed_a.triangle_count(), 1);

        let bin = write_stl_binary(&mesh, "occt-rs").expect("bin");
        assert_eq!(bin.len(), 84 + 50);
        let parsed_b = read_stl_binary(&bin).expect("parse bin");
        assert_eq!(parsed_b.triangle_count(), 1);
        assert!(read_stl_binary(&bin[..50]).is_err());
    }
}
