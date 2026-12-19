//! Wavefront OBJ mesh reader & writer.

use std::fmt::Write as _;

use occt_core::{KernelError, KernelResult, TriangleMesh};
use occt_math::{Point3, Vec3};

/// Writes a `TriangleMesh` to Wavefront OBJ text.
pub fn write_obj(mesh: &TriangleMesh, object_name: &str) -> KernelResult<String> {
    let mut out = String::new();
    let name = if object_name.trim().is_empty() {
        "occt_rs_mesh"
    } else {
        object_name.trim()
    };
    let _ = writeln!(out, "o {name}");
    for p in &mesh.positions {
        let _ = writeln!(out, "v {:.8} {:.8} {:.8}", p.x, p.y, p.z);
    }
    let has_normals = mesh.normals.len() == mesh.positions.len();
    if has_normals {
        for n in &mesh.normals {
            let _ = writeln!(out, "vn {:.8} {:.8} {:.8}", n.x, n.y, n.z);
        }
    }
    for &[a, b, c] in &mesh.indices {
        let (ia, ib, ic) = (a + 1, b + 1, c + 1);
        if has_normals {
            let _ = writeln!(out, "f {ia}//{ia} {ib}//{ib} {ic}//{ic}");
        } else {
            let _ = writeln!(out, "f {ia} {ib} {ic}");
        }
    }
    Ok(out)
}

/// Parses Wavefront OBJ text (`v`, `vn`, `f i`, `f i//n`, `f i/t/n`, fan-triangulating polygons).
pub fn read_obj(input: &str) -> KernelResult<TriangleMesh> {
    let mut positions = Vec::new();
    let mut raw_normals = Vec::new();
    let mut indices = Vec::new();

    for raw_line in input.lines() {
        let line = raw_line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut parts = line.split_whitespace();
        let Some(tag) = parts.next() else {
            continue;
        };
        match tag {
            "v" => {
                let coords: Vec<f64> = parts.filter_map(|s| s.parse::<f64>().ok()).collect();
                if coords.len() < 3 || coords.iter().any(|v| !v.is_finite()) {
                    return Err(KernelError::IoFormatError {
                        format: "OBJ",
                        detail: format!("invalid vertex: '{line}'"),
                    });
                }
                positions.push(Point3::new(coords[0], coords[1], coords[2]));
            }
            "vn" => {
                let coords: Vec<f64> = parts.filter_map(|s| s.parse::<f64>().ok()).collect();
                if coords.len() >= 3 {
                    raw_normals.push(Vec3::new(coords[0], coords[1], coords[2]));
                }
            }
            "f" => {
                let mut face_idx = Vec::new();
                for token in parts {
                    let v_str = token.split('/').next().unwrap_or("");
                    let idx_i: isize = v_str.parse().map_err(|_| KernelError::IoFormatError {
                        format: "OBJ",
                        detail: format!("invalid face vertex index '{token}'"),
                    })?;
                    let resolved = if idx_i > 0 {
                        (idx_i - 1) as usize
                    } else if idx_i < 0 {
                        positions
                            .len()
                            .checked_sub(idx_i.unsigned_abs())
                            .ok_or_else(|| KernelError::IoFormatError {
                                format: "OBJ",
                                detail: format!("negative index out of bounds: {idx_i}"),
                            })?
                    } else {
                        return Err(KernelError::IoFormatError {
                            format: "OBJ",
                            detail: "OBJ indices are 1-based; got 0".to_owned(),
                        });
                    };
                    if resolved >= positions.len() {
                        return Err(KernelError::IoFormatError {
                            format: "OBJ",
                            detail: format!("vertex index {resolved} out of bounds"),
                        });
                    }
                    face_idx.push(resolved as u32);
                }
                if face_idx.len() >= 3 {
                    for k in 1..(face_idx.len() - 1) {
                        indices.push([face_idx[0], face_idx[k], face_idx[k + 1]]);
                    }
                }
            }
            _ => {}
        }
    }

    let normals = if raw_normals.len() == positions.len() {
        raw_normals
    } else {
        vec![Vec3::Z; positions.len()]
    };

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
    fn obj_round_trip_and_quad_fan() {
        let input = "v 0 0 0\nv 1 0 0\nv 1 1 0\nv 0 1 0\nf 1 2 3 4\n";
        let mesh = read_obj(input).expect("read quad");
        assert_eq!(mesh.triangle_count(), 2);
        let text = write_obj(&mesh, "quad").expect("write");
        let reparsed = read_obj(&text).expect("reparse");
        assert_eq!(reparsed.triangle_count(), 2);
    }
}
