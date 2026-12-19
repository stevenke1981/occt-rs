//! Pure-Rust Stanford PLY (ASCII & binary little-endian) mesh writer & reader.

use std::fmt::Write as _;

use occt_core::{KernelError, KernelResult, TriangleMesh};
use occt_math::{Point3, Vec3};

/// Writes a triangle mesh in ASCII PLY format.
pub fn write_ply_ascii(mesh: &TriangleMesh) -> KernelResult<String> {
    validate_ply_mesh(mesh)?;
    let mut out = String::with_capacity(mesh.positions.len() * 32 + mesh.indices.len() * 20);
    let _ = writeln!(&mut out, "ply");
    let _ = writeln!(&mut out, "format ascii 1.0");
    let _ = writeln!(&mut out, "comment exported by occt-rs");
    let _ = writeln!(&mut out, "element vertex {}", mesh.positions.len());
    let _ = writeln!(&mut out, "property float x");
    let _ = writeln!(&mut out, "property float y");
    let _ = writeln!(&mut out, "property float z");
    let _ = writeln!(&mut out, "element face {}", mesh.indices.len());
    let _ = writeln!(&mut out, "property list uchar int vertex_indices");
    let _ = writeln!(&mut out, "end_header");
    for p in &mesh.positions {
        let _ = writeln!(&mut out, "{:.8} {:.8} {:.8}", p.x, p.y, p.z);
    }
    for &[a, b, c] in &mesh.indices {
        let _ = writeln!(&mut out, "3 {a} {b} {c}");
    }
    Ok(out)
}

/// Writes a triangle mesh in binary little-endian PLY format.
pub fn write_ply_binary(mesh: &TriangleMesh) -> KernelResult<Vec<u8>> {
    validate_ply_mesh(mesh)?;
    let mut header = String::new();
    let _ = writeln!(&mut header, "ply");
    let _ = writeln!(&mut header, "format binary_little_endian 1.0");
    let _ = writeln!(&mut header, "comment exported by occt-rs");
    let _ = writeln!(&mut header, "element vertex {}", mesh.positions.len());
    let _ = writeln!(&mut header, "property float x");
    let _ = writeln!(&mut header, "property float y");
    let _ = writeln!(&mut header, "property float z");
    let _ = writeln!(&mut header, "element face {}", mesh.indices.len());
    let _ = writeln!(&mut header, "property list uchar int vertex_indices");
    let _ = writeln!(&mut header, "end_header");

    let mut bytes =
        Vec::with_capacity(header.len() + mesh.positions.len() * 12 + mesh.indices.len() * 13);
    bytes.extend_from_slice(header.as_bytes());
    for p in &mesh.positions {
        bytes.extend_from_slice(&(p.x as f32).to_le_bytes());
        bytes.extend_from_slice(&(p.y as f32).to_le_bytes());
        bytes.extend_from_slice(&(p.z as f32).to_le_bytes());
    }
    for &[a, b, c] in &mesh.indices {
        bytes.push(3u8);
        bytes.extend_from_slice(&(a as i32).to_le_bytes());
        bytes.extend_from_slice(&(b as i32).to_le_bytes());
        bytes.extend_from_slice(&(c as i32).to_le_bytes());
    }
    Ok(bytes)
}

/// Reads an ASCII or binary little-endian PLY triangle mesh.
pub fn read_ply(bytes: &[u8]) -> KernelResult<TriangleMesh> {
    let marker = b"end_header";
    let hdr_pos = bytes
        .windows(marker.len())
        .position(|w| w == marker)
        .ok_or_else(|| ply_err("missing end_header"))?;
    let after_marker = hdr_pos + marker.len();
    let body_start =
        if bytes.get(after_marker) == Some(&b'\r') && bytes.get(after_marker + 1) == Some(&b'\n') {
            after_marker + 2
        } else if bytes.get(after_marker) == Some(&b'\n') {
            after_marker + 1
        } else {
            return Err(ply_err("missing newline after end_header"));
        };

    let header =
        std::str::from_utf8(&bytes[..hdr_pos]).map_err(|_| ply_err("invalid UTF-8 header"))?;
    let (is_binary, n_verts, n_faces) = parse_ply_header(header)?;
    let body = &bytes[body_start..];
    if is_binary {
        read_ply_binary_body(body, n_verts, n_faces)
    } else {
        let text = std::str::from_utf8(body).map_err(|_| ply_err("invalid UTF-8 ASCII body"))?;
        read_ply_ascii_body(text, n_verts, n_faces)
    }
}

fn validate_ply_mesh(mesh: &TriangleMesh) -> KernelResult<()> {
    for p in &mesh.positions {
        if !p.is_finite() {
            return Err(ply_err("mesh contains non-finite vertex position"));
        }
    }
    let n = mesh.positions.len();
    for &[a, b, c] in &mesh.indices {
        if a as usize >= n || b as usize >= n || c as usize >= n {
            return Err(ply_err("triangle index out of bounds"));
        }
    }
    Ok(())
}

fn parse_ply_header(header: &str) -> KernelResult<(bool, usize, usize)> {
    let mut is_binary = false;
    let mut saw_ply = false;
    let mut n_verts = 0usize;
    let mut n_faces = 0usize;
    for raw in header.lines() {
        let line = raw.trim();
        let parts: Vec<&str> = line.split_whitespace().collect();
        match parts.as_slice() {
            ["ply"] => saw_ply = true,
            ["format", "ascii", _] => is_binary = false,
            ["format", "binary_little_endian", _] => is_binary = true,
            ["format", other, _] => return Err(ply_err(format!("unsupported format '{other}'"))),
            ["element", "vertex", c] => {
                n_verts = c.parse().map_err(|_| ply_err("invalid vertex count"))?;
            }
            ["element", "face", c] => {
                n_faces = c.parse().map_err(|_| ply_err("invalid face count"))?;
            }
            _ => {}
        }
    }
    if !saw_ply {
        return Err(ply_err("missing 'ply' magic"));
    }
    Ok((is_binary, n_verts, n_faces))
}

fn read_ply_ascii_body(text: &str, n_verts: usize, n_faces: usize) -> KernelResult<TriangleMesh> {
    let mut lines = text.lines().filter(|l| !l.trim().is_empty());
    let mut positions = Vec::with_capacity(n_verts);
    for _ in 0..n_verts {
        let line = lines
            .next()
            .ok_or_else(|| ply_err("truncated vertex list"))?;
        let vals: Vec<&str> = line.split_whitespace().collect();
        if vals.len() < 3 {
            return Err(ply_err("vertex line has < 3 coordinates"));
        }
        let x = vals[0]
            .parse::<f64>()
            .map_err(|_| ply_err("bad vertex x"))?;
        let y = vals[1]
            .parse::<f64>()
            .map_err(|_| ply_err("bad vertex y"))?;
        let z = vals[2]
            .parse::<f64>()
            .map_err(|_| ply_err("bad vertex z"))?;
        positions.push(Point3::new(x, y, z));
    }
    let mut indices = Vec::with_capacity(n_faces);
    for _ in 0..n_faces {
        let line = lines.next().ok_or_else(|| ply_err("truncated face list"))?;
        let vals: Vec<&str> = line.split_whitespace().collect();
        let cnt: usize = vals
            .first()
            .ok_or_else(|| ply_err("empty face line"))?
            .parse()
            .map_err(|_| ply_err("bad face vertex count"))?;
        if cnt < 3 || vals.len() < cnt + 1 {
            return Err(ply_err("invalid polygon face entry"));
        }
        let mut poly = Vec::with_capacity(cnt);
        for tok in &vals[1..=cnt] {
            let idx: u32 = tok.parse().map_err(|_| ply_err("bad face index"))?;
            if idx as usize >= n_verts {
                return Err(ply_err("face index out of bounds"));
            }
            poly.push(idx);
        }
        for i in 1..(poly.len() - 1) {
            indices.push([poly[0], poly[i], poly[i + 1]]);
        }
    }
    Ok(finalize_mesh(positions, indices))
}

fn read_ply_binary_body(body: &[u8], n_verts: usize, n_faces: usize) -> KernelResult<TriangleMesh> {
    let mut cur = 0usize;
    let mut positions = Vec::with_capacity(n_verts);
    for _ in 0..n_verts {
        let x = read_f32_le(body, &mut cur)?;
        let y = read_f32_le(body, &mut cur)?;
        let z = read_f32_le(body, &mut cur)?;
        positions.push(Point3::new(f64::from(x), f64::from(y), f64::from(z)));
    }
    let mut indices = Vec::with_capacity(n_faces);
    for _ in 0..n_faces {
        let cnt = *body
            .get(cur)
            .ok_or_else(|| ply_err("truncated face count"))? as usize;
        cur += 1;
        if cnt < 3 {
            return Err(ply_err("face vertex count < 3"));
        }
        let mut poly = Vec::with_capacity(cnt);
        for _ in 0..cnt {
            let raw = read_i32_le(body, &mut cur)?;
            if raw < 0 || raw as usize >= n_verts {
                return Err(ply_err("face index out of bounds"));
            }
            poly.push(raw as u32);
        }
        for i in 1..(poly.len() - 1) {
            indices.push([poly[0], poly[i], poly[i + 1]]);
        }
    }
    Ok(finalize_mesh(positions, indices))
}

fn read_f32_le(bytes: &[u8], cur: &mut usize) -> KernelResult<f32> {
    let end = *cur + 4;
    let slice = bytes
        .get(*cur..end)
        .ok_or_else(|| ply_err("unexpected EOF reading float"))?;
    *cur = end;
    let arr: [u8; 4] = slice.try_into().map_err(|_| ply_err("float slice error"))?;
    Ok(f32::from_le_bytes(arr))
}

fn read_i32_le(bytes: &[u8], cur: &mut usize) -> KernelResult<i32> {
    let end = *cur + 4;
    let slice = bytes
        .get(*cur..end)
        .ok_or_else(|| ply_err("unexpected EOF reading int"))?;
    *cur = end;
    let arr: [u8; 4] = slice.try_into().map_err(|_| ply_err("int slice error"))?;
    Ok(i32::from_le_bytes(arr))
}

fn finalize_mesh(positions: Vec<Point3>, indices: Vec<[u32; 3]>) -> TriangleMesh {
    let normals = vec![Vec3::Z; positions.len()];
    TriangleMesh {
        positions,
        normals,
        indices,
    }
}

fn ply_err(detail: impl Into<String>) -> KernelError {
    KernelError::IoFormatError {
        format: "PLY",
        detail: detail.into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ply_ascii_and_binary_round_trip() {
        let mesh = TriangleMesh {
            positions: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(2.0, 0.0, 0.0),
                Point3::new(0.0, 3.0, 0.0),
                Point3::new(0.0, 0.0, 4.0),
            ],
            normals: vec![Vec3::Z; 4],
            indices: vec![[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]],
        };
        let asc = write_ply_ascii(&mesh).expect("asc");
        let m_asc = read_ply(asc.as_bytes()).expect("read asc");
        assert_eq!(m_asc.vertex_count(), 4);
        assert_eq!(m_asc.triangle_count(), 4);
        assert!((m_asc.signed_volume() - 4.0).abs() < 1e-5);

        let bin = write_ply_binary(&mesh).expect("bin");
        let m_bin = read_ply(&bin).expect("read bin");
        assert_eq!(m_bin.vertex_count(), 4);
        assert_eq!(m_bin.triangle_count(), 4);
        assert!((m_bin.signed_volume() - 4.0).abs() < 1e-5);
    }
}
