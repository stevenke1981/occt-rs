//! Pure-Rust, zero-dependency glTF 2.0 embedded-JSON writer (with RFC 4648 Base64 binary buffers).

use std::fmt::Write as _;

use occt_core::{KernelError, KernelResult, TriangleMesh};

const B64_TABLE: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";

/// Exports a single `TriangleMesh` as a self-contained glTF 2.0 JSON document with embedded buffer.
pub fn write_gltf(
    mesh: &TriangleMesh,
    name: &str,
    color: Option<[f32; 3]>,
) -> KernelResult<String> {
    write_gltf_assembly(&[(name, mesh, color)])
}

/// Exports multiple named, optionally colored meshes as a single glTF 2.0 scene.
pub fn write_gltf_assembly(
    parts: &[(&str, &TriangleMesh, Option<[f32; 3]>)],
) -> KernelResult<String> {
    if parts.is_empty() {
        return Err(KernelError::InvalidParameter {
            context: "write_gltf_assembly",
            detail: "parts must be non-empty".to_owned(),
        });
    }
    let mut bin: Vec<u8> = Vec::new();
    let mut buffer_views = Vec::with_capacity(parts.len() * 3);
    let mut accessors = Vec::with_capacity(parts.len() * 3);
    let mut meshes_json = Vec::with_capacity(parts.len());
    let mut materials_json = Vec::with_capacity(parts.len());
    let mut nodes_json = Vec::with_capacity(parts.len());
    let mut root_indices = Vec::with_capacity(parts.len());

    for (idx, &(name, mesh, color)) in parts.iter().enumerate() {
        if mesh.positions.is_empty() || mesh.indices.is_empty() {
            return Err(KernelError::InvalidParameter {
                context: "write_gltf_assembly",
                detail: format!("part '{name}' has empty mesh"),
            });
        }
        let n_verts = mesh.positions.len();
        let has_valid_normals = mesh.normals.len() == n_verts;
        let (mut min_p, mut max_p) = ([f32::INFINITY; 3], [f32::NEG_INFINITY; 3]);

        // 1. Positions buffer view & accessor
        let pos_off = bin.len();
        for p in &mesh.positions {
            if !p.is_finite() {
                return Err(KernelError::IoFormatError {
                    format: "GLTF",
                    detail: "non-finite vertex position".to_owned(),
                });
            }
            let xyz = [p.x as f32, p.y as f32, p.z as f32];
            for k in 0..3 {
                min_p[k] = min_p[k].min(xyz[k]);
                max_p[k] = max_p[k].max(xyz[k]);
                bin.extend_from_slice(&xyz[k].to_le_bytes());
            }
        }
        let pos_len = bin.len() - pos_off;
        let bv_pos = buffer_views.len();
        buffer_views.push(format!(
            r#"{{"buffer":0,"byteOffset":{pos_off},"byteLength":{pos_len},"target":34962}}"#
        ));
        let acc_pos = accessors.len();
        accessors.push(format!(
            r#"{{"bufferView":{bv_pos},"componentType":5126,"count":{n_verts},"type":"VEC3","min":[{:.6},{:.6},{:.6}],"max":[{:.6},{:.6},{:.6}]}}"#,
            min_p[0], min_p[1], min_p[2], max_p[0], max_p[1], max_p[2]
        ));

        // 2. Normals buffer view & accessor
        let nrm_off = bin.len();
        for i in 0..n_verts {
            let nv = if has_valid_normals {
                if let Some(n) = mesh.normals.get(i).filter(|n| n.is_finite()) {
                    let l = n.norm();
                    if l > 1e-12 {
                        [(n.x / l) as f32, (n.y / l) as f32, (n.z / l) as f32]
                    } else {
                        [0.0, 0.0, 1.0]
                    }
                } else {
                    [0.0, 0.0, 1.0]
                }
            } else {
                [0.0, 0.0, 1.0]
            };
            for c in nv {
                bin.extend_from_slice(&c.to_le_bytes());
            }
        }
        let nrm_len = bin.len() - nrm_off;
        let bv_nrm = buffer_views.len();
        buffer_views.push(format!(
            r#"{{"buffer":0,"byteOffset":{nrm_off},"byteLength":{nrm_len},"target":34962}}"#
        ));
        let acc_nrm = accessors.len();
        accessors.push(format!(
            r#"{{"bufferView":{bv_nrm},"componentType":5126,"count":{n_verts},"type":"VEC3"}}"#
        ));

        // 3. Indices buffer view & accessor (u32)
        let idx_off = bin.len();
        let n_indices = mesh.indices.len() * 3;
        for &[a, b, c] in &mesh.indices {
            if a as usize >= n_verts || b as usize >= n_verts || c as usize >= n_verts {
                return Err(KernelError::IoFormatError {
                    format: "GLTF",
                    detail: "triangle index out of bounds".to_owned(),
                });
            }
            for vi in [a, b, c] {
                bin.extend_from_slice(&vi.to_le_bytes());
            }
        }
        let idx_len = bin.len() - idx_off;
        let bv_idx = buffer_views.len();
        buffer_views.push(format!(
            r#"{{"buffer":0,"byteOffset":{idx_off},"byteLength":{idx_len},"target":34963}}"#
        ));
        let acc_idx = accessors.len();
        accessors.push(format!(
            r#"{{"bufferView":{bv_idx},"componentType":5125,"count":{n_indices},"type":"SCALAR"}}"#
        ));

        let rgb = color.unwrap_or([0.72, 0.78, 0.86]);
        let escaped = escape_json(name);
        materials_json.push(format!(
            r#"{{"name":"{escaped}_mat","pbrMetallicRoughness":{{"baseColorFactor":[{:.4},{:.4},{:.4},1.0],"metallicFactor":0.25,"roughnessFactor":0.55}}}}"#,
            rgb[0], rgb[1], rgb[2]
        ));
        meshes_json.push(format!(
            r#"{{"name":"{escaped}","primitives":[{{"attributes":{{"POSITION":{acc_pos},"NORMAL":{acc_nrm}}},"indices":{acc_idx},"material":{idx}}}]}}"#
        ));
        nodes_json.push(format!(r#"{{"name":"{escaped}","mesh":{idx}}}"#));
        root_indices.push(idx.to_string());
    }

    let b64 = base64_encode(&bin);
    let mut out = String::with_capacity(b64.len() + 1024);
    let _ = write!(
        &mut out,
        r#"{{"asset":{{"version":"2.0","generator":"occt-rs"}},"scene":0,"scenes":[{{"nodes":[{}]}}],"nodes":[{}],"meshes":[{}],"materials":[{}],"accessors":[{}],"bufferViews":[{}],"buffers":[{{"byteLength":{},"uri":"data:application/octet-stream;base64,{b64}"}}]}}"#,
        root_indices.join(","),
        nodes_json.join(","),
        meshes_json.join(","),
        materials_json.join(","),
        accessors.join(","),
        buffer_views.join(","),
        bin.len()
    );
    Ok(out)
}

fn escape_json(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '"' => out.push_str(r#"\""#),
            '\\' => out.push_str(r"\\"),
            '\n' => out.push_str(r"\n"),
            '\r' => out.push_str(r"\r"),
            '\t' => out.push_str(r"\t"),
            c => out.push(c),
        }
    }
    out
}

fn base64_encode(data: &[u8]) -> String {
    let mut out = String::with_capacity(data.len().div_ceil(3) * 4);
    for chunk in data.chunks(3) {
        let b0 = u32::from(chunk[0]);
        let b1 = if chunk.len() > 1 {
            u32::from(chunk[1])
        } else {
            0
        };
        let b2 = if chunk.len() > 2 {
            u32::from(chunk[2])
        } else {
            0
        };
        let n = (b0 << 16) | (b1 << 8) | b2;
        out.push(B64_TABLE[((n >> 18) & 63) as usize] as char);
        out.push(B64_TABLE[((n >> 12) & 63) as usize] as char);
        out.push(if chunk.len() > 1 {
            B64_TABLE[((n >> 6) & 63) as usize] as char
        } else {
            '='
        });
        out.push(if chunk.len() > 2 {
            B64_TABLE[(n & 63) as usize] as char
        } else {
            '='
        });
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use occt_math::{Point3, Vec3};

    #[test]
    fn gltf_embeds_valid_base64_and_header() {
        assert_eq!(base64_encode(b"Man"), "TWFu");
        assert_eq!(base64_encode(b"Ma"), "TWE=");
        assert_eq!(base64_encode(b"M"), "TQ==");
        let mesh = TriangleMesh {
            positions: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
            ],
            normals: vec![Vec3::Z; 3],
            indices: vec![[0, 1, 2]],
        };
        let json = write_gltf(&mesh, "tri", Some([1.0, 0.0, 0.0])).expect("gltf");
        assert!(json.contains(r#""version":"2.0""#));
        assert!(json.contains("data:application/octet-stream;base64,"));
        assert!(json.contains(r#""baseColorFactor":[1.0000,0.0000,0.0000,1.0]"#));
        assert!(json.contains(r#""byteLength":84"#)); // 3*12 + 3*12 + 3*4 = 84
    }
}
