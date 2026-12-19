//! Minimal 3MF Core model in an uncompressed OPC/ZIP32 package.
use occt_core::{KernelError, KernelResult, TriangleMesh};
use std::collections::HashSet;
use std::fmt::Write as _;

const TYPES: &str = r#"<?xml version="1.0" encoding="UTF-8"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
<Default Extension="model" ContentType="application/vnd.ms-package.3dmanufacturing-3dmodel+xml"/>
</Types>"#;
const RELS: &str = r#"<?xml version="1.0" encoding="UTF-8"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
<Relationship Target="/3D/3dmodel.model" Id="rel0" Type="http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel"/>
</Relationships>"#;

fn invalid(detail: &str) -> KernelError {
    KernelError::IoFormatError {
        format: "3MF",
        detail: detail.to_owned(),
    }
}

/// Writes one model object in millimetres. Supply a closed, outward-oriented,
/// indexed mesh with shared vertex IDs (weld tessellation seams first).
/// Checks edge pairing and degeneracy, but does not detect self-intersections.
pub fn write_3mf(mesh: &TriangleMesh) -> KernelResult<Vec<u8>> {
    if mesh.indices.is_empty() || mesh.positions.iter().any(|p| !p.is_finite()) {
        return Err(invalid("expected a nonempty mesh with finite coordinates"));
    }
    let mut model = String::from(
        r#"<?xml version="1.0" encoding="UTF-8"?>
<model unit="millimeter" xml:lang="en-US" xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02">
<resources><object id="1" type="model"><mesh><vertices>
"#,
    );
    for p in &mesh.positions {
        let _ = writeln!(model, r#"<vertex x="{}" y="{}" z="{}"/>"#, p.x, p.y, p.z);
    }
    model.push_str("</vertices><triangles>\n");
    let mut edges = HashSet::new();
    for &[a, b, c] in &mesh.indices {
        let [Some(pa), Some(pb), Some(pc)] = [a, b, c].map(|i| mesh.positions.get(i as usize))
        else {
            return Err(invalid("triangle vertex index out of bounds"));
        };
        let area2 = (*pb - *pa).cross(*pc - *pa).norm_squared();
        if !area2.is_finite() || area2 == 0.0 {
            return Err(invalid("degenerate triangle"));
        }
        for edge in [(a, b), (b, c), (c, a)] {
            if !edges.insert(edge) {
                return Err(invalid(
                    "non-manifold edge or inconsistent triangle winding",
                ));
            }
        }
        let _ = writeln!(model, r#"<triangle v1="{a}" v2="{b}" v3="{c}"/>"#);
    }
    if edges.iter().any(|&(a, b)| !edges.contains(&(b, a))) {
        return Err(invalid("open mesh or unwelded edges"));
    }
    model.push_str(
        r#"</triangles></mesh></object></resources><build><item objectid="1"/></build></model>"#,
    );
    package([
        ("[Content_Types].xml", TYPES),
        ("_rels/.rels", RELS),
        ("3D/3dmodel.model", &model),
    ])
}

fn crc32(bytes: &[u8]) -> u32 {
    let mut crc = u32::MAX;
    for &byte in bytes {
        crc ^= u32::from(byte);
        for _ in 0..8 {
            crc = (crc >> 1) ^ (0xedb8_8320 & 0u32.wrapping_sub(crc & 1));
        }
    }
    !crc
}

fn size(n: usize) -> KernelResult<u32> {
    u32::try_from(n)
        .ok()
        .filter(|&n| n != u32::MAX)
        .ok_or_else(|| invalid("package exceeds ZIP32 size limit"))
}

// All three package paths are fixed ASCII strings. Store entries without
// compression or data descriptors, using the DOS epoch (1980-01-01).
fn package(parts: [(&str, &str); 3]) -> KernelResult<Vec<u8>> {
    let mut out = Vec::new();
    let mut directory = Vec::new();
    for (path, body) in parts {
        let offset = size(out.len())?;
        let len = size(body.len())?;
        out.extend_from_slice(b"PK\x03\x04");
        directory.extend_from_slice(b"PK\x01\x02\x14\x00");
        let crc = crc32(body.as_bytes());
        for buf in [&mut out, &mut directory] {
            for word in [20u16, 0, 0, 0, 33] {
                buf.extend(word.to_le_bytes());
            }
            buf.extend(crc.to_le_bytes());
            buf.extend(len.to_le_bytes());
            buf.extend(len.to_le_bytes());
            buf.extend((path.len() as u16).to_le_bytes());
            buf.extend(0u16.to_le_bytes());
        }
        out.extend_from_slice(path.as_bytes());
        out.extend_from_slice(body.as_bytes());
        directory.extend([0; 10]); // comment length, disk, internal and external attributes
        directory.extend(offset.to_le_bytes());
        directory.extend_from_slice(path.as_bytes());
    }
    let start = size(out.len())?;
    out.extend_from_slice(&directory);
    out.extend_from_slice(b"PK\x05\x06");
    out.extend([0; 4]);
    out.extend(3u16.to_le_bytes());
    out.extend(3u16.to_le_bytes());
    out.extend(size(directory.len())?.to_le_bytes());
    out.extend(start.to_le_bytes());
    out.extend(0u16.to_le_bytes());
    size(out.len())?;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn zip_checksum() {
        assert_eq!(crc32(b"123456789"), 0xcbf4_3926);
    }
}
