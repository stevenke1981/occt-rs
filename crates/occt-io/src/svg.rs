//! Pure-Rust orthographic/isometric SVG hidden-line / silhouette projection renderer (`TKHLR`).

use std::collections::HashMap;
use std::fmt::Write as _;

use occt_core::{KernelError, KernelResult, TriangleMesh};
use occt_math::{Dir3, Point3, Vec3};

/// Standard CAD projection viewpoints.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ViewDir {
    /// Trimetric isometric view from `(+1, -1, +1)`.
    Iso,
    /// Front orthographic view looking from `-Y` toward `+Y`.
    Front,
    /// Top orthographic view looking from `+Z` toward `-Z`.
    Top,
    /// Right orthographic view looking from `+X` toward `-X`.
    Right,
}

impl ViewDir {
    /// Parses a viewpoint name (`iso`, `front`, `top`, `right`), case-insensitively.
    #[must_use]
    pub fn parse_name(name: &str) -> Option<Self> {
        match name.to_ascii_lowercase().as_str() {
            "iso" | "isometric" => Some(Self::Iso),
            "front" => Some(Self::Front),
            "top" => Some(Self::Top),
            "right" => Some(Self::Right),
            _ => None,
        }
    }

    fn basis(self) -> (Vec3, Vec3, Vec3) {
        // Returns (right, up, towards_viewer)
        match self {
            Self::Iso => {
                let fwd = Dir3::try_new(1.0, -1.0, 0.85).unwrap_or(Dir3::Z).as_vec();
                let right = Dir3::try_from_vec(Vec3::Z.cross(fwd))
                    .unwrap_or(Dir3::X)
                    .as_vec();
                let up = fwd.cross(right);
                (right, up, fwd)
            }
            Self::Front => (Vec3::X, Vec3::Z, Vec3::new(0.0, -1.0, 0.0)),
            Self::Top => (Vec3::X, Vec3::Y, Vec3::Z),
            Self::Right => (Vec3::Y, Vec3::Z, Vec3::X),
        }
    }
}

/// Configuration options for [`render_mesh_svg`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SvgOptions {
    pub width: u32,
    pub height: u32,
    pub padding: f64,
    pub crease_angle_deg: f64,
    pub shade_faces: bool,
    pub show_hidden_lines: bool,
}

impl Default for SvgOptions {
    fn default() -> Self {
        Self {
            width: 800,
            height: 600,
            padding: 32.0,
            crease_angle_deg: 25.0,
            shade_faces: true,
            show_hidden_lines: true,
        }
    }
}

/// Projects `mesh` using `view` into a self-contained SVG XML string with optional painter-sorted
/// Lambert shading and silhouette/crease feature edges.
pub fn render_mesh_svg(
    mesh: &TriangleMesh,
    view: ViewDir,
    opts: SvgOptions,
) -> KernelResult<String> {
    if mesh.indices.is_empty() || mesh.positions.is_empty() {
        return Err(KernelError::InvalidParameter {
            context: "render_mesh_svg",
            detail: "mesh must contain at least one triangle".to_owned(),
        });
    }
    if opts.width == 0 || opts.height == 0 {
        return Err(KernelError::InvalidParameter {
            context: "render_mesh_svg",
            detail: "SVG width and height must be > 0".to_owned(),
        });
    }

    let (right, up, fwd) = view.basis();
    let projected: Vec<(f64, f64, f64)> = mesh
        .positions
        .iter()
        .map(|&p| {
            let v = Vec3::new(p.x, p.y, p.z);
            (v.dot(right), v.dot(up), v.dot(fwd))
        })
        .collect();
    let mapper = ViewportMapper::fit(&projected, opts)?;
    let cos_crease = opts.crease_angle_deg.to_radians().cos();
    let face_normals = compute_face_normals(mesh);
    let edge_map = build_edge_adjacency(mesh);

    let mut out = String::with_capacity(4096);
    let _ = writeln!(
        &mut out,
        r#"<svg xmlns="http://www.w3.org/2000/svg" width="{}" height="{}" viewBox="0 0 {} {}">"#,
        opts.width, opts.height, opts.width, opts.height
    );
    let _ = writeln!(
        &mut out,
        r##"  <rect width="100%" height="100%" fill="#f8fafc"/>"##
    );

    if opts.shade_faces {
        write_shaded_triangles(&mut out, mesh, &projected, &face_normals, fwd, &mapper);
    }
    write_feature_edges(
        &mut out,
        mesh,
        &projected,
        &face_normals,
        &edge_map,
        fwd,
        cos_crease,
        opts.show_hidden_lines,
        &mapper,
    );
    out.push_str("</svg>\n");
    Ok(out)
}

/// Renders 2D/3D section contour polylines projected onto XY (or custom plane basis) as SVG XML.
pub fn render_contours_svg(
    contours: &[Vec<Point3>],
    width: u32,
    height: u32,
    padding: f64,
) -> KernelResult<String> {
    let mut all = Vec::new();
    for c in contours {
        for p in c {
            all.push((p.x, p.y, 0.0));
        }
    }
    if all.is_empty() {
        return Err(KernelError::InvalidParameter {
            context: "render_contours_svg",
            detail: "no contour points to render".to_owned(),
        });
    }
    let opts = SvgOptions {
        width,
        height,
        padding,
        ..SvgOptions::default()
    };
    let mapper = ViewportMapper::fit(&all, opts)?;
    let mut out = String::with_capacity(1024);
    let _ = writeln!(
        &mut out,
        r#"<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">"#
    );
    let _ = writeln!(
        &mut out,
        r##"  <rect width="100%" height="100%" fill="#ffffff"/>"##
    );
    for c in contours {
        if c.len() < 2 {
            continue;
        }
        out.push_str(r##"  <polygon fill="none" stroke="#0f172a" stroke-width="1.5" points=""##);
        for (i, p) in c.iter().enumerate() {
            if i > 0 {
                out.push(' ');
            }
            let (sx, sy) = mapper.map(p.x, p.y);
            let _ = write!(&mut out, "{sx:.2},{sy:.2}");
        }
        out.push_str("\"/>\n");
    }
    out.push_str("</svg>\n");
    Ok(out)
}

struct ViewportMapper {
    min_x: f64,
    max_y: f64,
    scale: f64,
    off_x: f64,
    off_y: f64,
}

impl ViewportMapper {
    fn fit(projected: &[(f64, f64, f64)], opts: SvgOptions) -> KernelResult<Self> {
        let (mut min_x, mut max_x) = (f64::INFINITY, f64::NEG_INFINITY);
        let (mut min_y, mut max_y) = (f64::INFINITY, f64::NEG_INFINITY);
        for &(x, y, _) in projected {
            if !x.is_finite() || !y.is_finite() {
                return Err(KernelError::DegenerateGeometry {
                    context: "render_mesh_svg(non-finite projection)",
                });
            }
            min_x = min_x.min(x);
            max_x = max_x.max(x);
            min_y = min_y.min(y);
            max_y = max_y.max(y);
        }
        let span_x = (max_x - min_x).max(1e-9);
        let span_y = (max_y - min_y).max(1e-9);
        let avail_w = (f64::from(opts.width) - 2.0 * opts.padding).max(1.0);
        let avail_h = (f64::from(opts.height) - 2.0 * opts.padding).max(1.0);
        let scale = (avail_w / span_x).min(avail_h / span_y);
        let off_x = opts.padding + 0.5 * (avail_w - span_x * scale);
        let off_y = opts.padding + 0.5 * (avail_h - span_y * scale);
        Ok(Self {
            min_x,
            max_y,
            scale,
            off_x,
            off_y,
        })
    }

    fn map(&self, x: f64, y: f64) -> (f64, f64) {
        (
            self.off_x + (x - self.min_x) * self.scale,
            self.off_y + (self.max_y - y) * self.scale,
        )
    }
}

fn compute_face_normals(mesh: &TriangleMesh) -> Vec<Vec3> {
    mesh.indices
        .iter()
        .map(|&[a, b, c]| {
            let (pa, pb, pc) = (
                mesh.positions[a as usize],
                mesh.positions[b as usize],
                mesh.positions[c as usize],
            );
            Dir3::try_from_vec((pb - pa).cross(pc - pa)).map_or(Vec3::ZERO, Dir3::as_vec)
        })
        .collect()
}

fn build_edge_adjacency(mesh: &TriangleMesh) -> HashMap<(u32, u32), Vec<usize>> {
    let mut map: HashMap<(u32, u32), Vec<usize>> = HashMap::new();
    for (ti, &[a, b, c]) in mesh.indices.iter().enumerate() {
        for (u, v) in [(a, b), (b, c), (c, a)] {
            let key = if u < v { (u, v) } else { (v, u) };
            map.entry(key).or_default().push(ti);
        }
    }
    map
}

fn write_shaded_triangles(
    out: &mut String,
    mesh: &TriangleMesh,
    projected: &[(f64, f64, f64)],
    face_normals: &[Vec3],
    fwd: Vec3,
    mapper: &ViewportMapper,
) {
    let mut visible: Vec<(f64, usize, f64)> = Vec::new();
    for (ti, &[a, b, c]) in mesh.indices.iter().enumerate() {
        let dot = face_normals[ti].dot(fwd);
        if dot <= 0.0 {
            continue;
        }
        let depth =
            (projected[a as usize].2 + projected[b as usize].2 + projected[c as usize].2) / 3.0;
        visible.push((depth, ti, dot));
    }
    // Painter's algorithm: farthest depth first.
    visible.sort_by(|l, r| l.0.total_cmp(&r.0));
    out.push_str(r#"  <g stroke="none">"#);
    out.push('\n');
    for (_, ti, dot) in visible {
        let [a, b, c] = mesh.indices[ti];
        let (ax, ay) = mapper.map(projected[a as usize].0, projected[a as usize].1);
        let (bx, by) = mapper.map(projected[b as usize].0, projected[b as usize].1);
        let (cx, cy) = mapper.map(projected[c as usize].0, projected[c as usize].1);
        let lum = (0.35 + 0.6 * dot.clamp(0.0, 1.0)).clamp(0.0, 1.0);
        let r = (180.0 * lum + 35.0) as u8;
        let g = (205.0 * lum + 35.0) as u8;
        let bl = (225.0 * lum + 25.0) as u8;
        let _ = writeln!(
            out,
            r##"    <polygon points="{ax:.2},{ay:.2} {bx:.2},{by:.2} {cx:.2},{cy:.2}" fill="#{r:02x}{g:02x}{bl:02x}"/>"##
        );
    }
    out.push_str("  </g>\n");
}

#[allow(clippy::too_many_arguments)]
fn write_feature_edges(
    out: &mut String,
    mesh: &TriangleMesh,
    projected: &[(f64, f64, f64)],
    face_normals: &[Vec3],
    edge_map: &HashMap<(u32, u32), Vec<usize>>,
    fwd: Vec3,
    cos_crease: f64,
    show_hidden_lines: bool,
    mapper: &ViewportMapper,
) {
    let front_tris: Vec<usize> = face_normals
        .iter()
        .enumerate()
        .filter_map(|(ti, n)| (n.dot(fwd) > 0.0).then_some(ti))
        .collect();
    let mut visible_lines = Vec::new();
    let mut hidden_lines = Vec::new();

    for (&(u, v), tris) in edge_map {
        let is_feature = match tris.as_slice() {
            [_only] => true,
            &[t0, t1] => {
                let (n0, n1) = (face_normals[t0], face_normals[t1]);
                let (d0, d1) = (n0.dot(fwd), n1.dot(fwd));
                let is_silhouette = (d0 >= 0.0) != (d1 >= 0.0);
                let is_crease = n0.dot(n1) < cos_crease;
                is_silhouette || is_crease
            }
            _ => true,
        };
        if !is_feature {
            continue;
        }
        let pa = projected[u as usize];
        let pb = projected[v as usize];
        let mid = (
            0.5 * (pa.0 + pb.0),
            0.5 * (pa.1 + pb.1),
            0.5 * (pa.2 + pb.2),
        );
        let occluded = is_midpoint_occluded(mid, tris, mesh, projected, &front_tris);
        let (ax, ay) = mapper.map(pa.0, pa.1);
        let (bx, by) = mapper.map(pb.0, pb.1);
        if occluded {
            hidden_lines.push((ax, ay, bx, by));
        } else {
            visible_lines.push((ax, ay, bx, by));
        }
    }

    if show_hidden_lines && !hidden_lines.is_empty() {
        out.push_str(
            r##"  <g stroke="#64748b" stroke-width="0.9" stroke-dasharray="4 3" stroke-linecap="round">"##,
        );
        out.push('\n');
        for (ax, ay, bx, by) in hidden_lines {
            let _ = writeln!(
                out,
                r#"    <line x1="{ax:.2}" y1="{ay:.2}" x2="{bx:.2}" y2="{by:.2}"/>"#
            );
        }
        out.push_str("  </g>\n");
    }

    out.push_str(r##"  <g stroke="#0f172a" stroke-width="1.2" stroke-linecap="round">"##);
    out.push('\n');
    for (ax, ay, bx, by) in visible_lines {
        let _ = writeln!(
            out,
            r#"    <line x1="{ax:.2}" y1="{ay:.2}" x2="{bx:.2}" y2="{by:.2}"/>"#
        );
    }
    out.push_str("  </g>\n");
}

fn is_midpoint_occluded(
    mid: (f64, f64, f64),
    incident: &[usize],
    mesh: &TriangleMesh,
    projected: &[(f64, f64, f64)],
    front_tris: &[usize],
) -> bool {
    for &ti in front_tris {
        if incident.contains(&ti) {
            continue;
        }
        let [a, b, c] = mesh.indices[ti];
        let (pa, pb, pc) = (
            projected[a as usize],
            projected[b as usize],
            projected[c as usize],
        );
        let denom = (pb.1 - pc.1) * (pa.0 - pc.0) + (pc.0 - pb.0) * (pa.1 - pc.1);
        if denom.abs() <= 1e-12 {
            continue;
        }
        let w1 = ((pb.1 - pc.1) * (mid.0 - pc.0) + (pc.0 - pb.0) * (mid.1 - pc.1)) / denom;
        let w2 = ((pc.1 - pa.1) * (mid.0 - pc.0) + (pa.0 - pc.0) * (mid.1 - pc.1)) / denom;
        let w3 = 1.0 - w1 - w2;
        if w1 >= -1e-6 && w2 >= -1e-6 && w3 >= -1e-6 {
            let tri_z = w1 * pa.2 + w2 * pb.2 + w3 * pc.2;
            if tri_z > mid.2 + 1e-5 {
                return true;
            }
        }
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn svg_render_box_produces_valid_xml_elements() {
        let box_mesh = TriangleMesh {
            positions: vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(2.0, 0.0, 0.0),
                Point3::new(2.0, 2.0, 0.0),
                Point3::new(0.0, 2.0, 0.0),
                Point3::new(0.0, 0.0, 2.0),
                Point3::new(2.0, 0.0, 2.0),
                Point3::new(2.0, 2.0, 2.0),
                Point3::new(0.0, 2.0, 2.0),
            ],
            normals: vec![Vec3::Z; 8],
            indices: vec![
                [0, 2, 1],
                [0, 3, 2],
                [4, 5, 6],
                [4, 6, 7],
                [0, 1, 5],
                [0, 5, 4],
                [2, 3, 7],
                [2, 7, 6],
                [1, 2, 6],
                [1, 6, 5],
                [3, 0, 4],
                [3, 4, 7],
            ],
        };
        let svg = render_mesh_svg(&box_mesh, ViewDir::Iso, SvgOptions::default()).expect("svg");
        assert!(svg.starts_with("<svg xmlns=\"http://www.w3.org/2000/svg\""));
        assert!(svg.trim_end().ends_with("</svg>"));
        assert!(svg.contains("<polygon "));
        assert!(svg.contains("<line "));
        assert_eq!(ViewDir::parse_name("ISO"), Some(ViewDir::Iso));
        assert_eq!(ViewDir::parse_name("unknown"), None);
    }
}
