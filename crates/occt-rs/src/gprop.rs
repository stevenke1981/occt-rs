//! Exact closed-form analytic mass properties (`BRepGProp`) for canonical single-primitive
//! B-Rep solids (`Box`, `Cylinder`, `Cone`, `Sphere`, `Torus`).

use std::f64::consts::PI;

use occt_core::{KernelResult, SurfaceDescriptor};
use occt_math::{Ax3, Dir3, Mat3, Point3, Tolerance};
use occt_mesh::MassProperties;
use occt_topo::{BRepStore, SolidId};

/// Principal moments, right-handed principal axes, and radii of gyration (`GProp_PrincipalProps`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PrincipalProperties {
    /// Principal moments of inertia sorted ascending.
    pub moments: [f64; 3],
    /// Orthonormal right-handed principal inertia axes matching `moments`.
    pub axes: [Dir3; 3],
    /// Radii of gyration `sqrt(I_k / volume)`.
    pub radii_of_gyration: [f64; 3],
}

/// Computes principal moments, axes, and radii of gyration from [`MassProperties`].
#[must_use]
pub fn principal_properties(props: &MassProperties) -> PrincipalProperties {
    let (moments, axes) = Mat3::new(props.inertia).eigen_symmetric();
    let inv_m = if props.volume > 1e-18 {
        1.0 / props.volume
    } else {
        0.0
    };
    let radii_of_gyration = [
        (moments[0].max(0.0) * inv_m).sqrt(),
        (moments[1].max(0.0) * inv_m).sqrt(),
        (moments[2].max(0.0) * inv_m).sqrt(),
    ];
    PrincipalProperties {
        moments,
        axes,
        radii_of_gyration,
    }
}

/// Computes exact closed-form mass properties when `solid_id` is a canonical analytic
/// primitive without inner void shells (`Box`, `Cylinder`, `Cone`/frustum, `Sphere`, `Torus`).
///
/// Returns `Ok(None)` for general/freeform/boolean solids; callers can fall back to
/// `solid_mass_properties`.
pub fn solid_analytic_properties(
    store: &BRepStore,
    solid_id: SolidId,
) -> KernelResult<Option<MassProperties>> {
    let solid = store.solid(solid_id)?;
    if !solid.inner_shells.is_empty() {
        return Ok(None);
    }
    let faces = store.solid_faces(solid_id)?;
    let mut descs = Vec::with_capacity(faces.len());
    for of in &faces {
        let face = store.face(of.id)?;
        let Some(desc) = face.surface.descriptor() else {
            return Ok(None);
        };
        let dom = face.surface.domain();
        descs.push((desc, dom));
    }

    match descs.as_slice() {
        [(SurfaceDescriptor::Sphere { frame, radius }, dom)]
            if is_full_sphere_domain(dom.u.length(), dom.v.length()) =>
        {
            Ok(Some(sphere_props(*frame, *radius)))
        }
        [
            (
                SurfaceDescriptor::Torus {
                    frame,
                    major_radius,
                    minor_radius,
                },
                dom,
            ),
        ] if is_full_circle(dom.u.length()) && is_full_circle(dom.v.length()) => {
            Ok(Some(torus_props(*frame, *major_radius, *minor_radius)))
        }
        _ => {
            if let Some(p) = try_cylinder_props(&descs) {
                return Ok(Some(p));
            }
            if let Some(p) = try_cone_props(&descs) {
                return Ok(Some(p));
            }
            try_box_props(store, solid_id, &descs)
        }
    }
}

fn is_full_circle(len: f64) -> bool {
    (len - std::f64::consts::TAU).abs() <= 1e-6
}

fn is_full_sphere_domain(u_len: f64, v_len: f64) -> bool {
    is_full_circle(u_len) && (v_len - PI).abs() <= 1e-6
}

fn rotate_diag_inertia(frame: Ax3, ix: f64, iy: f64, iz: f64) -> [[f64; 3]; 3] {
    let bx = frame.x_dir.as_vec().to_array();
    let by = frame.y_dir.as_vec().to_array();
    let bz = frame.z_dir.as_vec().to_array();
    let mut m = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            m[i][j] = ix * bx[i] * bx[j] + iy * by[i] * by[j] + iz * bz[i] * bz[j];
        }
    }
    m
}

fn sphere_props(frame: Ax3, r: f64) -> MassProperties {
    let volume = 4.0 / 3.0 * PI * r * r * r;
    let surface_area = 4.0 * PI * r * r;
    let i_diag = 0.4 * volume * r * r;
    MassProperties {
        volume,
        surface_area,
        centroid: frame.origin,
        inertia: [[i_diag, 0.0, 0.0], [0.0, i_diag, 0.0], [0.0, 0.0, i_diag]],
    }
}

fn torus_props(frame: Ax3, major: f64, minor: f64) -> MassProperties {
    let volume = 2.0 * PI * PI * major * minor * minor;
    let surface_area = 4.0 * PI * PI * major * minor;
    let i_axis = volume * (major * major + 0.75 * minor * minor);
    let i_trans = volume * (0.5 * major * major + 0.625 * minor * minor);
    MassProperties {
        volume,
        surface_area,
        centroid: frame.origin,
        inertia: rotate_diag_inertia(frame, i_trans, i_trans, i_axis),
    }
}

fn try_cylinder_props(descs: &[(SurfaceDescriptor, occt_core::UvRange)]) -> Option<MassProperties> {
    if descs.len() != 3 {
        return None;
    }
    let mut cyl = None;
    let mut planes = 0usize;
    for &(d, dom) in descs {
        match d {
            SurfaceDescriptor::Cylinder { frame, radius } => {
                if !is_full_circle(dom.u.length()) {
                    return None;
                }
                cyl = Some((frame, radius, dom.v));
            }
            SurfaceDescriptor::Plane { .. } => planes += 1,
            _ => return None,
        }
    }
    let (frame, r, v_range) = cyl?;
    if planes != 2 {
        return None;
    }
    let h = v_range.length();
    if h <= 0.0 || !h.is_finite() {
        return None;
    }
    let volume = PI * r * r * h;
    let surface_area = 2.0 * PI * r * (r + h);
    let centroid = frame.to_world_point(0.0, 0.0, v_range.lerp(0.5));
    let iz = 0.5 * volume * r * r;
    let ixy = volume * (3.0 * r * r + h * h) / 12.0;
    Some(MassProperties {
        volume,
        surface_area,
        centroid,
        inertia: rotate_diag_inertia(frame, ixy, ixy, iz),
    })
}

fn try_cone_props(descs: &[(SurfaceDescriptor, occt_core::UvRange)]) -> Option<MassProperties> {
    if descs.len() != 2 && descs.len() != 3 {
        return None;
    }
    let mut cone = None;
    let mut planes = 0usize;
    for &(d, dom) in descs {
        match d {
            SurfaceDescriptor::Cone {
                frame,
                ref_radius,
                semi_angle,
            } => {
                if !is_full_circle(dom.u.length()) {
                    return None;
                }
                cone = Some((frame, ref_radius, semi_angle, dom.v));
            }
            SurfaceDescriptor::Plane { .. } => planes += 1,
            _ => return None,
        }
    }
    let (frame, ref_r, semi_angle, v_range) = cone?;
    if planes == 0 {
        return None;
    }
    let (s, c) = semi_angle.sin_cos();
    let v0 = v_range.start;
    let v1 = v_range.end;
    let r0 = (ref_r + v0 * s).max(0.0);
    let r1 = (ref_r + v1 * s).max(0.0);
    let z0 = v0 * c;
    let z1 = v1 * c;
    let h = (z1 - z0).abs();
    if h <= 0.0 || !h.is_finite() {
        return None;
    }
    let z_lo = z0.min(z1);
    let (ra, rb) = if z0 <= z1 { (r0, r1) } else { (r1, r0) };
    let expected_caps = usize::from(ra > 1e-12) + usize::from(rb > 1e-12);
    if planes != expected_caps {
        return None;
    }
    let volume = PI * h / 3.0 * (ra * ra + ra * rb + rb * rb);
    let slant = (ra - rb).hypot(h);
    let surface_area = PI * (ra * ra + rb * rb + (ra + rb) * slant);
    let denom = ra * ra + ra * rb + rb * rb;
    let z_rel = h * (ra * ra + 2.0 * ra * rb + 3.0 * rb * rb) / (4.0 * denom);
    let centroid = frame.to_world_point(0.0, 0.0, z_lo + z_rel);

    // Exact 4-panel Simpson integration (exact for degree <= 4 polynomials r(z)^4 and r(z)^2*(z-zc)^2).
    let panels = 4usize;
    let dz = h / panels as f64;
    let mut iz = 0.0;
    let mut ixy = 0.0;
    for k in 0..=panels {
        let w = if k == 0 || k == panels {
            1.0
        } else if k % 2 == 1 {
            4.0
        } else {
            2.0
        };
        let t = k as f64 / panels as f64;
        let r = ra + (rb - ra) * t;
        let z = t * h - z_rel;
        let r2 = r * r;
        let r4 = r2 * r2;
        iz += w * (0.5 * PI * r4);
        ixy += w * (0.25 * PI * r4 + PI * r2 * z * z);
    }
    iz *= dz / 3.0;
    ixy *= dz / 3.0;
    Some(MassProperties {
        volume,
        surface_area,
        centroid,
        inertia: rotate_diag_inertia(frame, ixy, ixy, iz),
    })
}

fn try_box_props(
    store: &BRepStore,
    solid_id: SolidId,
    descs: &[(SurfaceDescriptor, occt_core::UvRange)],
) -> KernelResult<Option<MassProperties>> {
    if descs.len() != 6 {
        return Ok(None);
    }
    let mut normals = Vec::with_capacity(6);
    for &(d, _) in descs {
        let SurfaceDescriptor::Plane { frame } = d else {
            return Ok(None);
        };
        normals.push(frame.z_dir.as_vec());
    }
    let ex = normals[0];
    let mut ey = None;
    let mut ez = None;
    let tol = Tolerance::STANDARD.confusion * 100.0;
    for &n in &normals[1..] {
        if n.cross(ex).norm() <= tol {
            continue;
        }
        if ey.is_none() {
            if n.dot(ex).abs() > tol {
                return Ok(None);
            }
            ey = Some(n);
        } else if let Some(y) = ey {
            if n.cross(y).norm() <= tol {
                continue;
            }
            if n.dot(ex).abs() > tol || n.dot(y).abs() > tol {
                return Ok(None);
            }
            ez = Some(n);
        }
    }
    let (Some(ey), Some(ez)) = (ey, ez) else {
        return Ok(None);
    };
    let ex_d = occt_math::Dir3::try_from_vec(ex).unwrap_or(occt_math::Dir3::X);
    let ez_d = occt_math::Dir3::try_from_vec(ex.cross(ey))
        .unwrap_or(ez.try_normalize().unwrap_or(occt_math::Dir3::Z));
    let Some(frame) = Ax3::try_from_origin_z_x(Point3::ORIGIN, ez_d, ex_d) else {
        return Ok(None);
    };

    let exp = occt_topo::TopExp::from_solid(store, solid_id)?;
    if exp.vertices.len() != 8 {
        return Ok(None);
    }
    let (mut min_x, mut max_x) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut min_y, mut max_y) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut min_z, mut max_z) = (f64::INFINITY, f64::NEG_INFINITY);
    for &vid in &exp.vertices {
        let p = store.vertex(vid)?.point;
        let (lx, ly, lz) = frame.to_local_coords(p);
        min_x = min_x.min(lx);
        max_x = max_x.max(lx);
        min_y = min_y.min(ly);
        max_y = max_y.max(ly);
        min_z = min_z.min(lz);
        max_z = max_z.max(lz);
    }
    let (dx, dy, dz) = (max_x - min_x, max_y - min_y, max_z - min_z);
    if dx <= 0.0 || dy <= 0.0 || dz <= 0.0 {
        return Ok(None);
    }
    let volume = dx * dy * dz;
    let surface_area = 2.0 * (dx * dy + dy * dz + dz * dx);
    let centroid = frame.to_world_point(
        0.5 * (min_x + max_x),
        0.5 * (min_y + max_y),
        0.5 * (min_z + max_z),
    );
    let ix = volume * (dy * dy + dz * dz) / 12.0;
    let iy = volume * (dx * dx + dz * dz) / 12.0;
    let iz = volume * (dx * dx + dy * dy) / 12.0;
    let local_frame = Ax3 {
        origin: centroid,
        ..frame
    };
    Ok(Some(MassProperties {
        volume,
        surface_area,
        centroid,
        inertia: rotate_diag_inertia(local_frame, ix, iy, iz),
    }))
}
