//! Traced intersection against OCCT `GeomAPI_IntSS` (fixture written by
//! `scripts/ssi_oracle.py`): curve count, total length and residual.
//!
//! `SSI_DUMP=<file>` additionally writes the sample points so the script can
//! measure them inside OCCT (`--check <file>`).

mod r01_common;

use std::io::Write as _;

use occt_rs::geom::{IntersectionStatus, intersect_surfaces_traced};
use occt_rs::math::{BBox3, Tolerance};
use r01_common::{Case, cases, topological_count, total_length, worst_residual};

fn extent(case: &Case) -> f64 {
    [case.a.as_ref(), case.b.as_ref()]
        .into_iter()
        .map(|s| {
            let d = s.domain();
            let points = (0..=12).flat_map(|i| {
                (0..=12).map(move |j| s.point(d.u.lerp(i as f64 / 12.0), d.v.lerp(j as f64 / 12.0)))
            });
            BBox3::from_points(points).map_or(0.0, |b| b.size().norm())
        })
        .fold(f64::INFINITY, f64::min)
}

fn verify(names: &[&str]) {
    let all = cases();
    for name in names {
        let case = all
            .iter()
            .find(|c| c.name == *name)
            .unwrap_or_else(|| panic!("no case {name}"));
        let tol = Tolerance::STANDARD;
        let result = intersect_surfaces_traced(case.a.as_ref(), case.b.as_ref(), tol)
            .unwrap_or_else(|e| panic!("{name}: {e}"));
        let size = extent(case);
        assert!(result.complete, "{name}: incomplete");

        let expected = match *name {
            n if n.starts_with("coincident") => IntersectionStatus::Overlapping,
            n if n.starts_with("tangent") => IntersectionStatus::Tangential,
            "disjoint" | "torus_torus" => IntersectionStatus::Disjoint,
            _ => IntersectionStatus::Curves,
        };
        assert_eq!(result.status(), expected, "{name}");

        // OCCT has no notion of a coincident region.
        let Some((count, length)) = case.occt else {
            assert!(name.starts_with("coincident"), "{name}: no oracle");
            continue;
        };
        let ours = topological_count(&result.branches, 1e-5 * size);
        assert_eq!(ours, count, "{name}: curve count");
        let total = total_length(&result);
        assert!(
            (total - length).abs() <= 5e-5 * length,
            "{name}: length {total} vs OCCT {length}"
        );
        let residual = worst_residual(&result, case.a.as_ref(), case.b.as_ref());
        assert!(residual <= tol.confusion, "{name}: residual {residual:e}");

        if let Ok(path) = std::env::var("SSI_DUMP") {
            // One write per case: the tests append from parallel threads.
            let text: String = result
                .branches
                .iter()
                .flat_map(|b| &b.samples)
                .map(|s| format!("{name} {} {} {}\n", s.point.x, s.point.y, s.point.z))
                .collect();
            std::fs::OpenOptions::new()
                .create(true)
                .append(true)
                .open(path)
                .and_then(|mut file| file.write_all(text.as_bytes()))
                .unwrap_or_else(|e| panic!("dump: {e}"));
        }
    }
}

#[test]
fn bezier_patches_with_loops_match_occt() {
    verify(&[
        "poly_1loop",
        "rat_1loop",
        "poly_2loops",
        "rat_2loops",
        "poly_5loops",
        "rat_5loops",
    ]);
}

#[test]
fn wavy_patches_match_occt() {
    verify(&["wavy_plane", "wavy_cylinder", "wavy_wavy"]);
}

#[test]
fn cylinder_and_sphere_pairs_match_occt() {
    verify(&[
        "cyl_cyl",
        "cyl_cyl_skew",
        "steinmetz",
        "cyl_sphere",
        "cyl_sphere_axis",
        "sphere_sphere",
        "sphere_plane_poles",
        "half_cylinder",
        "huge_plane",
    ]);
}

#[test]
fn cone_and_torus_pairs_match_occt() {
    verify(&[
        "cone_sphere",
        "cone_cyl",
        "cone_plane_apex",
        "torus_plane",
        "torus_plane_tilt",
        "torus_cylinder",
        "torus_sphere",
        "torus_torus",
        "disjoint",
    ]);
}

#[test]
fn close_branches_and_small_loops_match_occt() {
    verify(&[
        "near_steinmetz",
        "close_saddle",
        "close_circles",
        "small_loop",
        "apex_near_cylinder",
        "apex_inside_sphere",
    ]);
}

#[test]
fn creased_and_polar_nurbs_match_occt() {
    verify(&[
        "crease_pyramid",
        "crease_sharp",
        "nurbs_sphere_poles",
        "nurbs_sphere_cyl",
    ]);
}

#[test]
fn other_model_scales_match_occt() {
    verify(&["tiny_1e-2", "tiny_torus_1e-2", "huge_1e3", "huge_cyl_1e3"]);
}

#[test]
fn tangential_and_coincident_pairs_are_reported() {
    verify(&[
        "tangent_sphere_plane",
        "tangent_cyl_plane",
        "coincident_cyl",
    ]);
}

#[test]
fn coincident_nurbs_patch_is_reported() {
    verify(&["coincident_patch"]);
}
