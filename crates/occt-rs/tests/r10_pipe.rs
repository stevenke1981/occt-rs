//! A swept polygon keeps its cross-section around spine corners.

use occt_rs::core::KernelResult;
use occt_rs::io::solid_properties;
use occt_rs::math::Point3;
use occt_rs::prim::MakePipe;
use occt_rs::topo::{BRepStore, validate_solid};

const SQUARE: [[f64; 2]; 4] = [[-0.5, -0.5], [0.5, -0.5], [0.5, 0.5], [-0.5, 0.5]];

fn volume(spine: &[Point3]) -> KernelResult<f64> {
    let mut store = BRepStore::new();
    let solid = MakePipe::new(&SQUARE, spine).build(&mut store)?;
    assert!(validate_solid(&store, solid)?.is_closed_manifold);
    Ok(solid_properties(&store, solid)?.volume)
}

#[test]
fn mitred_corners_keep_the_section_area() -> KernelResult<()> {
    let p = Point3::new;
    // For a centred profile the volume is the area times the spine length.
    let right = volume(&[p(0., 0., 0.), p(10., 0., 0.), p(10., 10., 0.)])?;
    assert!((right - 20.0).abs() < 1e-9, "{right}");
    let spatial = volume(&[p(0., 0., 0.), p(4., 0., 0.), p(4., 5., 0.), p(4., 5., 6.)])?;
    assert!((spatial - 15.0).abs() < 1e-9, "{spatial}");
    let slanted = volume(&[p(0., 0., 0.), p(0., 0., 5.), p(3., 0., 9.)])?;
    assert!((slanted - 10.0).abs() < 1e-9, "{slanted}");
    Ok(())
}

#[test]
fn impossible_corners_are_errors() {
    let p = Point3::new;
    assert!(volume(&[p(0., 0., 0.), p(5., 0., 0.), p(0., 0., 0.)]).is_err());
    assert!(volume(&[p(0., 0., 0.), p(5., 0., 0.), p(5., 0.2, 0.), p(0., 0.2, 0.)]).is_err());
}
