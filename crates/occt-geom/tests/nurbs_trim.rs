use occt_core::{ParamRange, Surface, UvRange};
use occt_geom::BSplineSurface;
use occt_math::Point3;

#[test]
fn clips_rational_surface_without_moving_its_native_uv_geometry() {
    let knots = vec![0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0];
    let poles = (0..5)
        .map(|u| {
            (0..5)
                .map(|v| Point3::new(u as f64, v as f64, (u * v) as f64 / 5.0))
                .collect()
        })
        .collect();
    let weights = (0..5)
        .map(|u| (0..5).map(|v| 1.0 + (1 + u * v) as f64 * 0.1).collect())
        .collect();
    let surface = BSplineSurface::new(3, 3, knots.clone(), knots, poles, weights).expect("surface");
    let range = |start, end| ParamRange { start, end };
    for u in [range(0.14, 0.83), range(0.4, 0.75), range(0.0, 0.4)] {
        let domain = UvRange::new(u, range(0.17, 0.89));
        let trimmed = surface.trim_rectangle(domain).expect("trim");
        assert_eq!(trimmed.domain(), domain);
        for t in 0..=20 {
            for s in 0..=20 {
                let u = domain.u.lerp(t as f64 / 20.0);
                let v = domain.v.lerp(s as f64 / 20.0);
                assert!(surface.point(u, v).distance(trimmed.point(u, v)) < 1e-12);
                let (du, dv) = surface.d1(u, v);
                let (tu, tv) = trimmed.d1(u, v);
                assert!((du - tu).norm().max((dv - tv).norm()) < 1e-11);
            }
        }
    }
    assert!(
        surface
            .trim_rectangle(UvRange::new(range(-0.1, 0.75), range(0.0, 1.0)))
            .is_err()
    );
    assert_eq!(surface.knots_u()[4], 0.4);
}
