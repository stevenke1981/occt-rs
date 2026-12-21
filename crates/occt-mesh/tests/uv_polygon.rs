use occt_core::uv_polygon::UvPolygon;
use occt_mesh::polygon::tessellate_uv_polygon;

#[test]
fn concave_trim_and_two_holes_tessellate_with_the_correct_area() {
    let outer = vec![
        [0., 0.],
        [1., 0.],
        [1., 1.],
        [0.7, 1.],
        [0.7, 0.65],
        [0.3, 0.65],
        [0.3, 1.],
        [0., 1.],
    ];
    let holes = vec![
        vec![[0.15, 0.15], [0.35, 0.15], [0.35, 0.35], [0.15, 0.35]],
        vec![[0.65, 0.15], [0.85, 0.15], [0.85, 0.35], [0.65, 0.35]],
    ];
    let polygon = UvPolygon::new(outer, holes).expect("valid concave polygon");
    assert!(!polygon.contains([0.5, 0.8]));
    assert!(!polygon.contains([0.2, 0.2]));
    assert!(polygon.contains([0.15, 0.25]));
    let mesh = tessellate_uv_polygon(&polygon).expect("valid tessellation");
    let mut area = 0.0;
    for indices in mesh.indices {
        let [a, b, c] = indices.map(|i| mesh.positions[i as usize]);
        let center = [(a.x + b.x + c.x) / 3.0, (a.y + b.y + c.y) / 3.0];
        assert!(polygon.contains(center), "{center:?}");
        area += (b - a).cross(c - a).z * 0.5;
    }
    assert!((area - 0.78).abs() < 1e-12, "{area}");
}

#[test]
fn rejects_intersection_touching_and_nested_holes() {
    let square = vec![[0., 0.], [1., 0.], [1., 1.], [0., 1.]];
    let crossing = vec![[0., 0.], [1., 0.], [0., 1.], [1., 1.], [0.25, 0.3]];
    let touching = vec![[0., 0.3], [0.15, 0.4], [0.15, 0.2]];
    let nested = vec![[0.15, 0.15], [0.3, 0.15], [0.15, 0.3]];
    let hole = vec![[0.1, 0.1], [0.5, 0.1], [0.5, 0.5], [0.1, 0.5]];
    assert!(UvPolygon::new(crossing, vec![]).is_err());
    assert!(UvPolygon::new(square.clone(), vec![touching]).is_err());
    assert!(UvPolygon::new(square, vec![hole, nested]).is_err());
}
