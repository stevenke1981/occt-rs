# occt-rs

A pure-Rust, zero-dependency, `#![forbid(unsafe_code)]` B-Rep CAD kernel replacing Open CASCADE Technology (OCCT) (`edition = "2024"`, `rust-version = "1.85"`).

## Workspace Crates

| Crate | OCCT Equivalent | Capabilities |
| --- | --- | --- |
| `occt-math` | `TKernel`, `TKMath` | `Point2`/`3`, `Vec2`/`3`, `Dir3`, `Ax1`/`Ax3`, `Trsf` (rigid, rotation, mirror, non-uniform scale, inverse, normal inverse-transpose), `BBox2`/`BBox3`, `Tolerance` |
| `occt-core` | `Standard_*`, `Geom` traits | `KernelError`, generational `Id<T>`/`Arena<T>`, `Curve3d`/`Curve2d`/`Surface` traits, `CurveDescriptor`/`SurfaceDescriptor`, `DescriptorCurve`/`DescriptorSurface`, `TransformedCurve3d`/`TransformedSurface`, shared Cox-de Boor NURBS data & evaluator, `TriangleMesh` |
| `occt-geom` | `TKG2d`, `TKG3d` | `Line3d`, `Circle3d`, `Ellipse3d`, `TrimmedCurve3d`, `Line2d`, `Circle2d`, `BSplineCurve2d`, `Plane`, `Cylinder`, `Cone`, `Sphere`, `Torus`, `SurfaceOfLinearExtrusion`, `SurfaceOfRevolution`, NURBS `BSplineCurve3d`/`BSplineSurface` (Boehm knot insertion, rational circular arcs, split, Bézier degree elevation, isocurves, arc length, point interpolation, uniform abscissa, curve-curve extrema), projections, curvature/Frenet frame, line/plane/cylinder/sphere intersections |
| `occt-topo` | `TKBRep`, `BRepCheck`, `TopExp` | Generational arena `BRepStore`, `Vertex`/`Edge`/`Wire`/`Face`/`Shell`/`Solid`/`Compound`, inner-shell validation, `validate_solid_geometry`, adjacency queries (`edge_faces`, `vertex_edges`), `TopExp` explorer, `make_polygon_wire`/`make_planar_face`, `solid_optimal_bbox`, immutable `transform_solid` (flipping face orientation on `det < 0`) |
| `occt-prim` | `TKPrim`, `BRepOffsetAPI`, `BRepFilletAPI` | `MakeBox`, `MakePrism` (with holes), `MakeCylinder`, `MakeCone` (frustum & apex), `MakeSphere`, `MakeTorus`, `MakeRevol`, `MakeWedge`, `MakeLoft`, `MakePipe` (parallel-transport RMF), `MakeFilletBox`, `MakeChamferBox`, `MakeHollowBox` (`BREP_WITH_VOIDS`), `MakePlateWithHoles` (`bolt_plate`), `MakeRoundedRectPrism`, `MakeChamferPrism`, `MakeFilletPrism` (convex & concave corners) |
| `occt-mesh` | `TKMesh`, `BRepGProp`, `BRepClass3d`, `BRepExtrema` | Adaptive surface tessellation, explicit `(nu, nv)` seam matching, Eberly polygon-with-holes ear clipping, exact-tetrahedron `MassProperties`, BVH-accelerated 3-ray point classification & minimum mesh-to-mesh distance, plane sectioning (`section_mesh_by_plane`), iterative BSP CSG (`Fuse`/`Cut`/`Common`), 27-neighbor vertex welding, T-junction healing, consistent winding repair, smooth normal recomputation |
| `occt-io` | `TKSTEP`, `TKIGES`, `TKSTL`, `TKHLR` | ISO 10303-21 STEP AP214 writer & reader (`MANIFOLD_SOLID_BREP`, `BREP_WITH_VOIDS`, analytic surfaces/curves, rational & non-rational NURBS curves/surfaces, faceted `POLY_LOOP`), IGES 5.3 80-column writer & reader (Types `100`/`110`/`126`/`128`), orthographic/isometric SVG HLR & shaded projection renderer (`render_mesh_svg`, `render_contours_svg`), ASCII/binary STL, Wavefront OBJ |
| `occt-bo` | `TKBO`, `ShapeUpgrade` | Mesh-backed boolean operations (`Fuse`/`Cut`/`Common`) reconstructed back into B-Rep `SolidId` with T-junction healing, signed-volume shell classification (`outer_shell` vs. cavity `inner_shells`), and `unify_same_domain` coplanar face merging |
| `occt-rs` | Facade & CLI | Unified re-exports, watertight seam-matched `tessellate_solid` (incl. open circular arcs), `boolean_solids`, `solid_mass_properties`, closed-form `solid_analytic_properties`, `classify_point_in_solid`, `slice_solid_by_plane`, `solid_distance`, and zero-dep `occt-rs` CLI |

## Quick Start

```rust
use occt_rs::math::{Ax3, Point3, Tolerance};
use occt_rs::prim::MakeFilletBox;
use occt_rs::topo::{BRepStore, validate_solid};
use occt_rs::io::{read_step_solid, write_step_solid};
use occt_rs::{solid_mass_properties, tessellate_solid};

let mut store = BRepStore::new();
let solid = MakeFilletBox::new(Point3::ORIGIN, 4.0, 5.0, 6.0, 0.5).build(&mut store)?;
let topo = validate_solid(&store, solid)?;
assert!(topo.is_closed_manifold);

let step = write_step_solid(&store, solid, "fillet_box")?;
let mut loaded_store = BRepStore::new();
let loaded = read_step_solid(&step, &mut loaded_store)?;
let props = solid_mass_properties(&loaded_store, loaded, Default::default())?;
println!("volume = {:.4}, area = {:.4}", props.volume, props.surface_area);
```

## CLI Usage

```sh
cargo run -- box 10 20 30 box.step
cargo run -- fillet-box 10 10 10 1.5 fillet.stl
cargo run -- hollow-box 10 10 10 1.0 hollow.step
cargo run -- bolt-plate 10 8 2 1.5 0.8 plate.step
cargo run -- slice plate.step 1.0 slice.svg
cargo run -- render plate.step view.svg iso
cargo run -- inspect box.step
cargo run -- convert fillet.stl fillet.obj
```

## Verification Gate

```sh
cargo fmt --all -- --check
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace
```

Licensed under `MIT OR Apache-2.0`.
