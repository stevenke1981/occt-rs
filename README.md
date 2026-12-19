# occt-rs

A pure-Rust, zero-dependency, `#![forbid(unsafe_code)]` B-Rep CAD kernel replacing Open CASCADE Technology (OCCT) (`edition = "2024"`, `rust-version = "1.85"`).

## Workspace Crates

| Crate | OCCT Equivalent | Capabilities |
| --- | --- | --- |
| `occt-math` | `TKernel`, `TKMath` | `Point2`/`3`, `Vec2`/`3`, `Dir3`, `Ax1`/`Ax3`, `Trsf` (rigid, rotation, mirror, non-uniform scale, inverse, normal inverse-transpose), `Quaternion` (`slerp`, `to_trsf`), `Mat3` (symmetric Jacobi eigensolver), `BBox2`/`BBox3`, `Tolerance` |
| `occt-core` | `Standard_*`, `Geom` traits | `KernelError`, generational `Id<T>`/`Arena<T>`, `Curve3d`/`Curve2d`/`Surface` traits, `CurveDescriptor`/`SurfaceDescriptor`, `DescriptorCurve`/`DescriptorSurface`, `TransformedCurve3d`/`TransformedSurface`, shared Cox-de Boor NURBS data & evaluator, `TriangleMesh` |
| `occt-geom` | `TKG2d`, `TKG3d` | Analytic/2D/swept curves & surfaces (`Ellipse2d`), `OffsetCurve3d`/`OffsetSurface`, NURBS `BSplineCurve3d`/`BSplineSurface` (Boehm knot insertion, arcs, split, degree elevation, isocurves, arc length, curve & grid surface interpolation, uniform abscissa, curve-curve extrema), `BndLib` bounds, GL4 area quadrature, projections, curvature/Frenet, intersections |
| `occt-topo` | `TKBRep`, `BRepCheck`, `TopExp` | Generational arena `BRepStore`, `Vertex`/`Edge`/`Wire`/`Face`/`Shell`/`Solid`/`Compound`, inner-shell validation, `validate_solid_geometry`, adjacency queries, `TopExp`, `make_polygon_wire`/`make_planar_face`, `solid_optimal_bbox`, `sew_faces` (`BRepBuilderAPI_Sewing`), `clone_solid`, immutable `transform_solid` |
| `occt-prim` | `TKPrim`, `BRepOffsetAPI`, `BRepFilletAPI` | `MakeBox`, `MakePrism`, `MakeCylinder`, `MakeCone`, `MakeSphere`, `MakeTorus`, `MakeRevol`, `MakeWedge`, `MakeLoft`, `MakePipe` (RMF), `MakeFilletBox`, `MakeChamferBox`, `MakeHollowBox`, `MakePlateWithHoles` (`bolt_plate`), `MakeRoundedRectPrism`, `MakeChamferPrism`, `MakeFilletPrism`, `MakeHollowCylinder`, `MakeHelixSweep` |
| `occt-mesh` | `TKMesh`, `BRepGProp`, `BRepClass3d`, `BRepExtrema` | Adaptive surface tessellation, explicit `(nu, nv)` seam matching, Eberly hole ear clipping, `MassProperties`, BVH-accelerated 3-ray classification, `raycast_closest`, `min_distance_between_meshes`, `section_mesh_by_plane`, `subdivide_mesh_midpoint`, iterative BSP CSG, vertex welding, T-junction healing, winding repair |
| `occt-io` | `TKSTEP`, `TKIGES`, `TKSTL`, `TKHLR` | STEP AP214 writer & reader (`MANIFOLD_SOLID_BREP`, `BREP_WITH_VOIDS`, analytic + NURBS), IGES 5.3 80-col reader/writer (Types `100`/`110`/`126`/`128` + solid wireframe), HLR SVG renderer (Lambert shading + dashed hidden lines), DXF R12 CAM contour writer, STL/OBJ/PLY (ASCII & binary) |
| `occt-bo` | `TKBO`, `ShapeUpgrade` | Mesh-backed booleans (`Fuse`/`Cut`/`Common`) reconstructed into B-Rep with cavity `inner_shells`, `unify_same_domain` coplanar merging, `boolean_meshes_to_solid_unified`, and half-space plane splitting (`split_mesh_by_plane`, `split_mesh_to_solids`) |
| `occt-rs` | Facade & CLI | Unified re-exports, watertight seam-matched `tessellate_solid`, `boolean_solids_unified`, `split_solid_by_plane`, `solid_mass_properties`, closed-form `solid_analytic_properties`, `principal_properties`, `pick_solid`, `classify_point_in_solid`, `slice_solid_by_plane`, `solid_distance`, and zero-dep `occt-rs` CLI |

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
cargo run -- hollow-cyl 4 2 5 tube.step
cargo run -- spring 3 0.35 1.2 2 spring.ply
cargo run -- dxf-slice tube.step 2.5 tube.dxf
cargo run -- principal tube.step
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
