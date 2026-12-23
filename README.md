# occt-rs

A pure-Rust, zero-dependency, `#![forbid(unsafe_code)]` B-Rep CAD kernel replacing Open CASCADE Technology (OCCT) (`edition = "2024"`, `rust-version = "1.85"`).

## Workspace Crates

| Crate | OCCT Equivalent | Capabilities |
| --- | --- | --- |
| `occt-math` | `TKernel`, `TKMath` | `Point2`/`3`, `Vec2`/`3`, `Dir3`, `Ax1`/`Ax3`, `Trsf` (incl. `from_ax3_to_ax3`), `Quaternion` (`slerp`, `to_trsf`, `from_mat3`), `Trsf::decompose_trs`, `Mat3` (Jacobi eigen), `brent_root`/`golden_section_min`/`solve_linear_nxn`, `BBox2`/`BBox3`, `Tolerance` |
| `occt-core` | `Standard_*`, `Geom` traits | `KernelError`, generational `Id<T>`/`Arena<T>`, `Curve3d`/`Curve2d`/`Surface` traits, `CurveDescriptor`/`SurfaceDescriptor`, `DescriptorCurve`/`DescriptorSurface`, `TransformedCurve3d`/`TransformedSurface`, shared Cox-de Boor NURBS data & evaluator, `TriangleMesh` |
| `occt-geom` | `TKG2d`, `TKG3d`, `IntPatch` | Analytic/conic/2D/swept/offset/trimmed curves & surfaces (`Parabola3d`, `Hyperbola3d`, `Ellipse2d`, `RectangularTrimmedSurface`), NURBS `BSplineCurve3d`/`BSplineSurface` (Boehm, arcs, split, elevate, iso, interp, least-squares fit), `BndLib` bounds, GL4 quadrature, `intersect_surfaces_march`, multi-branch `intersect_surfaces_all`, adaptive `fit_intersection_branch`/`resample_intersection_branch`, `HelixCurve3d`, `surface_principal_curvatures`, spline splitting and arc-length inversion |
| `occt-topo` | `TKBRep`, `BRepCheck`, `TopExp`, `XCAF` | Arena `BRepStore`, `TopExp`, `sew_faces` (with face-orientation propagation and manifold/non-orientable diagnostics), `heal_shell`/`heal_solid` (crack welding, collapsed-edge removal, orientation repair, tolerance clamping, shell diagnostics), `clone_solid`, `Assembly`/`AssemblyNode`/`ColorRgb` tree, validation, adjacency queries, `transform_solid`, patterns, mirror, tolerance analysis and limits |
| `occt-prim` | `TKPrim`, `BRepOffsetAPI`, `BRepFilletAPI` | `MakeBox`, `MakePrism`, `MakeCylinder`, `MakeCone`, `MakeSphere`, `MakeTorus`, `MakeRevol`, `MakeWedge`, `MakeLoft`, `MakePipe` (RMF), `MakeFilletBox`/`ChamferBox`/`HollowBox`, `MakePlateWithHoles`, `MakeRoundedRectPrism`, `MakeChamferPrism`/`FilletPrism`, `MakeHollowCylinder`, `MakeHelixSweep`, `MakeHexPrism`/`HexNut`/`Flange`, `MakeSlotPlate`, `MakeAngleBracket`, `MakeCounterboreWasher` |
| `occt-mesh` | `TKMesh`, `BRepGProp`, `BRepClass3d`, `BRepExtrema` | Adaptive tessellation, `(nu, nv)` seam matching, Eberly hole ear clipping, `MassProperties`, BVH 3-ray classify/`raycast_closest`/`min_distance_between_meshes`, SAT `meshes_intersect`, `analyze_draft_angles`, `mesh_deviation`, `smooth_mesh_taubin`, `section_mesh_by_plane`, `subdivide_mesh_midpoint`, BSP CSG, repair |
| `occt-io` | `TKSTEP`, `TKIGES`, `TKSTL`, `TKHLR` | STEP AP203/AP214/AP242 reader/writer (analytic, NURBS, trimmed NURBS, `BREP_WITH_VOIDS`, multi-solid I/O, `write_step_assembly`, shared protocol headers and `StepDocument::protocol()`), IGES 5.3 reader/writer (Types `100`/`110`/`126`/`128` + wireframe), zero-dep glTF 2.0 embedded Base64 writer, HLR dashed SVG renderer, DXF R12 CAM contour writer, STL/OBJ/PLY, 3MF Core export |
| `occt-bo` | `TKBO`, `ShapeUpgrade` | `boolean_solids_exact` for orthogonal solids, selected cylinders, and box unions with contained protruding cylindrical bosses, mesh-backed booleans (`Fuse`/`Cut`/`Common`, `fuse_all_meshes`, `cut_all_meshes`), `unify_same_domain`, half-space `split_mesh_by_plane`/`split_mesh_to_solids`, and `offset_mesh_shell` |
| `occt-rs` | Facade & CLI | Unified re-exports, watertight `tessellate_solid`, `boolean_solids_unified`, `split_solid_by_plane`, closed-form & principal `GProp`, `pick_solid`, `check_solids_interference`, `solid_deviation`, `slice_solid_by_plane`, `solid_distance`, `face_draft_angle`, `analyze_solid_draft`, zero-dep CLI |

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
cargo run -- cylinder 2 32 tool.step
cargo run -- boolean cut box.step tool.step corner.step
cargo run -- inspect corner.step
cargo run -- fillet-box 10 10 10 1.5 fillet.stl
cargo run -- hollow-box 10 10 10 1.0 hollow.step
cargo run -- bolt-plate 10 8 2 1.5 0.8 plate.step
cargo run -- hollow-cyl 4 2 5 tube.step
cargo run -- spring 3 0.35 1.2 2 spring.ply
cargo run -- hex-nut 2 1 0.5 nut.step
cargo run -- flange 6 2 1 4 6 0.5 flange.gltf
cargo run -- collide nut.step flange.step
cargo run -- slot-plate 20 10 2 12 4 slot.step
cargo run -- angle-bracket 8 12 15 2 bracket.3mf
cargo run -- counterbore-washer 8 2 4 3 1 washer.step
cargo run -- draft slot.step 0 0 1 2
cargo run -- convert slot.step slot.3mf
cargo run -- dxf-slice tube.step 2.5 tube.dxf
cargo run -- principal tube.step
cargo run -- slice plate.step 1.0 slice.svg
cargo run -- render plate.step view.svg iso
cargo run -- inspect box.step
cargo run -- convert fillet.stl fillet.obj
cargo run -- convert box.step box_ap242.step --protocol ap242
```

## Solid operations and interchange

- `intersect_surfaces_all` traces multi-branch surface-surface intersections together with unwrapped per-surface `(u, v)` tracks (`uv1`, `uv2`), and `fit_intersection_branch_with_pcurves` fits synchronized clamped 3D and 2D B-spline p-curves with surface deviation diagnostics.
- `linear_pattern` and `circular_pattern` return the original seed followed by independent transformed copies. The count includes the seed. A circular step of `TAU / count` covers a full turn. `mirror_solid` returns one reflected copy with outward orientation.
- `face_draft_angle` returns signed radians for a face occurrence from `store.solid_faces(id)?`. As in [OCCT Draft::Angle](https://dev.opencascade.org/doc/refman/html/class_draft.html), planes accept any direction, while cylinders and cones require axial pull. `analyze_solid_draft` and the CLI take a threshold in degrees and count tessellated triangles, including a separate degenerate count.
- `collide` tests for interior interference between closed, outward-wound meshes. Contact alone is excluded. Curved surfaces and narrow clearances depend on tessellation and tolerance.
- `read_step_assembly` and `cargo run -- assembly input.step` expose nested part occurrences and placements (including per-instance `CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM` colors and multiple representations per product). `read_step_assembly_with_attributes` and `write_step_assembly_with_attributes_in_unit` round-trip face colors, per-instance face colors, layers, and material designations (with density). `read_step_solids` expands occurrences into world coordinates in millimetres. Combined mesh properties count overlapping volume once per part.
- STEP exchange supports AP203 (`CONFIG_CONTROL_DESIGN`), AP214 (`AUTOMOTIVE_DESIGN`, default), and AP242 (`AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF`). `StepProtocol` selects the schema and application context, `parse_step` preserves the raw `FILE_SCHEMA` and exposes `StepDocument::protocol()`, and every writer has a protocol-aware variant (`write_step_solid_with_protocol`, `write_step_solids_with_protocol`, `write_step_assembly_with_protocol`, `write_step_from_mesh_with_protocol`, `write_step_nurbs_*_with_protocol`, `write_step_trimmed_nurbs_with_protocol`), and the B-spline reader accepts `B_SPLINE_*_WITH_KNOTS`, `BEZIER_*`, `QUASI_UNIFORM_*`, and `UNIFORM_*` curves and surfaces (including rational complex entities). The CLI accepts `--protocol ap203|ap214|ap242` on `convert`, `boolean`, and primitive/model builders when writing STEP files.
- `cargo run -- convert input.step output.step --unit in` converts analytic STEP assemblies and solids with 17 significant digits (`{:.16E}`). Output units are `mm` (default), `cm`, `m`, `in` and `ft`. Assembly conversion preserves supported hierarchies, names, rigid placements, solid colours, face colors, layers, and materials. The writer emits `PRESENTATION_STYLE_BY_CONTEXT` alongside legacy occurrence overrides. The reader decodes STEP sRGB into linear `ColorRgb`. See [Wave 19](TASKS.md#wave-19) for remaining OCP and exact-boolean follow-ups.
- `cargo run -- boolean cut a.step b.step result.step` accepts one solid per input and supports `cut`, `fuse` and `common`. `boolean_solids_exact` uses floating-point tolerances on axis-aligned orthogonal solids, convex and non-convex planar polyhedra (including face-touching `Fuse`, multi-plane oblique `Cut`, cavities, and chained operations via iterative polygon BSP), vertical cylinder through-bores/blind holes/coaxial unions, sealed cylindrical cavities, partial/full perimeter side cuts (including vertex crossings and multi-arc cuts), parallel eccentric cylinders (including end-contact `Fuse`/`Cut`/`Common`), double-ended eccentric shafts, oblique-plane mitered cylinders (analytic split `Ellipse3d`), and equal-radius or unequal-radius (`R > r`) cylinders whose axes intersect orthogonally or obliquely with all caps clear of the intersection (`B_SPLINE_CURVE_WITH_KNOTS` saddle seams). STEP-imported ellipse extrusions and revolutions (swept faces without an analytic descriptor) go through the general engine via their exact rational B-spline data. Unsupported intersections return an error without tessellation. An empty result returns zero solids through the API and a CLI error without writing a file.
- Freeform STEP booleans accept a rectangular polynomial B-spline height field and an axis-aligned box in a common frame. The height field uses a clamped spline lid with positive affine X/U and Y/V, four vertical planar walls, a flat base, and four full isoparametric lid edges. Planar faces can use analytic planes or monotone ruled polynomial splines with matching isoparametric seams. A box that spans the full height can intersect any rectangular part of the lid or cut across the full X or Y extent. Narrow through-cuts may return two solids. Unions support separated shapes, certified containment, and a box extending the entire flat base. Cuts producing an interior pocket and general intersections of two spline solids remain unsupported. The resulting spline and its seams retain their analytic STEP representation.
- Side cuts support partial or full height, transverse vertex crossings, and multi-arc through-cuts yielding multiple closed manifold solids with trimmed cylindrical walls. Tangent wall/vertex boundaries remain rejected. The mass properties printed by `inspect` use tessellation.
- General surface intersections use `intersect_surfaces_all` to find every connected branch, including closed loops and trimmed-boundary arcs, and `fit_intersection_branch` to convert sampled branches into clamped B-splines with adaptive control-point escalation and deviation diagnostics. See [Wave 20](TASKS.md#wave-20) and [Wave 21](TASKS.md#wave-21).
- [3MF Core](https://github.com/3MFConsortium/spec_core/blob/master/3MF%20Core%20Specification.md) export stores a single mesh object in a ZIP32 package. The CLI welds shared seams. When calling `io::write_3mf` directly, pass a closed indexed mesh, e.g. `mesh::weld_mesh_vertices(&triangles, Tolerance::STANDARD)`. Edge checks do not detect self-intersections.

## Verification Gate

```sh
cargo fmt --all -- --check
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace
```

For an external check, run `python scripts/verify_ocp_interop.py` with OCP available in Python (tested with `cadquery-ocp` 7.9.3.1). It builds the release CLI, generates temporary STEP files and compares assemblies and Boolean results with OCCT. Use `--optional` to allow a missing OCP package. See [Wave 19](TASKS.md#wave-19) for results and remaining limitations.

Licensed under `MIT OR Apache-2.0`.
