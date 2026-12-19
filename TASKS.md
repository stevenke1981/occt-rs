# occt-rs Implementation Tasks

- [x] Wave 1: Initialize git repo, architecture plan (`PLAN.md`), lane matrix (`lanes.json`), workspace `Cargo.toml`, `occt-math`, `occt-core`
- [x] Wave 2 (Parallel Worktrees):
  - [x] `lane/geom`: Implement `crates/occt-geom` (analytic curves/surfaces + NURBS B-Spline + tests)
  - [x] `lane/topo`: Implement `crates/occt-topo` & `crates/occt-prim` (Arena B-Rep + Euler/manifold checker + Box/Cylinder/Sphere/Prism builders + tests)
  - [x] `lane/mesh-io`: Implement `crates/occt-mesh` & `crates/occt-io` (B-Rep tessellator + STL/OBJ/STEP ISO 10303-21 I/O + tests)
- [x] Wave 3: Merge gate audit (`git diff --stat`), merge Wave 2 lanes into `main`, build `crates/occt-rs` facade & E2E tests
- [x] Wave 3 Review: Dual Zero-Context Adversarial Code Review & fixes (`gen` keyword in Rust 2024, NURBS guards, cylinder circular cap tessellation, STEP `/* ... */` comments)
- [x] Cleanup: Remove merged worktrees & temporary lane branches, verify `worktree_lanes.py status`, export `occt-rs.zip`
- [x] Wave 4: Fix baseline build & expand kernel capabilities
  - [x] Fix `Oriented<T>` manual trait impls (`occt-topo` build fix), add `clippy.toml` (`allow-expect-in-tests = true`), clean all `rustfmt` & `clippy -D warnings`
  - [x] `occt-math`: `Trsf` inverse/determinant/mirror/similarity/normal-transform/non-uniform-scale helpers, `BBox2`, `BBox3::contains_point`/`is_finite`
  - [x] `occt-core`: `CurveDescriptor`, `SurfaceDescriptor`, `TransformedCurve3d`, `TransformedSurface`
  - [x] `occt-geom`: `Curve2d` implementations (`Line2d`, `Circle2d`, `BSplineCurve2d`), `SurfaceOfLinearExtrusion`, `SurfaceOfRevolution`, `project_point_on_surface`, line-plane/sphere/cylinder intersections, `BSplineSurface::insert_knot_u/v`, `BSplineCurve3d::arc_length`, shared Boehm helper
  - [x] `occt-topo`: `transform_solid` (with mirror orientation flipping), inner-shell validation, `validate_solid_geometry`, `edge_faces`/`vertex_edges` queries, unit tests
  - [x] `occt-prim`: Deduplicate onto `occt-geom`, split into `box_prism.rs`/`curved.rs`/`revol.rs`, add `MakeCone`, `MakeTorus`, `MakePrism::extrude_polygon_with_holes`, `MakeRevol`
  - [x] `occt-mesh`: Eberly polygon-with-holes ear-clipping, explicit `(nu, nv)` surface tessellation, exact-tetrahedron `MassProperties`, 3-ray `classify_point_in_mesh`
  - [x] `occt-io`: Analytic ISO 10303-21 STEP AP214 writer (`write_step_solid` supporting `MANIFOLD_SOLID_BREP`/`BREP_WITH_VOIDS`), `read_step_faceted_mesh`, STEP quote escaping, STL/OBJ non-finite guards
  - [x] `occt-rs`: Watertight seam-matched solid tessellation with inner-wire holes, `solid_mass_properties`, `classify_point_in_solid`, E2E tests (box, large cylinder, cone frustum/apex, torus, sphere, hollow prism, revolved shaft)
- [x] Wave 5 (10-Round Self-Optimization & Evolution):
  - [x] Round 1: Analytic STEP AP214 B-Rep reader (`read_step_solid`) & `occt-core` descriptor evaluators (`DescriptorCurve`/`DescriptorSurface`)
  - [x] Round 2: Shared Cox-de Boor NURBS evaluator in `occt-core` + rational/non-rational NURBS STEP AP214 export/import (`step_nurbs.rs`)
  - [x] Round 3: NURBS circular arcs, `split`, Bézier `elevate_degree`, isocurves `iso_u`/`iso_v`, curvature/Frenet frame, plane-plane & plane-sphere intersections
  - [x] Round 4: `MakeWedge`, `MakeLoft` (`ThruSections`), and RMF parallel-transport `MakePipe`
  - [x] Round 5: Iterative stack-safe BSP CSG boolean engine (`occt-mesh::csg`: `Fuse`, `Cut`, `Common`)
  - [x] Round 6: New `crates/occt-bo` (`TKBO`) crate reconstructing B-Rep solids (with `inner_shells` cavity classification) + T-junction healing (`occt-mesh::repair`)
  - [x] Round 7: Flattened median-split `MeshBvh` accelerating point classification & distance queries, `fix_consistent_winding`, `recompute_vertex_normals`, 27-neighbor `analyze_mesh_quality`
  - [x] Round 8: Shared `(24V, 48E, 26F)` topology builders for `MakeFilletBox`, `MakeChamferBox`, and `MakeHollowBox` (`BREP_WITH_VOIDS`)
  - [x] Round 9: Zero-dep `occt-rs` CLI binary (`box`/`cylinder`/`cone`/`sphere`/`torus`/`fillet-box`/`chamfer-box`/`hollow-box`/`inspect`/`convert`), `fmt::Arguments` STEP writer optimization, and `README.md`
  - [x] Round 10: Adversarial E2E stress tests, `.github/workflows/ci.yml`, `cargo doc --workspace --no-deps`, and full validation gate
- [x] Wave 6 (10-Round OCCT-Aligned Evolution):
  - [x] Round 1: Curve interpolation (`interpolate_bspline_curve`), uniform abscissa sampling, curve-curve extrema (`occt-geom::interp`)
  - [x] Round 2: Analytic `intersect_cylinder_plane` & `intersect_sphere_sphere` (`occt-geom::geom_ext`)
  - [x] Round 3: `TopExp` topology explorer, `make_polygon_wire`, `make_planar_face`, `solid_optimal_bbox` (`occt-topo::explore`)
  - [x] Round 4: `ShapeUpgrade` `unify_same_domain` coplanar face merging & hole wire assignment (`occt-bo::unify`)
  - [x] Round 5: `MakePlateWithHoles` (`bolt_plate`) & `MakeRoundedRectPrism` (`occt-prim::plate`)
  - [x] Round 6: `MakeChamferPrism` & `MakeFilletPrism` (convex & concave corners) + open-arc seam matching (`occt-prim::fillet2d`, `occt-rs`)
  - [x] Round 7: Plane-mesh sectioning (`section_mesh_by_plane`) & BVH minimum distance (`min_distance_between_meshes`) (`occt-mesh::section`, `occt-rs`)
  - [x] Round 8: IGES 5.3 80-column writer & reader for Types `100`/`110`/`126`/`128` (`occt-io::iges`)
  - [x] Round 9: Orthographic/isometric SVG HLR renderer (`occt-io::svg`), split `occt-rs` integration tests, extend CLI (`bolt-plate`, `slice`, `render`)
  - [x] Round 10: Closed-form analytic `solid_analytic_properties` (`occt-rs::gprop`), Wave 6 E2E suite, file-size/`unsafe`/zero-dep audit, docs update & full verification gate
- [x] Wave 7 (10-Round Deep OCCT Evolution & Modularization):
  - [x] Round 1: `Quaternion` (`slerp`, `to_trsf`) & `Mat3` symmetric Jacobi eigensolver (`occt-math::mat`)
  - [x] Round 2: `OffsetCurve3d`, `OffsetSurface`, and tensor-product `interpolate_bspline_surface` (`occt-geom::offsets`)
  - [x] Round 3: `Ellipse2d`, `curve_bbox`/`curve2d_bbox`/`surface_bbox` (`BndLib`), and GL4 `surface_area_quadrature` (`occt-geom::bounds`)
  - [x] Round 4: `sew_faces` (`BRepBuilderAPI_Sewing`) & `clone_solid` (`occt-topo::sewing`)
  - [x] Round 5: `MakeHollowCylinder` & `MakeHelixSweep` (`occt-prim::mech`)
  - [x] Round 6: `MeshBvh::raycast_closest`, `subdivide_mesh_midpoint`, `pick_solid`, and modularized `occt-mesh` tests
  - [x] Round 7: Half-space `split_mesh_by_plane`/`split_solid_by_plane` & `boolean_solids_unified` (`occt-bo::clip`, `occt-rs`)
  - [x] Round 8: PLY ASCII/binary LE I/O, DXF R12 CAM contour writer, IGES 5.3 solid wireframe export (`occt-io`)
  - [x] Round 9: `principal_properties` (`GProp_PrincipalProps`), dashed hidden-line HLR SVG occlusion, CLI upgrades (`hollow-cyl`, `spring`, `dxf-slice`, `principal`, `.ply`, `.igs`)
  - [x] Round 10: Wave 7 E2E suite (`wave7_e2e.rs`), line-count/`unsafe`/zero-dep audit, docs update & full verification gate
- [x] Wave 8 (10-Round Assemblies, Solvers, IntSS, Mechanical CAD & glTF):
  - [x] Round 1: `brent_root`, `golden_section_min`, `solve_linear_nxn` (`occt-math::solver`), and `Trsf::from_ax3_to_ax3`
  - [x] Round 2: `Parabola3d`, `Hyperbola3d`, `fit_bspline_curve_least_squares` (`occt-geom::conics`), deduplicated `solve_linear_system`
  - [x] Round 3: `RectangularTrimmedSurface` & `intersect_surfaces_march` (`IntSS` local Newton + periodic wrap) (`occt-geom::trimmed`)
  - [x] Round 4: XCAF-style `Assembly`/`AssemblyNode`/`ColorRgb` tree & `build_compound` (`occt-topo::assembly`)
  - [x] Round 5: `MakeHexPrism`, `MakeHexNut`, and `MakeFlange` (`occt-prim::fasteners`)
  - [x] Round 6: SAT `meshes_intersect`, `mesh_deviation`, and `smooth_mesh_taubin` (`occt-mesh::analyze`)
  - [x] Round 7: `fuse_all_meshes`, `cut_all_meshes`, and `offset_mesh_shell` (`occt-bo::multi`)
  - [x] Round 8: Zero-dep glTF 2.0 embedded Base64 writer (`occt-io::gltf`) & multi-part STEP AP214 assembly exporter (`occt-io::step_asm`)
  - [x] Round 9: Split `occt-geom/src/lib.rs` tests into `tests/geom_tests.rs`, expose `check_solids_interference`/`solid_deviation`, extend CLI (`hex-nut`, `flange`, `collide`, `.gltf`)
  - [x] Round 10: Wave 8 E2E suite (`wave8_e2e.rs`), line-count/`unsafe`/zero-dep audit, docs update & full verification gate
- [x] Wave 9 (OCCT interoperability and mechanical workflows)
  - [x] Round 1 — quaternion matrix and Euler conversions, TRS decomposition
  - [x] Round 2 — B-spline surface splits, arc-length inversion and continuity
  - [x] Round 3 — `HelixCurve3d` and surface principal curvatures
  - [x] Round 4 — `analyze_solid_tolerance` and `limit_solid_tolerance`
  - [x] Round 5 — slot plate, angle bracket and counterbore washer
  - [x] Round 6 — distinguish contact from interference, reuse BVHs, classify triangle draft
  - [x] Round 7 — linear and circular patterns, mirrored solids
  - [x] Round 8 — explicit multi-solid STEP I/O, OCCT curve wrappers and product roots, 3MF Core writer
  - [x] Round 9 — analytic face draft, solid draft report, CLI builders, multi-solid conversion
  - [x] Round 10 — `crates/occt-rs/tests/wave9_e2e.rs`, interop checks, independent review and docs

### Wave 9 verification

Windows x86-64 MSVC, Intel Core i7-11800H, rustc 1.95.0. OCP and lib3mf were used as external readers for verification only.

| Target | Observation and evidence | Status |
| --- | --- | --- |
| Workspace gate | README commands for fmt, Clippy and tests. 80 tests passed. The ignored timing test ran separately in release mode. | PASS |
| Kernel invariants | Offline Cargo metadata shows 9 workspace packages and zero external dependencies. No unsafe blocks. Largest Rust file under 800 lines. | PASS |
| Draft and placement | `wave9_e2e` checks axial cone values ±0.46364760900080615 rad from OCP 7.9.3.1, plane and cylinder angles, reversal, off-axis errors, pattern centres and signed mirror volume. | PASS |
| Contact and containment | `clearance_contact_and_material_overlap` checks both input orders for a pin through a bore, tangency, penetration and flush contact. Mesh unit tests cover identical and nested boxes. | PASS |
| Interference timing | `cargo test --release -p occt-rs --test wave9_e2e bore_clearance_timing -- --ignored --nocapture`. Median of 21 batches of 20 calls after warmup, 256 × 12 triangles, tessellation excluded. Incoming Wave 9 working tree 250,590 ns/query, final 88,495 ns/query. This measures the bore-clearance case only. | PASS |
| STEP exchange | Two OCP box roots of size 2 × 3 × 4 at X offsets 0 and 10 survived CLI conversion and OCP transfer. Combined volume 48 mm³, centroid (6, 1.5, 2) mm. OCP cylinder and frustum both imported as closed manifolds. OCP BRepCheck accepted the two-box output, slot plate, bracket, washer, cylinder and hollow box. | PASS |
| Slot seams | `multi_step_keeps_order_cavities_slots_and_later_errors` checks watertightness and centroid after reload. The README plate produced 311.028439 mm³ at default tessellation versus 310.867259 mm³ analytically. | PASS |
| 3MF and CLI | lib3mf 2.5.0 strict mode reported no warnings and valid oriented meshes for six exports (two boxes, bracket, washer, sphere, plate directly and via STEP). ZIP CRC, XML and opposite edge pairing also checked. CLI regression covers invalid direction, recovery and preservation of both solids. | PASS |
| Independent review | A separate Rust reviewer inspected the changes and repeated CLI, OCP and package checks, including the corrected slot seam, curved-face bounds and extreme direction scale. | PASS |
