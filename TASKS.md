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

## Wave 10

階段提交 [16743de](https://github.com/stevenke1981/occt-rs/commit/16743de3801683aee376c77fd110e3d5e86475d7) 已推送至 `main`。每個階段結束時，將已驗證的項目連同證據移到驗收表，保留未完成項目和下一步驗收條件。

### 後續驗證

- [x] 共用零件個別顏色、混合單位旋轉組裝、盲孔與階梯軸的 OCP 即時交叉比對已於 [Wave 11](#wave-11) 完成。Wave 10 原本只靠舊式覆寫記錄，OCP 讀回時缺少實例顏色，Wave 11 已修正。

### 階段驗收

| 目標 | 觀察與證據 | 狀態 |
| --- | --- | --- |
| 工作區 | `cargo fmt --all -- --check`、`cargo clippy --workspace --all-targets -- -D warnings`、`cargo test --workspace`、`cargo doc --workspace --no-deps` 全數通過（97 項通過、0 項失敗、3 項手動計時預設略過）；最大 `.rs` 檔 `step_reader.rs` 790 行（`< 800`）、0 `unsafe`、9 個 crate / 0 外部依賴。 | PASS |
| 組裝與單位 | [wave10_step.rs](crates/occt-rs/tests/wave10_step.rs) 7 項通過：覆蓋共用零件、巢狀旋轉和平移、繼承色、五種長度單位、混合表示與無效參照。先前 `16743de` 已以 OCP 7.9.3.1 驗收 3 實例共用定義（49,161.192 mm³）。 | PASS |
| 共用零件個別顏色 | `step_asm.rs` 改以 `SolidId` 作為定義鍵值；不同實例顏色輸出單一 `MANIFOLD_SOLID_BREP` 與 `CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM` 覆寫。`shared_part_preserves_per_instance_colors_and_single_definition` 驗證紅／藍／無色三實例往返共用單一 `SolidId`，保留個別顏色、名稱與座標。 | PASS |
| 多重表示與屬性 | `step_reader/tree.rs` 與 `step_reader/attrs.rs` 支援單一產品多個形狀表示並依實體 ID 去重（不重複計入實體），新增 `read_step_assembly_with_attributes` 擷取 `ADVANCED_FACE` 面色、覆寫色、`PRESENTATION_LAYER_ASSIGNMENT` 圖層與 `MATERIAL_DESIGNATION` 材質。`multiple_product_representations_and_attributes_do_not_duplicate` 通過。 | PASS |
| STEP 精度與混合單位 | `step_brep.rs` 浮點輸出精度由 `{:.15E}` 升級至 `{:.16E}`（17 位有效十進位數字，完整往返 IEEE 754 `f64`）。`adjacent_float_thin_box_roundtrips_in_millimetres` 驗證 `1e12` 相鄰浮點薄盒往返不塌縮；`mixed_unit_rotated_assembly_inch_parent_mm_child` 驗證父英吋、子毫米旋轉組裝世界座標、半徑（5 mm）與體積正確。 | PASS |
| 精確布林 | [wave10_boolean.rs](crates/occt-rs/tests/wave10_boolean.rs) 7 項通過：新增 `exact/blind.rs` 支援方盒頂／底單端盲孔，`exact/round.rs` 擴充同軸盲孔與不同半徑階梯軸／凸緣聯集（以 `MakeRevol` 產生精確 `Plane` + `Cylinder`，無網格回退；封閉同軸內腔回傳 `UnsupportedOperation`）。先前 `16743de` 已以 OCP 比對 10 個正交／通孔／同軸案例（差異 `< 1e-7`）。 | PASS |
| 一般相交與大模型 | [wave10_general.rs](crates/occt-rs/tests/wave10_general.rs) 3 項通過：覆蓋斜向平面截切橢圓與水密分割、圓柱穿越側壁（並修正 `occt-mesh/src/repair.rs` `MAX_TJUNC_PASSES` 16 → 64 消除長直線 T-junction 裂縫）、以及非同軸正交圓柱交線追蹤與 Steinmetz 體積。 | PASS |
| 效能量測與可重現腳本 | Windows x86-64 MSVC，i7-11800H，rustc 1.95.0。`cargo test -p occt-rs --release --test wave10_timing -- --ignored --nocapture`：固定 STEP 單盒文字 16-digit（9,254 B）`195,365 ns/op` vs 15-digit（9,104 B）`183,270 ns/op`；`exact cut` `341,140 ns/op` vs `mesh unified cut` `1,095,700 ns/op`；12-step 偏移梳狀正交差集（`49×49×27 = 64,827` 單元，12 實體、101 面）耗時 `62.23 ms`，暫不急需稀疏分割。新增選用 [scripts/verify_ocp_interop.py](scripts/verify_ocp_interop.py) 維持 Rust 工作區零外部依賴。 | PASS |
| 獨立複查 | `16743de` 階段已複查組裝、單位與布林；本輪額外確認並修復 `{:.15E}` 相鄰浮點碰撞與 `MAX_TJUNC_PASSES` 裂縫。 | PASS |

## Wave 11

基準為 [6092301](https://github.com/stevenke1981/occt-rs/commit/6092301ef802497dfdc870d9bd1fd8c5d175a918)。在 Windows x86-64 MSVC、Intel Core i7-11800H、rustc 1.95.0、Python 3.12 和 OCP 7.9.3.1 驗證。OCP 僅用於外部比對。

### 階段驗收

| 目標 | 觀察與證據 | 狀態 |
| --- | --- | --- |
| 工作區 | README 的 fmt、Clippy、工作區測試及 `cargo doc --workspace --no-deps` 均成功。103 項通過，0 項失敗，4 項手動計時預設略過。離線 Cargo metadata 顯示 9 個工作區套件，無外部相依。最大 Rust 檔案 790 行。 | PASS |
| XCAF 實例顏色 | [wave11_step.rs](crates/occt-rs/tests/wave11_step.rs) 驗證兩種實例樣式、重疊定位、預定義色、失效參照與重試。讀寫時轉換線性 RGB 和 STEP sRGB。OCP 產生紅、藍、無色三個實例，經 CLI 轉成英吋後，STEPCAF 讀回同一零件定義、各自的名稱、顏色與位置。 | PASS |
| STEP 混合單位 | 英吋父組裝將毫米圓柱繞 Z 軸轉 90°。轉檔前後的世界質心為 (50.8, 25.4, 10) mm，體積 500π mm³，表面積 250π mm²。`FileUnits` 另核對英吋與毫米輸出宣告。 | PASS |
| 精確側壁差集 | [wave11_boolean.rs](crates/occt-rs/tests/wave11_boolean.rs) 檢查四角、四側、長短圓弧的 STEP 往返、圓柱角域和網格水密性。原先失敗的 10 mm 方盒與原點半徑 2 mm 圓柱切削，讀回 7 面、封閉且水密，OCP 體積 968.584073 mm³，表面積 585.132741 mm²。 | PASS |
| OCP 交叉比對 | `python scripts/verify_ocp_interop.py` 共 20/20 項通過，含上述兩組組裝及 18 組布林。以 BRepCheck 檢查實體，並與 BRepAlgoAPI 比對體積、面積與質心，絕對容差 1e-7，相對容差 1e-9。隔離 OCP 後，預設模式回傳 1，`--optional` 明示 SKIP 並回傳 0。 | PASS |
| 側壁差集效能 | `cargo test -p occt-rs --release --test wave11_boolean -- --ignored --nocapture`。同一半圓側槽含建構，暖機後 21 批、每批 5 次的中位數。既有統一網格差集 4,106,200 ns/op，精確差集 31,820 ns/op。兩條路徑產生的幾何精度不同。 | PASS |
| 組裝讀取效能 | 同一份 19,981 B、3 實例的 OCP STEP，以兩版 release CLI 交替執行 `assembly`，包含程序啟動及讀檔。暖機後 21 批、每批 5 次的中位數，基準 5.869 ms/op，Wave 11 為 6.167 ms/op。基準漏讀個別顏色，此數值無法單獨歸因於解析器。 | PASS |
| 獨立複查 | 分別複查 Rust、Python 驗證腳本與整合結果。補強了輸出單位宣告檢查及線性 RGB 轉換，最終複查重跑工作區驗證並核對 20 項 OCP 結果。 | PASS |

### 未完成事項

以下項目已於 [Wave 12](#wave-12) 實作或留作後續階段（依建議優先順序排列）：

- [x] **XCAF 屬性往返** — 已於 Wave 12 實作並通過 [wave12_step.rs](crates/occt-rs/tests/wave12_step.rs)。
- [x] **側壁相交的其他拓撲** — 局部深度側槽、穿過頂點與多段圓弧已於 Wave 12 實作並通過 [wave12_notch.rs](crates/occt-rs/tests/wave12_notch.rs)（相切邊界維持明確拒絕）。
- [x] **一般精確布林（側切交集／聯集與非同軸平行圓柱）** — 已於 Wave 12 實作並通過 [wave12_notch.rs](crates/occt-rs/tests/wave12_notch.rs) 與 [wave12_round.rs](crates/occt-rs/tests/wave12_round.rs)。
- [x] **大型組裝量測** — 已於 Wave 12 新增 [wave12_timing.rs](crates/occt-rs/tests/wave12_timing.rs) 並完成行程內解析／拓撲／屬性時間與峰值記憶體量測。

## Wave 12

基準為 [be29294](https://github.com/stevenke1981/occt-rs/commit/be29294272b791e72365f2e1beec8397d70905a0)。於 Windows x86-64 MSVC、Intel Core i7-11800H、rustc 1.95.0 驗證；本機 Python 環境目前未安裝 `OCP`（`C:\Users\steven\AppData\Local\Programs\Python\Python310` 無 `OCP`，`Python312` 無執行檔），故 Wave 12 尚未重跑即時 OCP 7.9.3.1 交叉比對。

### 階段驗收

| 目標 | 觀察與證據 | 狀態 |
| --- | --- | --- |
| 工作區 | `cargo fmt --all -- --check`、`cargo clippy --workspace --all-targets -- -D warnings`、`cargo test --workspace`、`cargo doc --workspace --no-deps` 全數通過（111 項通過、0 項失敗、5 項手動計時預設略過）；最大 `.rs` 檔 `step_reader.rs` 791 行（`< 800`）、0 `unsafe`、9 個套件 / 0 外部依賴。 | PASS |
| XCAF 屬性往返 | `step_asm.rs` 新增 `write_step_assembly_with_attributes_in_unit`，`step_brep.rs` 追蹤 `ADVANCED_FACE` ID，`step_reader/attrs.rs` 補 `StepMaterial`（含密度），`main.rs` 轉檔保留屬性。[wave12_step.rs](crates/occt-rs/tests/wave12_step.rs) 驗證共用零件之面色、逐實例面色、圖層與材質往返不重複。 | PASS |
| 側壁相交與多段圓弧 | `exact/notch.rs` 與 `exact/notch/multicommon.rs` 支援局部深度側槽（`Cut`/`Common`/`Fuse`）、橫向頂點穿過、以及四段多弧貫穿切削（產生 4 個封閉流形角塊）；`occt-rs/src/lib.rs` 避免直線母線覆蓋圓弧邊取樣數。[wave12_notch.rs](crates/occt-rs/tests/wave12_notch.rs) 3 項全過並完成 STEP 往返與水密檢查。 | PASS |
| 平行非同軸圓柱 | `exact/round/eccentric.rs` 支援等高平行非同軸圓柱（等半徑、不等半徑、傾斜平行、內含孔）之精確 `Cut`/`Common`/`Fuse` 與 STEP 往返（內相切與局部深度內含圓柱明確回傳 `UnsupportedOperation`）。[wave12_round.rs](crates/occt-rs/tests/wave12_round.rs) 4 項全過，並同步更新 [wave10_general.rs](crates/occt-rs/tests/wave10_general.rs)（改驗證非平行正交圓柱遭精確路徑拒絕、平行等高非同軸 `Fuse` 精確成功）。 | PASS |
| 大型組裝效能與記憶體 | [wave12_timing.rs](crates/occt-rs/tests/wave12_timing.rs)（release，排除 CLI 啟動，21 批 × 5 次中位數）以單一 420,882 B、6,644 實體、256 實例（3 層、4 色、1 面色、32 實例面色、2 圖層、2 材質）STEP 量測：`parse_step` `4.086 ms/op`、`load_assembly` `3.024 ms/op`、`load_assembly_with_attributes` `2.991 ms/op`；OS `GetProcessMemoryInfo` 峰值 working set `7.42 MB`、峰值 commit `4.91 MB`。 | PASS |

### 後續事項

- [x] **局部深度偏心圓柱與斜向單平面精確切削** — 已於 [Wave 13](#wave-13) 實作並通過 [wave13_exact.rs](crates/occt-rs/tests/wave13_exact.rs)。
- [x] **Wave 12/13 OCP 即時交叉比對** 已在 [Wave 14](#wave-14) 執行。

## Wave 13

基準為 [de2fbd1](https://github.com/stevenke1981/occt-rs/commit/de2fbd1)。於 Windows x86-64 MSVC、Intel Core i7-11800H、rustc 1.95.0 驗證；本機 Python 3.10 未安裝 `OCP`（且 `Python312` 目錄無執行檔），故即時 OCP 7.9.3.1 交叉比對仍待外部環境重跑。

### 階段驗收

| 目標 | 觀察與證據 | 狀態 |
| --- | --- | --- |
| 工作區 | `cargo fmt --all -- --check`、`cargo clippy --workspace --all-targets -- -D warnings`、`cargo test --workspace`、`cargo doc --workspace --no-deps` 全數通過（114 項通過、0 項失敗、5 項手動計時預設略過）；最大 `.rs` 檔 `step_reader.rs` 791 行（`< 800`）、0 `unsafe`、9 個套件 / 0 外部依賴。 | PASS |
| 局部深度偏心圓柱 | [eccentric.rs](crates/occt-bo/src/exact/round/eccentric.rs) 抽出共用 `cyl_wall` / `cap_face`，新增 `blind_hole`（頂／底盲孔）與 `protruding_boss`（頂／齊平底／底凸台與反向參數順序）。[wave13_exact.rs](crates/occt-rs/tests/wave13_exact.rs) 與 [wave12_round.rs](crates/occt-rs/tests/wave12_round.rs) 驗證流形閉合、2 個 `CYLINDRICAL_SURFACE`、傾斜平行框架、STEP 往返與體積正確；封閉偏心內腔維持明確回傳 `UnsupportedOperation`。 | PASS |
| 凸多面體與斜向精確切削 | 新增 [oblique.rs](crates/occt-bo/src/exact/oblique.rs)（Sutherland-Hodgman 半空間裁切與共享邊重建），支援任意 3D 方位凸多面體 `Common`、單平面斜切 `Cut`（斜接／倒角）與不相交／內含 `Fuse`。[wave13_exact.rs](crates/occt-rs/tests/wave13_exact.rs) 驗證 45° 斜切方盒（5 面、體積 500 mm³、質心 `(10/3, 5, 10/3)` mm）、方盒與楔形 `Common`、不相交／重疊傾斜 `Fuse` 處理及 STEP 往返（無 `FACETED_BREP`）。 | PASS |
| 相切邊界與 OCP 腳本 | `external_wall_tangency_is_regularized_empty` 驗證外相切正則化空交集／無損差集；內相切維持拒絕不回歸。[verify_ocp_interop.py](scripts/verify_ocp_interop.py) 擴充 Wave 12/13 側槽、偏心圓柱與 45° 斜切案例（並修正 `gp_Vec` 與 `ecc_eq` 中心座標），`py_compile` 與 `--optional` 略過模式皆 exit `0`。 | PASS |

### 後續事項

- [x] **Wave 12/13 OCP 即時交叉比對** 已在 [Wave 14](#wave-14) 執行。
- [x] **進階精確布林** 多平面斜切、非等高偏心圓柱、雙端凸出軸與等半徑相交圓柱已在 [Wave 14](#wave-14) 驗證。

## Wave 14

基準 `492c417`。Windows x86-64 MSVC、Intel Core i7-11800H、Rust 1.95.0、Python 3.12、cadquery-ocp 7.9.3.1。

| 目標 | 觀察與證據 | 狀態 |
| --- | --- | --- |
| 工作區 | fmt、Clippy（所有目標，警告視為錯誤）、workspace 測試、文件建置皆成功。125 項通過，6 項手動計時預設略過。9 個套件，0 外部依賴，最大 Rust 檔 773 行。 | PASS |
| OCCT / OCP | [verify_ocp_interop.py](scripts/verify_ocp_interop.py) 實跑 61/61，含 4 組 XCAF 與單位案例、57 組布林。檢查共用零件、材質密度、圖層、面色、逐實例顏色及 STEP 目標面、混合單位、實體數、有效性、體積、面積和質心。 | PASS |
| 多平面斜切 | [wave14_convex.rs](crates/occt-rs/tests/wave14_convex.rs) 與 OCP 驗證凹形結果、分離實體和封閉內腔，內腔差集 988 mm³。 | PASS |
| 偏心及交叉圓柱 | [wave14_round.rs](crates/occt-rs/tests/wave14_round.rs) 驗證非等高側壁橫交及雙端凸出軸。[wave14_steinmetz.rs](crates/occt-rs/tests/wave14_steinmetz.rs) 驗證等半徑、軸線相交且端面避開交區的三種布林。三維交線為解析橢圓，STEP 的 UV 曲線使用分段七次 B-Spline 近似。另測 1° 淺角弦誤差、完整斜切圓柱的分段橢圓與水密性。 | PASS |
| 布林效能 | release，半徑 2 mm、高 12 mm 正交圓柱 Common，預熱後各 21 次中位數。排除輸入建構及輸出驗證，既有網格 unified 32.7169 ms，解析路徑 0.0147 ms。兩者輸出精度不同，數據限這組幾何。 | PASS |
| 組裝效能 | [wave12_timing.rs](crates/occt-rs/tests/wave12_timing.rs) 同一 420,882 B、256 實例檔，release 交替 7 個程序，各 21 批 × 5 次，取中位數。重用實體索引後程序峰值 working set 中位數 8,032,256 → 7,839,744 B。一般載入 3.283 → 3.927 ms，含屬性 3.274 → 3.915 ms，未觀察到加速。 | PASS |
| Rust 1.85 | 已移除審查發現的 let chain 語法。此機只有 1.95.0，尚未以最低版本執行。 | NOT_RUN |

### 後續事項

- [x] Rust 1.85 全工作區測試、組裝載入效能、多面體 Fuse、封閉圓柱內腔與奇數細分已於 [Wave 15](#wave-15) 驗證。仍待處理的案例列於下方。

## Wave 15

基準 [083988f](https://github.com/stevenke1981/occt-rs/commit/083988f)。Windows x86-64 MSVC，Intel Core i7-11800H。

| 目標 | 觀察與證據 | 狀態 |
| --- | --- | --- |
| 最低版本與工作區 | Rust 1.85.0 首次執行發現 `bounds.rs` 球面包圍盒仍使用不相容語法。修正後 1.85.0 的 `cargo test --workspace --locked --offline` 和 1.95.0 的 `cargo test --workspace` 各 125 項通過、6 項手動計時預設略過。1.95.0 的 fmt、全目標 Clippy 與文件建置通過。9 個套件、0 外部依賴，最大 Rust 檔 787 行。 | PASS |
| 斜向凸多面體 | [fragments.rs](crates/occt-bo/src/exact/oblique/fragments.rs) 保留兩側外露片段，重疊的同向共平面只取一次。旋轉盒雙向 Fuse 體積皆為 1262.584648 mm³，任意軸傾斜盒 Fuse 為 1167.638155 mm³。 | PASS |
| 圓柱內腔與內切 | 盒內、同軸與偏心圓柱密閉內腔採反向內殼。內切圓柱支援包含聯集、交集與切除較小被包含實體。會造成非流形接觸線的切孔仍拒絕。 | PASS |
| 取樣 | [wave14_steinmetz.rs](crates/occt-rs/tests/wave14_steinmetz.rs) 先重現 9 段只得到 28 個三角形，修正後 32 個，3、7、9、10、11 段均水密。整圈上限 1 或 2 及無效上下限回傳參數錯誤。 | PASS |
| STEP 與外部驗證 | [wave12_step.rs](crates/occt-rs/tests/wave12_step.rs) 驗證一般與含屬性讀取的組裝樹一致，保留非法密度錯誤。[verify_ocp_interop.py](scripts/verify_ocp_interop.py) 使用 Python 3.12 和 cadquery-ocp 7.9.3.1 實測 72/72，包含 4 組組裝及單位、68 組布林。 | PASS |
| 獨立審查 | Rust 與 Python 變更已審查，細分上限過低的缺陷修正後複審通過。 | PASS |

### 效能

Rust 1.95.0 release，基準與本次版本各預熱一次後，交替執行 7 次取中位數。相同 [組裝測試](crates/occt-rs/tests/wave12_timing.rs) 每次 21 批 × 5 次，420,882 B、256 實例。一般載入省去面索引、圖層和材質結果建構，兩條路徑減少座標解析配置及重複解析位姿。一般載入 2.726 → 2.258 ms/op，含屬性 2.734 → 2.304 ms/op，解析文字 4.043 → 4.012 ms/op。先前不同批次的耗時差異不能單獨歸因於索引重用。相同正交圓柱 Common 每次 21 筆，網格路徑 29.214 → 28.040 ms/op，解析路徑 7.4 → 7.3 µs/op。

### 後續事項

- [x] **內切／偏心圓柱端面接觸與斜向共面接觸聯集** — 已於 [Wave 16](#wave-16) 實作並通過 [wave16_contact.rs](crates/occt-rs/tests/wave16_contact.rs) 與 [wave16_poly.rs](crates/occt-rs/tests/wave16_poly.rs)。
- [x] **非凸多面體與連續斜向布林** — 已於 [Wave 17](#wave-17) 實作並通過 [wave17_poly.rs](crates/occt-rs/tests/wave17_poly.rs)。
- [x] **斜向平面截切圓柱與不等半徑交叉圓柱交線／最佳化** — 已於 [Wave 18](#wave-18) 實作並通過 [wave18_exact.rs](crates/occt-rs/tests/wave18_exact.rs)、[mesh_tests.rs](crates/occt-mesh/tests/mesh_tests.rs) 與 [wave18_timing.rs](crates/occt-rs/tests/wave18_timing.rs)。

## Wave 18

基準 `eb3d09f`。Windows x86-64 MSVC、Intel Core i7-11800H、rustc 1.95.0（靜態稽核確認無 Rust 1.85 不相容之 `let` chains）；本機 Python 3.10 未安裝 `OCP`，故即時 OCP 7.9.3.1 交叉比對仍待外部環境重跑。

| 目標 | 觀察與證據 | 狀態 |
| --- | --- | --- |
| 工作區 | `cargo fmt --all -- --check`、`cargo clippy --workspace --all-targets -- -D warnings`、`cargo test --workspace`、`cargo doc --workspace --no-deps` 全數通過（133 項通過、0 項失敗、7 項手動計時預設略過）；最大 `.rs` 檔 `step_reader.rs` 787 行（`< 800`）、0 `unsafe`、0 `let` chains、9 個套件 / 0 外部依賴。 | PASS |
| 零堆積配置 BVH（套用外部 patch） | 套用使用者提供之 `occt-rs-9f2f3e9-bvh.patch` 至 [bvh.rs](crates/occt-mesh/src/bvh.rs)：以固定容量堆疊 `Traversal<T>`（65 slots）取代查詢期間 `Vec` 配置、緊縮 `nodes` 預配置容量，並新增 `MeshBvh::closest_triangle` 回傳 `(point, dist_sq, triangle_index)`。[mesh_tests.rs](crates/occt-mesh/tests/mesh_tests.rs) 驗證正確性。 | PASS |
| 斜向截切圓柱（解析 `ELLIPSE`） | 新增 [miter_cyl.rs](crates/occt-bo/src/exact/miter_cyl.rs) 並接線至 [exact.rs](crates/occt-bo/src/exact.rs)，支援以凸多面體單一斜向平面截切完整圓柱（`Cut`/`Common`、雙向運算元順序），輸出精確 `Plane` + `Cylinder` + 分段 `Ellipse3d`（無網格回退）。[wave18_exact.rs](crates/occt-rs/tests/wave18_exact.rs) 驗證 45° 與 30° 截切、STEP 往返（保留 2 條 `ELLIPSE`）與體積正確。 | PASS |
| 不等半徑／異面圓柱交線追蹤 | [wave18_exact.rs](crates/occt-rs/tests/wave18_exact.rs) 驗證 `intersect_surfaces_march` 對正交不等半徑（`r=3, 1.5`）及異面偏移（`y=1.0`）圓柱追蹤交線（所有採樣點誤差 `< 1e-4`）。 | PASS |
| 效能量測（Release） | [wave18_timing.rs](crates/occt-rs/tests/wave18_timing.rs)：`MeshBvh::closest_triangle`（4,512 三角形）**`507 ns/query`**；連續 3 次斜向精確布林（`Fuse -> Cut -> Cut`，含非凸多邊形 BSP）**`632 µs/op`**。 | PASS |

### 後續事項

- [ ] **Wave 16–19 OCP 即時交叉比對**：[verify_ocp_interop.py](scripts/verify_ocp_interop.py) 已擴充 Wave 16–19 案例（端面接觸偏心圓柱、共面旋轉盒、置中斜切圓柱與不等半徑正交／斜交圓柱）；待於安裝 `cadquery-ocp` 7.9.3.1 的環境實測。
- [x] **不等半徑交叉圓柱之完整精確 B-Rep 構築** — 已於 [Wave 19](#wave-19) 實作（支援正交與斜交 $R > r$ 圓柱，`B_SPLINE_CURVE_WITH_KNOTS`）並通過 [wave19_tee.rs](crates/occt-rs/tests/wave19_tee.rs)；異面偏移（skew-axis）與端面裁切仍列於 Wave 19 後續事項。

## Wave 19

基準 `0440791`。Windows x86-64 MSVC、Intel Core i7-11800H、rustc 1.95.0（`clippy::incompatible-msrv` 通過 `rust-version = "1.85"` 檢查，靜態稽核確認無 `let` chains）；本機未安裝 `OCP` 與 Rust 1.85.0 toolchain，故即時 OCP 7.9.3.1 交叉比對與 1.85 實機建置仍待外部環境重跑。

| 目標 | 觀察與證據 | 狀態 |
| --- | --- | --- |
| 工作區 | `cargo fmt --all -- --check`、`cargo clippy --workspace --all-targets -- -D warnings`、`cargo test --workspace`、`cargo doc --workspace --no-deps` 全數通過（138 項通過、0 項失敗、8 項手動計時預設略過）；最大 `.rs` 檔 `step_reader.rs` 787 行（`< 800`）、0 `unsafe`、0 `let` chains、9 個套件 / 0 外部依賴。 | PASS |
| 有界 BVH 查詢（套用外部 patch） | 套用使用者提供之 `occt-rs-0440791-contact14.patch` 至 [bvh.rs](crates/occt-mesh/src/bvh.rs)：新增 `MeshBvh::intersects_ball`、`closest_triangle_within` 與單元測試 `inclusive_cutoff_matches_unbounded`。[section.rs](crates/occt-mesh/src/section.rs) `update_from_vertices` / `update_from_edge_samples` 改用有界距離剪枝（以 `f64::from_bits(r.to_bits() + 1)` 維持 Rust 1.85 相容且避免 `next_up` MSRV 錯誤）。 | PASS |
| 不等半徑交叉圓柱（`B_SPLINE_CURVE_WITH_KNOTS`） | 新增 [tee.rs](crates/occt-bo/src/exact/tee.rs)（共用 `steinmetz.rs` 之 `Tube`/`tube`/`unit`/`axes`/`solid`）並接線至 [exact.rs](crates/occt-bo/src/exact.rs)，支援正交與斜交不等半徑（`R > r`）交叉圓柱之 `Common`、`Cut(big, small)`（genus 1，`V-E+F = 0`）、`Cut(small, big)`（2 獨立實體）與 `Fuse`（無網格回退，雙圓柱鞍線誤差 `< 1e-5`）。[trimmed_cylinder.rs](crates/occt-rs/src/trimmed_cylinder.rs) 新增 `GeneralStrip` 與 `lib.rs` 邊長傳播 / `custom_fracs`，支援含 `BSplineCurve3d` 與分段直線母線側邊之水密曲面三角化（STEP 往返前後結果一致）。 | PASS |
| 測試與 OCP 腳本 | [wave19_tee.rs](crates/occt-rs/tests/wave19_tee.rs) 4 項通過（正交／60° 斜交全布林、水密、`B_SPLINE_CURVE_WITH_KNOTS` STEP 往返、體積誤差 `< 1%`、端面碰撞拒絕、球距測試）。[verify_ocp_interop.py](scripts/verify_ocp_interop.py) 新增 Wave 16–19 案例並通過 `py_compile` 與 `--optional` 檢查（本機輸出 `SKIP OCP is not installed`）。 | PASS |
| 效能量測（Release） | [wave19_timing.rs](crates/occt-rs/tests/wave19_timing.rs)：`MeshBvh::intersects_ball`（4,512 三角形）**`hit=125 ns/query`** / **`miss=4 ns/query`**；`min_distance_between_meshes`（1,472×1,472 三角形）**`1.62 ms`**（`dist=3.5000`）；不等半徑 tee `Common` 解析 **`249 µs/op`** vs 網格聯集 **`27.37 ms`**。 | PASS |

### 後續事項

- [ ] **Wave 16–19 OCP 即時交叉比對**：於安裝 `cadquery-ocp` 7.9.3.1 的環境執行 `scripts/verify_ocp_interop.py` 確認 `B_SPLINE_CURVE_WITH_KNOTS`（無額外 `PCURVE`）與 Wave 16–18 案例是否全數通過 `BRepCheck` 與質量比對。
- [ ] **異面偏移（skew-axis）交叉圓柱與端面裁切**：延伸 `exact/` 支援軸線不共面或端蓋截斷交線之不等半徑圓柱布林。
- [ ] **有界 BVH 進一步應用**：視需求將 `MeshBvh::intersects_ball` 接入網格間窄間隙快速剔除或碰撞預篩選。

## Wave 16

基準 [9f2f3e9](https://github.com/stevenke1981/occt-rs/commit/9f2f3e9)。Windows x86-64 MSVC、Intel Core i7-11800H、rustc 1.95.0（遵守 Rust 1.85 語法，不使用 `let` chains）。

| 目標 | 觀察與證據 | 狀態 |
| --- | --- | --- |
| 工作區 | `cargo fmt --all -- --check`、`cargo clippy --workspace --all-targets -- -D warnings`、`cargo test --workspace`、`cargo doc --workspace --no-deps` 全數通過（128 項通過、0 項失敗、6 項手動計時預設略過）。9 個套件、0 外部依賴、0 `unsafe`。 | PASS |
| 偏心與端面接觸圓柱 | [eccentric.rs](crates/occt-bo/src/exact/round/eccentric.rs) 修正垂直間隙防衛條件（`hi >= lo - eps`），[layered.rs](crates/occt-bo/src/exact/round/layered.rs) 支援橫交端面接觸之正則化 `Cut`（回傳 `a`）、`Common`（空）與 `Fuse`（層狀封閉實體）。[wave16_contact.rs](crates/occt-rs/tests/wave16_contact.rs) 驗證頂／底／雙向順序端面接觸 `Fuse` STEP 往返與水密性，浮空偏心圓柱保持分離，內相切凸出維持明確拒絕。 | PASS |
| 斜向多面體共面／邊／點接觸 | [oblique.rs](crates/occt-bo/src/exact/oblique.rs) 在 `common_faces` 非空且 `< 4` 時（正向面積共面接觸）轉交 `fragments::fuse` 合併；邊與點接觸維持兩獨立實體。[wave16_poly.rs](crates/occt-rs/tests/wave16_poly.rs) 驗證旋轉盒共面（1 實體）、邊／點接觸（2 實體）與 STEP 往返體積 16 mm³。 | PASS |

## Wave 17

基準 `e140552`。Windows x86-64 MSVC、Intel Core i7-11800H、rustc 1.95.0（遵守 Rust 1.85 語法，零 `let` chains）。

| 目標 | 觀察與證據 | 狀態 |
| --- | --- | --- |
| 工作區 | `cargo fmt --all -- --check`、`cargo clippy --workspace --all-targets -- -D warnings`、`cargo test --workspace`、`cargo doc --workspace --no-deps` 全數通過（131 項通過、0 項失敗、6 項手動計時預設略過）。9 個套件、0 外部依賴、0 `unsafe`。 | PASS |
| 非凸多邊形 BSP CSG | 新增 [bsp.rs](crates/occt-bo/src/exact/oblique/bsp.rs)（迭代式堆疊安全多邊形 BSP，內建凹面簡單多邊形耳切分解、共面正／反向真值表與內腔殼自動配對），不經三角網格回退並完整保留 `Plane` + `Line3d`。[wave17_poly.rs](crates/occt-rs/tests/wave17_poly.rs) 驗證連續斜切（`Fuse` → 水平 `Cut` → 0.5 rad 斜切）、L 型凹多面體自等式／內袋接觸聯集／切片分離、以及中空內腔方盒之軸向與 0.6 rad 斜向貫穿裁切（體積 468 mm³）與 STEP 往返。 | PASS |
| `conform` 連通性最佳化 | [fragments.rs](crates/occt-bo/src/exact/oblique/fragments.rs) 之 BFS 連通分量搜尋由逐邊線性掃描（`O(F·E)`）改為預建鄰接表（`O(F + E)`），並共用 `conform_faces` 供 `bsp.rs` 呼叫。 | PASS |

## Wave 20

基準 [f822490](https://github.com/stevenke1981/occt-rs/commit/f822490)。Windows x86-64 MSVC、Intel Core i7-11800H、rustc 1.95.0（遵守 Rust 1.85 語法）。

| 目標 | 觀察與證據 | 狀態 |
| --- | --- | --- |
| 通用多分支曲面交線 | 新增 [surface_intersect.rs](crates/occt-geom/src/surface_intersect.rs)：`intersect_surfaces_all`／`intersect_surfaces_all_with_options` 以三角網格 BVH 粗篩種子、雙向切線行進、閉環偵測、分支去重與殘差檢查，支援任意 `Surface`（含 trimmed surface 邊界裁切）。[wave20_surface_intersect.rs](crates/occt-rs/tests/wave20_surface_intersect.rs) 驗證圓柱－球面兩道閉合圓、B-spline 穹頂－平面封閉交線、半圓柱開放弧與錯誤選項拒絕。 | PASS |
| 工作區 | `cargo fmt --all -- --check`、`cargo clippy --workspace --all-targets -- -D warnings`、`cargo test --workspace` 全數通過。 | PASS |

## Wave 21

基準 `bd9372b`。Windows x86-64 MSVC、Intel Core i7-11800H、rustc 1.95.0。

| 目標 | 觀察與證據 | 狀態 |
| --- | --- | --- |
| 交線分支曲線化 | 新增 [intersection_curve.rs](crates/occt-geom/src/intersection_curve.rs)：`SurfaceIntersectionFitOptions`、`SurfaceIntersectionFit`、`fit_intersection_branch` 與 `resample_intersection_branch`。以 adaptive 控制點數最小平方擬合 clamped B-spline，支援等弧長重採樣、閉合迴圈端點焊接、`max_deviation` 與 `sample_count` 診斷；同時修正 [conics.rs](crates/occt-geom/src/conics.rs) `fit_bspline_curve_least_squares` 的 knot span 參數（`num_ctrl` 而非 `num_ctrl - 1`）。[wave21_intersection_curve.rs](crates/occt-rs/tests/wave21_intersection_curve.rs) 4 項測試通過，封閉圓與開放弧皆在 `1e-4` 內。 | PASS |
| 圓柱橢圓 p-curve 與 tee 精度 | `step_brep/pcurve.rs` 改為一般化圓柱橢圓 p-curve（degree 5 piecewise Bézier Hermite B-spline，含 inner wire 與橢圓自身參數錨定），`step_brep.rs` 支援 `SURFACE_CURVE` 多個 `PCURVE`。[tee.rs](crates/occt-bo/src/exact/tee.rs) `SADDLE_SAMPLES = 128`，`big_z-common-small_x` 體積與面積相對解析積分誤差降至 `< 2e-8`。 | PASS |
| OCP 交叉驗證 | [verify_ocp_interop.py](scripts/verify_ocp_interop.py) 的 `properties()` 改用 adaptive `BRepGProp.VolumeProperties_s`／`SurfaceProperties_s(..., 1e-9)`，避開固定積分在 trimmed cylinder 交線上的 `1e-4` 偏差；完整腳本 exit `0`，全數案例 PASS。 | PASS |
| 工作區 | `cargo fmt --all -- --check`、`cargo clippy --workspace --all-targets -- -D warnings`、`cargo test --workspace` 全數通過；README 更新曲面交線與曲線化能力。 | PASS |

## Wave 22

基準 `ce69227`。Windows x86-64 MSVC、Intel Core i7-11800H、rustc 1.95.0。

| 目標 | 觀察與證據 | 狀態 |
| --- | --- | --- |
| 方盒與凸出圓柱凸台精確聯集 | 新增 [boss.rs](crates/occt-bo/src/exact/round/boss.rs) 並接入 [round.rs](crates/occt-bo/src/exact/round.rs)：支援軸對齊方盒與徑向完全位於盒內、軸向凸出頂面和／或底面的圓柱 `Fuse`（雙向操作數皆可），維持解析 `Plane`、`Cylinder`、共用接縫邊與水密外殼。 | PASS |
| 測試與 OCP 交叉驗證 | [wave22_boss.rs](crates/occt-rs/tests/wave22_boss.rs) 驗證單面／雙面凸台與雙向操作數、拓撲封閉、STEP 保留 `CYLINDRICAL_SURFACE` 並通過往返水密與體積檢查，以及凸出圓柱的 `Cut`／`Common` 保持精確。新增案例至 [verify_ocp_interop.py](scripts/verify_ocp_interop.py)（`box-fuse-top`、`box-fuse-bottom`、`box-fuse-both`、`top-fuse-box`），完整腳本 exit `0`。 | PASS |
| 工作區 | `cargo fmt --all -- --check`、`cargo clippy --workspace --all-targets -- -D warnings`、`cargo test --workspace` 全數通過；README 更新精確布林能力。 | PASS |

## Wave 23

基準 `2671ef6`。Windows x86-64 MSVC、Intel Core i7-11800H、rustc 1.95.0。

| 目標 | 觀察與證據 | 狀態 |
| --- | --- | --- |
| 縫合方向一致化與診斷 | [sewing.rs](crates/occt-topo/src/sewing.rs) 僅對非退化邊追蹤面與邊的合成方向（段階邊組成二部圖），以廣度優先逐連通分量翻轉殼層面參照方向（`Oriented<Face>`）使共用邊方向相反且不變更原輸入面，並回傳 `flipped_faces`、`non_manifold_edges`、`inconsistent_edges`；非定向閉環不會再被誤判為封閉流形。 | PASS |
| 回歸測試 | 新增 [wave23_sewing.rs](crates/occt-rs/tests/wave23_sewing.rs) 驗證反置單一盒面會被翻正且外殼體積維持正向 `+8`、三面共邊回報 `non_manifold_edges == 1`、Möbius 三角剖分回報 `inconsistent_edges == 1` 與正確自由邊數。 | PASS |
| 工作區 | `cargo fmt --all -- --check`、`cargo clippy --workspace --all-targets -- -D warnings`、`cargo test --workspace` 全數通過；README 更新 `occt-topo` 能力說明。 | PASS |

## Wave 24

基準 `b14e08a`。Windows x86-64 MSVC、Intel Core i7-11800H、rustc 1.95.0。

| 目標 | 觀察與證據 | 狀態 |
| --- | --- | --- |
| 拓撲修復與修復 | 新增 [heal.rs](crates/occt-topo/src/heal.rs)：`heal_shell` 與 `heal_solid` 以 `HealOptions` 控制縫合公差、移除焊接後端點重合的塌縮邊、修復面方向、選擇性夾限頂點／邊／面公差，並回報自由邊、非流形邊與方向不一致邊。`heal_solid` 逐殼層修復以保留內腔 `inner_shells`，且不改動原輸入幾何；[tolerance.rs](crates/occt-topo/src/tolerance.rs) 新增殼層級公差夾限輔助函式。 | PASS |
| 回歸測試 | 新增 [wave24_heal.rs](crates/occt-rs/tests/wave24_heal.rs) 驗證小裂縫焊接、塌縮邊移除、破損方向盒面修復與公差夾限、含內腔空心盒的雙殼層保留與體積不變，以及非法選項拒絕。 | PASS |
| 工作區 | `cargo fmt --all -- --check`、`cargo clippy --workspace --all-targets -- -D warnings`、`cargo test --workspace` 全數通過；README 更新 `occt-topo` 修復能力。 | PASS |

## Wave 25

基準 `2135e1e`。Windows x86-64 MSVC、Intel Core i7-11800H、rustc 1.95.0。

| 目標 | 觀察與證據 | 狀態 |
| --- | --- | --- |
| STEP 協定模型與標頭 | 新增 `StepProtocol`（`Ap203`、`Ap214`、`Ap242`）及 `FromStr`／`Display`／`Default`，提供各協定的 `FILE_SCHEMA`、`APPLICATION_CONTEXT`、`APPLICATION_PROTOCOL_DEFINITION` 名稱與年份；`StepDocument` 新增 `file_schema` 並可透過 `protocol()` 辨識來源協定。抽出共用 `write_step_header`，統一所有 STEP 寫入器的標頭格式並保留單引號轉義。 | PASS |
| 全 writer 協定傳遞 | `StepEmitter` 改為 `with_protocol` 並傳遞至 analytic B-Rep、assembly／attributes、NURBS 曲線／曲面、trimmed NURBS 與 faceted mesh；所有既有 API 維持預設 AP214，新增 `*_with_protocol` 變體。`occt-io` 匯出全部新 API。 | PASS |
| CLI `--protocol` | `convert`、`boolean` 與各 primitive／model 建構命令支援 `--protocol ap203|ap214|ap242`，驗證未知協定、非 STEP 輸出搭配 `--protocol`，並在 usage 中說明。 | PASS |
| 回歸測試與 OCP 交叉驗證 | 新增 [wave25_step_protocols.rs](crates/occt-rs/tests/wave25_step_protocols.rs) 4 項測試，驗證協定別名／schema 辨識、三協定 analytic 與 faceted 匯出讀回、assembly 單位往返、CLI `convert`／`boolean`／primitive `--protocol` 與錯誤拒絕。[verify_ocp_interop.py](scripts/verify_ocp_interop.py) 新增 `check_protocols`，以 OCP 讀取三協定輸出並檢查單位轉換、BRepCheck 與體積／面積／質心，完整腳本 exit `0`。 | PASS |
| 工作區 | `cargo fmt --all -- --check`、`cargo clippy --workspace --all-targets -- -D warnings`、`cargo test --workspace` 全數通過；README 更新 STEP 協定說明。 | PASS |

## Wave 26

基準 `4ef8f41`。Windows x86-64 MSVC、Intel Core i7-11800H、rustc 1.95.0。

| 目標 | 觀察與證據 | 狀態 |
| --- | --- | --- |
| STEP B-spline 家族相容性 | [step_nurbs.rs](crates/occt-io/src/step_nurbs.rs) 新增支援 `BEZIER_CURVE`、`QUASI_UNIFORM_CURVE`、`UNIFORM_CURVE`、`BEZIER_SURFACE`、`QUASI_UNIFORM_SURFACE`、`UNIFORM_SURFACE`（含獨立實體與 `RATIONAL_B_SPLINE_*` 複合實體），自動推導標準分段 Bézier／clamped 準均勻／非 clamped 均勻節點向量。 | PASS |
| 解析器強健性 | `extract_complex_parts` 改為引號安全（處理字串內的括號與 `''` 跳脫）；`load_points` 驗證實體類型必須為 `CARTESIAN_POINT`；複合有理實體驗證權重陣列與控制點維度相符。 | PASS |
| 回歸測試 | 新增 [wave26_step_bspline.rs](crates/occt-rs/tests/wave26_step_bspline.rs) 4 項測試，涵蓋 AP203／AP214／AP242 標頭下的單段／雙段 Bézier、準均勻、均勻曲線與曲面、有理複合實體引號括號名稱及無效定義拒絕。 | PASS |
| 工作區 | `cargo fmt --all -- --check`、`cargo clippy --workspace --all-targets -- -D warnings`、`cargo test --workspace` 全數通過。 | PASS |

## Wave 27

基準 `d1cc943`。Windows x86-64 MSVC、Intel Core i7-11800H、rustc 1.95.0。

| 目標 | 觀察與證據 | 狀態 |
| --- | --- | --- |
| 雙曲面 UV p-curve 追蹤與週期展開 | [surface_intersect.rs](crates/occt-geom/src/surface_intersect.rs) 在 `SurfaceIntersectionBranch` 新增與 `points` 一一對齊的 `uv1` 與 `uv2`，於雙向行進與閉環拼接時對週期性曲面（`u`/`v`）進行接縫展開（unwrap），消除 `0 ↔ 2π` 跳躍。 | PASS |
| 2D/3D 同步 B-spline 擬合 | [intersection_curve.rs](crates/occt-geom/src/intersection_curve.rs) 新增 `SurfacePcurveFit`、`SurfaceIntersectionFullFit`、`fit_intersection_pcurve` 與 `fit_intersection_branch_with_pcurves`，並以 chord-length 參數評估 UV 誤差與曲面 3D 回投誤差（`max_surface_deviation`）。 | PASS |
| 回歸測試 | 新增 [wave27_intersection_pcurves.rs](crates/occt-rs/tests/wave27_intersection_pcurves.rs) 3 項測試，驗證圓柱－球面雙閉環（無週期跳躍、兩條 p-curve 與 3D 曲線一致、誤差 `< 1e-3`）、B-spline 穹頂－平面交線雙 p-curve 擬合及無效輸入拒絕。同步更新 `wave21_intersection_curve.rs`。 | PASS |
| 工作區 | `cargo fmt --all -- --check`、`cargo clippy --workspace --all-targets -- -D warnings`、`cargo test --workspace` 全數通過。 | PASS |

## Wave 28

基準 `cd8d600`。Windows x86-64 MSVC、Intel Core i7-11800H、rustc 1.99.0、Python 3.12 與 cadquery-ocp 7.9.3.1（OCP 僅作外部比對）。

| 目標 | 觀察與證據 | 狀態 |
| --- | --- | --- |
| 異面軸不等半徑圓柱 | [tee.rs](crates/occt-bo/src/exact/tee.rs) 延伸至 skew axes（`R > r + \|offset\|`）：`SaddleFrame::eval` 以 `y = offset_n + r cosθ`、`phi_bounds` 以兩端 `asin`、`small_center` 移至小軸最近點；端面間隙界限經推導對 skew 仍成立；`\|offset\| + r >= R` 回退 general engine。[wave28_skew_tee.rs](crates/occt-rs/tests/wave28_skew_tee.rs) 3 項通過（解析積分體積、水密、`B_SPLINE_CURVE_WITH_KNOTS` STEP 往返、正負 offset 對稱、超出兩迴圈範圍時正確或明確拒絕）。 | PASS |
| OCP 交叉驗證 | [verify_ocp_interop.py](scripts/verify_ocp_interop.py) 新增 `big_z`/`small_x_skew` 四案例，exit `0`（common `38.293769`，與 OCCT 一致）。 | PASS |
| 工作區 | `cargo fmt --all -- --check`、`cargo clippy --workspace --all-targets -- -D warnings`、`cargo test --workspace` 全數通過。 | PASS |

## Wave 29

同 Wave 28 環境（rustc 1.99.0、OCP 7.9.3.1）。

| 目標 | 觀察與證據 | 狀態 |
| --- | --- | --- |
| 解析曲線 NURBS 資料 | [descriptors.rs](crates/occt-core/src/descriptors.rs) 新增 `CurveDescriptor::nurbs_curve_data`（Line 為 degree 1、Circle/Ellipse 為每段 ≤90° 的 rational quadratic），`DescriptorCurve` 與 geom `Line3d`/`Circle3d`/`Ellipse3d` 覆寫；[nurbs_data.rs](crates/occt-core/src/nurbs_data.rs) 新增 `extruded_nurbs_surface_data` / `revolved_nurbs_surface_data` tensor helpers 並匯出。 | PASS |
| Swept 曲面載入 | geom `SurfaceOfLinearExtrusion`/`SurfaceOfRevolution` 與 io `ExtrusionSurface`/`RevolutionSurface` 實作 `nurbs_surface_data`（profile 資料須涵蓋曲面參數域），general engine 的 `Surf::from_surface` 不再拒絕 STEP 匯入的 ellipse 拉伸／旋轉面。`swept_data_tests` 2 項驗證 tensor 資料逐點等於解析曲面。 | PASS |
| Ellipse 布林 vs OCCT | 新增 [oracle_ellipse_boolean.py](scripts/oracle_ellipse_boolean.py) 6/6 PASS（prism cut `410.094254` vs OCCT `410.094180`、revolution common `33.703783` 一致）；[wave29_ellipse_boolean.rs](crates/occt-rs/tests/wave29_ellipse_boolean.rs) prism 通過，revolution 標 `#[ignore]`（debug 建置 general-engine NURBS tracing 需數分鐘，release 由 oracle 覆蓋）。對照表同步更新。 | PASS |
| 工作區 | `cargo fmt --all -- --check`、`cargo clippy --workspace --all-targets -- -D warnings`、`cargo test --workspace` 全數通過。 | PASS |

### 後續事項

- [x] Parabola profile 的 extrusion STEP 匯入面可進入布林運算（Wave 30，`r09_imported.rs`）
- [ ] general engine NURBS tracing 在 debug 建置過慢（revolution 案例數分鐘），release 為秒級

## Wave 30

基準 `ca85db8`。Windows x86-64 MSVC、rustc 1.99.0、Python 3.12 與 cadquery-ocp 7.9.3.1（OCP 僅作外部比對）。合併 `round/fillet`、`round/attrs`、`round/bridge`、`round/stress`。

| 目標 | 觀察與證據 | 狀態 |
| --- | --- | --- |
| 邊線圓角與倒角 | [features.rs](crates/occt-rs/src/features.rs) 對選取邊與相切鏈做定值圓角／倒角；非解析曲面的封閉邊環改用滾球 B-spline（偏差 `< 2e-7`）。`r14_*` 測試與 `oracle_features.py`。 | PASS |
| STEP 產品結構與線框 | 顏色（件、面、occurrence）、圖層、材質、驗證屬性寫出與讀回；純曲線 STEP 讀為 wire。`r15_*` 測試、`oracle_step_attributes.py`、`oracle_wires.py`。 | PASS |
| 匯入修復 | `occt-exchange repair`：縫合、T 接點、反向面／迴圈、缺失 seam、重複／微小／狹長面。直線邊改通過焊接頂點；[trim_uv.rs](crates/occt-io/src/trim_uv.rs) 把差一點碰到極點的邊吸附到極點（原本 `1e-7` 縫隙就會讓圓角盒體積偏 `0.1`）。`oracle_repair.py` 29/29、[r16_repair.rs](crates/occt-rs/tests/r16_repair.rs)。 | PASS |
| `occt-forma` | 取代 Forma 3D 的 Python worker：import、export、sew、precision、solid-gaps、intersection。`crosscheck_forma_worker.py` 241 案例：183 一致、40 雙方皆拒絕、18 已註明差異、0 失敗；[r17_forma.rs](crates/occt-rs/tests/r17_forma.rs)。 | PASS |
| 布林壓力測試 | `stress_boolean.py` 160 條隨機布林鏈對 OCCT：596 步一致、0 錯誤；`oracle_forma_exchange.py` 509 項 0 不符。球面 seam p-curve 改用 `[0, 2π)` 的圓參數起點，修正 OCCT 讀成補面的問題。swept 面統一以 `Surface::spline_form` 提供（參數不必與 `point` 一致），取代 Wave 29 在 `nurbs_surface_data` 的做法。 | PASS |
| 工作區 | fmt、clippy `-D warnings` 通過；測試 485 通過、0 失敗，另以 release 執行 44 項 ignored 測試全過。 | PASS |

### 後續事項

- [ ] Forma 的 `shell`／`shell-step`／`shell-audit` 與 Img2CAD 模型仍明確拒絕
- [ ] B-Rep 的非等比縮放與鏡像匯出
- [ ] 修復時不重新擬合曲線邊：頂點偏離超過 `1e-3` mm 會在寫出時拒絕
