# occt-rs Workspace Rules

Pure-Rust, zero-dependency, `#![forbid(unsafe_code)]` B-Rep CAD kernel (`edition = "2024"`, `rust-version = "1.85"`).

## Toolchain & Verification Gate
- On Windows PowerShell, `cargo` may be absent from default `PATH`; prepend `$env:USERPROFILE\.cargo\bin` before invoking Cargo.
- In PowerShell 5.1, do not use `&&`/`||` and never chain `git commit` after `cargo` checks with `;` alone — check `if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }` after every step.
- Never claim a change compiles or passes without running all three checks cleanly (exit `0`):
  - `cargo fmt --all -- --check`
  - `cargo clippy --workspace --all-targets -- -D warnings`
  - `cargo test --workspace`
- Production code must respect workspace lints (`unsafe_code = "forbid"`, `unwrap_used = "deny"`, `expect_used = "warn"`). `clippy.toml` sets `allow-expect-in-tests = true` for `#[test]` functions, not helper trait impls (e.g., `impl Surface` in `tests/*.rs`) — construct known-valid structs directly or use `.unwrap_or(...)` there.
- Keep `.rs` files under 800 lines; split focused modules when growing.
  - Note: `crates/occt-io/src/step_reader.rs` is at 790 lines — place new assembly/attribute code in `step_reader/tree.rs` or `step_reader/attrs.rs`.

## Architecture & Crate DAG
- Keep dependencies strictly acyclic:
  `occt-math` → `occt-core` → `{occt-geom, occt-topo, occt-mesh, occt-io}` → `occt-prim` → `occt-bo` → `occt-rs`
- `occt-io` depends on `occt-core`, `occt-math`, and `occt-topo` (do not add `occt-io -> occt-geom`).
- Reuse `occt-bo::split_mesh_by_plane` / `occt-mesh::boolean_mesh` for half-space clipping instead of adding a parallel polygon-capping engine.
- Do not duplicate analytic curve/surface types in `occt-prim`; reuse `occt-geom` types directly.
- Expose analytic geometry metadata via `occt-core`'s `CurveDescriptor` / `SurfaceDescriptor` trait methods (`descriptor()`) instead of `Any` downcasting.

## Rust & B-Rep Kernel Invariants
- **`Ax3::from_origin_and_z` XY orientation**: `Dir3::Z.any_orthogonal()` returns `Dir3::Y` (so `y_dir = Dir3::NEG_X`), rotating local X/Y by 90° relative to world XY. Whenever `Circle3d`/`Cylinder` angles must match world `atan2(dy, dx)`, explicitly construct `Ax3 { origin, x_dir: Dir3::X, y_dir: Dir3::Y, z_dir: Dir3::Z }` or `Ax3::try_from_origin_z_x`.
- **Generic handle wrappers**: Never use `#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]` on structs holding `Id<T>` (e.g., `Id<T>`, `Oriented<T>`); implement those traits manually so no spurious bounds are placed on `T`. `Id<T>` intentionally does not implement `Ord` — use `HashSet` or deduplicated `Vec` instead of `BTreeSet`.
- **Negative-determinant transforms (`det < 0`)**:
  - `TransformedSurface::normal` must align with `normalize(du × dv) = sign(det(A)) * normalize(A^{-T}(u × v))` (including pole fallbacks).
  - `transform_solid` must flip `face.orientation` when `det < 0` so mirrored solids retain outward normals and positive signed volume.
  - `SurfaceDescriptor::transformed` returns `Some(...)` only for proper similarities (`det > 0`).
- **Watertight curved-seam tessellation**: Never choose cap segment counts independently of lateral curved faces. Propagate curved-face `nu` counts across shared curved edges (both closed circles and open arcs) in `occt-rs::tessellate_solid`, sampling `k in 0..segs` (reversed via `1.0 - frac`) so cylinders, cones, revolved solids, and filleted prisms remain watertight at any radius.
- **Planar polygon-with-holes ear clipping**: Duplicate bridge vertices sit on zero-width slits; point-in-triangle checks must skip candidates coinciding with triangle corners (`<= DUPLICATE_POINT_SQ_EPS`) to avoid stalling.
- **Euler characteristic with inner wires**: `validate_solid`'s `euler_characteristic` reports `V - E + F`. For solids with inner wire rings (`R`), check `V - E + F - R = 2 - 2g` (e.g., genus-1 hollow prisms and revolved bushings).
- **Revolved profile edge pairing (`MakeRevol`)**: Orient closed `(r, z)` profiles CCW; each incoming segment must consume `e_ring[k]` with effective orientation `Reversed` and each outgoing segment with `Forward` to guarantee manifold `fwd = 1, rev = 1` pairing.
  - Reuse `MakeRevol` for coaxial blind cuts and stepped cylinder unions (`exact/round.rs`). For box blind holes (`exact/blind.rs`), pair inward wall (`Reversed`, wire `[e_lo Fwd, e_seam Fwd, e_hi Rev, e_seam Rev]`) with `+Z` floor disk (`e_lo Fwd`) and `+Z` top inner wire (`e_hi Rev`).
- **BSP CSG T-junction healing**: `find_t_junction_on_tri` splits at most one vertex per triangle per pass; keep `MAX_TJUNC_PASSES` high enough for long collinear cut chains (raised from `16` to `64` in `occt-mesh/src/repair.rs` after lateral cylinder cuts left 14 open edges).
- **Surface-surface marching seeds**: On equal-radius intersecting cylinders (Steinmetz curve), points like `(0, r, 0)` are singular (`n1 × n2 = 0`) and halt `intersect_surfaces_march` after 1 point; seed at a transverse point (e.g., `(1, √3, 1)`).
- **`MakePlateWithHoles::bolt_plate` parameter order**: Signature is `(dx, dy, dz, inset, hole_radius)` (`inset` precedes `hole_radius`).
- **STEP ISO 10303-21 formatting, units & AP214 assemblies**:
  - Always escape single quotes (`'` → `''`) using `escape_step_string` before writing headers or entity names.
  - Format exported `f64` coordinates/dimensions with `{:.16E}` (17 significant digits), not `{:.15E}`, so adjacent floats at large magnitudes (e.g., `1e12`) stay distinct on round-trip.
  - Key assembly part definitions by `SolidId` alone (not `(SolidId, color)`); emit base `STYLED_ITEM('',(),#shape)` plus per-occurrence `CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM('',(#assign),#shape,#base,(#cds))` (5th arg = `style_context`) when occurrence colors differ.
  - `StepLoader::use_units` clears `self.faces` on unit switches, so capture `loader.face_ids()` immediately after each `load_solid` call.
- **IGES 5.3 formatting & geometry**: Every line must be exactly 80 ASCII bytes (`S`/`G`/`D`/`P`/`T` at col 73, 7-digit seq at cols 74..=80). Type `100` circular arcs are strictly XY-plane (`Z = ZT`), so tilted circles must be discretized into Type `110` segments in `write_iges_solid_wireframe`. Type `128` NURBS surfaces order `W` and `P` with U (`i`) varying fastest inside V (`j`).
