# occt-rs Workspace Rules

Pure-Rust, zero-dependency, `#![forbid(unsafe_code)]` B-Rep CAD kernel (`edition = "2024"`, `rust-version = "1.85"`).

## Toolchain & Verification Gate
- On Windows PowerShell, `cargo` may be absent from default `PATH`; prepend `$env:USERPROFILE\.cargo\bin` before invoking Cargo.
- Never claim a change compiles or passes without running all three checks cleanly (exit `0`):
  - `cargo fmt --all -- --check`
  - `cargo clippy --workspace --all-targets -- -D warnings`
  - `cargo test --workspace`
- Production code must respect workspace lints (`unsafe_code = "forbid"`, `unwrap_used = "deny"`, `expect_used = "warn"`). `clippy.toml` sets `allow-expect-in-tests = true` for unit/integration tests.
- Keep `.rs` files under 800 lines; split focused modules when growing.

## Architecture & Crate DAG
- Keep dependencies strictly acyclic:
  `occt-math` → `occt-core` → `{occt-geom, occt-topo, occt-mesh, occt-io}` → `occt-prim` → `occt-rs`
- `occt-io` depends on `occt-core`, `occt-math`, and `occt-topo` (do not add `occt-io -> occt-geom`).
- Do not duplicate analytic curve/surface types in `occt-prim`; reuse `occt-geom` types directly.
- Expose analytic geometry metadata via `occt-core`'s `CurveDescriptor` / `SurfaceDescriptor` trait methods (`descriptor()`) instead of `Any` downcasting.

## Rust & B-Rep Kernel Invariants
- **Generic handle wrappers**: Never use `#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]` on structs holding `Id<T>` (e.g., `Id<T>`, `Oriented<T>`); implement those traits manually so no spurious bounds are placed on `T`.
- **Negative-determinant transforms (`det < 0`)**:
  - `TransformedSurface::normal` must align with `normalize(du × dv) = sign(det(A)) * normalize(A^{-T}(u × v))` (including pole fallbacks).
  - `transform_solid` must flip `face.orientation` when `det < 0` so mirrored solids retain outward normals and positive signed volume.
  - `SurfaceDescriptor::transformed` returns `Some(...)` only for proper similarities (`det > 0`).
- **Watertight curved-seam tessellation**: Never choose cap segment counts independently of lateral curved faces. Propagate curved-face `nu` counts across shared closed curve edges (two-pass matching in `occt-rs::tessellate_solid`) so cylinders, cones, and revolved solids remain watertight at any radius.
- **Planar polygon-with-holes ear clipping**: Duplicate bridge vertices sit on zero-width slits; point-in-triangle checks must skip candidates coinciding with triangle corners (`<= DUPLICATE_POINT_SQ_EPS`) to avoid stalling.
- **Euler characteristic with inner wires**: `validate_solid`'s `euler_characteristic` reports `V - E + F`. For solids with inner wire rings (`R`), check `V - E + F - R = 2 - 2g` (e.g., genus-1 hollow prisms and revolved bushings).
- **Revolved profile edge pairing (`MakeRevol`)**: Orient closed `(r, z)` profiles CCW; each incoming segment must consume `e_ring[k]` with effective orientation `Reversed` and each outgoing segment with `Forward` to guarantee manifold `fwd = 1, rev = 1` pairing.
- **STEP ISO 10303-21 strings**: Always escape single quotes (`'` → `''`) using `escape_step_string` before writing headers or entity names.
