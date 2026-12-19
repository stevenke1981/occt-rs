# occt-rs — Open CASCADE Technology (OCCT) Native Rust Replacement Plan

## 1. Architecture & OCCT Module Mapping

`occt-rs` replaces the C++ Open CASCADE Technology (OCCT) B-Rep CAD kernel with a memory-safe (`#![forbid(unsafe_code)]`), pure-Rust (`edition = "2024"`, zero external dependencies) modular workspace.

| OCCT C++ Toolkit | `occt-rs` Crate | Responsibility |
| --- | --- | --- |
| `TKernel`, `TKMath` (`gp_*`, `Bnd_*`, `Precision`) | `crates/occt-math` | `Point2`/`Point3`, `Vec2`/`Vec3`, `Dir3`, `Ax1`/`Ax2`/`Ax3`, `Trsf` (3x4 rigid/affine), `BBox3`, `Tolerance` |
| `Standard_*`, shared interfaces | `crates/occt-core` | `KernelError` (`#[non_exhaustive]`), generational `Id<T>` + `Arena<T>`, `Curve3d`/`Curve2d`/`Surface` traits, `TriangleMesh`, `TessellationParams` |
| `TKG2d`, `TKG3d` (`Geom_*`, `Geom2d_*`) | `crates/occt-geom` | Analytic curves (`Line3d`, `Circle3d`, `Ellipse3d`, `TrimmedCurve3d`), analytic surfaces (`Plane`, `Cylinder`, `Cone`, `Sphere`, `Torus`), NURBS `BSplineCurve3d` & `BSplineSurface` (Cox-de Boor, derivatives, Boehm knot insertion, Newton projection) |
| `TKBRep`, `TKTopAlgo`, `TKPrim`, `TKBO` | `crates/occt-topo`, `crates/occt-prim` | Arena-backed B-Rep topology (`Vertex`, `Edge`, `Wire`, `Face`, `Shell`, `Solid`, `Compound`), `Orientation`, Euler-Poincaré & manifold validators, exact B-Rep primitive builders (`MakeBox`, `MakeCylinder`, `MakeSphere`, `MakePrism`), analytic boolean/classification foundations |
| `TKMesh`, `TKSTEP`, `TKIGES`, `TKSTL`, `TKHLR`, `TKBO` | `crates/occt-mesh`, `crates/occt-io`, `crates/occt-bo` | Adaptive B-Rep tessellator, BVH distance/classification, plane sectioning, BSP CSG booleans + `unify_same_domain`, STEP AP214, IGES 5.3, SVG HLR renderer, STL/OBJ I/O |
| Unified Facade & CLI | `crates/occt-rs` | Re-exports, watertight seam-matched tessellation, closed-form & mesh `GProp`, `slice_solid_by_plane`, `solid_distance`, zero-dep CLI |

## 2. Multi-Agent Worktree Execution Plan

- **Wave 1 (`foundation`)**: Workspace manifest, `occt-math`, `occt-core` shared contracts, `PLAN.md`, `TASKS.md`, `lanes.json`. Committed to `main`.
- **Wave 2 (3 Parallel Agent Lanes in Isolated Git Worktrees)**:
  - `lane/geom` (`../occt-rs-wt/lane-geom`) → `crates/occt-geom/**`
  - `lane/topo` (`../occt-rs-wt/lane-topo`) → `crates/occt-topo/**`, `crates/occt-prim/**`
  - `lane/mesh-io` (`../occt-rs-wt/lane-mesh-io`) → `crates/occt-mesh/**`, `crates/occt-io/**`
- **Wave 3 (`integration` + Adversarial Review)**:
  - Merge Wave 2 branches into `main` with `--no-ff` after write-surface audit.
  - Implement `crates/occt-rs` integration facade & end-to-end tests.
  - Run zero-context Adversarial Code Review subagent across the integrated kernel, fix any confirmed findings, and clean up worktrees.

## 3. Core Engineering Invariants

1. **Zero `unsafe`**: `#![forbid(unsafe_code)]` across all crates.
2. **Explicit Tolerances**: Every geometric predicate uses `Tolerance` (`confusion = 1e-7`, `angular = 1e-12`, `parametric = 1e-9`).
3. **Generational Arena Topology**: No `Rc<RefCell<...>>` cycles; all B-Rep entities use typed `Id<T>` handles with generation counters.
4. **Offline Buildability**: Pure `std` Rust (`edition = "2024"`) so `cargo test --workspace` runs immediately with zero external registry downloads.
