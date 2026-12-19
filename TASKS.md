# occt-rs Implementation Tasks

- [x] Wave 1: Initialize git repo, architecture plan (`PLAN.md`), lane matrix (`lanes.json`), workspace `Cargo.toml`, `occt-math`, `occt-core`
- [x] Wave 2 (Parallel Worktrees):
  - [x] `lane/geom`: Implement `crates/occt-geom` (analytic curves/surfaces + NURBS B-Spline + tests)
  - [x] `lane/topo`: Implement `crates/occt-topo` & `crates/occt-prim` (Arena B-Rep + Euler/manifold checker + Box/Cylinder/Sphere/Prism builders + tests)
  - [x] `lane/mesh-io`: Implement `crates/occt-mesh` & `crates/occt-io` (B-Rep tessellator + STL/OBJ/STEP ISO 10303-21 I/O + tests)
- [x] Wave 3: Merge gate audit (`git diff --stat`), merge Wave 2 lanes into `main`, build `crates/occt-rs` facade & E2E tests
- [x] Wave 3 Review: Dual Zero-Context Adversarial Code Review & fixes (`gen` keyword in Rust 2024, NURBS guards, cylinder circular cap tessellation, STEP `/* ... */` comments)
- [x] Cleanup: Remove merged worktrees & temporary lane branches, verify `worktree_lanes.py status`, export `occt-rs.zip`
