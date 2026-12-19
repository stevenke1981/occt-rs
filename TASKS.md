# occt-rs Implementation Tasks

- [x] Wave 1: Initialize git repo, architecture plan (`PLAN.md`), lane matrix (`lanes.json`), workspace `Cargo.toml`, `occt-math`, `occt-core`
- [ ] Wave 2 (Parallel Worktrees):
  - [ ] `lane/geom`: Implement `crates/occt-geom` (analytic curves/surfaces + NURBS B-Spline + tests)
  - [ ] `lane/topo`: Implement `crates/occt-topo` & `crates/occt-prim` (Arena B-Rep + Euler/manifold checker + Box/Cylinder/Sphere/Prism builders + tests)
  - [ ] `lane/mesh-io`: Implement `crates/occt-mesh` & `crates/occt-io` (B-Rep tessellator + STL/OBJ/STEP ISO 10303-21 I/O + tests)
- [ ] Wave 3: Merge gate audit (`git diff --stat`), merge Wave 2 lanes into `main`, build `crates/occt-rs` facade & E2E tests
- [ ] Wave 3 Review: Zero-context Adversarial Code Review & fixes
- [ ] Cleanup: Remove merged worktrees & temporary lane branches, verify `worktree_lanes.py status`
