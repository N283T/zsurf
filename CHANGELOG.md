# Changelog

## [Unreleased]

### Added

- SES area and volume: skeleton of the free region (SAS circles, exposed
  arcs, probe vertices), exact distance to the free region, closed-form
  convex, toroidal and reentrant patches, certificates for untrimmed tori
  (spindle strip only) and reentrant patches (`W` test), adaptive quadrature
  of trimmed patches over the exact `t*`.
- Per-atom SES area (`--per-atom`).
- Mesh output (`--mesh`, PLY or OBJ) by marching tetrahedra over the exact
  field, vertices projected onto the surface.
- CLI options `--cell`, `--force-trim`, `--naive`, `--reference-grid`.
- `zig build check`: random-cluster comparison against forced trimming and a
  grid volume.
- Lean: probe balls along a ray grow with depth, the membership test
  `|q − o|² < 2 t ⟪w, q − o⟫`, and the closed-form `t*` bound.
- Lean: the torus certificate (a point of the triangle of the two atom
  centres and the probe centre has that probe centre as a nearest
  admissible one), with a Zig test tying it to `p cos ψ ≤ ρ`.

### Changed

- Reentrant patches use the proven tetrahedron certificate (`capInTetra`)
  instead of the `W` scan; trimmed reentrant patches always confirm `t*`
  with the exact field. Same results, slightly more patches integrated,
  faster overall (1UBQ 0.19 s, 4HHB 2.4 s).
- Project scaffold: Zig 0.17 build that imports `ztopo`, minimal CLI with
  `--help` and `--version`.
- `proofs/`: Lean 4 project with the specification of the solvent excluded
  region and its first theorems (van der Waals balls inside it, the region
  inside the solvent accessible union).
