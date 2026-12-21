# Design notes

## Goal

A standalone, single-binary tool for the solvent excluded surface (SES) of
biomolecular structures: its area and enclosed volume (in total and per
atom) and a triangle mesh, computed analytically rather than on a grid, so
the accuracy does not depend on a grid spacing. It builds on ztopo's
regular triangulation and alpha complex instead of growing its own.

## Definition

Atoms are balls `B(a_i, r_i)`; the probe has radius `p > 0`. The free set
is where a probe centre can sit without entering an atom:

    F = { c : |c - a_i| >= r_i + p for every i }

A point `x` is in the solvent excluded region when no probe placed in `F`
covers it:

    X = { x : |x - c| >= p for every c in F }

The SES is the boundary of `X`. The same definitions are the specification
in [`proofs/ZsurfProofs/Spec.lean`](proofs/ZsurfProofs/Spec.lean); the
first theorems there show `B(a_i, r_i) ⊆ X` and that `X` lies inside the
union of the solvent accessible balls `B(a_i, r_i + p)`.

## Pipeline

1. **Input and radii.** ztopo's readers and radius tables
   (`ztopo.input`, `ztopo.radii`).
2. **Skeleton of `∂F`** (`src/skeleton.zig`). For every pair of SAS balls
   `B(a_i, R_i)`, `R_i = r_i + p`, that intersect: the SAS circle, the parts
   of it not covered by a third ball (exposed arcs), and the probe positions
   at their ends (vertices, each touching three balls). `∂F` is made of the
   exposed SAS sphere parts, these arcs and these vertices.
3. **Exact distance to `F`** (`src/field.zig`). `dist(x, F)` for `x` in the
   SAS union is the minimum over exposed spheres (radial projection), exposed
   arcs (nearest point on a circle arc) and vertices. Grids over atoms,
   circles and vertices bound the scan.
4. **SES area and volume** (`src/ses.zig`). The shell `U \ X` between the
   SAS and the SES is split by the nearest point on `∂F`:
   - over an exposed SAS sphere patch: a **convex** sector, never trimmed;
     area `A_i (r_i / R_i)²`, shell `A_i (R_i³ − r_i³) / (3 R_i²)`, with
     `A_i` the exposed SAS area of atom `i` from ztopo;
   - over an exposed arc: a **toroidal** wedge between the contact
     directions, area and shell in closed form in `(θ, ψ)`;
   - over a vertex: a **reentrant** cone spanned by the three contact
     directions, area `Ω p²`, shell `Ω p³ / 3`.

   Along every ray from the skeleton the excluded part starts at the depth
   `t*` (the largest `t` with no point of `F` inside `B(o + t w, t)`), so
   SES area `= ∫ [t* = p] dA` and shell volume `= ∫∫₀^{t*}`. The SES volume
   is the SAS volume (ztopo, exact) minus the shell.
5. **Trimming.** A patch is only integrated numerically when a
   certificate fails:
   - **torus:** a toroidal wedge can only lose area where it crosses the
     axis of its circle (spindle, `ρ < p cos ψ` for some `ψ` of the wedge).
     Directions with `p cos ψ ≤ ρ` keep `t* = p` (proven in
     `proofs/ZsurfProofs/Torus.lean`), so only the strip
     `|ψ| < acos(ρ / p)` is integrated;
   - **vertex:** the cap `v + p w` (`w` in the cone of the three contact
     directions) is untrimmed when it stays inside the tetrahedron of `v`
     and the three atom centres, i.e. `p max_w ⟪w, −n⟫ ≤ h` with `n` the
     unit normal of the centres' plane towards `v` at height `h`
     (`capInTetra`; proven in `proofs/ZsurfProofs/Reentrant.lean`).

   Both certificates come from one identity: for `x` a convex combination
   of the touched centres and the probe centre `c`,
   `Σ λ_k (|y − a_k|² − R_k²) + γ |y − c|² = |y − x|² − |c − x|²`, which is
   `≥ 0` for every admissible `y`, so no admissible centre is nearer to `x`
   than `c`, whatever the other atoms.

   A trimmed patch is integrated on a grid in parameter space (`--cell`)
   refined where `t_u − p` changes sign (`t_u` is `t*` evaluated up to
   `2p`); a leaf keeps the part where the linear interpolant of `t_u − p`
   is non-negative. `t*` comes from closed-form bounds
   `t ≤ |q − o|² / (2 ⟪w, q − o⟫)` over the nearby vertices (and the
   opposite point of a spindle circle), confirmed by one exact distance
   evaluation, with bisection as fallback (the bound and the monotonicity
   of the depth are proven in `proofs/ZsurfProofs/Ray.lean`).
6. **Per-atom area.** Convex area to its atom; toroidal and reentrant
   area to the nearest of the contact atoms, split in closed form where the
   patch is not trimmed.
7. **Mesh** (`src/mesh.zig`). Marching tetrahedra (Kuhn split of each grid
   cube) over the exact field `dist(x, F) − p`, with the vertices placed on
   the surface by root finding along the grid edge. Grid evaluation and edge
   root-finding are parallelized deterministically (`BuildOptions.threads` /
   `--threads`, bit-identical output across thread counts). The mesh is closed
   and consistently oriented; its vertices are on the SES to about 1e-7 Å,
   whatever the step, and only the faceting depends on `--mesh-step`. Output
   supports ASCII PLY (`.ply`), Wavefront OBJ (`.obj`), and glTF 2.0 Binary
   (`.glb`) with smooth outward normals.

## Decisions

- **Build on ztopo.** zsurf imports the `ztopo` module (path dependency
  while ztopo is private). Improvements to the triangulation or the alpha
  complex go to ztopo.
- **Analytic first.** Untrimmed patches (nearly all of them) are in closed
  form. Trimmed patches use adaptive quadrature over the exact `t*`, whose
  error is set by `--cell`; `--force-trim` integrates every patch that way
  and must agree with the default to rounding, and `--naive` skips trimming
  (the classic overlapping-patch sum) for comparison.
- **Lean for the specification and for each speed-up.** The definitions
  above, the geometric facts the construction relies on, and every faster
  reformulation of a slow reference are stated and proven in `proofs/`
  (see Validation).

## Open decisions

- Degeneracy: how far ztopo's exact predicates and weight perturbation
  carry into patch classification (probes exactly `2p` apart, tangent SAS
  spheres, four atoms on one probe sphere).
- Mesh: a patch-wise tessellation with exact patch boundaries instead of
  marching tetrahedra (glTF 2.0 Binary `.glb` export and deterministic
  multithreading are now implemented in `src/mesh.zig`).
- Whether area and volume belong in ztopo's `measure` beside the SAS
  measures, with zsurf keeping only patches and the mesh.
- Multithreading the per-patch loop is now implemented (`Options.threads` /
  `--threads`, deterministic sequential reduction over per-patch results).

## Validation

- **Reference from the definition.** Membership in `X` decided directly
  from `F` for small inputs, and quadrature or Monte Carlo estimates of area
  and volume from it, to test the analytic code (as ztopo tests its
  union-of-balls measure).
- **Closed forms.** One ball (the SES is the atom sphere), two balls (a
  torus patch between two caps, in closed form), three balls with one
  reentrant patch, and families that cross the singular cases (probes
  approaching `2p`, the SAS circle radius crossing `p`).
- **Limits.** As `p -> 0`, area and volume tend to those of the union of
  the van der Waals balls (`ztopo --measure` with `--probe 0`).
- **Random clusters** (`zig build check -- [cases] [max_atoms] [grid_step]
  [dense]`): default against `--force-trim` (agree to ~1e-15 relative) and
  against a grid volume of `{dist(x, F) ≥ p}` (agrees to the grid error,
  ~1e-4 at step 0.05).
- **Real structures.** `zsurf --reference-grid H` prints the grid volume and
  the coarea-formula area of `{dist(x, F) ≥ p}`; 1UBQ at `H = 0.1` gives
  9185.29 / 4027.72 against the analytic 9185.39 / 4027.77, and 4HHB at
  `H = 0.15` gives 70214.5 / 26754.2 against 70206.6 / 26760.7.
- **NanoShaper** (analytic SES, ray casting on a grid; built locally, see
  `docs/nanoshaper.md`), same `.xyzr` input, p = 1.4. NanoShaper's mesh area rises
  towards zsurf's as the grid is refined (Richardson extrapolation from
  scales 8 and 16 lands within 0.1 Å² of zsurf):

  | input | zsurf area / volume | NanoShaper scale 4 | scale 8 | scale 16 |
  |---|---|---|---|---|
  | 1crn (327 atoms) | 2372.14 / 5144.10 | 2368.01 / 5144.30 | 2370.98 / 5144.08 | 2371.80 / 5144.12 |
  | barstar (1426 atoms) | 4300.06 / 11839.45 | 4290.07 / 11839.98 | 4296.66 / 11839.97 | 4298.88 / 11840.16 |

- **Other programs not compared.** The bioconda MSMS build for macOS is a
  ppc/i386 binary and does not run on Apple silicon (its linux-64 build
  would need a container). EDTSurf and ESES are grid methods.
- **Lean (`proofs/`).** In order:
  1. specification of `F`, `X` and the SES; `B(a_i, r_i) ⊆ X ⊆ ⋃ B(a_i, r_i + p)`
     (done);
  2. rays: `B(o + t w, t)` grows with `t`; `q ∈ B(o + t w, t)` iff
     `|q − o|² < 2 t ⟪w, q − o⟫`; the closed-form `t*` bound
     (done, `ZsurfProofs/Ray.lean`);
  3. the torus certificate: a point `x` of the triangle `(a_i, a_j, c)`,
     `c` on both SAS spheres, has no admissible probe centre nearer than `c`
     (identity `α pow_i(y) + β pow_j(y) + γ |y − c|² = |y − x|² − |c − x|²`);
     in the Zig parametrisation the triangle is `p cos ψ ≤ ρ` within the
     wedge, checked by a unit test in `src/ses.zig` (done,
     `ZsurfProofs/Torus.lean`);
  4. the reentrant certificate: the same with the tetrahedron of three atom
     centres and the probe centre (done, `ZsurfProofs/Reentrant.lean`);
     `capInTetra` is checked against the tetrahedron by a unit test;
  5. the probe position formula used in the Zig code (two-sphere circle
     intersection, angular coverage intervals, and triple-sphere vertex
     endpoints) gives exactly the points at distance `r_i + p` from three
     centres (done, `ZsurfProofs/Probe.lean`);
  6. patch classification: every point of the SES lies on a convex,
     toroidal or reentrant patch as constructed in step 3 of the pipeline;
  7. closed-form patch areas and shell-volume integrals used in `src/ses.zig`
     (convex radial shell, untrimmed toroidal area and shell volume, spindle
     piecewise radial shell `torusShell`, and reentrant cone shell — done,
     `ZsurfProofs/Area.lean`; spherical polygon Gauss–Bonnet remains for future
     work);
  8. each pruning or acceleration (for example a cell list for probe–probe
     overlaps) returns what the brute-force scan returns, floating point
     included, in the style of `zproof` and `zpocket/proofs`.
  Small exact-rational cases are checked against the Zig output with
  `#guard`.
