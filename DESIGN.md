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
2. **Dual complex of the SAS balls.** Regular triangulation and alpha
   complex at alpha = 0 of the balls `B(a_i, r_i + p)`, from ztopo. Its
   simplices on the boundary of the union are the combinatorics of the
   solvent accessible surface.
3. **Patches.** Each boundary piece of the SAS gives one SES patch:
   - a vertex `i` with exposed SAS area gives a **convex** patch: that part
     of the SAS sphere scaled from `r_i + p` to `r_i` about `a_i`;
   - an edge `ij` with exposed arcs on its SAS circle gives a **toroidal**
     patch: the probe rolling along those arcs while touching `i` and `j`;
   - a triangle `ijk` with an uncovered side gives a **reentrant** patch:
     a probe at the point of the three SAS spheres on that side touches
     `i`, `j` and `k`, and the patch is the spherical triangle of the probe
     between the three contact points.
4. **Singularities.** Trim what the patches above get wrong:
   - reentrant probes closer than `2p` overlap, and their patches cut each
     other;
   - a toroidal patch whose SAS circle has radius below `p` is a spindle
     torus and intersects itself near its axis;
   - thin gaps can close a toroidal patch to a point or a pair of cones.
5. **Measures.** Patch areas in closed form (spherical polygons through
   Gauss–Bonnet, torus patches through their parametrisation), summed per
   atom with a documented attribution rule; enclosed volume through the
   divergence theorem over the patches.
6. **Mesh.** Tessellate the trimmed patches with shared boundary vertices,
   so the mesh is closed and its vertices lie on the analytic surface.
   Write PLY, OBJ and glTF.

## Decisions

- **Build on ztopo.** zsurf imports the `ztopo` module (path dependency
  while ztopo is private). Improvements to the triangulation or the alpha
  complex go to ztopo.
- **Analytic first.** No grid in the core computation. A grid method may
  come later only as a fast approximate mode with its error measured
  against the analytic result.
- **Lean for the specification and for each speed-up.** The definitions
  above, the geometric facts the construction relies on, and every faster
  reformulation of a slow reference are stated and proven in `proofs/`
  (see Validation).

## Open decisions

- Degeneracy: how far ztopo's exact predicates and weight perturbation
  carry into patch classification (probes exactly `2p` apart, tangent SAS
  spheres, four atoms on one probe sphere).
- Per-atom attribution of toroidal and reentrant area (by contact arc, by
  power cell, or by nearest atom).
- Mesh: tessellate each analytic patch, or march over the exact distance
  field of `X` and project the vertices onto the patches.
- Whether area and volume belong in ztopo's `measure` beside the SAS
  measures, with zsurf keeping only patches and the mesh.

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
- **Other programs.** NanoShaper (analytic SES mode), MSMS, the published
  values of the `sesa` program, EDTSurf and ESES for grid-based comparison;
  real PDB and AFDB structures from `$HOME/pdb`.
- **Lean (`proofs/`).** In order:
  1. specification of `F`, `X` and the SES; `B(a_i, r_i) ⊆ X ⊆ ⋃ B(a_i, r_i + p)`
     (done);
  2. the probe position formula used in the Zig code (two radical planes and
     a sphere) gives exactly the points at distance `r_i + p` from three
     centres;
  3. patch classification: every point of the SES lies on a convex,
     toroidal or reentrant patch as constructed in step 3 of the pipeline;
  4. closed-form patch areas used in the code (Gauss–Bonnet for spherical
     polygons, the torus patch area);
  5. each pruning or acceleration (for example a cell list for probe–probe
     overlaps) returns what the brute-force scan returns, floating point
     included, in the style of `zproof` and `zpocket/proofs`.
  Small exact-rational cases are checked against the Zig output with
  `#guard`.
