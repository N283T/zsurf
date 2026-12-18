# zsurf — solvent excluded surfaces: area, volume, mesh (analytic, see `DESIGN.md`)

## Checks

- Before committing: `zig fmt --check build.zig build.zig.zon src/*.zig bench/*.zig`
  and `zig build test`.
- After changing `src/ses.zig`, `src/field.zig` or `src/skeleton.zig`, also
  `zig build check -- 25 10 0.05 dense`: the default must match forced
  trimming to rounding.
- When `proofs/` changed: `cd proofs && lake build`.

## Reference & data

- `ztopo` (sibling repo, `../ztopo`) is a build dependency: regular
  triangulation, alpha complex and union-of-balls measures come from there.
- Reference implementations, for algorithms only (GPL or unlicensed; clone
  if needed): <https://gitlab.iit.it/SDecherchi/nanoshaper>,
  <https://github.com/nezix/QuickSES>, <https://github.com/WeilabMSU/ESES>,
  <https://github.com/wlincong/SESexact> (binary and papers only),
  <https://github.com/pkoehl/AlphaMol>.
- NanoShaper build for comparisons: `docs/nanoshaper.md`.
- Structure data: `$HOME/pdb` (AFDB under `$HOME/pdb/afdb`), read-only.

## Do not

- Copy ztopo code here; change it in ztopo.
- Modify `$HOME/pdb`.
- In `proofs/` (Lean 4): change a definition in `ZsurfProofs/Spec.lean` or
  the statement of an audited theorem without the user's approval; use
  `sorry`, `axiom` or `native_decide`.
