# Project Instructions

- ZBioKit tool: solvent excluded surfaces (area, volume, mesh). See
  `DESIGN.md`.
- `ztopo` (sibling repo, `../ztopo`) is a build dependency: regular
  triangulation, alpha complex and union-of-balls measures come from there.
  Change it there, not by copying code here.
- Reference implementations (algorithms only, they are GPL or unlicensed):
  `~/ghq/gitlab.iit.it/SDecherchi/nanoshaper`, `~/ghq/github.com/nezix/QuickSES`,
  `~/ghq/github.com/WeilabMSU/ESES`, `~/ghq/github.com/wlincong/SESexact`
  (binary and papers only), `~/ghq/github.com/pkoehl/AlphaMol`.
- Structure data: `$HOME/pdb` (AFDB under `$HOME/pdb/afdb`). Do not modify it.
- `proofs/` is a Lean 4 project. Do not change a definition in
  `ZsurfProofs/Spec.lean` or the statement of an audited theorem without the
  user's approval; no `sorry`, `axiom` or `native_decide`.
- Before committing: `zig fmt --check build.zig build.zig.zon src/*.zig bench/*.zig`
  and `zig build test`; after changing `src/ses.zig`, `src/field.zig` or
  `src/skeleton.zig`, also `zig build check -- 25 10 0.05 dense` (default
  must match forced trimming to rounding); when `proofs/` changed,
  `cd proofs && lake build`.
