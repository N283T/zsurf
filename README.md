# zsurf

Solvent excluded surfaces (SES) of biomolecular structures, written in Zig.
Part of the [ZBioKit](https://github.com/N283T) family.

> Status: scaffold. Only `--help` and `--version` work so far.

## Planned scope

- Analytic SES built from the dual complex of the solvent accessible balls,
  taken from [ztopo](https://github.com/N283T/ztopo): convex, toroidal and
  reentrant patches, with probe–probe self-intersections trimmed
- SES area and enclosed volume, in total and per atom
- Triangle mesh of the analytic surface (PLY, OBJ, glTF)
- Later: curvature, surface properties for pockets and interfaces

See [DESIGN.md](DESIGN.md) for the plan and open decisions, and
[proofs/](proofs/) for the Lean 4 specification and theorems.

## Build

Requires Zig 0.17 and a checkout of `ztopo` next to this repository
(`../ztopo`).

```bash
zig build              # build zig-out/bin/zsurf
zig build test         # run unit tests
zig build run -- --help
```

## License

MIT
