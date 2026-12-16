# zsurf

Solvent excluded surfaces (SES) of biomolecular structures, written in Zig.
Part of the [ZBioKit](https://github.com/N283T) family.

> Status: early. Area, volume (total and per atom) and mesh output work;
> not yet compared against other SES programs.

## What it computes

- SES area and enclosed volume, with the convex, toroidal and reentrant
  parts, built from the skeleton of the probe-centre free region over
  [ztopo](https://github.com/N283T/ztopo)'s exact SAS measures. Untrimmed
  patches are in closed form; patches that probe–probe overlaps or spindle
  tori may cut are found by certificates proven in Lean and integrated over
  the exact distance field.
- Per-atom SES area (`--per-atom FILE`, TSV).
- A closed triangle mesh with vertices on the exact surface (`--mesh FILE`,
  `.ply` or `.obj`).

```bash
zsurf 1ubq.cif                       # TSV row: areas, volumes, counts, time
zsurf -p 1.4 --per-atom atoms.tsv --mesh ses.ply 1ubq.cif
zsurf --help
```

1UBQ (602 heavy atoms, p = 1.4 Å): area 4027.77 Å², volume 9185.39 Å³ in
about 0.2 s; 4HHB (4558 atoms): 26760.7 Å², 70206.6 Å³ in about 2.4 s.

See [DESIGN.md](DESIGN.md) for the plan and open decisions, and
[proofs/](proofs/) for the Lean 4 specification and theorems.

## Build

Requires Zig 0.17 and a checkout of `ztopo` next to this repository
(`../ztopo`).

```bash
zig build              # build zig-out/bin/zsurf
zig build test         # run unit tests
zig build check -- 30 12 0.06   # random clusters vs forced trimming and a grid
zig build run -- --help
```

## License

MIT
