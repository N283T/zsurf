# zsurf

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25595794.svg)](https://doi.org/10.5281/zenodo.25595794)

Solvent excluded surfaces (SES) of biomolecular structures, written in Zig.
Part of the [ZBioKit](https://github.com/N283T) family.

> Status: early. Area, volume (total and per atom) and mesh output work;
> validated against a reference grid and NanoShaper (see Validation below).

## What it computes

- SES area and enclosed volume, with the convex, toroidal and reentrant
  parts, built from the skeleton of the probe-centre free region over
  [ztopo](https://github.com/N283T/ztopo)'s exact SAS measures. Untrimmed
  patches are in closed form; patches that probe–probe overlaps or spindle
  tori may cut are found by certificates proven in Lean and integrated over
  the exact distance field.
- Per-atom SES area (`--per-atom FILE`, TSV).
- A closed triangle mesh with vertices on the exact surface (`--mesh FILE`,
  `.ply`, `.obj`, or glTF 2.0 binary `.glb` with smooth outward normals).

```bash
zsurf 1ubq.cif                       # TSV row: areas, volumes, counts, time
zsurf -p 1.4 --per-atom atoms.tsv --mesh ses.glb 1ubq.cif
zsurf --help
```

1UBQ (602 heavy atoms, p = 1.4 Å): area 4027.77 Å², volume 9185.39 Å³;
4HHB (4558 atoms): 26760.7 Å², 70206.6 Å³. Input can be PDB, mmCIF, BinaryCIF
(`.bcif[.gz]`), or `.xyzr`. Patch and mesh evaluation run across multiple
threads by default (`--threads N`, bit-for-bit identical for any `N`).

## Validation

Compared against [NanoShaper](https://gitlab.iit.it/SDecherchi/nanoshaper)
(analytic SES, ray casting on a grid; identical `.xyzr` input, p = 1.4 Å).
NanoShaper's mesh area converges towards `zsurf` as the grid is refined
(Richardson extrapolation from scales 8 and 16 lands within 0.1 Å² of `zsurf`):

| Input | zsurf area / volume | NanoShaper scale 4 | scale 8 | scale 16 |
| --- | --- | --- | --- | --- |
| 1CRN (327 atoms) | 2372.14 / 5144.10 | 2368.01 / 5144.30 | 2370.98 / 5144.08 | 2371.80 / 5144.12 |
| Barstar (1426 atoms) | 4300.06 / 11839.45 | 4290.07 / 11839.98 | 4296.66 / 11839.97 | 4298.88 / 11840.16 |

See [DESIGN.md](DESIGN.md) for the full design and open decisions,
[docs/nanoshaper.md](docs/nanoshaper.md) for the NanoShaper build, and
[proofs/](proofs/) for the Lean 4 specification and theorems.

## Build

Requires Zig 0.17 (`build.zig.zon` fetches the pinned public [`ztopo`](https://github.com/N283T/ztopo) dependency automatically).

```bash
zig build              # build zig-out/bin/zsurf
zig build test         # run unit tests
zig build check -- 30 12 0.06   # random clusters vs forced trimming and a grid
zig build run -- --help
```

## License

MIT
