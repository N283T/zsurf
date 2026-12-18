# Building NanoShaper for comparisons

NanoShaper (<https://gitlab.iit.it/SDecherchi/nanoshaper>) builds on macOS
without C++ changes:

1. In the clone, `cp CMakeLists_standalone.txt CMakeLists.txt` and drop
   `system` from the Boost components (header-only since Boost 1.89).
2. Get the dependency prefixes, `;`-joined, from
   `nix build --no-link --print-out-paths nixpkgs#cgal_5 nixpkgs#boost.dev
   nixpkgs#boost nixpkgs#tbb.dev nixpkgs#tbb nixpkgs#gmp.dev nixpkgs#gmp
   nixpkgs#mpfr.dev nixpkgs#mpfr`.
3. In `build-macos/`: `cmake .. -DCMAKE_BUILD_TYPE=Release
   -DCMAKE_POLICY_VERSION_MINIMUM=3.5 -DCMAKE_PREFIX_PATH=<paths>`, then
   `nix shell nixpkgs#cmake -c cmake --build . -j`.
4. Run with a copy of `example/conf.prm`, setting `Surface = ses`,
   `Grid_scale` and `XYZR_FileName`.

The comparison itself is recorded in `DESIGN.md` (validation, NanoShaper).
