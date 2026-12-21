# zsurf proofs

Lean 4 (v4.36.0) with Mathlib: the specification of the solvent excluded
region and machine-checked facts the Zig code relies on.

## Specification

`ZsurfProofs/Spec.lean`, for atom centres `a i`, radii `r i` and probe
radius `p` in any metric space:

```lean
def free (a : ι → E) (r : ι → ℝ) (p : ℝ) : Set E :=
  {c | ∀ i, r i + p ≤ dist c (a i)}

def excluded (a : ι → E) (r : ι → ℝ) (p : ℝ) : Set E :=
  {x | ∀ c ∈ free a r p, p ≤ dist x c}
```

The solvent excluded surface is the boundary of `excluded a r p`.

## Theorems

| Theorem | Statement |
|---|---|
| `atom_subset_excluded` | `dist x (a i) ≤ r i → x ∈ excluded a r p` |
| `excluded_subset_sas` | `0 < p → x ∈ excluded a r p → ∃ i, dist x (a i) < r i + p` |
| `ball_along_ray_mono` | `‖w‖ = 1 → s ≤ t → dist x (o + s • w) < s → dist x (o + t • w) < t` |
| `mem_ball_along_ray_iff` | `‖w‖ = 1 → 0 ≤ t → (dist (o + t • w) q < t ↔ ‖q - o‖ ^ 2 < 2 * t * ⟪w, q - o⟫)` |
| `dist_le_of_mem_triangle` | `x = α • a + β • b + γ • c` (convex), `dist c a ≤ dist y a`, `dist c b ≤ dist y b` `→ dist x c ≤ dist x y` |
| `torus_point_nearest` | `c` on the SAS spheres of `i` and `j`, `x` in the triangle `(a i, a j, c)` `→ ∀ y ∈ free a r p, dist x c ≤ dist x y` |
| `torus_point_excluded` | the same with `dist x c = p` `→ x ∈ excluded a r p` |
| `dist_le_of_mem_tetra` | the same with three centres: `x` in the tetrahedron `(a, b, d, v)` `→ dist x v ≤ dist x y` |
| `reentrant_point_nearest` | `v` on the SAS spheres of `i`, `j`, `k`, `x` in the tetrahedron `(a i, a j, a k, v)` `→ ∀ y ∈ free a r p, dist x v ≤ dist x y` |
| `reentrant_point_excluded` | the same with `dist x v = p` `→ x ∈ excluded a r p` |
| `tstar_le_of_mem` | `‖w‖ = 1 → 0 < ⟪w, q - o⟫ → ‖q - o‖ ^ 2 / (2 * ⟪w, q - o⟫) < t → dist (o + t • w) q < t` |
| `circle_point_dist_eq` | every point `o + (ρ cos θ) • u + (ρ sin θ) • v` on the constructed SAS circle lies at exact distance `R_i` from `a_i` and `R_j` from `a_j` |
| `circle_point_mem_ball_iff` / `circle_point_lt_ball_iff` / `circle_point_on_sphere_iff` | exact equivalence between `dist (q θ) a_k` vs `R_k` and `⟪a_k - o, u⟫ cos θ + ⟪a_k - o, v⟫ sin θ` vs `s = (‖a_k - o‖² + ρ² - R_k²) / (2 ρ)` |
| `probe_vertex_on_three_spheres` | at `θ = φ ± arccos (s / m)`, `circlePoint o u v ρ θ` lies at exact distance `R_i`, `R_j`, `R_k` from all three centres |
| `circle_disjoint_of_ge_one` / `circle_buried_of_le_neg_one` | `s ≥ m → ∀ θ, R_k ≤ dist (q θ) a_k` and `s ≤ -m → ∀ θ, dist (q θ) a_k ≤ R_k` |
| `convex_shell_integral` | `∫ s in r..R, A_sas * (s / R)² = A_sas * (R³ - r³) / (3 R²)` |
| `torus_area_integral` | `∫ ψ in lo..hi, p * (ρ - p cos ψ) = p * (ρ * (hi - lo) - p * (sin hi - sin lo))` |
| `torus_shell_radial_integral` / `torus_shell_spindle_integral` | `∫₀ᵗ s (ρ - k s) ds = F(t)` and for `0 < k`, `0 ≤ ρ`, `ρ / k ≤ t`, `∫₀ᵗ s \|ρ - s k\| ds = 2 F(ρ / k) - F(t)` (`torusShell`) |
| `torus_volume_integral` | `∫ ψ in lo..hi, (ρ p² / 2 - cos ψ · p³ / 3) = ρ p² / 2 · (hi - lo) - p³ / 3 · (sin hi - sin lo)` |
| `reentrant_shell_integral` | `∫ s in 0..p, ω s² = ω p³ / 3` |

The plan for the next theorems is in [`../DESIGN.md`](../DESIGN.md)
(Validation).

Nothing here uses `sorry`, extra axioms or `native_decide`. `lake build`
prints the axioms of every headline theorem (`ZsurfProofs/Audit.lean`) and
fails if any is outside `propext`, `Classical.choice`, `Quot.sound`.

## Building

```bash
cd proofs
lake build
```

Do not let Lake build Mathlib from source. Populate `.lake/packages` with
prebuilt oleans from a project on the same Mathlib (an APFS clone is
instant): `cp -c -R ../../zpocket/proofs/.lake/packages .lake/packages`, or
`lake exe cache get`.
