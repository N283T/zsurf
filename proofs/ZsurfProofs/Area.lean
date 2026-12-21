import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/-!
# Closed-form patch area and shell-volume integrals

This file proves the closed-form 1D integrals evaluated by `src/ses.zig` for
the three kinds of solvent-excluded surface patches and their radial shells:

1. **Convex sphere shell** (`convex_shell_integral`, `src/ses.zig`):
   integrating the scaled spherical area element `A_sas * (s / R)²` from the
   atom radius `r` to the SAS radius `R` yields `A_sas * (R³ - r³) / (3 R²)`.
2. **Toroidal patch area** (`torus_area_integral`, `src/ses.zig`):
   integrating the surface-of-revolution strip element `p (ρ - p cos ψ)` over
   `ψ ∈ [lo, hi]` yields `p (ρ (hi - lo) - p (sin hi - sin lo))`.
3. **Toroidal radial shell** (`torus_shell_radial_integral` and
   `torus_shell_spindle_integral`, `src/ses.zig`, `torusShell`):
   for `k = cos ψ`, `∫₀ᵗ s (ρ - k s) ds = ρ t² / 2 - k t³ / 3`, and in the
   spindle regime (`0 < k`, `0 ≤ ρ`, `ρ / k ≤ t`) splitting at `s₀ = ρ / k`
   gives `∫₀ᵗ s |ρ - k s| ds = 2 F(s₀) - F(t)`.
4. **Toroidal untrimmed shell volume** (`torus_volume_integral`, `src/ses.zig`):
   integrating the full radial shell `(ρ p² / 2 - cos ψ · p³ / 3)` over
   `ψ ∈ [lo, hi]` yields `ρ p² / 2 · (hi - lo) - p³ / 3 · (sin hi - sin lo)`.
5. **Reentrant cone shell volume** (`reentrant_shell_integral`, `src/ses.zig`):
   integrating `ω s²` over `s ∈ [0, p]` yields `ω p³ / 3`.
-/

namespace ZsurfProofs

open MeasureTheory

/-- Convex shell volume between radii `r` and `R`:
`∫ s in r..R, A_sas * (s / R)² = A_sas * (R³ - r³) / (3 R²)`. -/
theorem convex_shell_integral (A_sas r R : ℝ) (hR : R ≠ 0) :
    ∫ s in r..R, A_sas * (s / R) ^ 2 = A_sas * (R ^ 3 - r ^ 3) / (3 * R ^ 2) := by
  have hderiv : ∀ s ∈ Set.uIcc r R,
      HasDerivAt (fun x => A_sas * x ^ 3 / (3 * R ^ 2)) (A_sas * (s / R) ^ 2) s := by
    intro s _
    have h1 : HasDerivAt (fun x : ℝ => x ^ 3) (3 * s ^ 2) s := by
      simpa using hasDerivAt_pow 3 s
    have h2 : HasDerivAt (fun x : ℝ => A_sas * x ^ 3 / (3 * R ^ 2))
        (A_sas * (3 * s ^ 2) / (3 * R ^ 2)) s := (h1.const_mul A_sas).div_const (3 * R ^ 2)
    convert h2 using 1
    field_simp [hR]
  have hint : IntervalIntegrable (fun s => A_sas * (s / R) ^ 2) volume r R :=
    (by fun_prop : Continuous fun s => A_sas * (s / R) ^ 2).intervalIntegrable r R
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv hint]
  ring

/-- Untrimmed toroidal patch area integral per unit azimuthal angle `dθ`:
`∫ ψ in lo..hi, p * (ρ - p * cos ψ) = p * (ρ * (hi - lo) - p * (sin hi - sin lo))`. -/
theorem torus_area_integral (p ρ lo hi : ℝ) :
    ∫ ψ in lo..hi, p * (ρ - p * Real.cos ψ) =
      p * (ρ * (hi - lo) - p * (Real.sin hi - Real.sin lo)) := by
  have hderiv : ∀ ψ ∈ Set.uIcc lo hi,
      HasDerivAt (fun x => p * (ρ * x - p * Real.sin x)) (p * (ρ - p * Real.cos ψ)) ψ := by
    intro ψ _
    have h1 : HasDerivAt (fun x : ℝ => ρ * x) (ρ * 1) ψ := (hasDerivAt_id ψ).const_mul ρ
    have h2 : HasDerivAt (fun x : ℝ => p * Real.sin x) (p * Real.cos ψ) ψ :=
      (Real.hasDerivAt_sin ψ).const_mul p
    have h3 := (h1.sub h2).const_mul p
    convert h3 using 1
    ring
  have hint : IntervalIntegrable (fun ψ => p * (ρ - p * Real.cos ψ)) volume lo hi :=
    (by fun_prop : Continuous fun ψ => p * (ρ - p * Real.cos ψ)).intervalIntegrable lo hi
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv hint]
  ring

/-- Radial shell antiderivative for `torusShell(rho, t, psi)` (`k = cos ψ`). -/
noncomputable def torusShellPrim (ρ k s : ℝ) : ℝ :=
  ρ * s ^ 2 / 2 - k * s ^ 3 / 3

private theorem hasDerivAt_torusShellPrim (ρ k s : ℝ) :
    HasDerivAt (torusShellPrim ρ k) (s * (ρ - k * s)) s := by
  unfold torusShellPrim
  have h1 : HasDerivAt (fun x : ℝ => ρ * x ^ 2 / 2) (ρ * (2 * s ^ 1) / 2) s :=
    ((hasDerivAt_pow 2 s).const_mul ρ).div_const 2
  have h2 : HasDerivAt (fun x : ℝ => k * x ^ 3 / 3) (k * (3 * s ^ 2) / 3) s :=
    ((hasDerivAt_pow 3 s).const_mul k).div_const 3
  convert h1.sub h2 using 1
  ring

/-- Non-crossing toroidal radial shell integral:
`∫ s in 0..t, s * (ρ - k * s) = ρ * t² / 2 - k * t³ / 3`. -/
theorem torus_shell_radial_integral (ρ k t : ℝ) :
    ∫ s in (0 : ℝ)..t, s * (ρ - k * s) = torusShellPrim ρ k t := by
  have hderiv : ∀ s ∈ Set.uIcc (0 : ℝ) t,
      HasDerivAt (torusShellPrim ρ k) (s * (ρ - k * s)) s := fun s _ =>
    hasDerivAt_torusShellPrim ρ k s
  have hint : IntervalIntegrable (fun s => s * (ρ - k * s)) volume 0 t :=
    (by fun_prop : Continuous fun s => s * (ρ - k * s)).intervalIntegrable 0 t
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv hint]
  simp [torusShellPrim]

/-- Spindle toroidal radial shell integral (`src/ses.zig`, `torusShell`):
when `0 < k`, `0 ≤ ρ` and `ρ / k ≤ t`, the factor `ρ - s * k` changes sign at
`s₀ = ρ / k`, so `∫ s in 0..t, s * |ρ - s * k| = 2 * F(s₀) - F(t)`. -/
theorem torus_shell_spindle_integral (ρ k t : ℝ) (hk : 0 < k) (hρ : 0 ≤ ρ) (ht : ρ / k ≤ t) :
    ∫ s in (0 : ℝ)..t, s * |ρ - s * k| =
      2 * torusShellPrim ρ k (ρ / k) - torusShellPrim ρ k t := by
  set s0 : ℝ := ρ / k
  have hs0_nonneg : 0 ≤ s0 := div_nonneg hρ hk.le
  have hcont : Continuous (fun s => s * |ρ - s * k|) := by fun_prop
  have hsplit : (∫ s in (0 : ℝ)..s0, s * |ρ - s * k|) + (∫ s in s0..t, s * |ρ - s * k|) =
      ∫ s in (0 : ℝ)..t, s * |ρ - s * k| :=
    intervalIntegral.integral_add_adjacent_intervals
      (hcont.intervalIntegrable 0 s0) (hcont.intervalIntegrable s0 t)
  rw [← hsplit]
  have hleft : ∫ s in (0 : ℝ)..s0, s * |ρ - s * k| = torusShellPrim ρ k s0 := by
    have heq : Set.EqOn (fun s => s * |ρ - s * k|) (fun s => s * (ρ - k * s)) (Set.uIcc 0 s0) := by
      intro s hs
      rw [Set.uIcc_of_le hs0_nonneg] at hs
      have hsk : s * k ≤ ρ := by
        have := (le_div_iff₀ hk).mp hs.2
        linarith
      have hnonneg : 0 ≤ ρ - s * k := by linarith
      dsimp only
      rw [abs_of_nonneg hnonneg]
      ring
    rw [intervalIntegral.integral_congr heq]
    exact torus_shell_radial_integral ρ k s0
  have hright : ∫ s in s0..t, s * |ρ - s * k| = torusShellPrim ρ k s0 - torusShellPrim ρ k t := by
    have heq : Set.EqOn (fun s => s * |ρ - s * k|) (fun s => -(s * (ρ - k * s))) (Set.uIcc s0 t) := by
      intro s hs
      rw [Set.uIcc_of_le ht] at hs
      have hsk : ρ ≤ s * k := by
        have := (div_le_iff₀ hk).mp hs.1
        linarith
      have hnonpos : ρ - s * k ≤ 0 := by linarith
      dsimp only
      rw [abs_of_nonpos hnonpos]
      ring
    rw [intervalIntegral.integral_congr heq, intervalIntegral.integral_neg]
    have hderiv : ∀ s ∈ Set.uIcc s0 t,
        HasDerivAt (torusShellPrim ρ k) (s * (ρ - k * s)) s := fun s _ =>
      hasDerivAt_torusShellPrim ρ k s
    have hint : IntervalIntegrable (fun s => s * (ρ - k * s)) volume s0 t :=
      (by fun_prop : Continuous fun s => s * (ρ - k * s)).intervalIntegrable s0 t
    rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv hint]
    ring
  rw [hleft, hright]
  ring

/-- Untrimmed toroidal shell volume integral per unit azimuthal angle `dθ`:
`∫ ψ in lo..hi, (ρ * p² / 2 - cos ψ * p³ / 3)
  = ρ * p² / 2 * (hi - lo) - p³ / 3 * (sin hi - sin lo)`. -/
theorem torus_volume_integral (p ρ lo hi : ℝ) :
    ∫ ψ in lo..hi, (ρ * p ^ 2 / 2 - Real.cos ψ * p ^ 3 / 3) =
      ρ * p ^ 2 / 2 * (hi - lo) - p ^ 3 / 3 * (Real.sin hi - Real.sin lo) := by
  have hderiv : ∀ ψ ∈ Set.uIcc lo hi,
      HasDerivAt (fun x => ρ * p ^ 2 / 2 * x - p ^ 3 / 3 * Real.sin x)
        (ρ * p ^ 2 / 2 - Real.cos ψ * p ^ 3 / 3) ψ := by
    intro ψ _
    have h1 : HasDerivAt (fun x : ℝ => ρ * p ^ 2 / 2 * x) (ρ * p ^ 2 / 2 * 1) ψ :=
      (hasDerivAt_id ψ).const_mul (ρ * p ^ 2 / 2)
    have h2 : HasDerivAt (fun x : ℝ => p ^ 3 / 3 * Real.sin x) (p ^ 3 / 3 * Real.cos ψ) ψ :=
      (Real.hasDerivAt_sin ψ).const_mul (p ^ 3 / 3)
    convert h1.sub h2 using 1
    ring
  have hint : IntervalIntegrable (fun ψ => ρ * p ^ 2 / 2 - Real.cos ψ * p ^ 3 / 3) volume lo hi :=
    (by fun_prop : Continuous fun ψ => ρ * p ^ 2 / 2 - Real.cos ψ * p ^ 3 / 3).intervalIntegrable lo hi
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv hint]
  ring

/-- Untrimmed reentrant spherical cone shell volume:
`∫ s in 0..p, ω * s² = ω * p³ / 3`. -/
theorem reentrant_shell_integral (ω p : ℝ) :
    ∫ s in (0 : ℝ)..p, ω * s ^ 2 = ω * p ^ 3 / 3 := by
  have hderiv : ∀ s ∈ Set.uIcc (0 : ℝ) p,
      HasDerivAt (fun x => ω * x ^ 3 / 3) (ω * s ^ 2) s := by
    intro s _
    have h1 : HasDerivAt (fun x : ℝ => ω * x ^ 3 / 3) (ω * (3 * s ^ 2) / 3) s :=
      ((hasDerivAt_pow 3 s).const_mul ω).div_const 3
    convert h1 using 1
    ring
  have hint : IntervalIntegrable (fun s => ω * s ^ 2) volume 0 p :=
    (by fun_prop : Continuous fun s => ω * s ^ 2).intervalIntegrable 0 p
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv hint]
  ring

end ZsurfProofs
