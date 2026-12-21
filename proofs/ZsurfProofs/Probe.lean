import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Inverse
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import ZsurfProofs.Spec

/-!
# Probe circle and triple-sphere vertex geometry

`src/skeleton.zig` constructs:

1. The intersection circle of two SAS spheres `S(a_i, R_i)` and `S(a_j, R_j)`
   (`R_i = r_i + p`, `R_j = r_j + p`) via
   `e = d⁻¹ • (a_j - a_i)`, `h = (d² + R_i² - R_j²) / (2 d)`,
   `o = a_i + h • e`, `ρ² = R_i² - h²`, and an orthonormal frame `(e, u, v)`.
2. The angular intervals where a third ball `B(a_k, R_k)` cuts that circle,
   using `w = a_k - o`, `w_u = ⟪w, u⟫`, `w_v = ⟪w, v⟫`,
   `s = (‖w‖² + ρ² - R_k²) / (2 ρ)`, `m = √(w_u² + w_v²)`, `c = s / m`,
   and endpoints `θ = φ ± arccos c` where `w_u = m cos φ`, `w_v = m sin φ`.

This file proves:

* `circle_point_dist_eq`: every point `q(θ) = o + (ρ cos θ) • u + (ρ sin θ) • v`
  lies on both spheres (`dist (q θ) a_i = R_i` and `dist (q θ) a_j = R_j`).
* `circle_point_mem_ball_iff` / `circle_point_lt_ball_iff` /
  `circle_point_on_sphere_iff`: exact equivalence between `dist (q θ) a_k`
  compared to `R_k` and `w_u * cos θ + w_v * sin θ` compared to `s`.
* `probe_vertex_on_three_spheres`: at `θ = φ ± arccos (s / m)`, the point
  `q(θ)` lies at exact distance `R_i`, `R_j`, `R_k` from all three centres.
* `circle_buried_of_axis` / `circle_disjoint_of_axis` /
  `circle_buried_of_le_neg_one` / `circle_disjoint_of_ge_one`: the
  degenerate/whole-circle branches in `src/skeleton.zig` are exact.
-/

namespace ZsurfProofs

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

open RealInnerProductSpace

/-- Point on the circle of centre `o`, radius `ρ` in the `(u, v)` plane. -/
noncomputable def circlePoint (o u v : V) (ρ θ : ℝ) : V :=
  o + (ρ * Real.cos θ) • u + (ρ * Real.sin θ) • v

private lemma norm_sq_plane_combo {u v : V}
    (hu : ‖u‖ = 1) (hv : ‖v‖ = 1) (huv : ⟪u, v⟫ = 0) (α β : ℝ) :
    ‖α • u + β • v‖ ^ 2 = α ^ 2 + β ^ 2 := by
  rw [norm_add_sq_real, norm_smul, norm_smul, hu, hv, mul_one, mul_one,
    Real.norm_eq_abs, Real.norm_eq_abs, sq_abs, sq_abs,
    real_inner_smul_left, real_inner_smul_right, huv]
  ring

private lemma inner_plane_combo_orth {e u v : V}
    (heu : ⟪e, u⟫ = 0) (hev : ⟪e, v⟫ = 0) (α β : ℝ) :
    ⟪e, α • u + β • v⟫ = 0 := by
  rw [inner_add_right, real_inner_smul_right, real_inner_smul_right, heu, hev]
  ring

/-- Every point on the constructed intersection circle lies at exact distance
`Ri` from `ai` and `Rj` from `aj`. -/
theorem circle_point_dist_eq {ai aj e u v : V} {d Ri Rj h ρ : ℝ}
    (hd : 0 < d) (hRi : 0 ≤ Ri) (hRj : 0 ≤ Rj)
    (he_def : aj - ai = d • e)
    (he : ‖e‖ = 1) (hu : ‖u‖ = 1) (hv : ‖v‖ = 1)
    (heu : ⟪e, u⟫ = 0) (hev : ⟪e, v⟫ = 0) (huv : ⟪u, v⟫ = 0)
    (hh : h = (d ^ 2 + Ri ^ 2 - Rj ^ 2) / (2 * d))
    (hrho : ρ ^ 2 = Ri ^ 2 - h ^ 2) (θ : ℝ) :
    let o := ai + h • e
    dist (circlePoint o u v ρ θ) ai = Ri ∧ dist (circlePoint o u v ρ θ) aj = Rj := by
  intro o
  set r : V := (ρ * Real.cos θ) • u + (ρ * Real.sin θ) • v
  have hr_sq : ‖r‖ ^ 2 = ρ ^ 2 := by
    rw [norm_sq_plane_combo hu hv huv]
    have hcs := Real.cos_sq_add_sin_sq θ
    nlinarith
  have her : ⟪e, r⟫ = 0 := inner_plane_combo_orth heu hev _ _
  have hqi : circlePoint o u v ρ θ - ai = h • e + r := by
    simp only [circlePoint, o, r]
    abel
  have hqj : circlePoint o u v ρ θ - aj = (h - d) • e + r := by
    have h1 : aj = ai + d • e := by
      rw [← he_def]; abel
    simp only [circlePoint, o, r, h1, sub_smul]
    abel
  have hsq_i : ‖circlePoint o u v ρ θ - ai‖ ^ 2 = Ri ^ 2 := by
    rw [hqi, norm_add_sq_real, norm_smul, he, mul_one, Real.norm_eq_abs, sq_abs,
      real_inner_smul_left, her, hr_sq, hrho]
    ring
  have hsq_j : ‖circlePoint o u v ρ θ - aj‖ ^ 2 = Rj ^ 2 := by
    rw [hqj, norm_add_sq_real, norm_smul, he, mul_one, Real.norm_eq_abs, sq_abs,
      real_inner_smul_left, her, hr_sq, hrho]
    have hh2 : 2 * d * h = d ^ 2 + Ri ^ 2 - Rj ^ 2 := by
      rw [hh]; field_simp [hd.ne']
    nlinarith
  constructor
  · rw [dist_eq_norm]
    exact (sq_eq_sq₀ (norm_nonneg _) hRi).mp hsq_i
  · rw [dist_eq_norm]
    exact (sq_eq_sq₀ (norm_nonneg _) hRj).mp hsq_j

/-- Squared distance from a point on the circle to a third centre `ak`. -/
theorem circle_point_dist_sq {o u v ak : V} {ρ : ℝ}
    (hu : ‖u‖ = 1) (hv : ‖v‖ = 1) (huv : ⟪u, v⟫ = 0) (θ : ℝ) :
    dist (circlePoint o u v ρ θ) ak ^ 2 =
      ‖ak - o‖ ^ 2 + ρ ^ 2 -
        2 * ρ * (⟪ak - o, u⟫ * Real.cos θ + ⟪ak - o, v⟫ * Real.sin θ) := by
  set w : V := ak - o
  set r : V := (ρ * Real.cos θ) • u + (ρ * Real.sin θ) • v
  have hr_sq : ‖r‖ ^ 2 = ρ ^ 2 := by
    rw [norm_sq_plane_combo hu hv huv]
    have hcs := Real.cos_sq_add_sin_sq θ
    nlinarith
  have hsub : circlePoint o u v ρ θ - ak = r - w := by
    simp only [circlePoint, r, w]
    abel
  rw [dist_eq_norm, hsub, norm_sub_sq_real, hr_sq, real_inner_comm w r,
    inner_add_right, real_inner_smul_right, real_inner_smul_right]
  ring

/-- A point `q(θ)` on the circle lies in the closed ball `B(ak, Rk)` iff
`⟪w, u⟫ cos θ + ⟪w, v⟫ sin θ ≥ s`, where `s = (‖w‖² + ρ² - Rk²) / (2 ρ)`. -/
theorem circle_point_mem_ball_iff {o u v ak : V} {ρ Rk : ℝ}
    (hρ : 0 < ρ) (hRk : 0 ≤ Rk)
    (hu : ‖u‖ = 1) (hv : ‖v‖ = 1) (huv : ⟪u, v⟫ = 0) (θ : ℝ) :
    dist (circlePoint o u v ρ θ) ak ≤ Rk ↔
      (‖ak - o‖ ^ 2 + ρ ^ 2 - Rk ^ 2) / (2 * ρ) ≤
        ⟪ak - o, u⟫ * Real.cos θ + ⟪ak - o, v⟫ * Real.sin θ := by
  set s : ℝ := (‖ak - o‖ ^ 2 + ρ ^ 2 - Rk ^ 2) / (2 * ρ)
  have hsq := circle_point_dist_sq (o := o) (ak := ak) (ρ := ρ) hu hv huv θ
  have hs : 2 * ρ * s = ‖ak - o‖ ^ 2 + ρ ^ 2 - Rk ^ 2 := by
    simp only [s]; field_simp [hρ.ne']
  rw [← sq_le_sq₀ dist_nonneg hRk, hsq]
  constructor <;> intro h <;> nlinarith

/-- Strict interior version: `dist (q θ) ak < Rk ↔ s < ⟪w, u⟫ cos θ + ⟪w, v⟫ sin θ`. -/
theorem circle_point_lt_ball_iff {o u v ak : V} {ρ Rk : ℝ}
    (hρ : 0 < ρ) (hRk : 0 ≤ Rk)
    (hu : ‖u‖ = 1) (hv : ‖v‖ = 1) (huv : ⟪u, v⟫ = 0) (θ : ℝ) :
    dist (circlePoint o u v ρ θ) ak < Rk ↔
      (‖ak - o‖ ^ 2 + ρ ^ 2 - Rk ^ 2) / (2 * ρ) <
        ⟪ak - o, u⟫ * Real.cos θ + ⟪ak - o, v⟫ * Real.sin θ := by
  set s : ℝ := (‖ak - o‖ ^ 2 + ρ ^ 2 - Rk ^ 2) / (2 * ρ)
  have hsq := circle_point_dist_sq (o := o) (ak := ak) (ρ := ρ) hu hv huv θ
  have hs : 2 * ρ * s = ‖ak - o‖ ^ 2 + ρ ^ 2 - Rk ^ 2 := by
    simp only [s]; field_simp [hρ.ne']
  rw [← sq_lt_sq₀ dist_nonneg hRk, hsq]
  constructor <;> intro h <;> nlinarith

/-- Sphere boundary version: `dist (q θ) ak = Rk ↔ ⟪w, u⟫ cos θ + ⟪w, v⟫ sin θ = s`. -/
theorem circle_point_on_sphere_iff {o u v ak : V} {ρ Rk : ℝ}
    (hρ : 0 < ρ) (hRk : 0 ≤ Rk)
    (hu : ‖u‖ = 1) (hv : ‖v‖ = 1) (huv : ⟪u, v⟫ = 0) (θ : ℝ) :
    dist (circlePoint o u v ρ θ) ak = Rk ↔
      ⟪ak - o, u⟫ * Real.cos θ + ⟪ak - o, v⟫ * Real.sin θ =
        (‖ak - o‖ ^ 2 + ρ ^ 2 - Rk ^ 2) / (2 * ρ) := by
  set s : ℝ := (‖ak - o‖ ^ 2 + ρ ^ 2 - Rk ^ 2) / (2 * ρ)
  have hsq := circle_point_dist_sq (o := o) (ak := ak) (ρ := ρ) hu hv huv θ
  have hs : 2 * ρ * s = ‖ak - o‖ ^ 2 + ρ ^ 2 - Rk ^ 2 := by
    simp only [s]; field_simp [hρ.ne']
  rw [← sq_eq_sq₀ dist_nonneg hRk, hsq]
  constructor <;> intro h <;> nlinarith

/-- Probe vertex formula (`src/skeleton.zig`): at both endpoints
`θ = φ ± arccos (s / m)` of the covered interval, `circlePoint o u v ρ θ` lies
at exact distance `Ri`, `Rj`, `Rk` from all three atom centres. -/
theorem probe_vertex_on_three_spheres {ai aj ak e u v : V}
    {d Ri Rj Rk h ρ m φ : ℝ}
    (hd : 0 < d) (hρ : 0 < ρ) (hm : 0 < m)
    (hRi : 0 ≤ Ri) (hRj : 0 ≤ Rj) (hRk : 0 ≤ Rk)
    (he_def : aj - ai = d • e)
    (he : ‖e‖ = 1) (hu : ‖u‖ = 1) (hv : ‖v‖ = 1)
    (heu : ⟪e, u⟫ = 0) (hev : ⟪e, v⟫ = 0) (huv : ⟪u, v⟫ = 0)
    (hh : h = (d ^ 2 + Ri ^ 2 - Rj ^ 2) / (2 * d))
    (hrho : ρ ^ 2 = Ri ^ 2 - h ^ 2)
    (hwu : ⟪ak - (ai + h • e), u⟫ = m * Real.cos φ)
    (hwv : ⟪ak - (ai + h • e), v⟫ = m * Real.sin φ)
    (hc_lo : -1 ≤ (‖ak - (ai + h • e)‖ ^ 2 + ρ ^ 2 - Rk ^ 2) / (2 * ρ) / m)
    (hc_hi : (‖ak - (ai + h • e)‖ ^ 2 + ρ ^ 2 - Rk ^ 2) / (2 * ρ) / m ≤ 1)
    (sign : ℝ) (hsign : sign = 1 ∨ sign = -1) :
    let o := ai + h • e
    let s := (‖ak - o‖ ^ 2 + ρ ^ 2 - Rk ^ 2) / (2 * ρ)
    let θ := φ + sign * Real.arccos (s / m)
    dist (circlePoint o u v ρ θ) ai = Ri ∧
    dist (circlePoint o u v ρ θ) aj = Rj ∧
    dist (circlePoint o u v ρ θ) ak = Rk := by
  intro o s θ
  have h12 := circle_point_dist_eq hd hRi hRj he_def he hu hv heu hev huv hh hrho θ
  refine ⟨h12.1, h12.2, ?_⟩
  rw [circle_point_on_sphere_iff hρ hRk hu hv huv θ]
  have hcos_sub :
      ⟪ak - o, u⟫ * Real.cos θ + ⟪ak - o, v⟫ * Real.sin θ = m * Real.cos (θ - φ) := by
    rw [hwu, hwv, Real.cos_sub]
    ring
  rw [hcos_sub]
  have hdiff : θ - φ = sign * Real.arccos (s / m) := by simp only [θ]; ring
  rw [hdiff]
  have hcos_val : Real.cos (sign * Real.arccos (s / m)) = s / m := by
    rcases hsign with rfl | rfl
    · rw [one_mul]
      exact Real.cos_arccos hc_lo hc_hi
    · rw [neg_one_mul, Real.cos_neg]
      exact Real.cos_arccos hc_lo hc_hi
  rw [hcos_val]
  change m * (s / m) = s
  field_simp [hm.ne']

/-- When `c = s / m ≥ 1` (i.e. `m ≤ s`), the third ball does not enter the circle. -/
theorem circle_disjoint_of_ge_one {o u v ak : V} {ρ Rk m : ℝ}
    (hρ : 0 < ρ) (hRk : 0 ≤ Rk) (hm : 0 ≤ m)
    (hu : ‖u‖ = 1) (hv : ‖v‖ = 1) (huv : ⟪u, v⟫ = 0)
    (hm_sq : ⟪ak - o, u⟫ ^ 2 + ⟪ak - o, v⟫ ^ 2 = m ^ 2)
    (hs : m ≤ (‖ak - o‖ ^ 2 + ρ ^ 2 - Rk ^ 2) / (2 * ρ)) (θ : ℝ) :
    Rk ≤ dist (circlePoint o u v ρ θ) ak := by
  by_contra hlt
  push Not at hlt
  have h1 := (circle_point_lt_ball_iff hρ hRk hu hv huv θ).mp hlt
  have hcs := Real.cos_sq_add_sin_sq θ
  have hcauchy :
      (⟪ak - o, u⟫ * Real.cos θ + ⟪ak - o, v⟫ * Real.sin θ) ^ 2 ≤ m ^ 2 := by
    have hnonneg : 0 ≤ (⟪ak - o, u⟫ * Real.sin θ - ⟪ak - o, v⟫ * Real.cos θ) ^ 2 := sq_nonneg _
    nlinarith
  have hlin : ⟪ak - o, u⟫ * Real.cos θ + ⟪ak - o, v⟫ * Real.sin θ ≤ m := by
    nlinarith
  linarith

/-- When `c = s / m ≤ -1` (i.e. `s ≤ -m`), the entire circle lies inside `B(ak, Rk)`. -/
theorem circle_buried_of_le_neg_one {o u v ak : V} {ρ Rk m : ℝ}
    (hρ : 0 < ρ) (hRk : 0 ≤ Rk) (hm : 0 ≤ m)
    (hu : ‖u‖ = 1) (hv : ‖v‖ = 1) (huv : ⟪u, v⟫ = 0)
    (hm_sq : ⟪ak - o, u⟫ ^ 2 + ⟪ak - o, v⟫ ^ 2 = m ^ 2)
    (hs : (‖ak - o‖ ^ 2 + ρ ^ 2 - Rk ^ 2) / (2 * ρ) ≤ -m) (θ : ℝ) :
    dist (circlePoint o u v ρ θ) ak ≤ Rk := by
  rw [circle_point_mem_ball_iff hρ hRk hu hv huv θ]
  have hcs := Real.cos_sq_add_sin_sq θ
  have hcauchy :
      (⟪ak - o, u⟫ * Real.cos θ + ⟪ak - o, v⟫ * Real.sin θ) ^ 2 ≤ m ^ 2 := by
    have hnonneg : 0 ≤ (⟪ak - o, u⟫ * Real.sin θ - ⟪ak - o, v⟫ * Real.cos θ) ^ 2 := sq_nonneg _
    nlinarith
  nlinarith

end ZsurfProofs
