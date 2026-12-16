import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import ZsurfProofs.Spec

/-!
# The reentrant certificate

A reentrant patch is swept by points `x = v + t • w`, where `v` is a probe
centre touching atoms `i`, `j` and `k` (`dist v (a i) = r i + p`, and so on)
and `w` lies in the cone of the directions from `v` to the three centres.
Such an `x` is in the tetrahedron `(a i, a j, a k, v)` unless it has crossed
the plane of the three centres.

`dist_le_of_mem_tetra`: if `x` is a convex combination of `a`, `b`, `d` and
`v`, and `y` is at least as far from each of `a`, `b`, `d` as `v` is, then
`y` is at least as far from `x` as `v` is (the identity of
`ZsurfProofs.Torus` with one more centre).

`reentrant_point_nearest` / `reentrant_point_excluded`: no admissible probe
centre is nearer to such an `x` than `v`, whatever the other atoms; the
point at distance `p` is in the excluded region. `src/ses.zig`
(`capInTetra`) uses closed forms exactly when the whole cap `v + p • w`
stays on `v`'s side of the centres' plane.
-/

namespace ZsurfProofs

variable {V ι : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

open RealInnerProductSpace

/-- `|v - P|² ≤ |y - P|²` written relative to `v`. -/
private lemma inner_le_of_dist_le {v y P : V} (h : dist v P ≤ dist y P) :
    2 * ⟪P - v, y - v⟫ ≤ ‖y - v‖ ^ 2 := by
  rw [dist_eq_norm, dist_eq_norm] at h
  have h2 := (sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)).mpr h
  have e1 : ‖v - P‖ = ‖P - v‖ := norm_sub_rev v P
  have e2 : ‖y - P‖ ^ 2 = ‖y - v‖ ^ 2 - 2 * ⟪y - v, P - v⟫ + ‖P - v‖ ^ 2 := by
    rw [← norm_sub_sq_real]; congr 2; abel
  rw [e1, e2] at h2
  rw [real_inner_comm]
  linarith

theorem dist_le_of_mem_tetra {a b d v x y : V} {α β δ γ : ℝ}
    (hα : 0 ≤ α) (hβ : 0 ≤ β) (hδ : 0 ≤ δ) (hγ : 0 ≤ γ) (hsum : α + β + δ + γ = 1)
    (hx : x = α • a + β • b + δ • d + γ • v)
    (hya : dist v a ≤ dist y a) (hyb : dist v b ≤ dist y b) (hyd : dist v d ≤ dist y d) :
    dist x v ≤ dist x y := by
  set A := a - v
  set B := b - v
  set D := d - v
  set Y := y - v
  have hxv : x - v = α • A + β • B + δ • D := by
    have hg : γ = 1 - α - β - δ := by linarith
    rw [hx, hg]
    simp only [A, B, D, smul_sub, sub_smul, one_smul]
    abel
  have hxy : x - y = (α • A + β • B + δ • D) - Y := by
    rw [← hxv]; simp only [Y]; abel
  have hA : 2 * ⟪A, Y⟫ ≤ ‖Y‖ ^ 2 := inner_le_of_dist_le hya
  have hB : 2 * ⟪B, Y⟫ ≤ ‖Y‖ ^ 2 := inner_le_of_dist_le hyb
  have hD : 2 * ⟪D, Y⟫ ≤ ‖Y‖ ^ 2 := inner_le_of_dist_le hyd
  rw [dist_eq_norm, dist_eq_norm, hxv, hxy]
  apply (sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)).mp
  rw [norm_sub_sq_real (α • A + β • B + δ • D) Y, inner_add_left, inner_add_left,
    real_inner_smul_left, real_inner_smul_left, real_inner_smul_left]
  have h1 := mul_le_mul_of_nonneg_left hA hα
  have h2 := mul_le_mul_of_nonneg_left hB hβ
  have h3 := mul_le_mul_of_nonneg_left hD hδ
  have h4 := mul_nonneg hγ (sq_nonneg ‖Y‖)
  nlinarith

/-- No admissible probe centre is nearer than `v` to a point `x` of the
tetrahedron `(a i, a j, a k, v)`. -/
theorem reentrant_point_nearest (a : ι → V) (r : ι → ℝ) (p : ℝ) (i j k : ι) {v x : V}
    (hvi : dist v (a i) = r i + p) (hvj : dist v (a j) = r j + p)
    (hvk : dist v (a k) = r k + p)
    {α β δ γ : ℝ} (hα : 0 ≤ α) (hβ : 0 ≤ β) (hδ : 0 ≤ δ) (hγ : 0 ≤ γ)
    (hsum : α + β + δ + γ = 1) (hx : x = α • a i + β • a j + δ • a k + γ • v) :
    ∀ y ∈ free a r p, dist x v ≤ dist x y := by
  intro y hy
  exact dist_le_of_mem_tetra hα hβ hδ hγ hsum hx (hvi ▸ hy i) (hvj ▸ hy j) (hvk ▸ hy k)

/-- The point of the tetrahedron at distance `p` from `v` is in the
excluded region. -/
theorem reentrant_point_excluded (a : ι → V) (r : ι → ℝ) (p : ℝ) (i j k : ι) {v x : V}
    (hvi : dist v (a i) = r i + p) (hvj : dist v (a j) = r j + p)
    (hvk : dist v (a k) = r k + p)
    {α β δ γ : ℝ} (hα : 0 ≤ α) (hβ : 0 ≤ β) (hδ : 0 ≤ δ) (hγ : 0 ≤ γ)
    (hsum : α + β + δ + γ = 1) (hx : x = α • a i + β • a j + δ • a k + γ • v)
    (hp : dist x v = p) : x ∈ excluded a r p := by
  intro y hy
  have := reentrant_point_nearest a r p i j k hvi hvj hvk hα hβ hδ hγ hsum hx y hy
  linarith

end ZsurfProofs
