import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith

/-!
# Probe balls along a ray

zsurf integrates over rays `o + t • w` (`‖w‖ = 1`) leaving the skeleton of
the free region `F`, and needs the depth `t*` up to which the ball
`B(o + t • w, t)` contains no point of `F`.

* `ball_along_ray_mono`: the balls `B(o + t • w, t)` grow with `t`, so the
  admissible depths form an interval `[0, t*]` and bisection on `t` is
  valid.
* `mem_ball_along_ray_iff`: a point `q` is inside `B(o + t • w, t)` exactly
  when `‖q - o‖² < 2 t ⟪w, q - o⟫`. With `t = p` this is the membership
  test for the region `W` of the reentrant certificate; solved for `t` it is
  the closed-form bound below.
* `tstar_le_of_mem`: a point `q` of `F` with `⟪w, q - o⟫ > 0` bounds
  `t* ≤ ‖q - o‖² / (2 ⟪w, q - o⟫)`: every deeper ball contains `q`.
-/

namespace ZsurfProofs

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

open RealInnerProductSpace

lemma dist_along_ray (o w : V) (hw : ‖w‖ = 1) {s t : ℝ} (hst : s ≤ t) :
    dist (o + s • w) (o + t • w) = t - s := by
  rw [dist_add_left, dist_eq_norm, ← sub_smul, norm_smul, hw, mul_one,
    Real.norm_eq_abs, abs_of_nonpos (by linarith)]
  ring

theorem ball_along_ray_mono (o w x : V) (hw : ‖w‖ = 1) {s t : ℝ} (hst : s ≤ t)
    (hx : dist x (o + s • w) < s) : dist x (o + t • w) < t := by
  have h1 := dist_triangle x (o + s • w) (o + t • w)
  rw [dist_along_ray o w hw hst] at h1
  linarith

theorem mem_ball_along_ray_iff (o w q : V) (hw : ‖w‖ = 1) {t : ℝ} (ht : 0 ≤ t) :
    dist (o + t • w) q < t ↔ ‖q - o‖ ^ 2 < 2 * t * ⟪w, q - o⟫ := by
  have hd : dist (o + t • w) q = ‖t • w - (q - o)‖ := by
    rw [dist_eq_norm]; congr 1; abel
  have hsq : ‖t • w - (q - o)‖ ^ 2 = t ^ 2 - 2 * t * ⟪w, q - o⟫ + ‖q - o‖ ^ 2 := by
    rw [norm_sub_sq_real, norm_smul, Real.norm_eq_abs, abs_of_nonneg ht, hw,
      real_inner_smul_left]
    ring
  rw [hd, ← sq_lt_sq₀ (norm_nonneg _) ht, hsq]
  constructor <;> intro h <;> linarith

theorem tstar_le_of_mem (o w q : V) (hw : ‖w‖ = 1) (hpos : 0 < ⟪w, q - o⟫) {t : ℝ}
    (ht : ‖q - o‖ ^ 2 / (2 * ⟪w, q - o⟫) < t) : dist (o + t • w) q < t := by
  have h2 : 0 < 2 * ⟪w, q - o⟫ := by linarith
  have ht0 : 0 ≤ t := le_trans (div_nonneg (sq_nonneg _) h2.le) ht.le
  rw [mem_ball_along_ray_iff o w q hw ht0]
  rw [div_lt_iff₀ h2] at ht
  linarith

end ZsurfProofs
