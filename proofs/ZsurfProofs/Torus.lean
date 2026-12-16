import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import ZsurfProofs.Spec

/-!
# The torus certificate

A toroidal patch is swept by points `x = c + t • w`, where `c` is a probe
centre on an exposed arc of the SAS circle of atoms `i` and `j`
(`dist c (a i) = r i + p`, `dist c (a j) = r j + p`) and `w` lies between
the directions from `c` to `a i` and to `a j`. In the plane of `a i`, `a j`
and `c`, such an `x` is in the triangle `(a i, a j, c)` exactly when it has
not crossed the axis through `a i` and `a j`. In the Zig parametrisation
(`src/ses.zig`, `Torus.dir`: `w = -cos ψ • radial + sin ψ • e`, `ψ` between
the contact angles) that is `t cos ψ ≤ ρ`, `ρ` the radius of the SAS circle.

`dist_le_of_mem_triangle`: if `x` is a convex combination of `a`, `b` and
`c`, and `y` is at least as far from `a` and from `b` as `c` is, then `y`
is at least as far from `x` as `c` is. The proof is the identity
`α (|y - a|² - |c - a|²) + β (|y - b|² - |c - b|²) + γ |y - c|²
 = |y - x|² - |c - x|²`.

`torus_point_nearest`: hence no admissible probe centre is nearer to such an
`x` than `c`, so along the ray from `c` the depth `t*` is not cut below
`dist x c`; and `torus_point_excluded`: the point at depth `p` lies in the
excluded region (it is on the SES, `c` being admissible at distance `p`).
This is why `src/ses.zig` integrates numerically only the strip
`p cos ψ > ρ` of a spindle torus and uses closed forms elsewhere.
-/

namespace ZsurfProofs

variable {V ι : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

open RealInnerProductSpace

theorem dist_le_of_mem_triangle {a b c x y : V} {α β γ : ℝ}
    (hα : 0 ≤ α) (hβ : 0 ≤ β) (hγ : 0 ≤ γ) (hsum : α + β + γ = 1)
    (hx : x = α • a + β • b + γ • c)
    (hya : dist c a ≤ dist y a) (hyb : dist c b ≤ dist y b) :
    dist x c ≤ dist x y := by
  -- Work relative to c.
  set A := a - c
  set B := b - c
  set Y := y - c
  have hxc : x - c = α • A + β • B := by
    have hg : γ = 1 - α - β := by linarith
    rw [hx, hg]
    simp only [A, B, smul_sub, sub_smul, one_smul]
    abel
  have hxy : x - y = (α • A + β • B) - Y := by
    rw [← hxc]; simp only [Y]; abel
  -- |y - a|² ≥ |c - a|² gives 2 ⟪Y, A⟫ ≤ |Y|², and the same for b.
  have key (P : V) (h : dist c (P + c) ≤ dist y (P + c)) : 2 * ⟪Y, P⟫ ≤ ‖Y‖ ^ 2 := by
    rw [dist_eq_norm, dist_eq_norm] at h
    have h2 := (sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)).mpr h
    have e1 : c - (P + c) = -P := by abel
    have e2 : y - (P + c) = Y - P := by simp only [Y]; abel
    rw [e1, e2, norm_neg, norm_sub_sq_real] at h2
    linarith
  have hA := key A (by simpa [A] using hya)
  have hB := key B (by simpa [B] using hyb)
  rw [dist_eq_norm, dist_eq_norm, hxc, hxy]
  apply (sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)).mp
  rw [norm_sub_sq_real (α • A + β • B) Y, inner_add_left, real_inner_smul_left,
    real_inner_smul_left]
  rw [real_inner_comm] at hA hB
  have h1 := mul_le_mul_of_nonneg_left hA hα
  have h2 := mul_le_mul_of_nonneg_left hB hβ
  have h3 := mul_nonneg hγ (sq_nonneg ‖Y‖)
  nlinarith

/-- No admissible probe centre is nearer than `c` to a point `x` of the
triangle `(a i, a j, c)`. -/
theorem torus_point_nearest (a : ι → V) (r : ι → ℝ) (p : ℝ) (i j : ι) {c x : V}
    (hci : dist c (a i) = r i + p) (hcj : dist c (a j) = r j + p)
    {α β γ : ℝ} (hα : 0 ≤ α) (hβ : 0 ≤ β) (hγ : 0 ≤ γ) (hsum : α + β + γ = 1)
    (hx : x = α • a i + β • a j + γ • c) :
    ∀ y ∈ free a r p, dist x c ≤ dist x y := by
  intro y hy
  exact dist_le_of_mem_triangle hα hβ hγ hsum hx (hci ▸ hy i) (hcj ▸ hy j)

/-- The point of the triangle at distance `p` from `c` is in the excluded
region: it is a point of the SES whenever `c` is admissible. -/
theorem torus_point_excluded (a : ι → V) (r : ι → ℝ) (p : ℝ) (i j : ι) {c x : V}
    (hci : dist c (a i) = r i + p) (hcj : dist c (a j) = r j + p)
    {α β γ : ℝ} (hα : 0 ≤ α) (hβ : 0 ≤ β) (hγ : 0 ≤ γ) (hsum : α + β + γ = 1)
    (hx : x = α • a i + β • a j + γ • c) (hp : dist x c = p) :
    x ∈ excluded a r p := by
  intro y hy
  have := torus_point_nearest a r p i j hci hcj hα hβ hγ hsum hx y hy
  linarith

end ZsurfProofs
