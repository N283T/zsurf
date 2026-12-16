import Mathlib.Tactic.Linarith
import ZsurfProofs.Spec

/-!
# The solvent excluded region lies between the atoms and the SAS union

`atom_subset_excluded`: every atom ball is inside the excluded region.
`excluded_subset_sas`: for a positive probe radius, every point of the
excluded region is inside some solvent accessible ball `B(a i, r i + p)`
(open). Together: van der Waals volume ≤ SES volume ≤ SAS volume.
-/

namespace ZsurfProofs

variable {E ι : Type*} [PseudoMetricSpace E]

theorem atom_subset_excluded (a : ι → E) (r : ι → ℝ) (p : ℝ) {x : E} (i : ι)
    (hx : dist x (a i) ≤ r i) : x ∈ excluded a r p := by
  intro c hc
  have h1 := hc i
  have h2 := dist_triangle c x (a i)
  rw [dist_comm x c]
  linarith

theorem excluded_subset_sas (a : ι → E) (r : ι → ℝ) {p : ℝ} (hp : 0 < p) {x : E}
    (hx : x ∈ excluded a r p) : ∃ i, dist x (a i) < r i + p := by
  by_contra h
  push Not at h
  have hfree : x ∈ free a r p := h
  have := hx x hfree
  rw [dist_self] at this
  linarith

end ZsurfProofs
