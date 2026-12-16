import Mathlib.Topology.MetricSpace.Pseudo.Defs

/-!
# Specification of the solvent excluded region

Atoms are closed balls `B(a i, r i)` in a metric space `E` (Euclidean
3-space in practice; nothing here needs more than the triangle inequality).
The probe has radius `p`.

* `free a r p`: where a probe centre can sit without entering an atom.
* `excluded a r p`: the points no probe centred in `free a r p` covers.
  The solvent excluded surface is the boundary of this set.

These definitions are the reference the Zig code is checked against. Do not
change them without the user's approval.
-/

namespace ZsurfProofs

variable {E ι : Type*} [PseudoMetricSpace E]

/-- Probe centres that keep a distance of at least `r i + p` from every
atom centre `a i`. -/
def free (a : ι → E) (r : ι → ℝ) (p : ℝ) : Set E :=
  {c | ∀ i, r i + p ≤ dist c (a i)}

/-- Points at distance at least `p` from every admissible probe centre: the
solvent excluded region. -/
def excluded (a : ι → E) (r : ι → ℝ) (p : ℝ) : Set E :=
  {x | ∀ c ∈ free a r p, p ≤ dist x c}

end ZsurfProofs
