import ZsurfProofs.Basic
import ZsurfProofs.Ray
import ZsurfProofs.Torus
import ZsurfProofs.Reentrant
import ZsurfProofs.Probe
import ZsurfProofs.Area

/-!
# Axiom audit

Building this file prints the axioms each headline theorem depends on and
fails if any of them is not one of Lean's standard three (`propext`,
`Classical.choice`, `Quot.sound`): no `sorryAx`, no axiom introduced by
`native_decide`, no project axioms. A theorem may use fewer than three.
-/

open Lean Elab Command in
/-- `#audit thm` runs `#print axioms thm` and then raises an error, which
fails `lake build`, if `thm` depends on an axiom other than `propext`,
`Classical.choice` and `Quot.sound`. -/
elab "#audit " id:ident : command => do
  elabCommand (← `(#print axioms $id))
  let name ← liftCoreM <| realizeGlobalConstNoOverloadWithInfo id
  let axs ← collectAxioms name
  let bad := axs.filter fun a => !([``propext, ``Classical.choice, ``Quot.sound].contains a)
  unless bad.isEmpty do
    throwErrorAt id "'{name}' depends on axioms outside Lean's standard three: {bad.toList}"

open ZsurfProofs

#audit atom_subset_excluded
#audit excluded_subset_sas
#audit ball_along_ray_mono
#audit mem_ball_along_ray_iff
#audit tstar_le_of_mem
#audit dist_le_of_mem_triangle
#audit torus_point_nearest
#audit torus_point_excluded
#audit dist_le_of_mem_tetra
#audit reentrant_point_nearest
#audit reentrant_point_excluded
#audit circle_point_dist_eq
#audit circle_point_mem_ball_iff
#audit circle_point_lt_ball_iff
#audit circle_point_on_sphere_iff
#audit probe_vertex_on_three_spheres
#audit circle_disjoint_of_ge_one
#audit circle_buried_of_le_neg_one
#audit convex_shell_integral
#audit torus_area_integral
#audit torus_shell_radial_integral
#audit torus_shell_spindle_integral
#audit torus_volume_integral
#audit reentrant_shell_integral
