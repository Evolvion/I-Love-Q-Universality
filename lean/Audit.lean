import Universality
import Lean.Util.CollectAxioms

/-! Inspect the full import closure of the paper's declarations, including
the private coefficient proofs. An imported dependency may use the three
usual foundations of mathlib. A different axiom is an error. -/
open Lean in
run_cmd do
  let allowed := #[`Classical.choice, `propext, `Quot.sound]
  let env ← getEnv
  let mut modules : Array Name := #[]
  let mut count : Nat := 0
  for mod in env.header.modules, data in env.header.moduleData do
    if mod.module.getRoot == `Universality then
      modules := modules.push mod.module
      for ci in data.constants do
        let actual ← collectAxioms ci.name
        let extra := actual.filter (fun dep => !allowed.contains dep)
        unless extra.isEmpty do
          throwError m!"{ci.name} needs unapproved axioms {extra}"
        count := count + 1
  let expected := #[`Universality, `Universality.Catalogue, `Universality.Directions,
    `Universality.Flow, `Universality.Gap, `Universality.Layer, `Universality.Number,
    `Universality.Prediction, `Universality.Rank, `Universality.Restoration,
    `Universality.Surface, `Universality.Tube]
  unless expected.size == modules.size && expected.all (fun m => modules.contains m) do
    throwError m!"Audit module list differs from the imported modules {modules}"
  logInfo m!"Audited {count} declarations in {modules.size} modules."

#print axioms Universality.signed
#print axioms Universality.Flow.project
#print axioms Universality.Flow.endpoints
#print axioms Universality.Surface.forward
#print axioms Universality.Pair.obstruction
#print axioms Universality.equal_tide
#print axioms Universality.Rank.lower
#print axioms Universality.Restoration.hide
#print axioms Universality.Layer.eliminate
#print axioms Universality.Number.coordinate
#print axioms Universality.Catalogue.five_points
