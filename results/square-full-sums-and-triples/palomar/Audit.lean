module

import Erdos943Solution
import Lean.Util.CollectAxioms
#print axioms Erdos943.erdos_943
#print axioms OAI.NumberTheory.Vojta.Unbounded.LinearForms.jointRadicalBound
#print axioms SquareFull.sumRep_exact
#print axioms SquareFull.tau_fifth
open Lean in
run_cmd do
  for decl in [``Erdos943.erdos_943, ``SquareFull.sumRep_exact, ``SquareFull.tau_fifth,
      ``OAI.NumberTheory.Vojta.Unbounded.LinearForms.jointRadicalBound] do
    for ax in ← collectAxioms decl do
      unless [`propext, `Classical.choice, `Quot.sound].contains ax do
        throwError "Unexpected axiom {ax} in {decl}"
