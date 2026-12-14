module
import Erdos937Solution
import Lean.Util.CollectAxioms

#print axioms Erdos937.erdos_937
open Lean in
run_cmd do
  for ax in ← collectAxioms ``Erdos937.erdos_937 do
    unless [`propext, `Classical.choice, `Quot.sound].contains ax do
      throwError "Unexpected axiom {ax}"
