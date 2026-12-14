module
import Counting
import Lean.Util.CollectAxioms

#print axioms PowerfulAP.admissible
#print axioms PowerfulAP.quartic
#print axioms PowerfulAP.elliptic
#print axioms PowerfulAP.narrow
#print axioms PowerfulAP.threeElevenths
#print axioms PowerfulAP.balancedFloor
#print axioms PowerfulAP.weighted_bound

open Lean in
run_cmd do
  for decl in [``PowerfulAP.admissible, ``PowerfulAP.quartic, ``PowerfulAP.elliptic,
               ``PowerfulAP.narrow, ``PowerfulAP.threeElevenths,
               ``PowerfulAP.balancedFloor, ``PowerfulAP.weighted_bound] do
    for ax in ← collectAxioms decl do
      unless [`propext, `Classical.choice, `Quot.sound].contains ax do
        throwError "Unexpected axiom {ax} in {decl}"
