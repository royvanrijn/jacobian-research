import SquareFull
import Lean.Util.CollectAxioms

/-! Reject additional axioms, including placeholder proofs, in the transitive
closure of every public endpoint. Run with lake env lean Audit.lean. -/
open Lean in
run_cmd do
  let allowed := [`propext, `Classical.choice, `Quot.sound]
  for decl in [``OAI.NumberTheory.Vojta.Unbounded.LinearForms.jointRadicalBound,
               ``Erdos943.erdos_943, ``Erdos943.erdos_943.variants.upper_bound_seven_eighteenths,
               ``SquareFull.full_iff_powerful, ``SquareFull.sumRep_exact,
               ``SquareFull.product, ``SquareFull.shared, ``SquareFull.radical_bound,
               ``SquareFull.pointwise, ``SquareFull.erdos943_explicit, ``SquareFull.realHeight, ``SquareFull.radical_realHeight,
               ``OAI.Ostmann.Arithmetic.divisors_card_pow_le_rpow,
               ``SquareFull.radical_uniform,
               ``SquareFull.tailBoundAt,
               ``SquareFull.realTail,
               ``SquareFull.rootTail,
               ``SquareFull.tailBound, ``SquareFull.Coordinates.unique, ``SquareFull.Full.coordinates,
               ``SquareFull.commonSquares, ``SquareFull.unrestricted, ``SquareFull.content_bounds,
               ``SquareFull.sandwich, ``SquareFull.rootSum, ``SquareFull.primitiveSum,
               ``SquareFull.primitiveEstimates, ``SquareFull.leadingA] do
    let axs ← collectAxioms decl
    for ax in axs do
      unless allowed.contains ax do
        throwError "Unexpected axiom {ax} in {decl}"
    logInfo m!"{decl} uses {axs}"

#print axioms Erdos943.erdos_943
#print axioms Erdos943.erdos_943.variants.upper_bound_seven_eighteenths
#print axioms SquareFull.realHeight
#print axioms SquareFull.radical_uniform
#print axioms SquareFull.realTail
#print axioms SquareFull.rootTail
#print axioms OAI.NumberTheory.Vojta.Unbounded.LinearForms.jointRadicalBound
#print axioms OAI.Ostmann.Arithmetic.divisors_card_pow_le_rpow
#check Erdos943.erdos_943
#check SquareFull.sumRep_exact
#check SquareFull.erdos943_explicit
#check SquareFull.realHeight
#check SquareFull.radical_uniform
#check SquareFull.realTail
#check SquareFull.rootTail
#check SquareFull.tailBound
#check SquareFull.primitiveEstimates
#check SquareFull.leadingA
