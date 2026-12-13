import Lean

/-! Standalone driver for a fresh kernel replay of the selected proofs.
Like LeanChecker, load compiled declarations and send them to the Lean kernel.
Restrict to the transitive proof dependencies, including entire inductive
blocks. This driver is never imported by the proof modules. -/
open Lean
partial def closure (env : Environment) (stack : List Name)
    (seen : Std.HashMap Name ConstantInfo) : IO (Std.HashMap Name ConstantInfo) := do
  match stack with
  | [] => return seen
  | n :: tail =>
    if seen.contains n then return ← closure env tail seen
    let some ci := env.find? n | throw <| IO.userError s!"unknown declaration {n}"
    let mut todo := ci.getUsedConstantsAsSet.toList ++ tail
    match ci with
    | .inductInfo i => todo := i.all ++ i.ctors ++ todo
    | .recInfo i => todo := i.all ++ todo
    | .ctorInfo i => todo := i.induct :: todo
    | .quotInfo _ => todo := [`Quot,`Quot.mk,`Quot.lift,`Quot.ind,`Eq] ++ todo
    | .axiomInfo _ =>
      unless [`propext,`Classical.choice,`Quot.sound].contains n do
        throw <| IO.userError s!"unexpected axiom {n}"
    | _ => pure ()
    return ← closure env todo (seen.insert n ci)

unsafe def main : IO Unit := do
  initSearchPath (← findSysroot)
  withImportModules #[{module := `SquareFull}] {} fun env => do
    let names := [`Erdos943.erdos_943, `Erdos943.erdos_943.variants.upper_bound_seven_eighteenths,
      `SquareFull.full_iff_powerful, `SquareFull.sumRep_exact, `SquareFull.erdos943_explicit, `SquareFull.realHeight,
      `SquareFull.radical_realHeight, `OAI.Ostmann.Arithmetic.divisors_card_pow_le_rpow,
      `SquareFull.radical_uniform,
      `SquareFull.tailBoundAt,
      `SquareFull.realTail,
      `SquareFull.rootTail,
      `SquareFull.tailBound, `SquareFull.sandwich,
      `SquareFull.primitiveEstimates, `SquareFull.primitiveSum, `SquareFull.rootSum,
      `SquareFull.commonSquares, `SquareFull.leadingA, `SquareFull.unrestricted,
      `SquareFull.pointwise, `SquareFull.erdos943, `SquareFull.product,
      `SquareFull.shared, `SquareFull.radical_bound, `SquareFull.content_bounds,
      `SquareFull.Coordinates.unique, `SquareFull.Full.coordinates]
    let m ← closure env names {}
    IO.println s!"Rechecking {m.size} declarations from the transitive proof closure"
    (← IO.getStdout).flush
    let replayed ← (← mkEmptyEnvironment).toKernelEnv.replay m
    for name in names do
      unless replayed.find? name |>.isSome do throw <| IO.userError s!"missing {name}"
    IO.println "All selected declarations replayed"
