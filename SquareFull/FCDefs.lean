/-
Copyright 2025 The Formal Conjectures Authors.
Copyright 2026 Roy van Rijn.

Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at

    https://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.
-/
module

public import Mathlib.Algebra.Group.Indicator
public import Mathlib.Algebra.Order.Ring.Nat
public import Mathlib.Algebra.Order.Star.Basic
public import Mathlib.Analysis.Asymptotics.Defs
public import Mathlib.Analysis.SpecialFunctions.Pow.Real
public import Mathlib.Data.Nat.PrimeFin
public import Mathlib.RingTheory.PowerSeries.Basic

@[expose] public section

namespace Set

variable {α R : Type*} [One R] [Zero R] (A : Set α)

/-- The indicator with value one on A and zero elsewhere. -/
noncomputable def indicatorOne : α → R := indicator A (fun _ ↦ 1)

scoped notation "𝟙_" A:max => indicatorOne A

end Set

namespace AdditiveCombinatorics

open Finset Set

variable {R : Type*} [Semiring R]

/-- At n, sum f(a)g(b) over all ordered pairs of naturals a + b = n. -/
def sumConv (f g : ℕ → R) (n : ℕ) : R := ∑ p ∈ antidiagonal n, f p.1 * g p.2

infixl:70 " ∗ " => sumConv

/-- The number of ordered representations of n by two members of A. -/
noncomputable def sumRep (A : Set ℕ) : ℕ → ℕ := (𝟙_A ∗ 𝟙_A)

end AdditiveCombinatorics

namespace Nat

/-- Each prime factor of n divides n to at least the kth power. -/
def Full (k : ℕ) (n : ℕ) : Prop := ∀ p ∈ n.primeFactors, p^k ∣ n

/-- Every prime dividing n occurs with exponent at least two for n positive.
Both 0 and 1 satisfy the predicate by the empty prime factor convention. -/
abbrev Powerful : ℕ → Prop := (2).Full

end Nat

namespace AdditiveCombinatorics
open Finset Set

open scoped Classical in
lemma sumRep_def (A : Set ℕ) (n : ℕ) :
    sumRep A n = ((antidiagonal n).filter (fun (p : ℕ × ℕ) ↦ p.1 ∈ A ∧ p.2 ∈ A)).card := by
  simp only [sumRep, sumConv, indicatorOne, indicator, mul_ite, mul_one, mul_zero]
  push_cast [← ite_and, card_filter, and_comm]
  congr!

end AdditiveCombinatorics
