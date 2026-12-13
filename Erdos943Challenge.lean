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

/-!
# Erdős problem 943 on sums of powerful numbers

For every positive real ε, the number of ordered representations of n as a
sum of two powerful numbers is at most n^ε for all sufficiently large n.
A positive integer is powerful when every prime divisor has exponent at
least two. The count can be zero. There is no lower bound.

The five definitions below come from Google DeepMind's Formal Conjectures
at dafc97c41c5b3807281840878d096534769e7876. The extracts from Indicator,
Convolution and Full have been combined, with shorter documentation and
only Mathlib imports. We spell the set of powerful numbers with set-builder
notation for the newer Mathlib. The original predicate includes zero, since
its set of prime factors is empty. Thus for n positive the convolution adds
exactly two ordered pairs to the positive count if n is powerful, and none
otherwise. The solution proves this identity.
-/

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

open AdditiveCombinatorics Nat Filter

namespace Erdos943

/-- The convolution for powerful numbers is eventually bounded above by n
raised to a real exponent tending to zero. This is the affirmative answer to
the main question in Formal Conjectures, Erdős problem 943. -/
theorem erdos_943 :
    ∃ (o : ℕ → ℝ), o =o[atTop] (1 : ℕ → ℝ) ∧ ∀ᶠ n in atTop, (sumRep {n | Powerful n} n) ≤ (n : ℝ)^(o n) := by
  sorry

end Erdos943
