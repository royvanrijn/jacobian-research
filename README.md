# Erdős problem 943 on sums of powerful numbers

For every real ε > 0 and all sufficiently large n, at most n^ε ordered
pairs of powerful natural numbers sum to n. A positive integer is powerful
if every prime that divides it occurs to exponent at least two. The count
may be zero.

The single target is `Erdos943.erdos_943`. This is the affirmative answer to
[the main Formal Conjectures question](https://github.com/google-deepmind/formal-conjectures/blob/dafc97c41c5b3807281840878d096534769e7876/FormalConjectures/ErdosProblems/943.lean).
The [benchmark](https://github.com/google-deepmind/formal-conjectures/blob/bench-v1-lean4.27.0/FormalConjectures/ErdosProblems/943.lean)
wraps that proposition in an answer placeholder. Here the theorem states the
proposition directly. The separate bound with exponent 7/18 + ε is not a
premise. The package makes no claim to formalize the asymptotics for triples.

## Statement and conventions

`Erdos943Challenge.lean` imports only Mathlib. Its one deliberate `sorry`
marks the statement to be checked by Comparator. `Erdos943Solution.lean`
proves it without importing the challenge. Both use the same five
definitions from the Formal Conjectures revision above. The newer Mathlib
spells the set as `{n | Powerful n}`. The indicator convolution counts
ordered pairs in the natural numbers, including a diagonal pair once.

Let r(n) denote that convolution and R(n) the count using positive summands.
Both 0 and 1 satisfy the formal predicate. For positive n, `SquareFull.sumRep_exact`
proves that r(n) = R(n) + 2 if n is powerful and r(n) = R(n) otherwise.
The proof gives R(n) ≤ C(ε) n^ε for all n ≥ 1. Applying it with ε/2 absorbs
the constant and endpoints, giving r(n) + 1 ≤ n^ε eventually. The function
log(1 + r(n)) / log n tends to zero and supplies the exponent in the theorem.
The equivalence in the other direction follows by bounding any such exponent
above by ε eventually.

## Proof

1. `SquareFull.Rational` and `SquareFull.Product` specialize OpenAI's joint
   radical bound to rational numbers u/w from positive coprime triples
   u + v = w. Their height is log w. Each contributing finite place injects
   into a prime of the product of the entries across all coordinates.
2. `SquareFull.Grid` counts triples with a common prime cover. When the
   radical outside that cover is small, every tuple belongs to the zero
   set of a fixed nonzero polynomial. Interpolation bounds the size of the
   set of possible rational coordinates.
3. `SquareFull.Reduction` removes the common divisor of the two summands.
   Write the reduced entries as A x² and C z² with A,C squarefree. Outside
   the target's prime divisors, square-fullness forces the primes of the
   reduced entries to divide xz. For large AC the grid bound applies.
4. For small AC, `SquareFull.Determinant` groups solutions of a fixed
   quadratic equation by a divisor of the reduced target. Within suitable
   dyadic intervals, divisibility and size force the determinant of two
   solutions in a group to vanish. `SquareFull.Count` and `SquareFull.Large`
   combine these estimates. `SquareFull.Divisors` bounds the fifth power
   of the divisor count by a constant times any positive power. Choosing
   the dimension after ε gives the pointwise estimate in `SquareFull.Pointwise`.

## Reproduce

Use Linux with Elan and Git. The toolchain is Lean 4.35.0-rc2. Keep the
committed Lake manifest. The first run downloads the packages and builds
the external OAI library.

~~~sh
lake exe cache get
lake build
lake env lean Audit.lean
lake comparator
~~~

The last command uses bubblewrap on Linux and compares the two modules.
Run it from the same directory as the manifest after building dependencies.
Lake includes the Lean primitives required for comparison automatically.

The expected axioms of the solution are `propext`, `Classical.choice` and
`Quot.sound`. A local comparison does not register a result with Palomar.

## Sources and credit

Roy van Rijn directed the work. OpenAI's ChatGPT and Codex assisted the
mathematical derivation and wrote the Lean code. See `formalization.yaml` for
the sources, the roles of the tools and the limits of review.

* [Roy van Rijn's earlier formalization](https://github.com/royvanrijn/jacobian-research/tree/7afa479e065ce9614531b2d6dc581cc9b652db44/research/arithmetic/formal/square-full)
  supplies the proof of the pointwise estimate. This edition uses the Lean
  module system, adds a direct import for rational places and proves the
  divisor estimate locally by Bernoulli's inequality.
* [OpenAI's joint radical theorem](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Vojta/Unbounded/LinearForms/Bounds.lean)
  enters via the pinned OAI library of [Max Guillabert's compatibility port](https://github.com/max-otc/crx-erdos-208/blob/9b28466e157ed400f12ef1a4721d5a193a9690aa/OAI/PATCHES.md).
  That repository's challenge and solution for problem 208 are never imported.
* The definitions, the statement and `sumRep_def` are adapted from
  [Formal Conjectures](https://github.com/google-deepmind/formal-conjectures/tree/dafc97c41c5b3807281840878d096534769e7876/FormalConjecturesForMathlib),
  copyright 2025 The Formal Conjectures Authors, Apache-2.0.
  [Adam Haytoumi's earlier result](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-11-000064)
  illustrates the same set notation for the weaker exponent.

The isolated source snapshot is licensed under Apache-2.0. External
dependencies and cited works keep their respective licences.
