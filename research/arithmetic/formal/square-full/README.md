# Square-full sums and bounded differences in Lean

[Formal Conjectures #943](SquareFull/Erdos943.lean) · [Positive summands](SquareFull/Statements.lean) · [Proof of the uniform estimate](SquareFull/Pointwise.lean) · [Axiom audit](Audit.lean)

Lean supplement to *Erdős Problem 943 and the Asymptotics of Square-Full Triples*
by Roy van Rijn (ORCID 0009-0000-2808-0645). The local proofs were
developed with OpenAI's ChatGPT and Codex. The upstream mathematical
inputs and the source of the problem statement are credited below.

For every real ε > 0 a constant C > 0 bounds the number of ordered positive
square-full pairs with sum N by C N^ε for all positive integers N.
`SquareFull.erdos943_explicit` spells out both divisibility tests and the
summation set. The test allows 1. `SquareFull.realHeight` bounds the sum
of the counts for a+b=N and a=N+b by C X^ε for 2 ≤ X and 1 ≤ N ≤ 2X.
It uses the integer cutoff ⌊X⌋. Neither statement takes a product inequality
or another number-theoretic conjecture as a parameter.

## Formal Conjectures

The [immutable benchmark question](https://github.com/google-deepmind/formal-conjectures/blob/bench-v1-lean4.27.0/FormalConjectures/ErdosProblems/943.lean)
has the form `answer(sorry) ↔ P`. We give the affirmative answer.
[check.py](check.py) extracts `P` from that tag, checks that the later
[problem statement cited in the paper](https://github.com/google-deepmind/formal-conjectures/blob/dafc97c41c5b3807281840878d096534769e7876/FormalConjectures/ErdosProblems/943.lean)
has the same proposition, and compiles it before importing the local proofs.
Lean checks `Erdos943.erdos_943 : P`, the resulting `True ↔ P`, and
the later file's separate \(7/18+\varepsilon\) variant. The replay never
imports either problem module or elaborates the answer placeholder.

The benchmark used Lean 4.27.0. Its prime-factor simplifier uses
`fromExpr?`, which no longer resolves there under Lean 4.34.1.
For the imported [Nat.Powerful](https://github.com/google-deepmind/formal-conjectures/blob/v4.33.1/FormalConjecturesForMathlib/Data/Nat/Full.lean)
and [sumRep](https://github.com/google-deepmind/formal-conjectures/blob/v4.33.1/FormalConjecturesForMathlib/Combinatorics/Additive/Convolution.lean)
we use the compatible `v4.33.1` tag. The checker compares the defining
lines of `Full`, `Powerful`, `sumConv`, `sumRep` and `indicatorOne` with
the benchmark. It also checks that all three imported definition files
match the later revision cited in the paper.

The convolution allows zero because `Nat.Powerful 0` holds.
For positive n, `SquareFull.sumRep_exact` proves

\[
\operatorname{sumRep}(\mathrm{Powerful},n)
= R_+(n;n)+2\,\mathbf{1}_{\mathrm{Powerful}}(n).
\]

Only the ordered endpoints (0,n) and (n,0) can be extra. Let r(n)
denote that convolution. For each ε > 0 the bound with exponent ε/2
gives r(n) + 1 ≤ n^ε eventually. Thus o(n) = log(1 + r(n)) / log n
tends to zero and r(n) ≤ n^o(n) for n > 1, including when r(n) = 0.

## Replay

### Pinned inputs

| Input | Tag or revision |
|---|---|
| Lean | `leanprover/lean4:v4.34.1` |
| [Mathlib](https://github.com/leanprover-community/mathlib4/tree/d13f23b723b8a846827a245b89c10fc7d3f11612) | `d13f23b723b8a846827a245b89c10fc7d3f11612` |
| [OpenAI math](https://github.com/openai/math/tree/0a7d702ba75db81ba09de7600adeefcd637588c1/lean) | `0a7d702ba75db81ba09de7600adeefcd637588c1`, subdirectory `lean` |
| Formal Conjectures benchmark | `bench-v1-lean4.27.0` at `7a41db3d761324599812d6ca6cb6a9f311046dc7` |
| Formal Conjectures definitions | `v4.33.1` at `fd5c0ab5d1a77c2dfc6bd1102e40a350e6a02965` |
| Later signatures including the \(7/18\) variant | `dafc97c41c5b3807281840878d096534769e7876` |

[Lake](lakefile.toml) requires OpenAI's `OAI` package directly.
The two inputs are the [joint radical theorem](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Vojta/Unbounded/LinearForms/Bounds.lean)
with its [affine statement](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Vojta/Unbounded/LinearForms/JointRadical.lean)
and the [divisor power bound](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Ostmann/Arithmetic/DivisorGrowth.lean).
OpenAI's [Lean licence](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/LICENSE)
is Apache 2.0. Sections 1 and 2 permit this use through imported names.
Section 4 sets the conditions for redistributing upstream code. The ZIP
contains the local project and dependency pins only. All upstream packages
are fetched from their repositories.

### Build instructions

Use Linux or WSL with Git, Bash, GNU coreutils, Python 3 and Elan.
From this directory or the extracted `erdos943-lean` directory run

~~~sh
bash replay.sh --kernel
LEAN_NUM_THREADS=3 lake env leanchecker -v SquareFull
~~~

Allow network access and several GB of storage on the first run. Set
`LEAN_NUM_THREADS` lower if memory is limited. The [script](replay.sh)
verifies `SHA256SUMS` when present. [pins.py](pins.py) stages shallow Git
checkouts from the [Lake manifest](lake-manifest.json), checks the 61
revisions, verifies both tags against their commits and compares the
shared dependencies and toolchain with OpenAI's pins. The script runs
`lake build SquareFull`, the signature and deletion tests, and the axiom
audit. Rebuild just the proofs with `lake build SquareFull`.

Use the supplied manifest. `lake update` attempts to regenerate it and
runs an upstream OAI hook that expects the `iut` checkout under OAI's
own package directory. The locked build uses the downstream package
directory and needs no update. For an older checkout with local OAI
objects, start in a fresh directory to avoid stale build products.

### Axiom audit

Run `lake env lean Audit.lean` after building. The following is the
`#print axioms` output from the pinned build.

~~~text
'Erdos943.erdos_943' depends on axioms: [propext, Classical.choice, Quot.sound]
'Erdos943.erdos_943.variants.upper_bound_seven_eighteenths' depends on axioms: [propext, Classical.choice, Quot.sound]
'SquareFull.realHeight' depends on axioms: [propext, Classical.choice, Quot.sound]
'SquareFull.radical_uniform' depends on axioms: [propext, Classical.choice, Quot.sound]
'SquareFull.realTail' depends on axioms: [propext, Classical.choice, Quot.sound]
'SquareFull.rootTail' depends on axioms: [propext, Classical.choice, Quot.sound]
'OAI.NumberTheory.Vojta.Unbounded.LinearForms.jointRadicalBound' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'OAI.Ostmann.Arithmetic.divisors_card_pow_le_rpow' depends on axioms: [propext, Classical.choice, Quot.sound]
~~~

[Audit.lean](Audit.lean) also checks the transitive axiom lists of the
other advertised endpoints and fails on any additional axiom, including
`sorryAx`. The [kernel replay](Replay.lean) checks the selected proofs
and their transitive declarations in an empty Lean environment. Look for
`All selected declarations replayed` and exit code zero. The second
command above checks the local modules over their imports. These are
internal Lean checks. They do not establish independent review.

### Deletion tests

Run `lake env python3 -B check.py` after the build to repeat the two
negative controls. They compile temporary source files under fresh module
names and require the specific missing declaration in each diagnostic.
An unrelated compilation error fails the test.

| Change in a temporary module | Observed result |
|---|---|
| Delete the `Bounds` import from `Product.lean` and keep the rational specialization. | Lean rejects the missing `jointRadicalBound`. |
| Delete the `erdos_943` declaration from `Erdos943.lean` and check the same target. | Lean rejects the missing `Erdos943.erdos_943`. |

The original modules passed. The two failures were expected.

~~~text
Checked bench-v1-lean4.27.0 with answer True and both later Formal Conjectures signatures
Deletion test passed. Lean rejected missing OAI.NumberTheory.Vojta.Unbounded.LinearForms.jointRadicalBound
Deletion test passed. Lean rejected missing Erdos943.erdos_943
~~~

The clean build also excludes the upstream problem file from the
working tree. The checker reads the specification from Git objects.
It imports only the tagged definition modules.

## Proof

1. [Rational specialization](SquareFull/Rational.lean) and [product bound](SquareFull/Product.lean).
   The rational height of u/w in lowest terms with 0 < u < w is log w.
   Each contributing place injects into a prime of the product of the
   entries and has weight log p. A one-sided bound suffices. Specializing
   the field cost at ℚ leaves a fixed constant. The polynomial and constant
   are chosen before the common prime cover.
2. [Grid](SquareFull/Grid.lean). If B and c(q) together cover the primes
   of each triple, the joint radical divides B times the product of the
   c(q). The sum of the strict logarithmic inequalities forces a full
   grid into the exceptional polynomial. Multivariate interpolation
   bounds the number of distinct rational coordinates by its total degree.
3. [Reduction](SquareFull/Reduction.lean). Fix g = gcd(a,b), write
   a/g = A x², b/g = C z² with A,C squarefree. For p outside N, p cannot
   divide g. If p divides a/g but misses x, square-fullness would force
   p² to divide A. Thus B = rad(N) and c = xz suffice, even for primes
   occurring in the common divisor. This avoids separate choices of
   valuation-one factors.
4. [Determinant](SquareFull/Determinant.lean) and [counting](SquareFull/Count.lean).
   With n = N/g and one reference solution (r,s), group solutions by
   gcd(n,xs+rz). The congruence (xs)² ≡ (rz)² mod n implies that for
   two solutions in the same class, n divides twice their determinant.
   Dyadic intervals for x² and z² force the determinant to vanish for
   either sign. This works for n = 1. We bound the number of choices of
   A,C of product j by the divisor count of j.
5. [Large products](SquareFull/Large.lean) and [assembly](SquareFull/Pointwise.lean).
   Since AC(xz)² ≤ w², the grid estimate applies above a constant
   times rad(N)^(2/m) (2X)^(2ρ). A fixed power of the maximum divisor
   function up to (2X)² absorbs all slicing factors. Choosing m after
   ε gives the subpower estimate. The fixed-dimensional result
   `radical_realHeight` retains the product assumption as an argument,
   discharged for every positive m by `SquareFull.product`. The resulting
   theorem with no product premise is `SquareFull.radical_uniform`.

## Triple results and limits

[Canonical coordinates](SquareFull/Canonical.lean) give existence,
uniqueness and scaling of x²y³ with squarefree y. [Common squares](SquareFull/Common.lean)
proves identity (11) even with an arbitrary set of allowed cube vectors.
The upper summation limit X adds only empty fibers above √X.
[Distribution](SquareFull/Distribution.lean) proves the exact finite
sandwich for the gcd law, including empty cutoffs. [Conics](SquareFull/Conics.lean)
proves both exact finite decompositions over the fixed diagonal conics,
retaining the entry gcd test for P and allowing repeated primes for Q.

[Tail](SquareFull/Tail.lean) proves a uniform O_ε(X^((1−v)/2+ε)) bound
at integer X ≥ 1 for triples admitting any cube witness y > X^v.
Dropping squarefreeness of this witness enlarges the counted set.
[Transfer](SquareFull/Transfer.lean) proves `realTail` for all real X ≥ 1
and thresholds T > 0, even for an arbitrary subfamily. In particular
`rootTail` proves the omitted primitive-root count at T = X^(1/7) is
O_ε(X^(3/7+ε)) with no conic estimate assumed.

The theorem `primitiveEstimates` removes the cutoff at v = 1/7 for
both primitivity conditions given the two explicitly stated truncated
estimates. The resulting error is O_ε(X^(3/7+ε)).
[Harmonic summation](SquareFull/Harmonic.lean) deduces
A(X) = (C/2) √X log X + O(√X) from the truncated estimate for Q.
It uses ε = 1/112 to make the power in the Q error 7/16 and bounds
the accumulated error by telescoping the eighth roots.

The uniform conic estimate, identification and summation of its densities,
the separate four-dimensional proof, the unrestricted second term and the
limiting distribution remain outside this formalization. In particular
`primitiveEstimates` has hypotheses even though its axiom audit passes.
