# Square-full sums and bounded differences in Lean

[Formal Conjectures #943](SquareFull/Erdos943.lean) · [Positive summands](SquareFull/Statements.lean) · [Proof of the uniform estimate](SquareFull/Pointwise.lean) · [Axiom audit](Audit.lean)

Lean supplement to *Square-full sums, differences and additive triples*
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

The [Lean proof](SquareFull/Erdos943.lean) gives `Erdos943.erdos_943` with
the signature from [Google DeepMind's Formal Conjectures, problem 943](https://github.com/google-deepmind/formal-conjectures/blob/dafc97c41c5b3807281840878d096534769e7876/FormalConjectures/ErdosProblems/943.lean).
It imports the upstream [`Nat.Powerful`](https://github.com/google-deepmind/formal-conjectures/blob/dafc97c41c5b3807281840878d096534769e7876/FormalConjecturesForMathlib/Data/Nat/Full.lean)
and [`AdditiveCombinatorics.sumRep`](https://github.com/google-deepmind/formal-conjectures/blob/dafc97c41c5b3807281840878d096534769e7876/FormalConjecturesForMathlib/Combinatorics/Additive/Convolution.lean)
definitions. Both definitions and their imports compile unchanged under
the project's Lean 4.34.1 and Mathlib pins. The upstream project specifies
Lean 4.33.1. We do not import the upstream problem module.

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
The same proof gives the file's separate 7/18 + ε variant.

On each replay the script compares both signatures with the pinned file
and compiles the two upstream propositions before importing any local
proof. A second Lean module checks the local proofs against those types.
It carries no claim of upstream acceptance or independent review.

## Replay

Use Linux or WSL with Git, Bash, GNU coreutils, Python 3 and Elan.
From this directory (the extracted `erdos943-lean` directory in the ZIP)
run the commands below. Allow network access for the pinned Lean compiler,
Mathlib, its dependencies and their build caches. A first build needs
several GB of storage. Set `LEAN_NUM_THREADS` lower if memory is limited.

```sh
bash replay.sh --kernel
LEAN_NUM_THREADS=3 lake env leanchecker -v SquareFull
```

The ZIP supplies the imported OpenAI and Formal Conjectures modules as
source under `vendor/`, each with the upstream LICENSE and Git revision.
It also includes the Formal Conjectures problem file for signature checks.
Running the script in the archive verifies the files against `SHA256SUMS`
before the build. In a repository checkout the script obtains the same
sources using Git. Success requires exit code zero. Look for
`Checked both pinned Formal Conjectures signatures for problem 943`
and `All selected declarations replayed` in the first command's output.

The [script](replay.sh) checks the source revisions, Lean version and shared
package revisions, runs Lake, and runs an audit that fails on any transitive
axiom outside `propext`, `Classical.choice` and `Quot.sound`.
The `--kernel` option also runs the standalone [replay driver](Replay.lean).
It collects the declarations used by the selected endpoints, checks the
axiom names, and sends their transitive closure to Lean's kernel in an
empty environment. The driver uses Lean's import API and is separate
from the proof modules. The second command replays the local modules in
Lean's kernel over their imports. For a longer replay of all imports
in an empty environment, use `bash replay.sh --fresh`. Lean's own checker is an internal
check. Independent verification and external review are separate.

Lean 4.34.1 and Mathlib revision
`d13f23b723b8a846827a245b89c10fc7d3f11612` match the
[OpenAI source revision](https://github.com/openai/math/tree/0a7d702ba75db81ba09de7600adeefcd637588c1/lean).
Lake builds the imported modules from the pinned sources under
`.lake/openai`. The two mathematical inputs are the
[joint radical theorem](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Vojta/Unbounded/LinearForms/Bounds.lean)
with its [affine statement](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Vojta/Unbounded/LinearForms/JointRadical.lean)
and the [divisor power bound](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Ostmann/Arithmetic/DivisorGrowth.lean).
The comparator challenges are unnecessary for this build.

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
