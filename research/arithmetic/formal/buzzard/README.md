# Buzzard’s Question 4.4 at level one, p = 2

[Three-page note](question-4-4.pdf) · [TeX](question-4-4.tex) · [Lean proof](Buzzard.lean) · [Axiom audit](Audit.lean)

Can one bound the degree of the local coefficient field of a normalized
eigenform by fixing just the level and the prime? The written argument
gives a negative answer at level one and the prime two. The second Fourier
coefficient alone forces arbitrarily large degrees.

For the short proof take the sequence with $e=u=1$ in
[Theorem QF3](../../BUZZARD_FIELDS.md#an-iterated-merger).
Weights 30 and 4158 give the first quadratic and quartic in the sequence.
The quartic by itself answers Question 4.3. Question 4.4 needs all the stages.

## Reading the argument

1. Page 1 deduces the bound from the residual matrix identity (1).
   Only a lower bound is needed, so Gauss’s lemma suffices even for
   nonmonic polynomials and repeated residual factors.
2. Pages 2–3 derive (1) from the estimates in
   [the companion proof](../../BUZZARD_CALEGARI.md).
   The essential estimates are (9)–(14b), the strict inequalities in
   (12) just before a merger, and the final classical comparison.
   Knowledge of the Newton polygon alone would give no such matrix identity.
3. [QF3](../../BUZZARD_FIELDS.md#an-iterated-merger) gives the stronger
   conclusion that the whole coefficient field is unramified of exact
   degree $2^n$ for a simple eigenvalue. The proof uses simplicity and
   lifting. The shorter argument does not require either conclusion.

## What Lean checks

In the notation of (1), put the first $m$ coordinates first, the last $m$
in reverse order next, and the middle coordinates last. Then the matrix is

$$
\begin{pmatrix}A&I&0\\ I&0&0\\0&0&D\end{pmatrix},
\qquad A=M_{n-1}.
$$

Here $D$ is a reversal, possibly empty. The inductive predicate
`Buzzard.Blocks n P` starts with $X-1$ and takes the characteristic
polynomial of this block matrix at each step, allowing arbitrary $D$
over the binary field. The old matrix need only have the previous
characteristic polynomial. Permuting coordinates preserves it.

- `Buzzard.Blocks.irreducible_factor` proves that $P$ has an irreducible
  factor of degree exactly $2^n$ over the binary field.
- `Buzzard.local_factor` takes any polynomial over the 2-adic integers
  with nonzero reduction divisible by $P$. It gives an irreducible
  factor over the 2-adic field of degree at least $2^n$.
- `Buzzard.large_root` assumes the reduction is $X^j P$. It finds a root
  $z$ such that every finite extension inside the algebraic closure
  containing $2^s z$ has degree at least $2^n$, for the specified $s$.
- `Buzzard.unbounded` applies this to a family satisfying the reduction
  at every positive stage, with arbitrary rescaling exponents.

For (1), use $j=d-2r$ and $s=6r$. Deriving the reduction for the actual
Hecke polynomials, reordering the matrices, and passing from a Hecke root
to a normalized eigenform remain written arguments. The full answer
to Question 4.4 has no end-to-end Lean verification or external review.

## Replay

Use Lean 4.34.1 and mathlib revision
`d13f23b723b8a846827a245b89c10fc7d3f11612` from the manifest.
With Elan installed, run in this directory.

```sh
lake exe cache get
lake build
lake env lean Audit.lean
```

The local build reused the pinned mathlib cache. Each of the six audited
declarations reported only `propext`, `Classical.choice` and `Quot.sound`.
There are no custom axioms or unfinished proofs. This was an internal run.

To rebuild the note with pdfLaTeX, run the following command twice.

```sh
SOURCE_DATE_EPOCH=1798502400 pdflatex -halt-on-error question-4-4.tex
```
