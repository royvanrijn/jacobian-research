# Elliptic periods and the pure cohomology of A_g in degree 2g−2

[Article](paper.pdf) · [LaTeX](main.tex) · [Mathematical record](../../research/arithmetic/PRIMITIVE_ELLIPTIC_PERIODS.md)

García–Greer–Iribar López prove cohomological modularity and state the
upper bound for the pure quotient. Their Theorem B under Hecke simplicity
and Corollary B.1 cover selected genera. The new lower bound pairs a
primitive coefficient on the rank-one link against an off-centre period.
It gives full rank on the entire cusp space. The pure-group argument
combines this with the all-rank formula in Canning–Petersen–Taïbi §7.

## Scope and build

Theorem 1 concerns ordinary rational cohomology over the complex numbers
at full level. It determines the lowest weight in degree \(2g-2\).
It makes no assertion about higher weights, the Chow analogue or pullback
to curves. The proof does not depend on a computation.

Run in this directory with TeX Live 2023/Debian and latexmk 4.83.

```sh
SOURCE_DATE_EPOCH=1798588800 FORCE_SOURCE_DATE=1 latexmk -pdf -jobname=paper -interaction=nonstopmode -halt-on-error main.tex
```

The bibliography is included. A separate build using only the source
produced a byte-identical PDF. The log had no unresolved references,
warnings or box diagnostics. All 12 pages were rendered and inspected,
including the normal equations, sign calculation and references.
[Metadata](metadata.json) pins the current source and PDF.

## Proof and references

- Proposition 2, Theorem 3 and Lemma 4 give the marked link, compact test
  and signed wall integral. Proposition 5 uses the Hecke series at
  \(2g-3\) and a triangular Fourier basis. Neither the cycle modularity
  theorem nor the endoscopic classification enters this lower bound.
- The coefficient map uses García–Greer–Iribar López v1, Theorem A,
  §3 Theorem 3.6 and (25), including the compactified elliptic
  pushforward and the constant term. Theorem B and Corollary B.1
  specify the earlier range. Theorem 13 of Giansiracusa–Kupers–Tshishiku
  v2 gives the cohomological basis and nonzero constant line directly.
- Proposition 6 uses the Betti formula in Canning–Petersen–Taïbi v1,
  §7, Theorem 7.1, with trivial coefficient system. We checked the
  degree convention against (7.1), the level-one parity against
  Taïbi v2, Remark 3.1.4 and the appendix to Hulek–Tommasi v3,
  Definitions 4–5. The proof uses the minimum of the degree bound
  on the truncated interval. The full-spin estimate suffices.
- Section 7.1 compares Appendix Remark 6(ii) with the sign formula
  preceding CPT Theorem 2.4 and the Type C calculation. Taïbi v2
  (4.7.3) fixes the even-position sign. Propositions 3.5.2 and 6.2.1
  exclude the four-dimensional orthogonal alternative in the adjacent
  odd degree. Table 3 gives the two weight-16 examples. It has a finite
  cutoff and supplies no all-genus estimate.
- For the classification proviso on CPT p. 5 the argument imports
  Halleck-Dubé v1, Theorems 1.1 and 1.4, with the comparison and
  stabilization argument of §1.14. This is a recent preprint input.
  Durfee, Lemma 2(2), applies to the projective coarse Satake variety
  and its rationally smooth open subset. Surjectivity on the lowest
  weight becomes an isomorphism by comparing the two bounds.
- These are checks on the cited statements and their application.
  They do not constitute a new verification of the full trace formula,
  weighted fundamental lemmas or modularity theorem. The bibliography
  gives the versions used. No priority determination is claimed.

## Internal review

The PDF-only reading used the 12-page edition with SHA-256
`0eb3b790f87a1a5dcde6c260149e8fa1c8dceead42e2083d2f3bf28bd96dc94f`.
A fresh ChatGPT reader received only the compiled article and five
review questions. It read text extracted from all pages without
consulting other files, research history or outside sources.

1. The reader identified the compact period and full cusp rank as the
   main contribution, and distinguished the known modularity and stated
   upper bound from the uniform calculation and restriction conclusion.
2. It recovered the primitive quotient, unequal exponents and the
   invertible Hecke series as the mechanism.
3. It located the hardest comparison in Lemma 4 and §§4–5, including
   the determinant, nonsaturated counts and labelled unfolding.
4. It identified the lowest-weight restriction and the open Chow analogue.
5. The main obstacle was verification of the automorphic imports from
   the PDF alone. The reader also requested separation of the adjacent
   degree, a narrower statement of rationality and removal of repetition.

The revision explains how the weighted fundamental lemmas enter, isolates
the degree \(2g-1\) exclusion, and states rationality on the tested span.
A separate source-based AI referee reconstructed the branch counts, current,
normal determinant and spin sign. It caught an erroneous reference to a
quotient by Hodge classes. The product is algebraic and is detected modulo
the tautological subspace. The corrected passages were checked in the
rebuilt PDF. These reviews are internal.

From the repository root, the optional check is

```sh
python3 research/arithmetic/check_primitive_elliptic_periods.py
```

On CPython 3.12.3 it matched the three period series through degree eight
with first pairs \((1,-528),(1,0),(0,1)\), and passed the mixed
degree-twelve determinant at 17 slopes and the negative controls.
A separate AI calculation with alternative coset representatives and
the Eisenstein formula for the discriminant also recovered the three
series through degree eight. These finite checks do not certify the
geometry or the all-rank assertion.

## Outstanding review

Obtain independent specialist review of the descent of the marked
branches, the primitive coefficient and the current paired with their
Thom classes. Separately check the application of the all-rank formula,
the classification inputs, and the half-spin convention against the
primary proofs. There has been no external review or formal verification.
