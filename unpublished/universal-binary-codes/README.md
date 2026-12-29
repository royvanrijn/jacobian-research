# Universal Binary Codes in One Modular Form

Roy van Rijn · 29 December 2026 · Ready for mathematical review

[Read the paper](paper.pdf) · [LaTeX source](main.tex) · [Source and supplement](source.zip) · [Literature review](LITERATURE.md) · [Reproduction instructions](REPRODUCE.md)

Theorem 1.1 constructs uniform binary linear codes by reading a single bit
per coordinate with a common moving prime. It determines two separate
minima in this model. Section 4 gives explicit primes for a Hamming code.
Lemma 4.2 marks the complement coset, giving the general lower bound
$m(k,2)\ge n_2(k+1,k)-1$. Proposition 4.3 gives direct proofs of
$m(10,2)=29$, $m(11,2)\ge32$ and $m(12,2)\ge35$. The [table
comparison](LITERATURE.md#minimal-lengths-and-the-complement-coset)
covers dimensions 1–17, including the external inputs for 13, 14 and 17.

Section 6 and Appendix A prove the arithmetic input in terms of negative
twist ratios at conductor 431.

Section 7 reads a binary matrix and all its minors on the same primes.
It gives a uniform Grassmannian law and a formula for the simultaneous
2-Selmer dimensions, including the contribution from edges between
moving vertices. Theorem 7.4 proves the full edge law with a common
prime bound for fixed dimensions and progressions. The proofs require
no other manuscript from this project.

## Verification and review

The current PDF has 21 pages. The [metadata](metadata.json) pins the
edition and supplement. The following internal checks were performed by
Codex on 29 December 2026.

* **Scope and logic.** Checked the empty matching, zero and repeated
  coordinates, the two implications of the simplex test, inactive
  vertices in the hyperplane argument, the rank and maximum-weight
  bounds, the simultaneous probability estimate, both parities of the
  triple count and the four small dimensions. Universal through a
  dimension allows all finite lengths. The two minima need not hold
  together and there is no bound here on the size of the primes.
* **Arithmetic.** Checked the unit stabilizer at −3, both embedding
  orientations, the reference ratio, the common local quadratic form,
  vanishing at 3 and the cyclotomic intersection. Traced the degree,
  module, limit and specialization arguments in Appendix A separately.
  The height-one comparisons use bounded orders and the base comparison
  keeps both ordinary factors. The rational divisibility uses Kato
  17.4(2) only away from two. The [literature record](LITERATURE.md)
  identifies the inspected inputs and closest comparisons.
* **Finite evidence.** The self-contained [Sage program](verify.py)
  invokes the [GP script](symbols.gp). The checks in
  [REPRODUCE.md](REPRODUCE.md) passed after clean extraction, including
  the certified class group, explicit Hilbert matrix, 432 paths,
  37-class mass, nine ratio comparisons, twelve direct table entries,
  300 pair counts and 256 determinants. A copy with one incorrect
  modular-symbol difference was rejected. The programs adapt the
  existing 431 and universal-pool computations. They share inputs and
  mathematical reductions with the original code. The scripts do not
  independently prove the infinite statements.
* **Several primes.** Checked the two orders of density limits and
  the common-bound proof separately. The latter uses character
  separation on the splitting field, principal generators with a
  positive real embedding and the ninth moment over the cubic
  integer lattice. The GP checks include the three generators at two
  and a norm-one unit. The Sage checks include 27 direct coefficients,
  16,384 block ranks and 5,120 determinant identities. Altering the
  repeated-column coefficient from 8 to 12 in a test copy triggered
  the expected assertion. The Selmer dimensions use Section 6.
* **Minimal lengths.** Verified the two spans and both marker cosets,
  including dimension one. In the even subcode distinct columns allow
  at most one zero column. Both cases are covered. Checked the length-32
  polynomial, each weight identity by exact rational row reduction and
  the dimension-ten generator on 1,023 hyperplanes. Changing 2944 to
  2943 in a test copy failed at the expected identity. Replayed all
  17 comparisons. The length-41 exclusion is taken from Proposition 2
  of Bouyuklieva and Bouyukliev without repeating their enumeration.
  The length-35, dimension-17 exclusion is a table input. Its underlying
  preprint was unavailable. No claim of priority is made.
* **PDF-only reading.** An isolated Codex reviewer received just the
  21-page PDF with SHA-256
  `0b6d39fac9d50cfdaaed4d97125f7cd20450afa96036e003051b449ae6588d03`
  and the five reader questions. It identified the separate coding
  optima, the three direct marker results and the several-prime law.
  It traced matching expansion, the simplex test and forced columns to
  the pool result. It located the hardest step in Theorem 6.1 and
  Appendix A, and the common-bound estimate in Lemma 7.3. It noted the
  limits on simultaneous optimization and on the corank formula.
  It could not audit Kato's conventions, the outside exclusions,
  priority or the computational supplement from the PDF alone.
  It requested explicit mention of the fifth dual weight equation.
  The revised proof now states where it is used for both lengths.
  Rechecked the affected identities and pages in the final build.
* **Build and layout.** The clean archive rebuild reproduced the PDF
  byte for byte. There were no unresolved references, citation or box
  warnings. Checked all rendered pages, the tables, appendix displays
  and all 21 bibliography link targets.

The review is internal. There has been no independent replay, formal
verification, external human review, submission or public deposit.
Priorities for specialist review are the integral comparison in
Appendix A and the transfer from optimal embeddings to the normalized
theta coefficient. The joint extremal question is open here for
general dimension.
