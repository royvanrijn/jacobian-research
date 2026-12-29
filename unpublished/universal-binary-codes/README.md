# Universal Binary Codes in One Modular Form

Roy van Rijn · 29 December 2026 · Ready for mathematical review

[Read the paper](paper.pdf) · [LaTeX source](main.tex) · [Source and supplement](source.zip) · [Literature review](LITERATURE.md) · [Reproduction instructions](REPRODUCE.md)

Theorem 1.1 constructs uniform binary linear codes by reading a single bit
per coordinate with a common moving prime. It determines two separate
minima in this model. Section 4 gives explicit primes for a Hamming code.
Section 6 and Appendix A prove the arithmetic input in terms of negative
twist ratios at conductor 431.

Section 7 reads a binary matrix and all its minors on the same primes.
It gives a uniform Grassmannian law and a formula for the simultaneous
2-Selmer dimensions, including the contribution from edges between
moving vertices. Theorem 7.4 proves the full edge law with a common
prime bound for fixed dimensions and progressions. The proofs require
no other manuscript from this project.

## Verification and review

The current PDF has 19 pages. The [metadata](metadata.json) pins the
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
* **PDF-only reading.** A fresh isolated Codex reviewer received just
  the 19-page PDF with SHA-256
  `af1b9c85b8ee484ce401a9e299730164c3cf481d66c8717ea5a41d75100b5069`
  and the five reader questions. It identified the separate coding
  optima and the matrix and Selmer extension, explained matching
  expansion and uniform adjacencies, and located the main difficulty
  in Theorem 6.1 and Appendix A. It distinguished Lemma 7.3 from the
  successive-prime argument and identified the fixed-size restriction
  and the moving-block condition for twice the corank. It could not
  check the cited normalizations or replay the supplement from the
  article alone. It suggested a table comparing the conventions in
  Kato with equation (7). Section A.6 gives that comparison in prose.
  Checking those conventions remains a priority for specialist review.
* **Build and layout.** The clean archive rebuild reproduced the PDF
  byte for byte. There were no unresolved references, citation or box
  warnings. Checked all rendered pages, the three tables, appendix
  displays and all 19 bibliography link targets.

The review is internal. There has been no independent replay, formal
verification, external human review, submission or public deposit.
Priorities for specialist review are the integral comparison in
Appendix A and the transfer from optimal embeddings to the normalized
theta coefficient. The joint extremal question is open here for
general dimension.
