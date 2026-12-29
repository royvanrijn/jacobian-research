# Universal Binary Codes in One Modular Form

Roy van Rijn · 29 December 2026 · Ready for mathematical review

[Read the paper](paper.pdf) · [LaTeX source](main.tex) · [Source and supplement](source.zip) · [Literature review](LITERATURE.md) · [Reproduction instructions](REPRODUCE.md)

Theorem 1.1 constructs uniform binary linear codes by reading a single bit
per coordinate with a common moving prime. It determines two separate
minima in this model. Section 4 gives explicit primes for a Hamming code.
Section 6 and Appendix A prove the arithmetic input in terms of negative
twist ratios at conductor 431. The proofs require no other manuscript
from this project.

## Verification and review

The current PDF has 16 pages. The [metadata](metadata.json) pins the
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
* **PDF-only reading.** A fresh isolated Codex reviewer received only
  the 15-page PDF with SHA-256
  `26107b5a08a46d01fc0c0d1382fe8a6e0751b89fead2d25812fdd1816e4fb727`
  and the five reader questions. It had no research history or other
  supplied files. It identified the contribution as one shared prime
  with sharp separate costs, and the mechanism as a Selmer determinant,
  matching expansion and a uniform column. It located the hardest step
  in Theorem 6.1 and Appendix A. It identified the scope limits of
  relative density, cost by number of primes and the open joint minimum.
  It needed the supplement and cited sources to verify the computations
  and asked for the Hilbert matrix and an explicit component map at two.
  This was a communication test on the earlier edition.
* **Revisions and build.** Added five explicit two-units with their
  invertible pairing matrix, the class parity argument bounding its rank,
  the cyclotomic component formula and the direction of rational
  divisibility. Clarified the existence statement at 2h, availability
  of all rows, closed subgroup and supplement filenames. Rechecked
  these passages, compared the period sign to Kato's printed formula
  and reran the expanded computations. The archive builds byte-for-byte
  in a clean directory. The final log has no unresolved references,
  citation or box warnings. Checked all rendered pages, the two tables,
  the appendix displays and the 15 bibliography link targets.

The review is internal. There has been no independent replay, formal
verification, external human review, submission or public deposit.
Priorities for specialist review are the integral comparison in
Appendix A and the transfer from optimal embeddings to the normalized
theta coefficient. The joint extremal question is open here for
general dimension.
