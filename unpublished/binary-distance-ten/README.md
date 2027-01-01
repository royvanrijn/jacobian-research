# Improved upper bounds for binary codes of lengths 22 and 23

[Review PDF](binary-distance-ten.pdf) · [LaTeX source](main.tex) · [Edition and checksums](metadata.json) · [Incidence search](incidence.cpp) · [Exact arithmetic](arithmetic.py)

**Ready for mathematical review.** Theorem 1 excludes 81 words at length 22
and 150 at length 23 for unrestricted binary codes of minimum distance at
least ten. It does not determine either maximum. No prior upper bound is
used. No submission or deposit has been made.

## Standalone build and replay

From this directory or the extracted review bundle, use TeX Live 2023/Debian
(pdfTeX 1.40.25, latexmk 4.83), GCC 13.3 and CPython 3.12.3 on 64-bit Linux.
The programs generate every input and need no solver. OpenMP distributes
independent branches. A serial build may omit the OpenMP flag.

~~~sh
SOURCE_DATE_EPOCH=1798761600 FORCE_SOURCE_DATE=1 latexmk -pdf -jobname=binary-distance-ten -interaction=nonstopmode -halt-on-error main.tex
g++ -std=c++20 -O3 -march=native -Wall -Wextra -D_GLIBCXX_ASSERTIONS -fopenmp incidence.cpp -o /tmp/binary-distance-ten-incidence
OMP_NUM_THREADS=6 /tmp/binary-distance-ten-incidence
python3 arithmetic.py
~~~

Both programs must exit successfully. Compare the fifteen vertex counts
with the table on page 4 in block order 7, 4, 5, 6 in the output.
The seven-block triple case gives 228 tight ten-sets. The arithmetic
prints six positive margins over 41,006 profiles and 6,505 energies,
the two residual budgets 6,848 and 1,472 and the minimum guaranteed
rank of three over 234 two-edge tuples.

## Adversarial audit of 1 January 2027

The authoring assistant examined the research proofs and existing
implementations at revision `452d28942` and wrote separate programs
for the article. The implementations share the mathematical reductions.
The original replays and both programs above passed. A serial Clang 18
build of the new incidence search with `-fsanitize=undefined
-fno-sanitize-recover=all` gave identical output. A clean TeX build
reproduced the PDF byte for byte. All eleven pages were rendered for
inspection. The final log has no box warnings or unresolved references.

- **[Length 22](../../research/combinatorics/BINARY_MOMENTS.md), Sections 1–2.**
  Subsetting before puncturing permits exactly 81 rows. Direct Gram
  expansion gives the diagonal offset −978, the ordered off-diagonal
  floor 462 and the lower bound 22 for the squared column sums. Paired
  antipodes have opposite row sums. Rechecked every triangle allocation
  at all three vertices, including both orientations of a side. For the
  sides 12, 14 and 16 the two nonzero contributions use all 36 units
  of the supply at unit weight. The sum over centres is essential.
  The incidence defect is 0, 2, 1 or 1. For five blocks the paper lists
  the eight cases by hand. The [original search](../../research/combinatorics/replay/check_binary_triangles.cpp)
  generates defect patterns up to permutation and deletes pair orbits
  during search. The new implementation generates point subsets
  recursively, fixes a static order by union-find on unordered pairs
  and updates ordinary integer marked degrees. A minimal six-block
  violation justifies every degree restriction. The seven-block
  search allows all marks, includes the empty tight family, and tests
  size ten. All fifteen graphs agree in size. The
  [original moment checker](../../research/combinatorics/replay/binary_moments.py)
  clears denominators and squares after sign checks. Here the row entries
  are reconstructed from the distances. The six rational minima were
  recomputed, with an outward square-root bound at every integer energy.

- **[Length 23](../../research/combinatorics/BINARY_23_UPPER.md), Sections 3–5.**
  Checked the ordered-pair factor 256, all column parity counts, invariance
  of marked triples after switching, the all-plus and two-minus cell
  congruences, and both possible common row parities after switching.
  The new computation uses sign products and enumerates triple cell counts
  modulo four, with the total fixed. It recovers the same two residual
  budgets as the [original arithmetic checks](../../research/combinatorics/replay/check_binary_23_upper.py).
  The five surviving columns when there are three even columns have two
  available cells of capacity ten. With one even column, the empty-graph
  argument counts disjoint slices and subtracts irregular rows only once.
  Even coincident sole triple terms still give 86 required positives against
  79 available. In the two-edge case the new single Cauchy–Schwarz estimate
  uses the **squared** cost before passing to absolute values. Rank is first
  established on the whole plus slice and can fall by at most one per deleted
  row. No auxiliary claim about size 128 is required.
- **Negative controls.** In disposable copies, requiring three marked pairs
  at size eight instead of two failed on the triple-point case with seven
  blocks. Replacing the six-block credit by max(0,4a−42) failed the energy
  check. Reversing the sign of 2p in the final residue failed on a feasible
  budget tuple. These tests detect specific mistakes. They do not prove
  enumeration completeness or the passage from codes to local conditions.

## Priority comparison

The search on 1 January 2027 covered the unrestricted entries, both
punctured parameter pairs, recent projection and semidefinite work,
TCSExam, Shoal, Brouwer and Leaps in Bounds. These are comparisons to
identified sources. No claim of absolute priority or independent verification
of the older certificates is made.

| Source inspected | Scope and comparison |
|---|---|
| [Best et al., report ZN 66/76](https://ir.cwi.nl/pub/6624/6624D.pdf#page=24), Table 1, printed p. 23 (1976), and [journal article](https://neilsloane.com/doc/Me54.pdf#page=7), Theorem 8 (1978) | The report gives 64–150 at (23,10). The later parity theorem assumes extremality and size 2 modulo 4. The present derivation needs only a fixed size of 150. The new bound reduces the upper endpoint by one. |
| [Gijswijt, Mittelmann and Schrijver](https://arxiv.org/pdf/1005.4959v1#page=3), Table 1, 26 May 2010 | The quadruple calculation gives 84 at (22,10) and lists the earlier 150 at (23,10). The latter SDP value of 151.324 does not give 150. |
| [Chen, Zhu and Long](https://zenodo.org/records/23599648/files/upper_bounds.pdf), Table 1 and Theorem 2, 23 October 2026 | The distance-ten improvement is 46 at length 21. Shortening would give at most 92 at length 22. Their coset-count inequality controls sums of squares. |
| [Luo et al.](https://arxiv.org/pdf/2611.07962v1#page=44), Appendix F.2, 5 November 2026, and [Shoal](https://shoal.club/news/binary-code-a22-10/), v1, 17 November 2026 | Both report 82 at (22,10). Shoal describes the spectral approach and private proof files. The present 80 is two lower than these reports and four lower than 84. The reports establish neither identical proofs nor a basis for asserting method priority. |
| [Tseng and Yu](https://arxiv.org/pdf/2612.18146v2), Table I, Lemma 6, Theorems 7 and 13, 23 December 2026 | Projection and capacity inequalities apply to fixed-size codes. The table gives no improvement at distance ten. The five-column capacity here follows by counting pairs directly. |
| [Brouwer](https://aeb.win.tue.nl/codes/binary-1.html) and [Leaps in Bounds, length 22](https://leapsinbounds.org/constants/binary-code-22-10/) and [length 23](https://leapsinbounds.org/constants/binary-code-23-10/) | Upper entries 84 and 150 in the tables checked. Lower entries differ between tables at length 23. Neither the lower records nor the completeness of the tables is assumed. |

## Review requested

Please give a reader only the PDF first. Ask what is new, why it works,
which step is hardest and where it is proved, what is limited, and what
prevents verification. Then supply the two programs. In particular ask
for a fresh enumeration of Lemma 3, an audit of triangle multiplicities,
and a derivation of the plus and minus congruences and the rank bound
without using the arithmetic script.

PDF-only blind reading is outstanding. The internal checks above carry
no claim of external replay, human review or formal verification. Recheck
priority and the chosen venue's requirements before submission.
