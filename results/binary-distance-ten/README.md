# Improved upper bounds for binary codes of lengths 22 and 23

[Review PDF](binary-distance-ten.pdf) · [LaTeX source](main.tex) · [Edition and checksums](metadata.json)

**Roy van Rijn** · [Hexagon preprint v1](https://hexagonmath.org/2701.00714v1) · 1 January 2027 · [Deposited files](published/)

Theorem 1 gives
\(A(21,9)=A(22,10)\le80\) and \(A(22,9)=A(23,10)\le148\)
for unrestricted binary codes. Neither maximum is determined. The two
exclusions use no previous numerical upper bound.

| Proof | Argument | Supplement |
|---|---|---|
| Section 2, length 22 | Exclude 81 words using weighted triangles and a third spectral moment. | [Incidence search](incidence.cpp) and [rational comparisons](arithmetic.py) |
| Sections 3–7, length 23 | Exclude 149 words using contacts, a binary orthogonal representation and opposite slices. | [Integer replay and potential table](contacts.py) and [optional generator](generate.py) |
| Appendix A, Proposition 6 | Exclude 150 words directly by signed equations on regular rows. This weaker bound can be checked by hand. The proof of Theorem 1 does not depend on it. | [Arithmetic checks](arithmetic.py) |

## Standalone build and replay

From this directory use TeX Live 2023/Debian (pdfTeX 1.40.25, latexmk 4.83),
GCC 13.3 and CPython 3.12.3 on 64-bit Linux. The proof checks need only
the standard libraries. Keep Python assertions enabled. OpenMP distributes
independent branches of the incidence search. A serial build may omit the
OpenMP flag.

~~~sh
SOURCE_DATE_EPOCH=1798761600 FORCE_SOURCE_DATE=1 latexmk -pdf -jobname=binary-distance-ten -interaction=nonstopmode -halt-on-error main.tex
g++ -std=c++20 -O3 -march=native -Wall -Wextra -D_GLIBCXX_ASSERTIONS -fopenmp incidence.cpp -o /tmp/binary-distance-ten-incidence
OMP_NUM_THREADS=6 /tmp/binary-distance-ten-incidence
python3 -I arithmetic.py
python3 -I contacts.py
~~~

All three programs must exit successfully. They generate their inputs
from the stated parameters and the tables included in the programs.

- Compare the fifteen vertex counts with Lemma 3 in block order 7, 4,
  5, 6 in the output. The seven-block triple case gives 228 tight ten-sets.
  The six margins in Section 2.4 must be positive over 41,006 row
  profiles and 6,505 energies.
- The contact replay first checks the 89 rows of the rational table
  for Lemma 4. It excludes exceptional weights 0 through 20, then all
  432 budgets with a positive number of unmarked singletons. For
  Section 7 expect 134 degree lists and 12,834 budgets, of which 880
  remain after the graph test and 244 after the length tests. The last
  three triples in Section 7.5 are printed as `(b,e,G)`, with `G`
  denoting the paper's remaining budget \(J_0\). The program checks
  the final inequalities, the component bounds of Lemma 5 and the
  potential loss by direct deletion on all 5,273 labelled graph and
  matching choices of order five with triangle-free plain edges.
- For Appendix A the arithmetic script prints the residual budgets
  6,848 and 1,472 and a minimum guaranteed rank of three over 234
  two-edge tuples. Here \(e\) counts exceptional pairs. In Sections
  3–7 the same letter counts their total weight.

## Generating other potentials

The optional search was run with NumPy 1.26.4 and SciPy 1.14.1. From this directory use

~~~sh
python3 generate.py
python3 generate.py --degree 20 --triangles 3 --vertices 96 --matching 10 --edges 450
~~~

The degree and triangle parameters are caps in Lemma 4. The other
parameters select the graph sizes where the linear program maximizes
its guarantee. The coefficients multiply the vertex count, twice the
edge count and twice the matching size, in units of \(10^{-11}\).
The search checks the rounded table with integer inequalities and
can reject a rounding. In the recorded environment the default run
reproduced the embedded table and gave a slightly stronger plane than
the rounded coefficients used in the paper. The second test also
returned a verified plane. Applying the graph bound to other code
parameters requires separate geometric and character estimates.

## Verification record, 1 January 2027

For this edition the authoring assistant ran the three checks above
on the source bytes identified in the metadata. Their counts and
inequalities agreed with the paper. A clean build with only the TeX
source reproduced the PDF byte for byte. All 21 pages were rendered
and inspected. The log had no box, citation or cross-reference warnings.

The switch in Section 3.1 selects vertices with `p_j = q_ij`. After
deleting vertex \(i\), their degrees have parity \(w\). The selected
set has even size, so the cut still contains an even number of edges.
The same correction applies to the [odd-size calculation](../../research/combinatorics/BINARY_MOMENTS.md#signed-cost-beyond-the-least-representatives).
The residue and the 544-unit bound are unchanged. The research replay
`python3 -I research/combinatorics/replay/binary_moments.py` from the
repository root also passed.

### Proof checks and controls

The following internal checks on the component arguments also apply
to the unchanged programs. The implementations share the mathematical
reductions. A serial Clang 18 build of the incidence search with
`-fsanitize=undefined -fno-sanitize-recover=all` gave identical output
in the earlier audit.

- **[Length 22](../../research/combinatorics/BINARY_MOMENTS.md), Section 2.**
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
  during search. The manuscript implementation generates point subsets
  recursively, fixes a static order by union-find on unordered pairs
  and updates ordinary integer marked degrees. A minimal six-block
  violation justifies every degree restriction. The seven-block
  search allows all marks, includes the empty tight family, and tests
  size ten. All fifteen graphs agree in size. The
  [original moment checker](../../research/combinatorics/replay/binary_moments.py)
  clears denominators and squares after sign checks. Here the row entries
  are reconstructed from the distances. The six rational minima were
  recomputed, with an outward square-root bound at every integer energy.

- **Length 23, Sections 3–7.** Checked the charges on matched and
  unmatched vertices, the two stages of deletion, the sign of the
  quadratic form, common-neighbour limits, the extra point needed by
  a component of five triples and the sharing of unmarked triple costs
  across isolates. The replay relies on the written coverage of the
  profiles and the final link arguments. In the generator audit the
  default search reproduced the embedded potential. The checker
  rejected a potential above one at degree zero and an excessive
  negative neighbour credit at degree fourteen.
- **[Length 23](../../research/combinatorics/BINARY_23_UPPER.md), Appendix A.**
  Checked the ordered-pair factor 256, all column parity counts, invariance
  of marked triples after switching, the all-plus and two-minus cell
  congruences, and both possible common row parities after switching.
  The manuscript computation uses sign products and enumerates triple cell counts
  modulo four, with the total fixed. It recovers the same two residual
  budgets as the [original arithmetic checks](../../research/combinatorics/replay/check_binary_23_upper.py).
  The five surviving columns when there are three even columns have two
  available cells of capacity ten. With one even column, the empty-graph
  argument counts disjoint slices and subtracts irregular rows only once.
  Even coincident sole triple terms still give 86 required positives against
  79 available. In the two-edge case the single Cauchy–Schwarz estimate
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

The literature review recorded for the component proofs on 1 January 2027 covered the unrestricted entries, both
punctured parameter pairs, recent projection and semidefinite work,
TCSExam, Shoal, Brouwer and Leaps in Bounds. These are comparisons to
identified sources. No claim of absolute priority or independent verification
of the older certificates is made.

| Source inspected | Scope and comparison |
|---|---|
| [Best et al., report ZN 66/76](https://ir.cwi.nl/pub/6624/6624D.pdf#page=24), Table 1, printed p. 23 (1976), and [journal article](https://neilsloane.com/doc/Me54.pdf#page=7), Theorem 8 (1978) | The report gives 64–150 at (23,10). The later parity theorem assumes extremality and size 2 modulo 4. Section 3 and Appendix A derive the required restrictions directly at fixed sizes 149 and 150. The main bound lowers that upper endpoint by two. |
| [Gijswijt, Mittelmann and Schrijver](https://arxiv.org/pdf/1005.4959v1#page=3), Table 1, 26 May 2010 | Proposition 1 and Table 1 give 84 at (22,10). The table lists the earlier 150 at (23,10) separately from the quadruple calculation of 151.324. |
| [Chen, Zhu and Long](https://zenodo.org/records/23599648/files/upper_bounds.pdf), Table 1 and Theorem 2, 23 October 2026 | The distance-ten improvement is 46 at length 21. Shortening would give at most 92 at length 22. Their coset-count inequality controls sums of squares. |
| [Luo et al.](https://arxiv.org/pdf/2611.07962v1#page=44), Appendix F.2, 5 November 2026, and [Shoal](https://shoal.club/news/binary-code-a22-10/), v1, 17 November 2026 | Both report 82 at (22,10). Shoal describes the spectral approach and private proof files. The present 80 is two lower than these reports and four lower than 84. The reports establish neither identical proofs nor a basis for asserting method priority. |
| [Tseng and Yu](https://arxiv.org/pdf/2612.18146v2), Table I, Lemma 6, Theorems 7 and 13, 23 December 2026 | Projection and capacity inequalities apply to fixed-size codes. The table gives no improvement at distance ten. The five-column capacity in Appendix A follows by counting pairs directly. |
| [Brouwer](https://aeb.win.tue.nl/codes/binary-1.html) and [Leaps in Bounds, length 22](https://leapsinbounds.org/constants/binary-code-22-10/) and [length 23](https://leapsinbounds.org/constants/binary-code-23-10/) | Upper entries 84 and 150 in the tables checked. Lower entries differ between tables at length 23. Neither the lower records nor the completeness of the tables is assumed. |
| [Shearer, A note on the independence number of triangle-free graphs, II](https://research.ibm.com/publications/a-note-on-the-independence-number-of-triangle-free-graphs-ii) | The IBM Research abstract describes the degree-sum bound for triangle-free graphs. Lemma 4 proves the variant allowing a matching directly. |

## Review requested

A PDF-only blind reading has not been performed. Ask a reader to
identify the contribution, mechanism, hardest step and its location,
limitations and obstacles to verification from the PDF alone. In
particular, request a reconstruction of Lemmas 3 and 5, the five-term
slice estimate in Section 7.3 and the rank argument in Appendix A.

Then supply the programs for a separate replay. Check the triangle
multiplicities, six spectral comparisons, degree lists and all-marked
singleton budgets independently. Refresh the table comparison before a future revision.
Independent replay, formal verification and external review remain open.
