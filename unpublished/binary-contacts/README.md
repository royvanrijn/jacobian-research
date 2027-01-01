# At most 148 binary words of length 23 and minimum distance ten

[Manuscript](binary-contacts.pdf) · [Source](main.tex) · [Integer replay](contacts.py) · [Potential generator](generate.py) · [Metadata](metadata.json)

**Draft for review.** Theorem 1 excludes 149 words without a linearity or symmetry hypothesis. Puncturing and extending give the same upper bound for length 22 and minimum distance nine. This argument is self-contained and supersedes the length-23 numerical bound in [the earlier distance-ten paper](../binary-distance-ten/). It does not settle the maximum.

## Reproduction

From this directory, with CPython 3.12.3, TeX Live 2023/Debian and latexmk 4.83, run

~~~sh
python3 -I contacts.py
SOURCE_DATE_EPOCH=1798761600 FORCE_SOURCE_DATE=1 latexmk -pdf -jobname=binary-contacts -interaction=nonstopmode -halt-on-error main.tex
~~~

The replay needs only the standard library and must run with assertions enabled. It tests the 89-row rational table in Lemma 2 before using it. Failure to find a contradiction for any allowed case fails the replay. The 432 positive-class budgets all fail the contact test. For class zero expect 134 degree lists, 12,834 budgets, 880 cases after the graph test, 244 after the length ranges, and the three cancellations in Section 6.5. The program also checks the component counts in Lemma 3 and the potential loss by direct deletion on all 5,273 labelled graph and matching choices of order five with triangle-free plain edges.

## Generating other potentials

The optional search was run with NumPy 1.26.4 and SciPy 1.14.1. From this directory use

~~~sh
python3 generate.py
python3 generate.py --degree 20 --triangles 3 --vertices 96 --matching 10 --edges 450
~~~

The degree and triangle parameters are caps in Lemma 2. The last three parameters select the point at which the linear program maximizes its guarantee. The output plane has coefficients for vertex count, twice the edge count and twice the matching size, in units of 10 to the power −11. The search rounds candidate coefficients and verifies the rounded table with integer inequalities. It can fail to certify a particular rounding. The default reproduced the embedded table in the tested environment. Its printed plane is slightly stronger than the convenient rounded coefficients used in the paper. The second test also returned a verified plane. Applying the graph bound to other code parameters requires separate geometric and character estimates.

## Verification record, 1 January 2027

The authoring assistant ran the checker in a clean directory, regenerated the default table, and checked that a potential above one at degree zero and a deliberately excessive negative neighbour credit at degree fourteen were rejected. A clean TeX build matched the designated PDF byte for byte. All eleven pages were rendered for layout inspection. The final log has no box or unresolved-reference warnings.

The proof audit covered triangle charges on matched and unmatched vertices, the two stages of deletion, the sign of the quadratic form, common-neighbour limits, the extra point needed by a component of five triples, and the sharing of unmarked triple costs across isolates. The finite replay relies on the written reductions, in particular the coverage of the profiles and the final link arguments. It is internal evidence. No independent replay, formal verification, external review, priority determination, submission or deposit has occurred.

The comparison uses Gijswijt, Mittelmann and Schrijver, Proposition 1 and Table 1, and Brouwer's binary table. The other references give context for the column, projection and degree methods. Shearer's triangle-free result was checked against the author's IBM abstract. No external graph bound is assumed.

**Outstanding review.** The PDF-only blind-reader test has not been performed. A fresh reader should reconstruct the support bounds in Lemma 3 and the five-term slice estimate from the PDF alone. Separately, a second implementation should check the budget coverage, especially the all-marked singleton case.
