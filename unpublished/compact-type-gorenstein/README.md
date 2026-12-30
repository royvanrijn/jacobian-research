# The Gorenstein kernel in genus two and the classification for curves of compact type

[Article](paper.pdf) · [LaTeX source](main.tex) · [Dimension check](check_dimensions.py) · [Metadata](metadata.json)

This unpublished draft determines the Gorenstein kernel in genus two
for every number of markings. Theorem 1 identifies rational tautological
Chow with tautological cohomology over the complex numbers. The radical
is square-zero and is supported exactly in codimensions \(5\) through
\(n-3\). A minimal set of ideal generators in codimension \(2a+1\)
comes from the noncrossing matchings on every \(4a\)-subset, \(a\ge2\).

## Two ways to read the paper

* Section 2 gives the short proof of perfection at seven marks. With
  Canning–Larson–Schmitt this completes the compact-type classification
  for \(g\ge2\) in Theorem 2. Section 10 computes the middle rank of
  52,330 separately.
* Sections 3–8 prove the [all-markings result](../../research/arithmetic/GENUS_TWO_GORENSTEIN_KERNEL.md).
  Proposition 6 determines the radical by its Gysin lines. Proposition 7
  produces every multiplicity by correspondence. Lemma 8 and Proposition 9
  give the two Chow bounds, yielding the exact sequence in Theorem 10.
  Proposition 11 shows which generators are necessary on a fixed space.
  Section 9 explains why the radical of dimension 816,585 in degree seven
  at twelve marks requires only 132 new generators.

The product uses the same first elliptic factor throughout, as in
Canning et al. v3, Proposition 47 and §5.7. The paper proves generation
using the genus-two operations alone. Equality with the genus-two part
of the smallest system allowing every genus is stated assuming (P1)
in all genera. The [note on the product convention](../../research/arithmetic/GENUS_TWO_GORENSTEIN_KERNEL.md#which-product-and-which-generation-question)
records the additional dependency in the comparison with the global system.

## Proof inputs

| Step | Source and application checked |
|---|---|
| Cycle map, Lemma 3 | Canning–Larson v2, Theorem 1.4, Lemmas 3.11 and 4.1, §§5.2–6. On the stable compactification in genus two at seven markings, cycles give all cohomology and the cycle map is injective. On the stable genus-one source with nine markings, even cohomology is algebraic. Apply the full cohomology row in the proof of Canning–Larson–Schmitt v2, Lemma 9, then Chow localization. |
| Restriction, Lemma 4 | Petersen v4, Theorem 2.1, Proposition 2.3 with its footnote, Theorem 3.4, Remark 3.5, proof of Theorem 3.6 and Theorem 5.1 at zero. Petersen–Tommasi v1, Proposition 4.2 and proof. The tensor bound leaves only weight (2,2) besides the trivial system among the candidate Gysin terms. There is no level-one cusp form of weight eight. Strictness applies to restriction to the pure fibre, and evaluation at the split point sees both supports. |
| Pairing, Proposition 5 | Deligne, Théorie de Hodge III, Proposition 8.2.5 on the proper fibre. The ordered products cover it by smooth sources. Canning–Larson–Schmitt, genus one in Theorem 2 and socle pushforward (18). The complementary class on a product has codimension \(7-d\) before gluing. Equation (5) detects the other classes on a smooth fibre. |
| Classification, Theorem 2 | Canning–Larson–Schmitt, arXiv:2607.02249v2, Theorems 1 and 2, (3)–(4), §§2 and 5–7. The equality line belongs to the failure range. Their finite rank computations are imported and have not been replayed here. |
| Dimensions, Proposition 12 | Petersen §4 and Proposition 4.4. Labelled configuration polynomials with the trace of the flag transposition give the split fibre. The restriction has rank 45,055 and its kernel dimension 7,275 in the middle. |

For the general proof, Petersen v4, Theorems 2.1, 3.4 and 5.1 and
Remark 3.5 give (6)–(10), including the missing \(a=1\) Gysin line.
Petersen–Tommasi v1, Propositions 4.1–4.2 and 4.5, Li v2, Theorem 4.2
and Tavakol v1, Theorem 1.3 and Lemma 1.5 supply the fibre and curve-power
inputs for Sections 3, 5, 6 and 8. Canning et al. v3, Theorem 12,
Propositions 36 and 47, (59) and Theorem 52(i) give the projection and
the genus-two normalization. Proposition 7 checks the common-factor
pullback directly by cutting the curve and adjusting the row at the flag.
The four-mark vanishing follows from perfection, without the computation
in Theorem 52(ii) of that paper.

* [Petersen, Theorem 2.1(ii) and proof, pp. 5–6](https://arxiv.org/pdf/1310.7369v4#page=5)
  splits the direct image in mixed Hodge modules. After the shifts
  the two summands in degree \(q\) are polarized variations of weight
  \(q\) on their smooth supports. At a point of the divisor both
  contribute their ordinary fibres by proper base change. Petersen
  applies exactly this purity to the normalization in the proof of
  Lemma 3.3. A splitting of rational sheaves alone would leave a gap.
  Deligne 8.2.5 gives injectivity on the weight-\(q\) quotient and
  here that quotient is the whole stalk.
* In Lemma 3 the normalization source has \(7+2=9\) markings. This
  falls in the genus-one range through ten of Canning–Larson §5.2.
  The genus-two target already lies in the range through eight before
  the additional argument for nine in §6. The top row of CLS Lemma 9
  and cycle injectivity upstairs suffice.
* For (4) the seven tensor positions exclude all \(4r\ge8\). The
  remaining nonconstant candidate has zero target by Petersen
  Proposition 2.3. For (5), testing any nonzero linear combination
  against a dual invariant detects it, so no multiplicative Leray
  splitting is required. In Proposition 5 the extreme cuts have a
  factor \(\mathcal M_{1,1}\) with socle in degree zero. Gluing its
  unit appends an elliptic leaf to a socle tree, still giving the
  nonzero socle by CLS (18).

## Reproduction

Run in this directory with TeX Live 2023, latexmk 4.83, CPython 3.12.3
and the repository environment for SymPy.

~~~sh
SOURCE_DATE_EPOCH=1798502400 FORCE_SOURCE_DATE=1 latexmk -pdf -jobname=paper -interaction=nonstopmode -halt-on-error main.tex
../../.venv/bin/python check_dimensions.py
python3 check_strata.py
python3 ../../research/arithmetic/check_genus_two_gorenstein_kernel.py
python3 ../../research/arithmetic/check_genus_two_gorenstein_kernel.py 12
~~~

The source alone reproduced all 17 pages byte for byte. The log had
no unresolved references or box warnings and all pages were inspected.
The two seven-mark computations agree. The first includes zero through
six marks. The [forest and matching check](../../research/arithmetic/check_genus_two_gorenstein_kernel.py)
passed through twelve marks, with 14 and 132 distinct noncrossing leading
words on eight and twelve labels. These finite checks concern arithmetic.
The geometric arguments and the quantifier over all markings are written
proofs.

## Internal reader checks

The first internal AI reader received a PDF copy (SHA-256
`8c2f9c76c30c55f6f1d8768253e9577283b19e56b38948ce09558e61709dfed2`)
and the five reading questions. The reader distinguished correspondence
generation from ideal generation and identified the specialization in
Proposition 9 as the crux. The query about applying Theorem 51 of
Canning et al. to one common factor prompted the direct calculation in
Proposition 7. We also separated the notations for the quadratic and
the cohomological degree, and rechecked the Gysin and filtration statements
against Petersen.

A fresh internal AI reader used only the text of the final PDF (SHA-256
`b5a62db56f9a12f6f04a9d86ffa12aa1116a648e45b5cb4d68e054a3894927de`) for the five questions. The reader identified the
all-markings theorem and the new classification case, recovered the two
fibre tests, the Gysin lines and the multiplicity argument, and singled
out (22)–(24) on pages 11–13. The relation retains a nonzero coefficient
before gluing. The reader correctly limited the theorem to rational
tautological classes in genus two and flagged the extra hypothesis for
the global comparison. The reader could not verify the cited results,
the product convention in the original source or the tables from the PDF
alone.

Both readings used fresh sessions without prior mathematical discussion
or file inspection beyond the supplied PDF. Repository instructions
were visible, so a fully isolated blind test remains open. Specialist
review of the boundary relation, transport and minimality, independent
proof replay and formal verification remain open.

### A second computation of the middle dimension

Run `python3 check_strata.py` in this directory with CPython 3.12.3.
The [second checker](check_strata.py) uses only the standard library.
It stratifies at a root component in place of the two recurrences
in Proposition 5. An arm of size one is a point. For an arm with
\(n\ge2\) ordinary marks and one attaching flag, partition the labels
into \(r\ge2\) nonempty arms. The open root has polynomial
\((x-2)_{r-2}\) by fixing three flags on the line. Multiply by the
smaller arms and sum with labelled multiplicities.

For the swap trace, a fixed labelled tree must have both exchanged
flags on one vertex. An edge separating them would give a stable
partition with ordinary labels on both sides. Its transformed split
is incompatible with it, so cannot occur on the same tree. Partition
the ordinary labels into \(r\ge1\) arms on that vertex. Put the two
flags at zero and infinity and one distinguished arm at one. Swap
acts on the other \(r-1\) distinct attachment points by inversion on
\(\mathbb G_m\setminus\{1\}\). The alternating weight trace on
\(\mathbb P^1\) is \(1+x\), the exchanged points contribute zero,
and the fixed puncture subtracts one. Excluding diagonals by
inclusion-exclusion therefore gives \((x)_{r-1}\), since every
diagonal is invariant. The arms contribute their ordinary polynomials.

For the ordered fibre the punctured curves together have class
\(2x+u_1+u_2\). The checker extracts trivial characters using the
constant term after multiplication by the product of \(1-e^{-\gamma}\)
over positive roots, by the Weyl character formula. This uses the
two rank-one root systems and type \(C_2\) separately. It evaluates
the polynomials at integers zero through nine and recovers coefficients
by finite differences. The degree bound is eight.

The trace in ascending powers is \(1,105,1024,2065,1024,105,1\).
In degree four the ordered value is \(90\,640\), so the invariant
value is \(45\,832\). Subtracting \(8052\) and adding \(7275\)
gives restriction rank \(45\,055\). The other \(7275\) give
\(52\,330\), attaining the upper bound in CLS Table 1. This recomputes
the dimension formula and leaves the proof of perfection independent
of both scripts.
