# The Gorenstein property for tautological rings of curves of compact type

[Article](paper.pdf) · [LaTeX source](main.tex) · [Dimension check](check_dimensions.py) · [Metadata](metadata.json)

Unpublished draft for specialist review. Over the complex numbers with rational
coefficients, both tautological rings are Gorenstein exactly for \(2g+n<12\)
when \(g\ge2\). The contribution is the seven-pointed genus-two case, including
the middle rank of 52,330. Canning–Larson–Schmitt v2 give the other cases.

## Proof and scope

The [general genus-two kernel theorem](../../research/arithmetic/GENUS_TWO_GORENSTEIN_KERNEL.md)
gives the exceptional case by an empty sum. It also describes where
perfection fails from eight marks onward. Its [minimal generators](../../research/arithmetic/GENUS_TWO_GORENSTEIN_KERNEL.md#minimal-generators-on-each-space)
are the noncrossing pairings on each subset of \(4a\) labels, \(a\ge2\),
using the same elliptic factor for every pair. At eight marks all 14
generators are in codimension five. The five-page paper has a shorter proof
independent of the all-markings Chow and generation arguments. Its proof of
perfection does not use a computed rank at seven markings.

| Step | Source and application checked |
|---|---|
| Cycle map, Lemma 2 | Canning–Larson v2, Theorem 1.4, Lemmas 3.11 and 4.1, §§5.2–6. On the stable compactification in genus two at seven markings, cycles give all cohomology and the cycle map is injective. On the stable genus-one source with nine markings, even cohomology is algebraic. Apply the full cohomology row in the proof of Canning–Larson–Schmitt v2, Lemma 9, then Chow localization. |
| Restriction, Lemma 3 | Petersen v4, Theorem 2.1, Proposition 2.3 with its footnote, Theorem 3.4, Remark 3.5, proof of Theorem 3.6 and Theorem 5.1 at zero. Petersen–Tommasi v1, Proposition 4.2 and proof. The tensor bound leaves only weight (2,2) besides the trivial system among the candidate Gysin terms. There is no level-one cusp form of weight eight. Strictness applies to restriction to the pure fibre, and evaluation at the split point sees both supports. |
| Pairing, Proposition 4 | Deligne, Théorie de Hodge III, Proposition 8.2.5 on the proper fibre. The ordered products cover it by smooth sources. Canning–Larson–Schmitt, genus one in Theorem 2 and socle pushforward (18). The complementary class on a product has codimension \(7-d\) before gluing. Equation (3) detects the other classes on a smooth fibre. |
| Classification, Theorem 1 | Canning–Larson–Schmitt, arXiv:2607.02249v2, Theorems 1 and 2, (3)–(4), §§2 and 5–7. The equality line belongs to the failure range. Their finite rank computations are imported and have not been replayed here. |
| Dimensions, Proposition 5 | Petersen §4 and Proposition 4.4. Labelled configuration polynomials with the trace of the flag transposition give the split fibre. The restriction has rank 45,055 and its kernel dimension 7,275 in the middle. |

## Reproduction

Run in this directory with TeX Live 2023 and latexmk 4.83, then CPython 3.12.3
with SymPy 1.14.0 in the repository environment.

```sh
SOURCE_DATE_EPOCH=1798502400 FORCE_SOURCE_DATE=1 latexmk -pdf -jobname=paper -interaction=nonstopmode -halt-on-error main.tex
../../.venv/bin/python check_dimensions.py
```

The standalone source reproduced the same five-page PDF in a clean directory.
The log had no unresolved references or box warnings. All pages were rendered
and inspected, including equations (1)–(4), the coefficient table and bibliography.
The exact polynomial checks passed in degrees through the socle for zero through
seven markings. They reproduce the first seven genus-two rows in Table 1 of
Canning–Larson–Schmitt and give the complete eighth row. They check the arithmetic
of the formulas only. No relation matrix or geometric map is verified by the code.

## Review record

An isolated internal AI reader received only the text extracted from the
five-page PDF with SHA-256
`39296bf521577b62d6a093019091c261fab31a30a801750ec513fbdcfac4dc64`
and the five reading questions. The reader identified the contribution as
perfection at (2,7) and the exact middle rank, and recovered the two tests
using elliptic gluings and smooth-fibre duality. The reader singled out the
dimension argument in Lemma 3, especially the exclusions after (2). The
limitations identified were the small-marking inputs, rational coefficients
and the absence of a general presentation. The reader could not check the
external sources or reconstruct the entire table from that reading alone.

The revised PDF expands (2), makes the nonzero ordered pushforward explicit,
and explains the cycle isomorphism in the other positive cases. The revised
passages were checked in context and the polynomial calculation rerun.
The metadata pins the current edition. The PDF-only reading concerned the
earlier bytes. No external review, independent replay, formal verification,
priority determination or submission is recorded.

### Current edition

A fresh internal AI reader was given only a copy of the current five-page
PDF (SHA-256 `f1c393939655625cdafd84062584f3bf5b0a06ef6d585de770f1fb010fc0707d`)
and the five reading questions. The reader used text extracted from that
copy. They identified the new case and middle rank, reconstructed the
component and smooth-fibre tests, and singled out exhaustion of the
kernel in Lemma 3 via (2) and (3). They distinguished the small-marking
inputs and the rational tautological rings from a presentation or a
description of all ordinary cohomology. The reader could not check the
imports or reconstruct the table from that reading. The main concern
was whether purity holds for the actual mixed Hodge structure of the
singular fibre.

The following checks use the sources separately from that reading.

* [Petersen, Theorem 2.1(ii) and proof, pp. 5–6](https://arxiv.org/pdf/1310.7369v4#page=5)
  splits the direct image in mixed Hodge modules. After the shifts
  the two summands in degree \(q\) are polarized variations of weight
  \(q\) on their smooth supports. At a point of the divisor both
  contribute their ordinary fibres by proper base change. Petersen
  applies exactly this purity to the normalization in the proof of
  Lemma 3.3. A splitting of rational sheaves alone would leave a gap.
  Deligne 8.2.5 gives injectivity on the weight-\(q\) quotient and
  here that quotient is the whole stalk.
* In Lemma 2 the normalization source has \(7+2=9\) markings. This
  falls in the genus-one range through ten of Canning–Larson §5.2.
  The genus-two target already lies in the range through eight before
  the additional argument for nine in §6. The top row of CLS Lemma 9
  and cycle injectivity upstairs suffice.
* For (2) the seven tensor positions exclude all \(4r\ge8\). The
  remaining nonconstant candidate has zero target by Petersen
  Proposition 2.3. For (3), testing any nonzero linear combination
  against a dual invariant detects it, so no multiplicative Leray
  splitting is required. In Proposition 4 the extreme cuts have a
  factor \(\mathcal M_{1,1}\) with socle in degree zero. Gluing its
  unit appends an elliptic leaf to a socle tree, still giving the
  nonzero socle by CLS (18).

A clean build reproduced the same PDF byte for byte and all five pages
were inspected. The original arithmetic check and the separate computation
below both passed. These are internal checks. External specialist assessment
of the cycle comparison, fibre argument and classification remains open.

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
