# The Gorenstein property for tautological rings of curves of compact type

[Article](paper.pdf) · [LaTeX source](main.tex) · [Dimension check](check_dimensions.py) · [Metadata](metadata.json)

Unpublished draft for specialist review. Over the complex numbers with rational
coefficients, both tautological rings are Gorenstein exactly for \(2g+n<12\)
when \(g\ge2\). The contribution is the seven-pointed genus-two case, including
the middle rank of 52,330. Canning–Larson–Schmitt v2 give the other cases.

## Proof and scope

The [general genus-two kernel theorem](../../research/arithmetic/GENUS_TWO_GORENSTEIN_KERNEL.md)
gives the exceptional case by an empty sum. The paper has a shorter proof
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

The next review should check the cycle comparison across the nonseparating
boundary, the use of purity and strictness in Lemma 3, and the two socle
tests. Recompute the trace on the bridge independently and compare the
result with the middle entry of Table 1 before any submission.
