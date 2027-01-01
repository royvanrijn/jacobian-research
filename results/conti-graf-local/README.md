# A weight-four counterexample to the local congruence conjecture of Conti and Gräf

[Four-page paper](conti-graf-local.pdf) · [LaTeX source](main.tex) · [Edition and review record](metadata.json)

**Roy van Rijn** · [Hexagon preprint v1](https://hexagonmath.org/2612.12583v1) · 30 December 2026 · [Deposited files](published/)

For \(p=5\), weight four and \(L=-L'=1/3125\), the two
[local hypotheses](https://arxiv.org/pdf/2602.15211v1#page=8)
hold with \(C_{5,4}=4\). The prediction is congruence modulo
\(5^6=15625\). Both trace and physical congruence have exact depth one.
The theorem covers every \(p\ge5\) and every pair of negative invariant
valuations in weight four.

## What to check

- Section 2 identifies the standard semistable modules. The scalar
  Frobenius printed on p. 5 of v1 is incompatible with nonzero
  monodromy. Retaining the second entry forces the first. The article
  compares the representation dual, the unramified twist, the modular
  sign and the filtration coordinate.
- Section 3 applies Breuil–Mézard's semistable reduction theorem, then
  Liu's comparison at height \(3<p-1\) on the root tower. The traces
  \(30,-30\) belong to module Frobenius.
- Section 4 derives the reduction directly from a strongly divisible
  lattice and the crystalline case. Full faithfulness on torsion preserves
  a filtered quotient with Frobenius scalar \(5\) or \(20\) modulo 25.
  This proof also works at \(v(1/L)=1\), where agreement with a
  crystalline endpoint modulo \(p\) would not settle depth two.
- The proofs share the elementary trace lemma and semistable conventions.
  The second bypasses both Kisin modules and the semistable reduction
  table. Neither proof uses a deformation ring or a numerical experiment.

The [research note](../../research/arithmetic/CONTI_GRAF_LOCAL.md)
also treats modular realizations and deformation questions. These are
outside this paper. The universal quantifier in Conjecture 2.1 is
essential. [Conjecture 1.9](https://arxiv.org/pdf/2602.15211v1#page=6)
concerns a unique modular partner and remains separate.

## Build and review

Run in this directory with TeX Live 2023 and latexmk 4.83. The source
includes its bibliography and needs no supplementary files.

```sh
SOURCE_DATE_EPOCH=1798502400 FORCE_SOURCE_DATE=1 latexmk -pdf -jobname=conti-graf-local -interaction=nonstopmode -halt-on-error main.tex
```

A clean build from the single source reproduced the recorded PDF.
The log had no unresolved references or box warnings. All four pages
were inspected. The symbolic checks of the two signs are supplementary
to the written proof. Specialist review and the isolated PDF-only
reader test are outstanding. The metadata identifies the edition and
the points for review.
