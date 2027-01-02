# The Buzzard–Calegari polygon and classical slopes at two

[Paper](paper.pdf) · [LaTeX bundle](source.zip) · [Edition record](metadata.json)

**Parked at the author’s request.** No submission is planned.

Theorem 1.1 identifies the whole classical level-one Hecke polygon for
every even weight at least 12. In weight 148 the increments 12 and 6
produce a repeated slope of 9. Section 6.7 illustrates why two previously
joined indices must sometimes be controlled together. Theorems 8.1,
9.1 and 10.1 give the sharp last-slope bound, multiplicity and
distribution estimates, and the level-two spectrum.

## Proof and source map

| In the paper | Research source | Point to check |
|---|---|---|
| §§2–3 | [M3](../../research/arithmetic/MAEDA_PERIOD_ORDERS.md), [M16](../../research/arithmetic/MAEDA_DYADIC_EXPONENT.md), [BC1](../../research/arithmetic/BUZZARD_CALEGARI.md) | The paper derives the coordinate identities and factorization over the rational function field for both parities. The recurrence must hold through the last supported upper entry. |
| §§4–7 | [Classical polygon](../../research/arithmetic/BUZZARD_CALEGARI.md) | The trace determines the reflected Schur complement. Equation (5.5) subtracts both endpoint deviations. Equations (6.3)–(6.4) control the entire reflected residue and the later rows. Specialization uses twice as many input columns as output rows. |
| §§8–10 | [BC2–BC4](../../research/arithmetic/BUZZARD_SLOPES.md) | Pairing the halves of every suffix gives strictness for length greater than one. The long segments give matching limsups. The central atom moves, so weak convergence and uniform convergence of distribution functions differ. |

The argument is specific to two and tame level one. The separate results
on local coefficient fields are outside this article.

## Literature comparison

- [Buzzard–Calegari, Conjecture 1, Theorem 1 and §2, Lemma 1](https://arxiv.org/pdf/math/0311364v1)
  gives the exact classical target, the overconvergent weight-zero
  theorem and the sum and product of the two branches. The proof of
  Lemma 1 uses the degree bound on the modular curve and the product
  expansion. These identities enter Lemma 2.1 here.
- [Chiriac–Jorza, Theorem 2 and p. 2](https://arxiv.org/pdf/1912.02909v2#page=2)
  distinguishes the degree truncation at predicted vertices between
  7 and 15 from agreement of full polygons through 4 for sufficiently
  large half-weight. The full assertion requires controlling later
  coefficients. The block argument uses all cuts, without a
  half-weight threshold or a fixed degree cutoff.
- [Gouvêa, pp. 5–9](https://arxiv.org/pdf/math/0009046v1#page=5)
  defines the old measure and asks about its limit and support.
  [Buzzard, Questions 4.9–4.10](https://www.numdam.org/article/AST_2005__298__1_0.pdf#page=14)
  discusses consequences of a recursive conjecture. Here the spectral
  conclusions follow from the factorial polygon, without identifying
  the two prescriptions.
- [Bergdall–Pollack, §§2–3 and Proposition 5.2](https://arxiv.org/pdf/1710.01572v2)
  treats abstract ghost slopes under growth and monotonicity hypotheses.
  The level example uses a prime times tame level greater than three.
  [Liu–Truong–Xiao–Zhao, Theorem 1.3 and §6](https://arxiv.org/pdf/2302.07697v4)
  uses an Atkin–Lehner rank comparison, but its theorem assumes a
  prime at least 11 and local genericity. Neither result is used to
  infer the classical polygon at two. No priority claim is made.

## Build and checks

The [main source](main.tex) includes the bibliography,
[the factorization](factors.tex) and [the applications](slopes.tex).
From this directory or the extracted archive, use TeX Live 2023
and latexmk 4.83.

```sh
SOURCE_DATE_EPOCH=1798588800 FORCE_SOURCE_DATE=1 latexmk -pdf -jobname=paper -interaction=nonstopmode -halt-on-error main.tex
```

A clean build from the three archived sources reproduced the PDF
byte for byte. All 18 pages were rendered and inspected. No citation,
cross-reference or box warnings remained.

The four existing finite controls were rerun locally in Ubuntu 24.04
with CPython 3.12.3, python-flint 0.9.0 and PARI/GP 2.15.4.
All exited successfully. Run from the repository root.

```sh
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python research/arithmetic/check_buzzard_calegari.py
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python research/arithmetic/audit_buzzard_calegari.py
gp -q -f -s 512M < research/arithmetic/audit_buzzard_calegari.gp
gp -q -f -s 512M < research/arithmetic/check_buzzard_slopes.gp
```

The [Fourier check](../../research/arithmetic/check_buzzard_calegari.py)
and [PARI comparison](../../research/arithmetic/audit_buzzard_calegari.gp)
both covered the same 131 weights including 14. The former also tested
60 trace ranks and 40 rectangular factorizations.
The [polynomial audit](../../research/arithmetic/audit_buzzard_calegari.py)
used both orientations for seven parameter pairs, including the gain
from 18 to 19 in §6.7. The [slope check](../../research/arithmetic/check_buzzard_slopes.gp)
covered 49,152 digit comparisons, 32 selected intervals, 68 level-one
spectra and 64 level-two spectra. Exact inputs and limits are specified
in the linked scripts and research notes. The unrestricted proofs use
no finite verification hypothesis.

## Review

Two isolated internal AI readers each received only a PDF and the
blind-reading questions. The first read the edition with SHA-256
`74be5daa4b83c9b91bcff2953025daf5cc98e39504f7737160174677552ab38e`.
The second read the current edition identified in [metadata.json](metadata.json).

Both readers identified the full classical formula and sharp slope
consequences. They explained how the trace controls merging pivots
and located the hardest step in Proposition 4.2, especially the
average residue bound and strictness beyond the reflection in
§§6.4–6.6. Both distinguished the classical scope from splitting,
irreducibility and comparison of the recipes. They could follow
the proof given the cited parameter identity and standard modular-form
facts. Neither checked priority or independent sources in this reading.

The first reader requested the determinant of the leading coefficient
matrix in §6.4 and the conjugation and column scaling in §7. Both
are now explicit. The abstract distinguishes the uniform discrepancy
bound from its sharp limsup. These passages were rechecked in the
rendered paper. The second reader reported no further obstruction.

The checks and readings are internal.
External mathematical review of BC1–BC4 remains open, particularly
for the cuts, residues, specialization, suffix argument and sharpness
family. No independent replay, formal verification, submission or
public deposit is claimed.
