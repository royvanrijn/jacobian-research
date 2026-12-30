# Infinite index and congruence approximation for the four-strand Burau image

[Article](four-strand-burau.pdf) · [Main source](main.tex) · [Small orders](exceptional.tex) · [Large orders](ordinary.tex) · [Exact calculations](verify.py) · [Edition metadata](metadata.json)

**Ready for mathematical review.** Theorem 1 proves infinite index in both
of Salter’s four-strand central quotients, exhibits a disjoint free subgroup
of rank four and separates double cosets. Its proof ends on page 6.
Theorem 2 gives an injective approximation on the entire free subgroup for
each prescribed list of finite congruences and integral Taylor order. The
approximating subgroup may depend on the tests. Neither theorem assumes
generic faithfulness. The paper does not classify the full closure.

## Build and verification

Run in this directory with latexmk 4.83, pdfTeX 1.40.25 and TeX Live
2023/Debian. The three TeX files include the bibliography and the TikZ
diagram. The separate supplement needs Python 3.12.3 and SymPy 1.14.0
in the tested environment. It uses no files or online services.

~~~sh
SOURCE_DATE_EPOCH=1798588800 FORCE_SOURCE_DATE=1 latexmk -pdf -jobname=four-strand-burau -interaction=nonstopmode -halt-on-error main.tex
python3 -I verify.py
~~~

A clean build using only the three TeX sources reproduced the designated
PDF byte for byte. All 20 pages were rendered and inspected, including the
disk sectors on page 6, the initial word, the Smith and binary tables, the
worked transition and the bibliography. The final log had no warnings,
unresolved references or bad boxes. All seven bibliography links were
present in the PDF and the fonts were embedded.

The isolated supplement run ended with “All exact checks passed”.
The four underlying image, jet, congruence and Salter checkers were also
replayed internally. The supplement covers the proof inputs used here.

| Location | Exact control and observation |
|---|---|
| §§2–4 | Both blocks, integral lift criterion, central scalar residues, reflection, normalized conjugator and specialized braid words. Rotation orders 5 and 3, disk coordinates and determinant-one trace formulas. |
| §5 | The eleven factors agree with the commutator modulo the square of the degree-four polynomial. Increasing the first exponent by one fails. The fourth-root row is \((-4,4i)\). |
| §§6.1–6.2 | The 28 columns and 378 brackets each have rank 16 with only powers of two in the Smith entries. Each projection has eight unit entries. At 1 the three nonzero entries are 8. |
| §6.3 | Both eight-row matrices have binary rank eight. The divided operations on Av reproduce CBAv. Duplicating a row drops rank. |
| §9 | Dominant eigenrows and all required cross terms of the conjugating powers. |

The checkers verify finite calculations. The specialization argument,
propagation of the local layers, separation of residue orbits, integral
jet induction and two ping-pong arguments are written proofs.

## Sources and scope of comparison

- Salter’s author version of 15 May 2020, Question 1.1 and Definitions
  2.1, 2.3 and 2.5 specify the targets. Theorem A and Corollary B use
  the integral Taylor topology for at least five strands.
- Lee, arXiv:2412.11853v2, Theorems 1.1 and 1.2 and Definition 2.1,
  and Bharathram, Birman and Brendle, arXiv:2607.05283v2, Main Theorem,
  give another route to nonsurjectivity. Their proofs are not inputs.
  The paper makes no priority claim.
- Dlugie, arXiv:2210.06561v2, Theorem 1.3, Lemma 3.2 and §5.1, supplies
  the linear kernel at the two rows \((10,5,5)\) and \((18,3,9)\) for
  four strands. Checked the distinguished point in Remark 5.3 and the
  scope of the correction in §5.2. Funar and Kohno, arXiv:0907.0568v4,
  §3, provide the geometric context. The free product used here is
  proved directly.
- Chen, Lubotzky and Tiep, Theorem 4.3 and Proposition 4.4, give selected
  generating field specializations. Section 7 handles every parameter
  of residue order at least five at arbitrary finite depth, simultaneously.
  The classification is used as stated in Brunat and Marin,
  arXiv:1203.5210v2, Theorem 1.1. Checked primitivity, dimension,
  semisimplicity, order and the exclusion of the small exceptional case.
  The original classification proof was not independently reconstructed.

## PDF-only reading and revisions

A fresh internal AI reader received only the 20-page PDF with SHA-256
`1063330afc1b6731671bdaf9df4ee9725e87df49204393c9fc1408d344611eac`
and the five reading questions. The reader had no research history,
supplement or accompanying mathematical explanation.

- The reader identified the rank-four separation, infinite index, double
  cosets and simultaneous injective approximation as the contributions.
- It explained the disagreement of the two folds, disk ping-pong,
  simultaneous local lifting and the second ping-pong construction.
- It located the hardest steps at the collision at two in Lemma 6 and
  the recovery of the parameter from Sylow subgroups in §7.5.
- It identified dependence on the tests and the absence of a full
  density or faithfulness assertion.
- The reader could not check the imported kernel and classification
  theorems or replay the finite arithmetic from the PDF alone. It asked
  for a worked transition between the two binary tables.

The revised paper follows Av through the two divided commutators to
CBAv on page 12. The supplement now checks this transition separately.
A second internal technical review with source access led to making the
fixed residue characteristic explicit in Lemma 5 and including the
comparison with Chen, Lubotzky and Tiep. The two kernel rows and the
classification hypotheses were rechecked against the cited statements.
The final PDF, code and clean build were checked after these changes.

## Before submission

Have a specialist review the kernel comparison, the level transition at
two and the lifting and independence arguments of §7. Obtain an independent
replay of the finite inputs. The author should review the arguments
and disclosure and check the chosen venue’s requirements before release.
No external human review, independent replay, formal verification,
submission or deposit is recorded.
