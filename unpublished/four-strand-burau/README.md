# The profinite and congruence closures of the four-strand Burau image

[Article](four-strand-burau.pdf) · [Main source](main.tex) · [Small orders](exceptional.tex) · [Large orders](ordinary.tex) · [Exact calculations](verify.py) · [Edition metadata](metadata.json)

**Ready for mathematical review.** Theorem 1 compares the profinite
and Laurent congruence closures for an explicit free subgroup of rank
four in Salter’s four-strand targets, including their central quotients.
Each nonidentity word can be separated from all braids in a finite group.
No finite Laurent reduction separates it. A second copy of the free
profinite group, obtained by correcting the four generators, lies in
the congruence kernel.

| Where | Result |
|---|---|
| Theorem 1 and §8 | Separation for all words surviving a given finite test of the free group. The example over \(\mathbb F_{16}\) reduces the matrices after folding. |
| Theorem 2 and §§9–13 | A single injective braid approximation for all words given any finite list of finite Laurent tests and any integral Taylor order. |
| Theorem 3 and §§5–7 | Exact triangle fibre product over \(S_3\), retraction at index 150 and a quotient onto \(F_4\times F_4\) at index 3750 preserving the braid diagonal. |
| Theorem 4 and §§2–4 | Infinite index, a disjoint free subgroup and powers giving distinct double cosets. |
| Proposition 5 and §5 | Linear index 10 and projective index 5 at order ten. The specialized reduced Salter target equals the specialized braid image. |
| Theorem 14 and Proposition 15 in §14 | Discreteness and finite index at orders 8, 10 and 18, then a virtual quotient onto \(F_2^{12}\) by folding and deleting strands. |

The virtual product result is a lower bound. The approximating map and
finite separating quotient can depend on the tests. The arguments use
no generic faithfulness assumption and do not determine the full
closure of the braid image in either topology.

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
PDF byte for byte. All 28 pages were rendered and inspected, including the
disk sectors on page 6, the initial word, the Smith and binary tables, the
worked transition and the bibliography. The final log had no warnings,
unresolved references or bad boxes. All nine bibliography links were
present in the PDF and the fonts were embedded.

The isolated supplement run ended with “All exact checks passed”.
The run used the supplement digest in the edition metadata. The separate
image, jet, congruence and Salter research checks were also replayed
internally during development. The supplement is self-contained.

| Location | Exact control and observation |
|---|---|
| §§2–4 | Both blocks, integral lift criterion, central scalar residues, reflection, normalized conjugator and specialized braid words. Rotation orders 5 and 3, disk coordinates and determinant-one trace formulas. |
| §§5–8 | Fourth reflection, change of basis and descent inequalities, groups of orders 24 and 120, triangle relations, cyclic generators and detection of all four words over \(\mathbb F_{16}\). |
| §9 | The eleven factors agree with the commutator modulo the square of the degree-four polynomial. Increasing the first exponent by one fails. The fourth-root row is \((-4,4i)\). |
| §§10.1–10.2 | The 28 columns and 378 brackets each have rank 16 with only powers of two in the Smith entries. Each projection has eight unit entries. At 1 the three nonzero entries are 8. |
| §10.3 | Both eight-row matrices have binary rank eight. The divided operations on Av reproduce CBAv. Duplicating a row drops rank. |
| §13 | Dominant eigenrows and all required cross terms of the conjugating powers. |
| §14 | Pure lifts at all three orders. The order-eight boundary scalar survives linearly and dies projectively. The order-eighteen deletion test fails as predicted. |

The supplement checks finite identities and initial lattices. The
descent and coset argument, retractions, profinite section, local
induction, independence of residue orbits, two ping-pong arguments
and passage from pairs to a finite-index product are written proofs.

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
  scope of the correction in §5.2. The order-eight boundary scalar has
  order two although the linear table prints four. The proof in §14.1
  uses the projective argument of Corollary 1.2 and Lemmas 4.2–4.5,
  with the collision angles and finite volume from Thurston,
  arXiv:math/9801088, Theorem 0.2.
- Koike, arXiv:math/0009200, Theorem 3.1(1), gives the arithmetic
  context for the five-point permutation quotient, with the sign
  adjoined. Proposition 5 computes the indices directly in the Burau
  lattice.
- Funar and Kohno, arXiv:0907.0568v4, Definition 3.1 and Proposition
  3.4, give the complete projective presentation on the squares for
  parameters 1 and \(k=4,5,9\). The passage to the full projective group
  is proved in §6. The free product in §4 is proved by disk ping-pong.
- Chen, Lubotzky and Tiep, Theorem 4.3 and Proposition 4.4, give selected
  generating field specializations. Section 11 handles every parameter
  of residue order at least five at arbitrary finite depth, simultaneously.
  The classification is used as stated in Brunat and Marin,
  arXiv:1203.5210v2, Theorem 1.1. Checked primitivity, dimension,
  semisimplicity, order and the exclusion of the small exceptional case.
  The original classification proof was not independently reconstructed.

## PDF-only readings and technical review

Two fresh internal AI readers each received only a compiled PDF under a
generic filename and the five reader questions. They had no research
history, source, supplement or accompanying mathematical explanation.

The first read the 28-page PDF with SHA-256
`fa04ea896b84bf1484ec4dde8d483ba1d605d5a0a20df73920fd8c8dbba09013`.
It identified the separation and approximation results, virtual
retraction, two profinite copies and twelve-factor quotient. It explained
both folds, the two ping-pong constructions and the local lifting, and
located the main difficulties in §§10.3 and 11.5. It distinguished
the test-dependent conclusions from whole-target density and the lower
bound from a maximality claim. It could not replay the tables, equation
(2) or the imported theorems from the PDF alone.

That reader and an internal reviewer with source access both caught
two issues. In §14.4 the cyclic factors must have order \(m=d/2\),
which at eighteen is nine, while the rotation in §4 has order three.
The introduction also needed to specify the topology for the closure
of \(M(N)\). Both passages were corrected and rechecked. The revised
proof names the continuous left inverse in §8.3 and spells out the
intersection with the lower central subgroups in §14.4. Technical
review also covered the two indices at ten, the common permutation
map, the normal core, the scalar discrepancy at eight and all types
of coordinate pairs.

The second reader received the final PDF with SHA-256
`9025a0e988c5f3936d04398028c4aa3bf2835172c6af1fa361f86c293a6783a5`.

- It identified the explicit free virtual retract, the contrast
  between closures, the corrected copy in the kernel and the product
  of twelve free groups.
- It explained how the folds and retraction separate words, while
  local lifting and a second ping-pong argument give free approximants.
- It identified the two successive commutator operations at the prime
  two in Lemma 9, §10.3, and independence across residue orders in §11.5
  as the hardest steps.
- It noted the four-strand and subgroup restrictions, dependence on
  the tests, absence of whole-target density and scope of the lower bound.
- It found no concrete internal blocker. It did not independently
  recompute the Smith forms or binary tables or check the imported
  theorems. The source checks and supplement run above are separate
  internal checks.

## Before submission

Obtain specialist review of the descent, folds and deletions, profinite
section and the lifting and independence arguments of §§10–11. Obtain an
independent replay of the finite inputs. The author should review the
arguments and disclosure and check the chosen venue’s requirements before
release. No external human review, independent replay, formal verification,
submission or deposit is recorded.
