# The profinite and congruence closures of the four-strand Burau image

[Article](four-strand-burau.pdf) · [Main source](main.tex) · [Small orders](exceptional.tex) · [Large orders](ordinary.tex) · [Kernel](modular.tex) · [Closure comparison](comparison.tex) · [Separability](separation.tex) · [Marked apartment](frame.tex) · [Finite orbit quotient](orbit.tex) · [Exact calculations](verify.py) · [Edition metadata](metadata.json)

**Ready for mathematical review.** In Salter’s four-strand targets
one finite Laurent test determines the open congruence braid closure
\(Q\). The profinite braid closure \(P\) has infinite index. The
congruence kernel \(\mathcal C\) and its braid part
\(\mathcal C_B=\mathcal C\cap P\) both have free profinite quotients
of countably infinite rank. Their difference is measured on the
coset space \(\mathcal C/\mathcal C_B\). The statements about
closures hold also modulo the centre.

| Where | Result |
|---|---|
| Theorem 1 and §§15–17 | Both kernels map onto the free profinite group on a sequence tending to one, hence onto \(\prod_{m\ge5} A_m^{\mathbb N}\). Lemma 20 and §15 also give a direct proof for twelve copies in every degree from 49 on an open subgroup. |
| Theorem 2 and §18 | The braid image modulo \((2304,(t^2-1)^2(t^2-t+1)(t^2+1))\) determines \(Q\). The normalized conjugator \(W_0\) passes all the congruence tests. |
| Theorem 3 and §§19–20 | Exact modular and order-ten images. The quotient in (23) maps onto the profinite completion of \(\Delta(5,5,5)\). An abelian quotient of \(\mathcal C\) kills \(\mathcal C_B\) and realizes an index-192 lattice. |
| Theorem 4 and §8 | A rank-four free virtual retract has profinite closure disjoint from \(P\) away from the identity. Correcting its generators gives a closed free profinite subgroup in \(\mathcal C\). |
| Theorem 5 and §§9–13 | One injective braid approximation for all words at any prescribed finite Laurent tests and integral Taylor order at \(1\). |
| Theorem 6 and §§5–7 | Triangle fibre product over \(S_3\), retraction at index 150 and a quotient onto \(F_4\times F_4\) at index 3750 preserving the braid diagonal. |
| Theorem 7 and §21 | One braid matches the determinant, jets, small values and full matrices at orders 8, 10 and 18 of \(-t\) for any discrete point of \(P\) upstairs. Equation (24) isolates the remaining closure condition. |
| Theorem 8 and §§2–4 | Infinite index, a disjoint free subgroup and powers giving distinct double cosets. |
| Proposition 9 and §5 | Linear index 10 and projective index 5 at order ten. The specialized reduced Salter target equals the specialized braid image. |
| Theorem 18 and Proposition 19 in §14 | Discreteness and finite index at orders 8, 10 and 18, then a virtual quotient onto \(F_2^{12}\) by folding and deleting strands. |
| Theorems 21 and 22 in §22 | The centralizer of every nonzero power of \(x\) in \(J_0\) is \(\langle x\rangle\), which is malnormal. The apartment meets the integral orbit along one line. The four nearest neighbours give a two-loop quotient and an exact connectivity criterion. |
| Theorem 23 and §23 | One finite quotient detects \(5^7\) orbits of conjugates under the image of \(L\). Of these, \(5^6\) have representatives that every finite Laurent reduction places in the orbit of \(x\). The quotient distinguishes the conjugate by \(D_*\), also modulo the centre. |

**Open questions.** The comparison in (23) classifies cosets in
the joint image. It is unknown here whether it distinguishes all
cosets in (1). Full separability of the braid image in the ambient
profinite topology remains open. The orbit criterion (25) would suffice.
The completed centralizer requires a separate argument. The building
gives no stopping rule for a negative search. The finite quotient in
(28) factors through \(t_{10}\), so every element of \(U_0\) maps
to the identity. Section 22.2 describes the precise finite covers
needed for (24). The arguments use no generic
faithfulness assumption. They do not establish minimality of the
finite test, maximality of the twelve factors or integral Taylor
density in the whole target.

## Hexagon source ZIP

[Download the source ZIP](four-strand-burau-hexagon-source.zip). Select `main.tex` as the pdfLaTeX
entry point. The eight TeX files at the archive root contain the full
paper, including the diagram and bibliography. The only ancillary file
is the self-contained Python supplement. To run it after extraction
with Python 3.12.3 and SymPy 1.14.0, use

~~~sh
python3 -I anc/verify.py
~~~

On 2 January 2027 the extracted supplement passed all its exact checks
locally. With `anc/` omitted and shell escape disabled, the recorded
build reproduced the 47-page PDF byte for byte. Three plain pdfLaTeX
passes with the default job name also produced identical text and page
renders. The final logs had no unresolved references or box warnings.

## Build and verification

Run in this directory with latexmk 4.83, pdfTeX 1.40.25 and TeX Live
2023/Debian. The eight TeX files include the bibliography and the TikZ
diagram. The separate supplement needs Python 3.12.3 and SymPy 1.14.0
in the tested environment. It uses no files or online services.

~~~sh
SOURCE_DATE_EPOCH=1798588800 FORCE_SOURCE_DATE=1 latexmk -pdf -jobname=four-strand-burau -interaction=nonstopmode -halt-on-error main.tex
python3 -I verify.py
~~~

A clean build using only the eight TeX sources reproduced the designated
PDF byte for byte. All 47 pages were rendered and inspected, including the
disk sectors on page 8, the initial word, the Smith and binary tables, the
worked transition, correction table (19), Lee product, joint images,
apartment calculation, bracket table, (28) and bibliography. The final log had no warnings,
unresolved references or bad boxes. All fifteen bibliography links were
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
| §§15–16 and 20 | Translation basis at \(-1\), shears and their commutator modulo 8 and 16, reductions at 3 and 5, and the two small specializations. |
| §18 | All five rows of (19) and both correction vectors. Omitting the swap fails modulo eight. Binomial divisibility at level 2304 and the five unit Smith entries of the edge differences. |
| §19 | Lee’s 40 ordered factors, norm, integral lift and edge coefficients. The plane shear is 3600, the discrepancy is \((1816,8)\) and the gcd of the orbit minors is 192. |
| §21 | Common permutation images, exceptional order-eight twist and isolation of the squares at all three orders. |
| §22 | Eigenframe, generator interchange, full twist and translation rows. There are 1,459 candidate sixth-root columns, 64 triples, ten isometries passing the radical test and five survivors including the identity. |
| §23 | The four bracket ranks are 3, 4, 10 and 21 over \(\mathbb F_5\). Both formulas for the eleven power columns agree and adjoining them gives rank 32. Duplicating one power column or using a single twist in place of the difference reduces the respective ranks. |

The supplement checks finite identities and initial lattices. The
descent and coset argument, retractions, profinite section, local
induction, independence of residue orbits, two ping-pong arguments
and passage from pairs to a finite-index product are written proofs.
The extension to completed local points in (14), the lift of finite
embedding problems in §17, the passage from (19) to all congruence
levels and the closure argument in §21 likewise require the text.
The counts in §22 require the Laurent support and norm bounds.
In §23 the proof of (27) uses the Jacobi bounds and the action of
the fifth-power relators. The orbit counts then require (26), (28)
and the comparison with the congruence closure of \(L\).
Internal negative controls also rejected changes in a jet, a correction
exponent, the order or signs in Lee’s product and an isolation exponent.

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
  adjoined. Proposition 9 computes the indices directly in the Burau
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
- Everitt, arXiv:math/9907148, theorem on p. 1, treats all sufficiently
  large degrees for finitely generated non-elementary Fuchsian groups.
  Larsen and Pink, Theorem 0.2, supplies the comparison with bounded
  dimensional linear groups over fields. Section 15 proves the explicit
  section bound and independence directly.
- Mel’nikov, Math. USSR-Izv. 12 (1978), p. 17 after Proposition 4.2,
  uses the centre of the congruence quotient in the classical case.
  Section 17 gives the lifting proof with the additional abelian test.
- Lee, arXiv:2405.16607v3, Definition 4.8 and the example on p. 32,
  supplies the three-strand parameters. The ordered product, signs,
  normalization and lift are checked directly. No classification of
  three-strand elements is used.
- Lee, arXiv:2412.11853v2, Theorems 1.5 and 4.5, Definition 4.6
  and Lemma 4.7, supplies the building comparison. Section 22 uses
  the integral orbit at distance two and makes no simple connectivity
  assumption on Lee’s spanning complex.
- Minasyan, arXiv:0905.1282v5, Proposition 12.1, identifies the
  condition for equality of relative centralizers in a residually
  finite group and its completion. No such equality is used in (25).
- Darné, arXiv:1809.07632v2, §6, equations (6.0.1)–(6.1.2), gives
  the Artin action and splitting. Theorem 6.2 concerns the integral
  filtration. Section 23 computes directly modulo fifth powers and
  uses the order-ten kernel inclusion of Dlugie from §3.

## PDF-only readings and technical review

Fresh internal AI readers each received only a compiled PDF and the
five reader questions. They had no research
history, source, supplement or accompanying mathematical explanation.

### Earlier edition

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

The second reader received the revised 28-page PDF with SHA-256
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

### The 40-page edition

A fresh reader of the 40-page PDF with SHA-256
`00bde22793900b4bfaf3fa9a0f35e6efb4f07ce26e4fbe94f5ad367ca92bffdb`
identified the single finite test, infinite index, two countable-rank
quotients, joint comparison and rank-four witnesses. It explained
why the folds distinguish elements while local corrections approximate
them. It located the key extension at (14) on p. 31 and the hardest
steps in Lemma 13 on pp. 17–19 and Proposition 14 on pp. 19–24.
It distinguished (23) from full separation of cosets and (24) from a
solution of separability. It found no definite error. External inputs
and the longer finite calculations required separate checking. It
also pointed out that the supplement was unnamed. The revised p. 40
names the supplied file. The other 39 pages rendered identically.

A second fresh PDF-only reader reviewed the revised 40-page PDF,
SHA-256 `1aa2c92d139527ef626b32afb48ad40f9d0880ad81f98d431a0462c33300aaac`.

- It identified the finite closure criterion, infinite index, two
  free profinite quotients, joint images and explicit rank-four
  subgroup. It could not assess priority from the PDF.
- It explained how the folds agree on braids, how the reflection
  gives the pure triangle image and how the retraction separates
  words. It related the local corrections to the jet tests.
- It traced (14) to the two successive commutators of Lemma 13
  and to the action on Sylow abelianizations in Proposition 14.
- It noted the two open questions on pp. 38–40 and the dependence
  of the approximating homomorphism on the tests.
- It found no definite internal error. The Smith forms, binary data,
  integral word and 40-factor product still require arithmetic
  replay, and the classification and specialization hypotheses
  require the sources. The reader recognized the projective treatment
  of the order-eight exponent on p. 27. The supplement run and
  literature checks above were separate from this reading.

### The 47-page edition

The first isolated AI reader received the PDF with SHA-256
`c9865e45205f034f3eabaf5d27f93fedac3b05925ed03049414ec8dfe4c3372e`. It identified the closure criterion, kernel images,
rank-four approximations and the 15,625 orbit representatives. It
explained why the folds lose information on conjugates and the
commutator with \(x^2\) recovers it. It located the hard steps in
Lemma 13, §16.1 and the bound (27), especially \(32-11=21\) in §23.3.
It distinguished the cover question from connectivity and noted that
\(U_0\) survives the test. It could not independently establish
priority, check the external theorems or replay the finite arithmetic.
Following this reading, the abstract identifies the acting group
and the averaging formula on p. 46 spells out the conjugation.

A separate internal technical reading of §§22–23 checked the
Jacobi bounds, averaging, central quotient and both counts. The
introduction now restricts the apartment criterion explicitly to
\(J_0\). The proof specifies the bracket choices by multidegree,
positive depth for the derivation argument, and both sources
for the image of \(t^{16}W_0\).

A second isolated AI reader received the PDF with SHA-256
`3fbe9fc1b031dd16d9347b39d5dafb49aff8155d4091db2dd5434b6026bf8ce3`. It identified the finite closure test, infinite index,
two free profinite quotients and simultaneous approximation. It traced
the fold discrepancy to \(W_0\) and local lifting, with the collision
at two on pp. 17–19 and independence in §11.5 as the hardest steps.
It reported the subgroup restriction and why the finite orbit
quotient leaves full separability open. It did not independently
replay the arithmetic or check the cited kernel and classification
theorems. It caught an inaccurate heading in §18.3. The reflection
is \(U\), whereas \(W_0\) is the normalized conjugator. The final
heading was corrected and the page rechecked. Only p. 36 changed
in the rendered comparison. The final digest is in the metadata.

## Before submission

Obtain specialist review of the descent, folds and deletions, profinite
section, the lifting and independence arguments of §§10–11, the extension
to completed points, the finite criterion and §§17–23, including (25),
the neighbour exhaustion and the passage from (27) to (28). Obtain an
independent replay of the finite inputs. The author should review the
arguments and disclosure and check the chosen venue’s requirements before
release. No external human review, independent replay, formal verification,
submission or deposit is recorded.
