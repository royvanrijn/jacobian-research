# Elliptic Noether–Lefschetz classes and the pure cohomology of A_g in degree 2g−2

[Article](paper.pdf) · [LaTeX](main.tex) · [Mathematical record](../../research/arithmetic/PRIMITIVE_ELLIPTIC_PERIODS.md)

[Hexagon source ZIP](primitive-elliptic-periods-hexagon-source.zip) · [Copy-ready form](HEXAGON.txt) · [Form data and checksums](hexagon-metadata.json)

Ready for mathematical review. The local package has not been submitted.
The [submission form](https://hexagonmath.org/submit), [source requirements](https://hexagonmath.org/about)
and [guidelines](https://hexagonmath.org/guidelines) were checked on 1 January 2027.
The author selected CC BY 4.0 and reserved the human-understanding declaration
for submission. The contributor must confirm the declarations and preview.
Only the ZIP goes in the source field.

## Scope and build

Theorem 1 concerns ordinary rational cohomology of the complex moduli stack
at full level. It determines the lowest weight in degree \(2g-2\). Theorems 6 and 7 prove
Chow modularity in genera four and five. In genus five the rational
cycle map is injective through codimension four. Higher weights,
general Chow modularity and Torelli nonvanishing are outside these claims.

Run in this directory or in a clean extraction of the ZIP with TeX Live
2023/Debian and latexmk 4.83.

```sh
SOURCE_DATE_EPOCH=1798761600 FORCE_SOURCE_DATE=1 latexmk -pdf -jobname=paper -interaction=nonstopmode -halt-on-error main.tex
```

The ZIP contains only `main.tex` with the bibliography included. The clean
build reproduced the final fourteen-page PDF byte for byte. The default
job name also gave identical extracted text. The logs had no unresolved
references, warnings or box diagnostics. All fourteen rendered pages were
inspected, including the orientation calculation, spin weights, quartic evaluation, Hecke counts, graph decomposition, boundary weights and references.
[Metadata](metadata.json) pins the current source, PDF and local package.

## Argument and sources

- Theorem 2 gives the direct test on the unmarked moduli stack. It uses
  \(g-2\) fixed coordinates, the flatness of the pulled-back Hodge
  bundle and the two exponents \(1,2g-3\). Sections 3–4 prove the
  compact support, transversality, lattice densities and Hecke normalization.
  Proposition 3 uses a common eigenvector in the image of a putative
  Hecke relation and absolute convergence at \(2g-2\). This lower bound
  needs neither cycle modularity nor the endoscopic classification.
  The separate marked calculation in the mathematical record detects
  the primitive coefficient on the universal family at \(2g-3\).
- García–Greer–Iribar López v1, Theorem A, Theorem 3.6 and (25), give
  modularity with all homomorphisms and the stated constant. Their
  Theorem B and Corollary B.1 give the earlier conditional reduction
  and selected genera. They state the pure quotient bound on p. 3.
  Yao v1, Theorem 1.1, gives the same level-one modularity. The mention
  of Cheek–Tamura–Xia follows García–Greer–Iribar López p. 3.
  Petersen v4, §§5.4–5.5, uses a central symbol in genus two.
  The new period gives full cusp rank without a central-value hypothesis.
- Giansiracusa–Kupers–Tshishiku v2, Theorem 13, gives the square-free
  cohomology basis. Durfee, Lemma 2(2), applies to the projective coarse
  Satake variety and its rationally smooth open subset. Surjectivity on
  the lowest weight becomes an isomorphism by comparing the dimensions.
- Proposition 5 uses the all-rank Betti formula in Canning–Petersen–Taïbi
  v1, §7, Theorem 7.1, with trivial coefficients. We checked the degree
  convention against (7.1), the level-one parity against Taïbi v2,
  Remark 3.1.4 and the appendix to Hulek–Tommasi v3, Definitions 4–5.
  Bounding by both half-spins suffices for the main theorem.
- Section 5.1 compares Appendix Remark 6(ii) with the sign formula
  preceding CPT Theorem 2.4 and the Type C calculation. Taïbi v2,
  (4.7.3), fixes the even-position sign. Propositions 3.5.2 and 6.2.1
  exclude the four-dimensional orthogonal alternative in the adjacent
  odd degree. Table 3 gives the genus-nine example within its cutoff.
- The classification proviso on CPT p. 5 uses Halleck-Dubé v1,
  Theorems 1.1 and 1.4 and the deduction in §1.14. The transfer and
  stabilization references are reported via that preprint. The checks
  concern the cited statements and their application. They do not
  independently verify the full trace formula or weighted fundamental
  lemmas. No priority determination is claimed.

## Internal review

An isolated OpenAI AI reader received only the nine-page PDF with SHA-256
`c1a05feb54f93e1bab94e5106b12a50cd1092800930bf116422c4e9706100fb1`
and the review questions. It read all pages by text extraction, without
the source, research history or external references.

1. It identified the all-genus dimension result, pure basis, restriction
   isomorphism and odd-genus correction.
2. It recovered flatness, the oriented geodesics, the absolutely
   convergent Hecke period and the upper bound of one line per eigenform.
3. It located the hardest step in §§4.1–4.4 and reconstructed the normal
   determinant, wedge sign, imprimitive multiplicities and sign quotient.
4. It distinguished the level-one lowest-weight conclusion and the
   classification dependency from the open Chow question.
5. It found no internal error. The PDF alone did not establish the
   external hypotheses or priority. It requested more precise pointers
   for the transfer, a local-to-global Thom argument and a scalar check.

The revision supplies all three on pp. 6–7. The recheck used the
compact inverse image on the immersion, the equality of the two
multipliers \(m^{2g-2}\) for \(mI\), and the locators in Halleck-Dubé
§1.14. We also clarified the homomorphism degrees and the Hecke action.
The current PDF retains these edits.

Run the optional exact checks from the repository root with

```sh
python3 research/arithmetic/check_primitive_elliptic_periods.py
```

On CPython 3.12.3 both genus-nine periods matched \(\Delta E_6\)
through degree eight. Omitting \(2I\) changed the degree-four coefficient
by \(2^{16}\). Both signed degree-twelve determinants passed at 17 slopes,
including the two zero directions. The two marked genus-fifteen inputs
gave first pairs \((1,0),(0,1)\) and matched their series through degree
eight. The corrupted tensors were rejected. These checks are finite
controls. No computation is needed for the proof.

## Genus-four argument and review

Theorem 6 on pp. 9–11 is independent of Theorems 1 and 2. The rank
and base locus used in (14) are in Izadi §1.1, Theorem 4(ii) and
Corollary 6.20. We checked the distinction between the closed Jacobian
locus and the theta-null divisor against pp. 94–96 and 146–147, including
the use of the degree and origin multiplicity in §§6.16–6.19. We checked
the Chow presentation and the Schottky application in Canning–Oprea–
Pandharipande v3, Theorem 1 and proof of Proposition 37, the projection
in Canning–Molcho–Oprea–Pandharipande v4, (9), and properness in Iribar
López v2, §1.6. For the smooth-curve bound we used Di Lorenzo v1,
Theorem 4.2 and §4.5. Only vanishing on the nonhyperelliptic open and
the dimension and irreducibility of its complement are needed. We
checked the isogeny argument against Iribar López v2, Proposition 18,
and García–Greer–Iribar López v1, (38)–(39).

A new isolated OpenAI reader received only the eleven-page PDF with
SHA-256 `75e15783eea82ad26c9e1fbf745464a93835085f3bb7762310479814e5ddbd43`
and the five questions. It extracted all pages without repository,
conversation or external source access.

1. It identified independence, exhaustion of lowest weight and the
   genus-four Chow kernel and modularity statement.
2. It recovered the cusp test, the matching dimension bound and the
   quartic argument on the complement followed by localization.
3. It found §§4.1–4.4 the hardest part and recovered both signed
   multiplicities. It checked the Chern coefficients −8 and 1152.
4. It distinguished the genus-four result from general Chow modularity.
5. The PDF did not establish the external classification, Izadi's
   hypotheses or priority. The reader detected a missing exponent in
   the subtraction defining the normalized operator.

We corrected the subtraction to \(p^{g-1}+p^g\), verified the Hodge
eigenvalue and supplied the lift criterion and the three weights on
pp. 10–11. The recurrence now proves the full series directly.
Intertwining for the small primes reduces the remaining test to primes
and finitely many composites per genus. The checker verifies the cubic
power sum on the grid \(\{0,1,2,3\}^4\) and the normalized counts
against \(E_4^2\) through degree 64. These are algebra checks only.


## Genus-five argument and review

Theorem 7 uses the preprint of Carasca and Redigolo v1, Theorem I.2
on p. 2. We inspected the definitions of the Prym data, Notation 6.4,
the strata used in §§6–8, and the proof of Corollary 9.3 on pp. 95–96.
The assumption on the Chow ring of A₄ concerns the product locus,
which is absent from the open theorem. The proof here imports Theorem
I.2. We have not independently verified the full Prym calculation.
Canning–Oprea–Pandharipande v3, Proposition 38, gives the earlier
Torelli pullback. Laterveer v1, Lemmas 1–3, gives the diagonal method
and the two field arguments. We checked the restrictions to the
smaller open, the bound on the residual first support and the
separate roles of the compactification boundary and omitted locus.

For Lemma 9 the external inputs are CPT v1, §3.1, Lemma 4.1,
Proposition 4.4 and Theorem 2.4, Tables 2–4, and Hulek–Tommasi v3,
§4, Proposition 2, Theorems 17 and 33. The exceptional contributions
start at weight ten. Algebraicity in total degrees through eight
also needs the polarizations, Poincaré classes and Hodge classes.
The obstruction uses CPT §6.1, proof of Theorem 1.10. Their genus-eight
argument about non-Tate cohomology does not furnish the holomorphic
form used here. The genus-six coefficient test is open. Its coefficient
at two is (179280 + 720 × 24)/24 = 8190. The checker also compared
the genus-five rank recurrence with the negative of E₄E₆/24 and
11σ₉ through degree 64. These computations do not test cycle equivalence.

A fresh isolated OpenAI AI reader received only the fourteen-page PDF
with SHA-256
`95ef0965dfdf22d938d0c0682f540f56b043ad4c0873a5ead7aaa9086fb87e4a`
and the review questions. It read all pages by text extraction, with
no access to the repository, earlier discussion or external sources.

1. It identified the cohomology basis in every genus, the two Chow
   series and cycle map injectivity through codimension four on A₅.
2. It recovered the flat restriction, the Hecke period and the upper
   bound. It explained why the dimension of the omitted locus suffices.
3. It singled out the normal determinant and multiplicities in §§4.2–4.4
   and the action on the omitted locus in Lemma 8.
4. It distinguished the missing finiteness input in genus six from
   the obstruction in genus seven and genera at least nine.
5. It found no internal contradiction. The PDF alone did not establish
   priority or the imported theorems. It requested explicit Prym data,
   the cap product on the omitted locus, the Hodge index argument for
   singular supports and the passage to neat level.

The revision on pp. 12–13 gives all four clarifications and states the
prime criterion in weight twelve. We rechecked the two covers against
Carasca–Redigolo pp. 1–2 and §8.1, the action before pushforward to the
ambient variety, and the Hodge type after duality. The final PDF hash
is in the metadata.


## Outstanding review

Obtain independent specialist review of the parabolic current, pullback
of the labelled immersion and lattice densities. Separately check the
all-rank formula, classification and half-spin conventions against the
primary proofs. Independently audit the quartic jet bundle, the two localization steps and the Chow recurrence.
Check Theorem I.2 of Carasca and Redigolo and the application of
the two support bounds in Lemmas 8 and 9.
There has been no external review or formal verification.
