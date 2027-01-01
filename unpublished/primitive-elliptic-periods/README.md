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
at full level. It determines the lowest weight in degree \(2g-2\). It makes
no assertion about higher weights, Chow modularity or Torelli pullbacks.

Run in this directory or in a clean extraction of the ZIP with TeX Live
2023/Debian and latexmk 4.83.

```sh
SOURCE_DATE_EPOCH=1798761600 FORCE_SOURCE_DATE=1 latexmk -pdf -jobname=paper -interaction=nonstopmode -halt-on-error main.tex
```

The ZIP contains only `main.tex` with the bibliography included. The clean
build reproduced the reviewed nine-page PDF byte for byte. The default
job name also gave identical extracted text. The logs had no unresolved
references, warnings or box diagnostics. All nine rendered pages were
inspected, including the orientation calculation, spin weights and references.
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
The current PDF incorporates these edits.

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

## Outstanding review

Obtain independent specialist review of the parabolic current, pullback
of the labelled immersion and lattice densities. Separately check the
all-rank formula, classification and half-spin conventions against the
primary proofs. There has been no external review or formal verification.
