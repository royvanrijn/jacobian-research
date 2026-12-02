# Current internal review record

The two passes below were performed on 2 December 2026. The first record
was frozen before supporting-source inspection and is preserved as written.
The second records the subsequent source audit and replay. Both concern
the unchanged six-page PDF identified below. This is internal AI review;
external specialist review and a strict blind-reader test remain open.

The focused rank and Pell diagnostic is retained in
[review-support/rank_pell.py](review-support/rank_pell.py), with its
[recorded output](review-support/rank_pell_output.txt). The current article
and its source ZIP were not revised as part of retaining this review.

---

# Internal PDF-first mathematical review

Reviewer: isolated AI agent, 2026-12-02. This is internal AI review, not external specialist or human review. No supporting manuscript source, canonical research note, checker, metadata or existing verification record was read before this record was written. Generic repository working guides and the PDF skill were read first.

## Edition and supplied context

- PDF: `results/genus-three-rational-three-torsion/genus-three-rational-three-torsion.pdf`.
- SHA-256: `5d8683e909b518fed9d0ff0e4632af39765e3ace2a9c90ce0893d91d6daeffe4`.
- Six pages, extracted with `pdftotext -layout`, rendered with `pdftoppm -scale-to 1600 -png`; every page visually inspected.
- Supplied task named the target genus-three rational-three-torsion paper, its current released directory (moved from unpublished), and requested focus on map degrees/signs, independent rational C3^3, prime-to-three Selmer/Sha transfer, exact rational points/torsion, and literature scope. It supplied no proof, checker result, or mathematical verdict, and no parent transcript was inherited. Nevertheless the targeted proof-mechanism context exceeds the literal PDF-only protocol, so this is accurately a PDF-first internal reader pass, not an unqualified blind-reader test.

## Reader questions

1. **Contribution:** An explicit genus-three hyperelliptic curve over Q with maximal rational three-torsion dimension three. The example is geometrically split; it does not address geometrically simple examples or full torsion exactly (Z/3)^3. It also supplies explicit prime-to-three isogenies, all-twist 3-power Selmer/Sha identifications and an exact finite Mordell-Weil group.
2. **Conceptual reason:** A rational conic and commuting sign involutions produce three elliptic targets with rational order-three points. Different characters separate their pullbacks. Degree eight is invertible modulo three; the Weil pairing supplies the upper bound.
3. **Hardest steps:** For Theorems 1-2, the explicit degree-four quartic-to-elliptic map (Lemma 4), character signs and cross-term vanishing are visible and appear correct. For Theorem 3, rank bounds, the full list of E1(Q), and finite Jacobian group arithmetic are asserted computational inputs rather than reproduced certificates.
4. **Limitations:** Split Jacobian; no geometric-simplicity result; no exact full torsion (Z/3)^3 example; no external review or formal verification established by this pass.
5. **Verification obstacles:** Section 5 does not identify a supplement or reproducible descent/certificate method for its exact rank bounds, elliptic rational-point list, and F7 divisor arithmetic. The polynomial B is specified sufficiently as a polynomial part and its identity can be reconstructed, but displaying B or a stable supplement would ease verification. Essential Poonen-Schaefer descent use requires checking the actual statement and infinity convention.

## Mathematical PDF findings before support inspection

- No fatal logical error found in Theorems 1-2 on the PDF reading. The quotient fields, degree calculation in Lemma 4, sign table, character separation, dual-isogeny degrees and Kummer naturality argument appear coherent.
- The all-twist Selmer and Sha argument correctly uses multiplication by an inverse of eight modulo 3^n and does not require finiteness of Sha.
- Theorem 3 is plausible but cannot be certified from the prose alone: the exact elliptic two-descent and finite-field divisor arithmetic remain computational inputs to audit.
- The finite-order upper bound uses good reduction at several primes. The usual prime-to-residue-characteristic injection justifies the claimed gcd because each residue prime in the table has another listed reduction excluding that prime. It would help to state this rather than silently use injection of all torsion at a single prime.
- In Section 5, writing H for the two-primary subgroup, T=3P is asserted to be order two and non-divisible by two. Combined with a rational order-four element and H embedding in (Z/4)^2, the subgroup argument is valid.
- The conductor deduction is a consequence of isogeny invariance and multiplicativity; the displayed labels and conductors still need verification.
- The statement about exact torsion groups versus subgroups is helpfully qualified. The HLP/Levin-Yan-Wiljanen/Mueller-Reitsma comparisons require primary-text inspection before being accepted.

## Rendered document

All six pages were inspected. No clipping, overlap, broken glyph or missing cross-reference was observed. Page 3 has an awkward one-character line containing the final zero in the nonsingularity discussion; harmless layout defect. The page-6 reference block is readable. There is no declared computational supplement or availability paragraph in the PDF.

## Commands

`sha256sum PDF`; `pdfinfo PDF`; `pdftotext -layout PDF .scratch/genus-three-construction/paper_review_20261202/paper.txt`; `pdftoppm -scale-to 1600 -png PDF .scratch/genus-three-construction/paper_review_20261202/page`.

Supporting-source audit begins only after this record has been written.

---

# Internal mathematical and proof-support audit

Date: 2026-12-02. Reviewer: isolated AI agent. This is internal review and internal same-environment replay. It is not external specialist review, an independently implemented verification, formal verification, or a historical-priority determination.

The preceding `01_pdf_only_review.md` was written before opening manuscript sources, metadata, existing review records, checkers, or primary-source support. That record identifies all supplied context and explains why this is a PDF-first internal pass rather than an unqualified blind-reader test.

## Exact reviewed edition

| File | SHA-256 |
|---|---|
| `genus-three-rational-three-torsion.pdf` | `5d8683e909b518fed9d0ff0e4632af39765e3ace2a9c90ce0893d91d6daeffe4` |
| `main.tex` | `36176318b10ac2ab88bba0ff7f62fd52ea1f90604c7ac1b05c4ecd8a21a112a0` |
| `verify_construction.py` | `dd3d7081ef67dd6a096c21ba6e5b8bc98b9909a72f2ee57ce1b0863ad538f9e6` |
| `verify_arithmetic.py` | `915477535f6920aee9c19d16badbd75311a492936e5361722f14934a43ceaef3` |

The current metadata records a pending Hexagon submission, contributor-reported under-review status and reserved identifier `hexagon:2611.01278v1`; it does not record a published deposit. No `published/` directory exists in this paper directory. This audit establishes neither submission nor publication independently. No paper source, PDF, bundle, canonical note, status DAG, navigation or existing verification file was edited.

## Verdict and revision requests

No fatal mathematical error was found in Theorems 1-3. The explicit construction, nonzero independent rational three-torsion, isogenies and all-twist Selmer/Sha transfer survive the detailed written audit. The exact arithmetic of Theorem 3 was corroborated by the supplied exact Sage checker and focused additional diagnostics.

1. **Computational evidence visibility:** Section 5 invokes exact elliptic two-descent, the complete rational group of E1, and F7 divisor arithmetic. The PDF supplies concrete curves and finite generators, and these computations can be reconstructed, but it does not identify a computational supplement, implementation or stable availability location. The existing source ZIP contains useful checkers. A concise availability statement and an identified supplement would remove substantial verification friction. This is a reproducibility/exposition request, not a discovered counterexample or a claim that the theorem is false.
2. **Sharper finite certificate:** The F7 paragraph gives sufficient mathematical targets to replay, but an addition/multiple table, or an explicitly identified exact checker, would make the sixteen-class computation easier to inspect. The group-theoretic deduction itself is correct.
3. **Minor layout:** Page 3 has an isolated final zero after the nonsingularity discriminant expression. Reflow it if revising the article.
4. **Review limits must remain explicit in metadata:** This pass does not discharge external specialist/human review or the literal isolated PDF-only reader protocol, since the task supplied targeted proof-mechanism context. It also does not establish historical priority or geometric simplicity.

## Proof audit

### Theorem 1: smooth curve, maps and three-torsion

- The octic is squarefree modulo seven. A monic squarefree octic in characteristic zero gives a smooth hyperelliptic model of genus three and two rational infinities.
- The conic parametrization satisfies both displayed equations and the stated rational inverse. Its homogeneous conic has no rational point at infinity. The three sign involutions therefore act on the function field and extend to the smooth projective curve.
- For the simultaneous-sign quotient, `z=x/y` and `v=-w/(3y^2)` are invariant. The relation `y^2=2/(3(2z^2+1))`, together with `x=zy` and `w=-3y^2 v`, recovers the full field by adjoining y. The nontrivial involution changes y to -y, so this extension has degree exactly two. The other quotient fields have the analogous direct argument.
- In Lemma 4, U is a reduced rational function of z of degree four because a and c are nonzero. Since both curve-to-z and elliptic-target-to-U have degree two, the resulting curve-to-elliptic map has degree four. The cubic is nonsingular: its quadratic factor has nonzero constant term and discriminant ac. Thus all three composites have degree eight; no missing base-point or pole restriction remains on smooth projective curves.
- The coefficient shifts `X=U-1`, `Y=V` yield exactly the three stated targets. Changing z to -z preserves U and negates V, giving all three character rows, including the double-negative row.
- The function `Y+hX+h+1` has divisor three times `(P)-(O)` by the triple tangent. The finite point is nonzero and of exact order three.
- Push-pull equals multiplication by eight, which is invertible on order-three points, so each pullback is nonzero. Character projectors over F3 are legitimate because four is invertible modulo three, and distinguish the three nontrivial characters. The rational Weil pairing is trivial since mu_3(Q) is trivial, hence the rational subgroup is isotropic and has dimension at most three. The lower and upper bounds match.

### Isogenies and Theorem 2

- Distinct character rows force every off-diagonal push-pull homomorphism to equal its negative. Hom groups of abelian varieties in characteristic zero have no integer torsion; connected images contained in a finite group scheme vanish. No pairwise nonisogeny hypothesis is needed.
- The diagonal terms are multiplication by eight, giving `Psi Phi=[8]`. A finite kernel and equal dimensions make Phi surjective. Surjectivity yields `Phi Psi=[8]` on J. Canonical-polarization duality of pullback/pushforward gives equal degrees and hence degree `8^3=2^9` for each map.
- Both maps commute with the negation involution and descend on each quadratic twist. For m=3^n, a chosen integer inverse of eight modulo m gives inverse maps both on torsion Galois modules and on every local point quotient modulo m. Naturality of the Kummer sequence identifies local conditions at every place, including 3 and the real place. Consequently the entire Selmer groups identify, not only their sizes or ranks.
- On Sha[m], functoriality and the same composites give inverse maps. Multiplication by eight is an automorphism on any three-primary torsion abelian group, even when infinite, so the union over n is handled correctly. No finiteness hypothesis or compatibility gap is hidden here.

### Theorem 3: rank, points, torsion, conductor

- The supplied checker requests `rank(proof=True,use_database=False)`. The installed Sage implementation defaults to mwrank and returns only when its `certain()` flag certifies the result. Separately, the focused diagnostics obtained mwrank rank zero with `certain=True` and PARI `ellrank=[0,0,0,[]]` for all three curves. Labels 90a1, 90b1 and 30a2, torsion orders 6, 6, 12 and conductors 90, 90, 30 match the article. The `rank_bounds()` call also emits a Simon-descent deprecation warning; it is not a failed rank computation.
- The rank-zero elliptic decomposition implies rank zero for J. Isogeny invariance and multiplicativity of conductor give 243000.
- E1(Q) consists of the six stated torsion points. The conic has no rational infinity and y=0 would force x^2=1/3, so the poles excluded in the fibre argument have no rational preimages. For U=0,6 the quadratics in y^2 have nonsquare discriminants 96,600. For U=1 their rational roots are y=+-2/3. The conic then gives x=+-1/3, w=+-4/3 and hence exactly four t-values, each with two R-values. Both infinities are included; there is no omitted rational fibre.
- The reduction counts have gcd 432=2^4*3^3. At the listed odd primes over Q, reduction on all rational torsion is injective; alternatively prime-to-residue-characteristic injection at more than one listed prime suffices for the bound. The preliminary PDF-only request for more explanation of this point is therefore optional exposition, not a gap.
- The entire rational three-primary group has order 27 because the already proved elementary rank-three subgroup saturates the order bound. There can be no rational point of order nine.
- The F7 checker explicitly exhausts sixteen distinct classes generated by the three displayed generators, verifies exponent four and exactly four classes killed by two, and checks that 3I has order four after reduction. This certifies the full finite Sylow two subgroup (Z/4)^2 and the rational embedding into it.
- The rational identity for g has the correct divisor orientation: at (0,4) the function `g+(t^2+2)R` vanishes to order six; its pole is at infinity_+, and infinity_- does not contribute. The exact function-field checker verifies the whole divisor, not merely the polynomial norm. Thus T=3P is killed by two.
- Poonen-Schaefer's actual Proposition 5.1 kills doubles and rational infinity. Since the curve has a rational infinity, degree-zero divisor classes represent J(F17). The residue of T is represented by -theta modulo squares and scalars. In the irreducible quadratic factor `t^2+5`, Norm(-theta)=5 is a nonsquare in F17; multiplying by a scalar changes the norm by a square. Thus T is nonzero and not a double. Injectivity of fake descent is never used.
- Reconstructing B from its PDF definition (polynomial part of A sqrt(F)) gives exactly the polynomial used by the checker, with norm 19440000. The exact function-field divisor of `B+AR` is `12 infinity_- -12 infinity_+`, with the sign at infinity_+ fixed by leading terms. Hence 3I is rational order four, using its reduction for exact order.
- The nonzero double of that order-four point cannot be T because T is not a double. These classes generate a subgroup Z/4 plus Z/2. The only larger subgroup of (Z/4)^2 containing it is the entire group, in which every element killed by two is a double. This contradicts the property of T. Thus the rational two-primary group is exactly Z/4 plus Z/2, and the complete group has invariant factors [3,6,12] and order 216.

## Primary-source audit

Actual cached primary-source text was inspected; web records were also checked for source identity and listed versions. This is a bounded comparison, not a comprehensive search for later constructions or priority.

| Source | Actual inspected statement and scope |
|---|---|
| [Levin-Yan-Wiljanen, arXiv:1910.12276v1](https://arxiv.org/abs/1910.12276) | Theorem 9 (printed pp. 12-14) gives (r,g)=(1,1),(2,2),(3,4),(4,4),(5,14). Printed p. 13 explicitly asks about hyperelliptic (r,g)=(3,3). The article accurately answers that existence statement; this alone establishes no priority. |
| [Howe-Leprevost-Poonen, Proposition 14](https://arxiv.org/abs/math/9809210) | Printed pp. 21-24: characteristic not two, rational marked two-torsion and compatible discriminants define the gluing group; vanishing twisting factor gives the hyperelliptic conic double cover. The proof explicitly derives the three elliptic quotient Jacobians and their character decomposition. The article correctly credits this mechanism and does not rely on an unverified application to unspecified gluing data. HLP's Table 2 rank-three three-torsion examples are in non-hyperelliptic families, so that table is not an immediate replacement for the exact hyperelliptic claim here. |
| [Mueller-Reitsma, arXiv:2211.03372v4](https://arxiv.org/abs/2211.03372) | Theorem 1.1 and Remark 1.2 distinguish exact full torsion from subgroup occurrence and geometric simplicity. The split example [3,6,12] does not realize the [3,3,3] exception; the manuscript's qualification is accurate. The arXiv page lists v4 as its latest version. |
| [Poonen-Schaefer, author's version](https://math.mit.edu/~poonen/papers/descent.pdf) | Section 5, printed pp. 7-9, Proposition 5.1 including proof and equation (8). Over characteristic different from p, the x-T map on Pic kills the (1-zeta) image and rational infinities; for p=2 its degree-zero map factors through J/2J when Pic^0=J. The rational infinity supplies that identification in this application. These are precisely the needed hypotheses. |

Cached source digests match those in the existing verification record: LYW `7b78e3c4c7ae4d558b9d5e24338828fd50520537268576a6d50001f8457b113c`; HLP `6dcc1b8548ab14e1af76d4b88887d979dc4f20329aa8f93f1a60bce38fc66584`; Mueller-Reitsma `de9a8e22c7a839caa7229a557b328cc0f157b2749d494089d5594cfd26cecc7b`; Poonen-Schaefer `0b6ac56490e0ea313dbc436d738bfa343461345920b7466413b06d16e34c4454`.

## Executed commands and outcomes

All commands ran in Ubuntu-24.04 WSL using the canonical Git directory `/home/royvanrijn/src/jacobian-research/.git`. Existing unrelated worktree changes were not altered.

- `sage -python results/genus-three-rational-three-torsion/verify_construction.py`: exit 0; construction, degree-eight maps, exact order-three points and sign characters, including the repeated-root negative control.
- `sage -python results/genus-three-rational-three-torsion/verify_arithmetic.py`: exit 0; rank zero, fibres, exact divisors, finite Sylow certificate, obstruction at 17, full rational group and conductor. Its additional tangent calculation is outside this review's manuscript scope; its successful output is not evidence for a new rational deformation.
- `sage -python .scratch/genus-three-construction/paper_review_20261202/review_audit.py`: exit 0; focused mwrank/PARI bounds, labels, conductors and independent reconstruction of the displayed Pell polynomial. Output retained in `review_audit.log`. This uses the same installed software ecosystem, not a new verification implementation.
- Clean build from copied current `main.tex` with the declared epoch and latexmk command: byte-identical six-page PDF with the SHA-256 above. The LaTeX log has no Warning/Overfull/Underfull/undefined matches. The final grep command returned 1 because it found no such messages; the build itself succeeded.
- Fresh extraction of the source ZIP into the review's `bundle/` directory, declared latexmk build, then `sha256sum -c SHA256SUMS.txt`: all seven members, including the reproduced PDF, passed. The archive intentionally retains its bundled preparation metadata; current submission metadata lives beside it.
- Current paper-directory `sha256sum -c SHA256SUMS.txt`: all seven current files passed.
- All six rendered pages were visually inspected before supporting-source reading. No clipping, overlap or missing glyphs; minor page-3 line-break defect noted above.

No navigation/status file was changed, so navigation generation was not applicable to this read-only audit. No external service was written to, and no person was contacted or credited with a review.
