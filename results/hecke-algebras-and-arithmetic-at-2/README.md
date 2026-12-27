# Hecke Algebras and Arithmetic at 2

*An investigation into integral structure, arithmetic reconstruction and its limits*

Five volumes by Roy van Rijn · [Zenodo, 24 December 2026](https://zenodo.org/records/25601687) · [Hexagon v1, 25 December 2026](https://hexagonmath.org/2612.07214v1)

| Edition | Contents |
|---|---|
| [Zenodo book](published/) · [DOI 10.5281/zenodo.25601687](https://doi.org/10.5281/zenodo.25601687) | [816 pages](published/hecke-algebras-and-arithmetic-at-2.pdf) with the [deposited computation archive](published/computations.zip). |
| [Hexagon v1](published/hexagon-v1/) · [Published PDF](published/hexagon-v1/paper.pdf) | 817 pages. Adds the [GRH-conditional census for the open cotangent case](volume-i/03-products/cotangent.tex) and the [four-Selmer near-companion corollary](volume-iii/retention.tex) under the full two-torsion image hypothesis. |

Cite the Zenodo DOI for the 816-page book and [Hexagon v1](https://hexagonmath.org/2612.07214v1) for the 817-page edition. The single-file TeX below matches the Hexagon entry point. For page citations, use the PDF of the edition you read.

[Read the current revision](hecke-algebras-and-arithmetic-at-2.pdf) · [General introduction](introduction.pdf) · [Epilogue](volume-v/epilogue.tex) · [Single-file TeX](sources/hecke-algebras-and-arithmetic-at-2.tex) · [Separate articles](sources.zip) · [Computational index](computations-index.pdf) · [Scripts and data](computations.zip) · [Checksum](computations.zip.sha256)

## Reading order

The [general introduction](introduction.pdf) gives the main results, their hypotheses and several shorter routes. The five volumes close with the epilogue [Returning to 431](volume-v/epilogue.tex). The [computational index](computations-index.pdf) comes last. In the collected PDF, click a cross-volume reference number to reach its proof or statement. The separate papers print the same numbers and compile independently.

| Volume | Pages | Main question |
|---|---:|---|
| [I. Reconstruction and Structure](volume-i/volume-i.pdf) | 372 | How do sign actions and local Galois equations determine a Hecke algebra? |
| [II. Integral Geometry and Modular Quotients](volume-ii/volume-ii.pdf) | 50 | How does one rational packet give three different multiplicities? |
| [III. Selmer Groups, Congruences and Rational Points](volume-iii/volume-iii.pdf) | 124 | Which congruences and rational lines can Selmer statistics recover? |
| [IV. Randomness and Extremes in Arithmetic Families](volume-iv/volume-iv.pdf) | 166 | How large a subspace of twists can survive a higher Selmer test? |
| [V. Tate–Shafarevich Groups and the Limits of Reconstruction](volume-v/volume-v.pdf) | 85 | How much arithmetic can remain hidden from every rational character? |

## Following the curve of conductor 431

Start with the two curves in [I.1](volume-i/01-method/introduction.tex). Their point counts have the same parity at the good odd primes. Tracking the three nonzero points of order two gives a short way into each volume.

| Question | Route |
|---|---|
| Which point reduces to the identity on each curve? | I.1 §§1, 4–5 and [II §1](volume-ii/connected.tex) |
| What happens when we add the images of the two points labelled 3? | [II §2 and P4.b](volume-ii/P4.tex) give the missing differential. Follow the same block through §§3–6 to compare multiplicities 2, 8 and 18. |
| Can a point on one factor give a class of order 32 on the other? | Take 431 · 31 in [III §§4, 10–11](volume-iii/reciprocal.tex). At 431 · 13, [§12](volume-iii/logarithms.tex) asks how the logarithms behave once the rational lines are fixed. |
| Where does the first difference between two twisting primes appear? | Compare [IV §4](volume-iv/prime-pairings.tex) with [§11](volume-iv/origin.tex), then follow the plane through [§§12–14](volume-iv/extremes.tex). |
| Can seven quartic subfields tell us whether an element of order eight appears? | Follow the [twist by 19417](volume-iv/prime-pairings.tex) through V §§5–7 and [§10](volume-v/subfields.tex). [§11](volume-v/brauer.tex) doubles the torsor. [§12](volume-v/paths.tex) returns to the untwisted second curve. |

## Release scope

Exploratory work for the first edition is closed. The computation archive and the baseline for comparing the text with the research use revision `fde328286`. The scope baseline is `0c0eab6bf`. The freeze on I and II was lifted for review, corrections and simplification. All five volumes are open on those terms. In [I.3, Appendix H](volume-i/03-products/bianchi-full.tex) the good traces give a global representation. The marked map still requires the three local checks at the ramified prime, above 431 and above two.

| Result | Location and scope |
|---|---|
| Cubic cotangent space | [I.1 §3](volume-i/01-method/local-equations.tex) proves the upper bound. [I.3 §5](volume-i/03-products/cotangent.tex) isolates the sign in cyclic class rank one and gives the proved cases and the remaining tests. The general equality is open. The count agrees on all 153 decoded tables by level, using multisets at 28279. |
| Quotients and precision | The [free-extension theorem](volume-i/01-method/local-equations.tex) preserves type and multiplies geometric lengths. [I.3 §5](volume-i/03-products/limits.tex) distinguishes the rational maximum. [I.3 §7](volume-i/03-products/witt.tex) gives the precision for reading a product from regular determinants. |
| Four-torsion from two-Selmer ranks | [III §6](volume-iii/retention.tex) characterises near-companionship over any number field when one two-torsion image is \(S_3\). It also proves the retention of classes needed in V. |
| Graphs on marked groups | [IV §3](volume-iv/marked-graphs.tex) gives the ambient group test, the minimum and the relative frequencies with the vertices fixed. |
| Individual prime spins | [IV §8](volume-iv/spin.tex) gives the unconditional conductor range for a fixed divisor. The short-sum hypothesis remains in the half-density theorem. |
| Higher lifting | [IV §15](volume-iv/histories.tex) treats every fixed height. The joint history needs a subspace restriction. The maximum and fluctuation laws use the whole cube. |
| Simultaneous rational images | [V §4](volume-v/kummer.tex) gives the parity and exterior-square test for zero spaces and lines with distinct labels. |
| Two Kummer surfaces | [V §4](volume-v/surfaces.tex) gives the Brauer obstruction, the four outcomes on positive classes of even valuation at 431 and the prime and squarefree counts. Positive realisations in both parts of §4 use the cited low-corank converse preprint. |

For the embedding-dimension question, [I.1 §2.5](volume-i/01-method/fricke.tex) gives unbounded growth at squarefree levels. At negative prime discriminant with complete splitting at two, [I.1 §5.1](volume-i/01-method/prime-level.tex) reduces boundedness to bounding the cubic \(2\)-class rank. The [cotangent proofs](volume-i/03-products/cotangent.tex) use the [cubic Selmer bound and twist grading](volume-i/01-method/local-equations.tex). The [Witt calculation](volume-i/03-products/witt.tex) uses the square above 67. The full spectral packet comparisons at 431 stay in the [Witt notes](../../research/arithmetic/HECKE_WITT.md).

Volume V keeps the paired surfaces and the distribution theorem together. The test for Brauer obstructions on the locally soluble surfaces for [all signed parameters](../../research/arithmetic/HECKE_KUMMER_SIGNS.md) and the [octic refinements](../../research/arithmetic/HECKE_KUMMER_OCTICS.md) remain in the research notes.

**Correction to Volume IV §8.** In the proof of the central ratios,
the class sum equals \(C_r\). The two embedding packets already
cancel the factor \(1/2\) in the definition of the coefficient.
The extra division by two in the text cancels in every ratio.
See the [packet count and absolute calibration](../../research/arithmetic/HECKE_PRIME_SPIN.md#absolute-central-values-and-full-group-orders).
The deposited editions are unchanged.

## Where the proofs live

[Volume I](volume-i/) contains three separately compilable papers. The prefix I.2 in a reference means the second paper of Volume I. A prefix II, III, IV or V identifies a volume. The twelve supplementary proofs retain their original numbers P1–P6 and P9–P14. The [deformation comparison](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md) contains the [proofs of P7 and P8](../../research/arithmetic/hecke-comparison/proofs.tex) on the ordinary unit in odd characteristic and on two chains at Hilbert prime level. Each result has one proof location in the series. The build checks citations and follows every registered proof route through the research graph, including intermediate results in the notes. Imported theorems can be cited independently in several texts.

Three distinctions matter when reading the first paper.

- The type-three calculation and multiplicity two at prime level use the [socle and sign formula](volume-i/01-method/prime-level.tex). [Theorem C](volume-i/02-level-raising/old-and-new.tex) gives persistence at raised levels.
- The [integral order at norm 40289](volume-i/01-method/comparison.tex) gives defect four at the six original points. [Changing Hilbert level](volume-i/02-level-raising/ramification.tex) preserves it.
- The [length-twelve proof](volume-i/01-method/balanced-signs.tex) tests both primitives directly, including row 557. The [half-ideal criterion](volume-i/02-level-raising/P1.tex) has different dyadic hypotheses.

1. [Reconstruction from Sign Actions and Local Galois Equations](volume-i/01-method/reconstruction.pdf) · [Sources](volume-i/01-method/) · 107 pages
2. [Integral Level Raising and Multiplicity](volume-i/02-level-raising/level-raising.pdf) · [Sources](volume-i/02-level-raising/) · 107 pages
3. [What Determines a Hecke Product?](volume-i/03-products/products.pdf) · [Sources](volume-i/03-products/) · 157 pages

The method in the first paper is **Sign–Equation Reconstruction**. Local Galois equations bound the products, and the sign action supplies the independent lower bound. Read I.1 §§1, 4–5 for the example at 431. I.3 Appendices D–H follow the comparison over two imaginary quadratic fields. The final kernel calculation assumes the existence of a marked representation.

[Volume II](volume-ii/) uses only the first two papers of Volume I. Chapter 1 contains the [local calculation and squarefree quotient lemma](volume-ii/connected.tex). Chapters 2–3 compare the Manin index, the optimal quotient and its embedded dual. Chapters 4–6 treat integral transfer, component groups, polarisations and isogeny minima. At level 431 · 41 · 61 the embedded dual, Shimura Jacobian and optimal quotient have multiplicities 2, 8 and 18.

[Volume III](volume-iii/) uses Volumes I and II. The [graph construction](volume-iii/graphs.tex) and [inverse Selmer argument](volume-iii/inverse-selmer.tex) are here. The rank transfer uses the December finiteness preprint and the split ordinary converse. At 5603 the limiting correlation is −6/7 in absolute discriminant order. Chapter 10 compares the rational Kummer lines. For the distinction between individual twists and limiting laws, see the [one-place alternative under review](../../research/arithmetic/HECKE_BSD.md#what-volume-iii-needs-without-general-finiteness).

[Volume IV](volume-iv/) starts with the four-cycle at 431. Chapters 1–6 develop the higher pairings, including the [calculation with two relaxed primes](volume-iv/relaxed.tex). Chapters 7–11 compare different families. In [Section 7.4.1](volume-iv/growing.tex), survival at one further twist makes the sum of 28 fifth bits readable. The [general support classification](../../research/arithmetic/HECKE_PAIRING_FIELDS.md) stays in the notes. The individual prime law and the one-prime saving in Chapters 8–9 require a short character sum hypothesis. Chapters 12–14 pass from the largest surviving subspaces to their critical counts and the fluctuations of exact groups. P14 supplies the fixed-prime-count argument. The [original-origin calculation under review](../../research/arithmetic/HECKE_SELMER_ORIGIN.md#what-remains-at-the-original-origin) separates the remaining analytic estimates from the changes of coordinates. For the distinction between prescribing a finite row and detecting a bias, start with [choosing a mark](volume-iv/fixed-marks.tex), then read [the joint law](volume-iv/two-marks.tex) and [the disjoint samples](../../research/arithmetic/HECKE_FIXED_MARKS.md).

[Volume V](volume-v/) starts the change of field with the [signed restriction and trace formula](volume-v/multiquadratic.tex). For the two closing theorems read IV §§2–3, then V §§11–12. The [prescribed tower](volume-v/characters.tex) determines every cyclic factor above the degree and carries one fixed curve for each Brauer multiplier. The [second tower](volume-v/paths.tex) attains the degree with all rational two-Selmer groups zero. Both statements include non-coordinate subfields.

The chapter guides link the supporting notes, including the slice tables in I.3 and the alternative dyadic converse in III. The [weighted comparison for squared Hecke eigenvalues](../../research/arithmetic/HECKE_WEIGHTED_BANK_COMPARISON.md) belongs to the separate fixed-shift problem.

The [arithmetic notes](../../research/arithmetic/) and [dependency graph](../../research/MATH_STATUS.json) record hypotheses, proof dependencies and checks. Update the relevant note and proof before moving the [research snapshot](metadata.json).

## Build and update

Use Python 3.12 with pypdf (available in the repository virtual environment) and pdfLaTeX with the AMS packages, T1 fonts, Raleway (the TeX Live package `raleway`, including its Light and Regular Type 1 fonts and `Raleway.map`), mathpazo, fix-cm, microtype, geometry, TikZ, booktabs, needspace, etoolbox and hyperref. Run these commands in the series directory.

~~~sh
python3 build.py --changes
python3 build.py --order
python3 build.py --refresh-refs
python3 bundle.py
python3 bundle.py --check
sha256sum -c computations.zip.sha256
~~~

For a single upload, use [the full monograph](sources/hecke-algebras-and-arithmetic-at-2.tex). Run `python3 build.py --monograph` to regenerate it from the chapters. Compile it alone with pdfLaTeX three times for settled references. The full build also refreshes this export. The archive `sources.zip` retains the separate articles.

The first command reports changes to the notes and computation inputs, including untracked files. The order check requires registered manuscript claims for every chapter and reports an offending path if a proof draws on a later paper or volume. It checks the recorded dependencies. Unrecorded mathematical steps still require review. Review them before changing the snapshot. A normal build checks the stored cross-references. The refresh command updates them and builds the volumes, collection and source archive. The collection includes the twelve supplements and all five Bianchi appendices. The build checks internal destinations and rejects links to a separate PDF. To build one unit use the article option with I.1, I.2, I.3, II, III, IV or V. Each exported TeX file compiles independently with three pdfLaTeX passes.

See the [computation guide](computations.md) and [commands](replay-commands.txt) for prerequisites and scope. The computation archive takes its programs and data from the pinned revision.

## Review

The review copy dated 24 December 2026 has 817 pages. Its SHA-256 is
~~~text
c3b28647fa3004590815868037570ef9b0a1b5fb48677398158576bae3c38f91
~~~
The single-file source compiled in isolation without shell escape. Its text matched the bound edition page by page after normalising whitespace and discretionary hyphens. All 126 bookmarks matched. The output contains 2,892 internal links with valid destinations, including 707 cross-paper references. The review so far is internal and used the notes and source files. A separate PDF-only blind reading has not been performed. Independent proof replay, formal verification and external review remain outstanding.

Volume I has internal findings for the numbered checks in all three papers. The [free-extension review in I.1](volume-i/01-method/README.md#internal-review-of-the-section-3-proofs) and the [condensed cotangent proofs in I.3](volume-i/03-products/README.md#internal-review-of-the-cotangent-proofs) record the scope of the additional checks. Further checks in [I.1](volume-i/01-method/README.md#further-checks) and [I.3](volume-i/03-products/README.md#further-checks) remain separate. They include the scope of integral comparison, the distribution arguments, the provenance of the stored tables and the Bianchi appendices. The next reading should use the three standalone PDFs without access to the sources.

The build checks labels and PDF destinations. The seven manuscript units, general introduction and index have been compiled separately and compared with the collection. The replay archive includes finite checks and supporting data. A successful replay of a computation establishes neither the general theorem nor an independent proof review.

The Volume I replay included the generator count on 153 stored tables, the total sign on 416 classes in 23 fields and the row criterion on the 140 prime-level tables. PARI/GP certified the 18 cubic field examples in the cotangent tests. The linear count assumes a point modulo four. The Witt checks included 36 projected reconstructions and the mixed product above 67. These are internal checks on the specified inputs.

For the first review of I and II, 67 commands completed successfully from the [computation archive](computations.zip) at the pinned source revision `881b7de93`. The [command list](replay-commands.txt) lines were 1–5, 7, 9–16, 23–28, 43–49, 51–55, 57–73, 81–86, 88–93, 104–108 and 115. The archive and member checksums matched. The second pass repeated lines 4, 23–24, 26–28 and 82, including the resolutions, the mixed cuts and the two Manin index examples. These are internal reruns of the supplied programs. The findings beside the proof checklists give the scope of the individual checks.

The expanded archive adds commands 116–119 for the proper-subfield, Brauer, paired-prime and exponent distribution examples. These and command 98 for the visibility example were rerun from the extracted archive. The review findings in III–V distinguish finite checks from the general arguments.

Commands 120–126 check the new Bianchi, multiplicity, overlapping support, graph, origin, threshold and exact count examples. Each was run on its research source and compared with the archived program. These finite checks leave the general proof reviews open.

Commands 128–129 check the two marked tables and recover the coefficients \(120,0,168\) at \(19417,2393,19417\cdot2393\). Commands 130–132 cover the fixed-prime example. The first uses stored coefficients, the second regenerates the 30 singletons and a control product, and the last regenerates all 185 products. The full internal rerun from the archive reproduced the table. Interpreting the coefficients as second pairing bits uses (BSD0).

Command 133 computes exact finite distances for the sparse basis model through width ten and enclosures for the Hellinger affinity through width 64. The polar matrix in this check is uniform. Transferring the result to primes is a separate limiting argument.

Command 134 regenerates the Bianchi trace ranks and integral operator spans for I.3, Appendix H. It uses no table of Hecke values.

The numbers preserve the order of the 31 `next_steps` entries at `6b2f1ee3d`. The original six checklists contain 34 checks for those entries. Items 20 and 21 stay with the general pairing arguments in IV. Volume V has its own additional review tasks. Three items have two parts. Item 01 separates the local calculation from geometric detection, 19 separates the reflection quotient from the random-word law, and 31 separates central restriction from its application at 17831.

| Source | Review items |
|---|---|
| [I.1 · Reconstruction](volume-i/01-method/README.md#review) | 14, 19a, 30 |
| [I.2 · Level raising](volume-i/02-level-raising/README.md#review) | 01a, 02, 03, 04, 07, 08, 09, 11, 12, 13, 18, 22, 27, 28, 31a |
| [I.3 · Products](volume-i/03-products/README.md#review) | 01b, 10, 19b, 29, 31b |
| [II · Integral geometry](volume-ii/README.md#review) | 05, 17, 23 |
| [III · Selmer groups](volume-iii/README.md#review) | 06, 15, 16, 24, 25, 26 |
| [IV · Randomness and extremes](volume-iv/README.md#review) | 20, 21 |
| [V · Limits of reconstruction](volume-v/README.md#review) |  |

All 34 inherited checks have an internal finding beside the relevant step. The additional review tasks in the volume guides are tracked separately. Each linked checklist gives the proof location, the specific argument to check and the limits of any finite tests. An unchecked box means that proof review is outstanding. Some mathematical questions have since been answered under stated hypotheses, including geometric detection (01b) and the rank-one result at 5603 (06). The [research graph](../../research/MATH_STATUS.json) records mathematical status separately.

Blind reading, external review, independent replay and formal verification remain outstanding. The Zenodo deposit records the book as it stood before the two additions listed above.

Commands 135–140 were run internally from the extracted archive and their output compared with the research copies. They cover the local label and matrix calculations, graph completions and marked isometries, the carries and small lifting fibres, the spin sieve identities, the quartic invariants and the local and residue calculations. See the chapter reviews for the limits of these checks.
