# Hecke Algebras and Arithmetic at 2

[Book](hecke-algebras-and-arithmetic-at-2.pdf) · [General introduction](introduction.pdf) · [Epilogue](volume-v/epilogue.tex) · [Single-file TeX](sources/hecke-algebras-and-arithmetic-at-2.tex) · [Separate articles](sources.zip) · [Computational index](computations-index.pdf) · [Scripts and data](computations.zip)

Two elliptic curves of conductor 431 have point counts of the same parity at every good odd prime. What arithmetic can their shared data recover? These five volumes follow the curves from the integral structure of a Hecke algebra to Selmer groups, rational points and the Tate–Shafarevich group.

The book reconstructs Hecke algebras from sign actions and local Galois equations. It exhibits three lattices carrying the same order with multiplicities 2, 8 and 18. At the other end of the argument, a tower of multiquadratic fields has two-primary Tate–Shafarevich exponent equal to the field degree even though the two-Selmer groups of all rational character twists vanish.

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

In [I.3, Appendix H](volume-i/03-products/bianchi-full.tex) the good traces give a global representation. The marked map depends on three further local conditions at the ramified prime, above 431 and above two.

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

[Volume I](volume-i/) contains three separately compilable papers. The prefix I.2 in a reference means the second paper of Volume I. A prefix II, III, IV or V identifies a volume. The twelve supplementary proofs retain their original numbers P1–P6 and P9–P14. The [deformation comparison](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md) contains the [proofs of P7 and P8](../../research/arithmetic/hecke-comparison/proofs.tex) on the ordinary unit in odd characteristic and on two chains at Hilbert prime level.

Three distinctions matter when reading the first paper.

- The type-three calculation and multiplicity two at prime level use the [socle and sign formula](volume-i/01-method/prime-level.tex). [Theorem C](volume-i/02-level-raising/old-and-new.tex) gives persistence at raised levels.
- The [integral order at norm 40289](volume-i/01-method/comparison.tex) gives defect four at the six original points. [Changing Hilbert level](volume-i/02-level-raising/ramification.tex) preserves it.
- The [length-twelve proof](volume-i/01-method/balanced-signs.tex) tests both primitives directly, including row 557. The [half-ideal criterion](volume-i/02-level-raising/P1.tex) has different dyadic hypotheses.

1. [Reconstruction from Sign Actions and Local Galois Equations](volume-i/01-method/reconstruction.pdf) · [Sources](volume-i/01-method/) · 107 pages
2. [Integral Level Raising and Multiplicity](volume-i/02-level-raising/level-raising.pdf) · [Sources](volume-i/02-level-raising/) · 107 pages
3. [What Determines a Hecke Product?](volume-i/03-products/products.pdf) · [Sources](volume-i/03-products/) · 157 pages

The method in the first paper is **Sign–Equation Reconstruction**. Local Galois equations bound the products, and the sign action supplies the independent lower bound. Read I.1 §§1, 4–5 for the example at 431. I.3 Appendices D–H follow the comparison over two imaginary quadratic fields. The final kernel calculation assumes the existence of a marked representation.

[Volume II](volume-ii/) uses only the first two papers of Volume I. Chapter 1 contains the [local calculation and squarefree quotient lemma](volume-ii/connected.tex). Chapters 2–3 compare the Manin index, the optimal quotient and its embedded dual. Chapters 4–6 treat integral transfer, component groups, polarisations and isogeny minima. At level 431 · 41 · 61 the embedded dual, Shimura Jacobian and optimal quotient have multiplicities 2, 8 and 18.

[Volume III](volume-iii/) uses Volumes I and II. The [graph construction](volume-iii/graphs.tex) and [inverse Selmer argument](volume-iii/inverse-selmer.tex) are here. The rank transfer uses the December finiteness preprint and the split ordinary converse. At 5603 the limiting correlation is −6/7 in absolute discriminant order. Chapter 10 compares the rational Kummer lines. For the distinction between individual twists and limiting laws, see the [proposed one-place argument](../../research/arithmetic/HECKE_BSD.md#what-volume-iii-needs-without-general-finiteness).

[Volume IV](volume-iv/) starts with the four-cycle at 431. Chapters 1–6 develop the higher pairings, including the [calculation with two relaxed primes](volume-iv/relaxed.tex). Chapters 7–11 compare different families. In [Section 7.4.1](volume-iv/growing.tex), survival at one further twist makes the sum of 28 fifth bits readable. The [general support classification](../../research/arithmetic/HECKE_PAIRING_FIELDS.md) stays in the notes. The individual prime law and the one-prime saving in Chapters 8–9 require a short character sum hypothesis. Chapters 12–14 pass from the largest surviving subspaces to their critical counts and the fluctuations of exact groups. P14 supplies the fixed-prime-count argument. The [calculation at the original origin](../../research/arithmetic/HECKE_SELMER_ORIGIN.md#what-remains-at-the-original-origin) separates the remaining analytic estimates from the changes of coordinates. For the distinction between prescribing a finite row and detecting a bias, start with [choosing a mark](volume-iv/fixed-marks.tex), then read [the joint law](volume-iv/two-marks.tex) and [the disjoint samples](../../research/arithmetic/HECKE_FIXED_MARKS.md).

[Volume V](volume-v/) starts the change of field with the [signed restriction and trace formula](volume-v/multiquadratic.tex). For the two closing theorems read IV §§2–3, then V §§11–12. The [prescribed tower](volume-v/characters.tex) determines every cyclic factor above the degree and carries one fixed curve for each Brauer multiplier. The [second tower](volume-v/paths.tex) attains the degree with all rational two-Selmer groups zero. Both statements include non-coordinate subfields.

The chapter guides link the supporting notes, including the slice tables in I.3 and the alternative dyadic converse in III. The [weighted comparison for squared Hecke eigenvalues](../../research/arithmetic/HECKE_WEIGHTED_BANK_COMPARISON.md) belongs to the separate fixed-shift problem.

## Editions

| Edition | Contents |
|---|---|
| [Zenodo book](published/) · [DOI 10.5281/zenodo.25601687](https://doi.org/10.5281/zenodo.25601687) | [816 pages](published/hecke-algebras-and-arithmetic-at-2.pdf) with the [deposited computation archive](published/computations.zip). |
| [Hexagon v1](published/hexagon-v1/) · [Published PDF](published/hexagon-v1/paper.pdf) | 817 pages. Adds the [GRH-conditional census for the open cotangent case](volume-i/03-products/cotangent.tex) and the [four-Selmer near-companion corollary](volume-iii/retention.tex) under the full two-torsion image hypothesis. |

Cite the Zenodo DOI for the 816-page book and [Hexagon v1](https://hexagonmath.org/2612.07214v1) for the 817-page edition. The single-file TeX below matches the Hexagon entry point. For page citations, use the PDF of the edition you read.

[Build and computation guide](TECHNICAL.md#build-and-update) · [Related paper on Watkins’s conjecture](../watkins/)
