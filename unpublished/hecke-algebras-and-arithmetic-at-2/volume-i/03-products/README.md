# Hecke Algebras and Arithmetic at 2. Volume I. Paper 3. What Determines a Hecke Product?

[Paper 3](products.pdf) · [TeX](main.tex) · [Volume I](../README.md) · [Series](../../README.md) · [Metadata](metadata.json)

Class groups and local readings control some products. At 431 one excess integral relation obstructs the minimal marked comparison over the imaginary quadratic fields of discriminants −7 and −31.

## Reading guide

Section 2 reconstructs dihedral products and compares the two characters at 354871. Sections 3 and 4 treat units and governing fields. [Section 5](cotangent.tex) distinguishes the scalar tangent of the odd trace algebra from its survival after adjoining the ordinary mark. The [research note](../../../../research/arithmetic/HECKE_COTANGENT_DIRECTIONS.md) includes the field certificates and the row comparison. The distribution results follow. Appendices A–C contain the field certificate, the derived action at 17831 and the calculation at 231519. Section 7 treats filtered powers of individual operators and [regular determinants](witt.tex). The [Witt notes](../../../../research/arithmetic/HECKE_WITT.md) also compare packets across different orders. Appendix D locates an integral obstruction over the field of discriminant −7. Appendix E counts relations in both fields and explains the four dimensions lost on binary cohomology at discriminant −31. Appendix F compares the two ordinary units over the rational trace algebra. The kernel calculations in Appendices F and G assume the marks. [Appendix H](bianchi-full.tex) constructs the underlying representation and reduces that assumption to three local tests.

Paper 3 uses the real cubic examples and local equations of paper 1 and the transvection theorem and cohomology of paper 2. P9 treats minimal dihedral comparison. Appendix B applies the derived action to 17831. See the [guide to the proofs](../../README.md#where-the-proofs-live).

Topic sources include [deformation comparison](../../../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md) · [mixed product](../../../../research/arithmetic/HECKE_MIXED_PRODUCT.md) · [dyadic class](../../../../research/arithmetic/HECKE_DYADIC_CLASS.md) · [marked powers](../../../../research/arithmetic/HECKE_FILTERED_SQUARES.md) · [real actions](../../../../research/arithmetic/HECKE_REAL_BAR.md) · [split comparison](../../../../research/arithmetic/HECKE_BIANCHI_COMPARISON.md) · [two-field comparison](../../../../research/arithmetic/HECKE_BIANCHI_31.md) · [ordinary marks](../../../../research/arithmetic/HECKE_BIANCHI_MARKS.md).

The [slice calculations](../../../../research/arithmetic/HECKE_SLICE_PROFILES.md) supply the tables at 4481 and 11321 and the larger database of tight ideals. See the [class groups and slices](../../../../research/arithmetic/HECKE_GENUS_AND_SLICES.md) and the reconstructions with [one](../../../../research/arithmetic/HECKE_ONE_CYCLIC_FACTOR.md) and [two cyclic factors](../../../../research/arithmetic/HECKE_TWO_CYCLIC_FACTORS.md). The full database classification and the auxiliary grading tests remain in the supporting notes.

The rank certificate in [Section 3](units.tex) detects class characters. For a cubic field of prime discriminant \(-p\) split completely at two, write \(h\) for its \(2\)-class rank, \(C\) for the good odd trace algebra and \(A\) for the full block. The [weight-one parity argument](../../../../research/arithmetic/HECKE_COTANGENT_DIRECTIONS.md#the-scalar-direction-at-arbitrary-cubic-class-rank) gives a scalar tangent on \(C\) and \(e(C)\ge h+1\). Whether that tangent extends to \(A\) is a separate question.

For a nontrivial cyclic 2-class group, start with the table in [§5.7](cotangent.tex). The [sign test](../../../../research/arithmetic/HECKE_COTANGENT_DIRECTIONS.md#the-only-possible-loss-for-a-cyclic-cubic-class-group) gives \(e(C)=3\) and makes \(e(A)=4\) equivalent to survival of \(1+U_p\). Section 5.8 follows the table in order, first treating class number twice an odd number, then transverse columns and the two aligned cases. The last aligned test counts maps to \(\mathbb Z/4\). Section 5.9 gives a separate sufficient condition for sharp slice rank. Paper 1 supplies the upper bound and uses none of the case distinctions in Paper 3.

## Computations

The [download](../../computations.zip) includes the data, a script index and replay commands. Selected checks for this paper follow.

- [check_order17_orbits.py](../../../../research/arithmetic/hecke-slice-profiles/replay/check_order17_orbits.py)
- [check_marked_tower.py](../../../../research/arithmetic/hecke-slice-profiles/replay/check_marked_tower.py)
- [check_17831_symbols.py](../../../../research/arithmetic/hecke-slice-profiles/replay/check_17831_symbols.py)
- [check_filtered_squares.py](../../../../research/arithmetic/hecke-slice-profiles/replay/check_filtered_squares.py)
- [check_real_bar.py](../../../../research/arithmetic/hecke-slice-profiles/replay/check_real_bar.py)
- [check_bianchi_31.py](../../../../research/arithmetic/hecke-slice-profiles/replay/check_bianchi_31.py)
- [check_bianchi_431_galois.py](../../../../research/arithmetic/hecke-slice-profiles/replay/check_bianchi_431_galois.py)
- [check_bianchi_431.py](../../../../research/arithmetic/hecke-slice-profiles/replay/check_bianchi_431.py)
- [check_bianchi_coefficients.py](../../../../research/arithmetic/hecke-slice-profiles/replay/check_bianchi_coefficients.py)
- [check_bianchi_marks.py](../../../../research/arithmetic/hecke-slice-profiles/replay/check_bianchi_marks.py)
- [check_bianchi_full.py](../../../../research/arithmetic/hecke-slice-profiles/replay/check_bianchi_full.py)
- [check_bianchi_points.py](../../../../research/arithmetic/hecke-slice-profiles/replay/check_bianchi_points.py)

[Appendix G](bianchi-points.tex) uses the [marked points argument](../../../../research/arithmetic/HECKE_BIANCHI_POINTS.md) to select the cyclic alternative of Appendix F at discriminant \(-7\) and to distinguish reduction of the ring map from testing it on valuation rings at \(-31\). The conclusions for the comparison map require a global marked representation over the full image.

## Review

The [filtered powers](filtered-powers.tex) at 3407 and 83591 use the multiplication tables in I.2, P1. The [dihedral proof](dihedral.tex) distinguishes the sign isomorphism of the two layers from the independence of their generators. The [Bianchi calculation](bianchi-points.tex) leaves existence of the global marked representation open.

[Release scope](../../README.md#release-scope) · Internal mathematical review in progress.

Working draft supported by the Hecke research notes and dependency graph. Independent proof replay, blind reading, formal verification and external review remain outstanding. See the [series review index](../../README.md#review).

### Findings on this edition

The squarefree embedding-dimension formula is conjectural. The [arithmetic comparison](../../../../research/arithmetic/hecke-slice-profiles/check_arithmetic_fingerprints.py) gives 80, 66 and 7 tables of dimensions 3, 4 and 5 in the cotangent space. At negative prime discriminant the trace result applies at every cubic class rank. In the nontrivial cyclic case only the sign can be lost. The aligned count of eight maps modulo four tests this loss without excluding it. The row criterion suffices for sharpness over the binary field. The finite comparison uses level multisets, including at 28279.

The [cotangent replay](../../computations.md) tested 416 combinations in 23 fields, counted the linear possibilities once a lift exists, and selected 131 of 140 prime records. The field checks include vanishing Frobenius columns at 418751 and the aligned case at 314927. The two quartic arguments share the cubic identity. Only the quotient by inertia gives an everywhere unramified character directly. The aligned lattice argument instead uses division on the positive sign.

The [slice survey](limits.tex) uses Theorems I.1.3.1 and I.1.3.2. In the 13 composite records the deficit is the minimum \(2(q-1)\). In the separate named tables at 7223, 13823 and 14351 the even parts all have deficit two. The [table replay](../../../../research/arithmetic/hecke-slice-profiles/replay/check_index_two_tables.py) gives binary witnesses attaining their geometric bounds. No identification of an even part with a lower-level Hecke algebra is required.

For the free-extension formula, the binary example gives maxima 4 and 9 against geometric values 5 and 10. For the Witt test the level-67 calculation uses the regular action, with one copy per generic line. The mixed product is invisible modulo eight. Its cubic correction can be read modulo sixteen.

At 354871 the two polynomial rows refer to dimensions over the residue field of order 16. The order-17 field calculation and the separate ranks were checked. At 17831 the modular-symbol calculation starts with the ambient plus lattice and recovers the binary quotient ranks used in 31b. The individual checks below apply only to their indicated arguments. For Appendix E the two symbol runs gave 15 relations in relative embedding dimension 6 at precision 7 and 16 in dimension 7 at precision 8. The marked quotient runs gave lengths 17 and 24. In Appendix F the marked representation remains a hypothesis for the kernel conclusions.

### Proof checklist

- [x] **29. Audit both bounds in dihedral reconstruction and the ordering of places.**
  Verify [the lower and upper bounds](dihedral.tex), including the coefficient algebra supplied by [weight lowering](../01-method/fricke.tex) and scalar descent over the entire algebra. Check the same ordering of places throughout [Appendix A](field-certificate.tex). At 354871 the field calculation covers 952 elements per orbit and the polygon test uses four inert primes. The symbol calculation verifies Hilbert functions. Identifying the marked kernel requires a separate argument.
  **Internal check.** The sign square and the second application of \(X^2\) give the two distinct nonvanishing tests that force \(J^3=0\). The doubled class quotient is free for the chosen sign. Multiplication by its shift identifies the two layers, and the scalar reading over all of \(L\) gives independence even for radical coefficients. The order-17 replay used the edge of Frobenius squared at 7 for both the cycle and the folded path, with nonsquares at distances five and six. Four inert tests and the two counts of 952 group elements agreed. The separate Sage run gave Hilbert functions \(1,4,5,3,2,1\) and \(1,4,4,3,3,1\). These dimensions alone do not identify a marked kernel.
- [x] **10. Verify the minimal dihedral comparison and the three-class test.**
  In [P9](P9.tex), descend Fricke cohomology one genus variable at a time. Show that the genus norm times the unit survives in the negative integral Fricke image. Check both universal row relations, parity of the coefficient cocycle in a rotation basis, the Nakayama step for dyadic minors and all four kernel equations in the three-class test. Keep the four symbol bounds separate from integral equality. Check where nonsplit rotations force the correction to vanish. The proof leaves open additional unramified plane classes and the case where the ramified classes fail to generate the group.
  **Internal check.** For each genus variable freeness identifies kernel with cokernel via the natural map, forcing the connecting nilpotent to vanish. The norm times the ordinary unit survives on the integral negative sign by the doubled class action. The two rows give \(hL=0,wL=hs\). In the nonsplit case the first even off-diagonal error is a cocycle vanishing after normalisation on inertia and the rotation, so parity forces \(s\in(w^{r-1})\). The four lifted relations leave the minors and a spanning list of length \(2r\) modulo \(\mathfrak t I\). The four symbol bounds were replayed separately.
- [x] **19b. Check every index-two step in the depth law for random words.**
  In [the random-word lemma](distributions.tex), verify additivity of the next bit, construct every odd and even order and check the cancellations after rotation. Separate the Haar law from the heuristic for primes.
  **Internal check.** The lower entry is additive at its first possible degree because both diagonal entries are one modulo \(X\). Rotation of the commutator gives every odd order. For order \(2d\), cancelling the intervening odd bits preserves the invertible leading matrix of \(g-I\) at degree \(d\). Its determinant fixes the order of the trace at \(2d\). The even-word identity then forces the lower entry to have that order. Thus every index is two, including the first. The resulting law is for Haar measure only.
- [x] **31b. Verify the degree-one operation at 17831.**
  Trace the passage from the binary quotient to the coefficient field in [Appendix B](pencil.tex), using [central restriction](../02-level-raising/P3.tex). Check how the marking passes to the quotient.
  **Internal check.** The first-row map is linear for the dual action. The 17831 replay gives binary dimension 48 and row ranks 24, 12 and 12 on \(J,J^2,Y^2J\). The trace pairing over \(\mathbb F_8\) and projection to a common embedding give the surjection from dimension 16 to 8. Since \(Q(T_3)^3=0\) and \(Q\mid X^7+1\), one has \(T_3^{28}=1\). This yields the rank-four boundary on the quotient. The argument uses the dual action of \(T_2\), which discarding even coefficients alone would lose.
- [x] **01b. Audit geometric detection without imposing the real sign twice.**
  Start with [central restriction and the odd-level saturation argument in P3](../02-level-raising/P3.tex). The [real restriction theorem in the research notes](../../../../research/arithmetic/HECKE_REAL_BAR.md) uses this input to compare the actions on formal sums of lifts. Check the hypotheses on the full order and the level prime, the two actions and the first kernel in degree three at 431. Distinguish this comparison from an identification with the usual derived Hecke algebra.
  **Internal check.** The full-order comparison uses faithful reduction and a level prime \(3\bmod4\) splitting the centre. The auxiliary retract alone gives no such coefficient comparison. Translation and cap are detected on opposite sides of the pairing. Primitivity kills the product \(b\), whereas the singleton reads one. At 431 both checkers reproduced the coefficient test and the identity pairing in degree three. The first kernel has four binary dimensions. This concerns formal sums of lifts, with the cap law imposed on the ordinary quotient.

### Further checks

- In [the distribution arguments](distributions.tex) the antichain estimate first fixes the cutoff \(H\), then sends \(\eta\) to zero. The two error terms are \(O(H^{-1/2})\) and \(O(2^H\eta)\) after normalisation. The quartic count bounds the moment of \(2^{\rho_K}\) under both measures, giving the radical-layer bounds. The second measure weights by guaranteed dimension. The distribution of the remaining length is open. Retain the uniformity of the imported estimates in the next source review.
- The [nonunit prime ideal calculation](distributions.tex) uses the sign quotient \(C/I\). A positive power of \(y\) kills the extra ordinary socle class. At exponent zero the parity of the dyadic exponent still matters. The field replay gave squarefree indices 13, 377, 663 and 214555 using the stated depths as inputs.
- The decoder reproduced all 153 tables byte for byte from the parsed records with the [documented command](../../computations.md). The default profile run leaves eight large profiles unrecomputed. The internal run of `python3 check_slice_profiles.py --limit 21` reproduced all 142 stored profiles and verified all 22 deficient rank certificates. Here 21 is the largest radical-square dimension among the profiled records. Independent confirmation of the original encoding and modular origin remains open. Review precision over the split field separately from the symbol certificates.
- The internal replay of [command 115](../../replay-commands.txt) from the supplied archive reproduced the relation counts in [Appendix E](bianchi-relations.tex). At discriminant \(-31\) it gave 15 relations modulo \(2^7\). At \(-7\) it gave 16 modulo \(2^8\). The selected operators agreed on the quotients of lengths 17 and 24, respectively, and the marked special fibre at \(-31\) had dimension 18. The nonprincipal cusp incidences and stabilisers still need a separate reading. In [Appendix F](bianchi-marks.tex) check the passage from the finite calculations to the integral two-mark quotient. The replay does not establish the existence of a representation over the full image.

Build from this directory with `python3 ../../build.py --article I.3` or compile `products.tex` from the [standalone export](../../sources.zip) with three passes of pdfLaTeX.

- [Appendix G](bianchi-points.tex) has its own check. The internal Sage run of command 120 reproduced the tame correction and weighted identity at \(-7\), affine dimension 24 and the witness of image length 32 at \(-31\), and the free order of rank four. Review the passage from the finite obstruction to the cyclic alternative, the minimality argument and the hypotheses on the global representation separately. The calculation does not establish existence of that representation.

- In [Appendix H](bianchi-full.tex) the internal calculation for command 134 found both ranks 14 and closure lengths 71, 86 and 53, 58. Independently check the descent from principal level on degree one with torsion coefficients, central translation, the permutation-module readings and the two normalisers. The last three local tests are open, including the finite flat condition on the actual dyadic restriction.
