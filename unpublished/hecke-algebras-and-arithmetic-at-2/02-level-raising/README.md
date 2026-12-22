# Hecke Algebras and Arithmetic at 2. Volume I. Paper 2. Integral Level Raising and Multiplicity

[Paper 2](level-raising.pdf) · [TeX](main.tex) · [Series](../README.md) · [Metadata](metadata.json)

Mixed old and new quotients have a type formula at scalar primes. A sextic class group certifies at least six generators at one prime level with multiplicity two.

## Reading guide

Section 2 describes simultaneous level raising. Section 4 determines the sign lattice. Section 5 treats growth at fixed multiplicity. Appendix A applies the sextic class-group test to the prime 1628697788147. P1 and P10 explain why the multiplicity at all seventeen earlier levels is two. Section 7 treats mixed quotients under the base comparison and parameter hypotheses. Appendix B gives the six-generator lower bound. Appendix C treats descent, including a nonzero example for the upper triangular subgroup. The corresponding full-image question remains open.

Paper 2 uses the comparison, real cubics, ray counts and integral input of paper 1. The supplementary sections cover P1, P3, P8, P10, P12 and P13. See the [guide to the proofs](../README.md#where-the-proofs-live).

Topic sources include [deformation comparison](../../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md) · [Atkin–Lehner freeness](../../../research/arithmetic/HECKE_ATKIN_LEHNER_FREENESS.md) · [sextic test](../../../research/arithmetic/HECKE_ICOSAHEDRAL_FIVE.md) · [scalar raising](../../../research/arithmetic/HECKE_SCALAR_RAISES.md) · [six generators](../../../research/arithmetic/HECKE_ICOSAHEDRAL_SIX.md) · [descent](../../../research/arithmetic/HECKE_DESCENT_CORRECTION.md).

## Computations

The [download](../computations.zip) includes the data, a script index and replay commands. Selected checks for this paper follow.

- [check_squarefree_431.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_squarefree_431.py)
- [check_a5_transvection.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_a5_transvection.py)
- [check_a5_readings.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_a5_readings.py)
- [check_a5_sextic.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_a5_sextic.py)
- [check_scalar_raises.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_scalar_raises.py)
- [check_a5_six.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_a5_six.py)
- [check_sl28_symbols.gp](../../../research/arithmetic/hecke-slice-profiles/replay/check_sl28_symbols.gp)
- [check_sl28_descent.py](../../../research/arithmetic/hecke-slice-profiles/replay/check_sl28_descent.py)

## Review

[Release scope](../README.md#release-scope) · Internal mathematical review in progress.

Working draft supported by the Hecke research notes and dependency graph. Independent proof replay, blind reading, formal verification and external review remain outstanding. See the [series review index](../README.md#review).

### Findings on this edition

The transvection argument of Theorem C allows at most one scalar prime. The scalar-prime theorem in §7 uses both base inputs. The 431 sign calculations, the scalar raises and the four characters of the sextic example were replayed. The finite checks do not establish saturation in all mixed quotients. The central-restriction check is recorded in 31a below.

### Derived operations

- [x] **31a. Check central restriction and transfer on modular group cohomology.**
  In [P3.1](P3.tex), follow the double-coset operator through pullback, cup product and transfer. Verify compatibility with restriction to the central involution and the change to the effective group.
  **Internal check.** For a stabiliser \(H\) containing the centre \(\Delta\), the inverse image under multiplication is \(H\times\Delta\). The projection formula leaves the central factor unchanged. At \(q\equiv3\bmod4\) the quadratic character splits off \(\Delta\), and the effective group has no even stabilisers. This gives injectivity on the \(T_q\)-invertible part. Cup powers on that same coset give surjectivity. Venkatesh's local coefficient assumption excludes residue characteristic two, so the proof supplies the injective-resolution argument at two.
- [ ] **13. Check the integral cup product and the precision of the labels.**
  In [P3.2](P3.tex), verify the coefficient maps and saturation of the eigenlattice before reduction. Check the normal closure in the coinvariants and the precision threshold for degree-one labels local at \(q\). Distinguish a local Bockstein from a direct degree-two label.
- [ ] **12. Verify the first homotopy bounds and the determinant splitting.**
  In [P3.3](P3.tex), check the real condition and the homotopy pullback with one allowed tame inertia character. Recompute the two degree-one cokernel functionals and the strict trace-zero count. Verify the splitting over the determinant ring, the integral Bockstein class from the derived dual and the use of the classical quotient on the globally fixed determinant factor. Identify where the splitting depends on choices and where the finite conditions are assumed discrete.
- [ ] **01a. Check the tame obstruction and the two loop rings.**
  In [P3.4](P3.tex), test the obstruction pairing on the square-zero extension and attach the relative cells over the discrete dyadic base. Compare the loop rings through homotopy degree two. Identify where the sign intersection alone has different higher tangents.

### Minimal comparison and descent

- [ ] **07. Audit both proofs of minimal comparison.**
  In [P10.1–2](P10.tex), test the framed presentation on Artinian rings for all finite flat lifts, the precision needed for the Koszul socle test and the adjoint Selmer condition on dual numbers. Recount relations with one frame. Check fixed-sign finiteness, the generic tangent and passage from the Khare–Wintenberger input to a variable unit and all signs. The first route needs actual Galois relations and a rank-three test. The second uses patching through its sources and assumes minimal squarefree level, ordinary modularity, trivial dyadic restriction and nonsolvable image. Removing that dependence in general and treating the extra dihedral relation remain separate problems.
- [ ] **18. Verify the prime-level tangent and relative class group test.**
  In [P1.5–8](P1.tex), check the projection, dual local conditions, class module filtration and norm test against the realisation in [P10.2](P10.tex). Distinguish the [six-generator construction](six-generators.tex) from unbounded growth of relative class ranks at prime level, which remains open.
- [ ] **02. Check the two-involution test and the real local contribution.**
  In [P13](P13.tex), repeat the count before strict conjugation, including trivial real restriction. Change both lifts and recompute the pushout rank. Verify the [image hypotheses](descent.tex) and the four independent characters in the [sextic construction](six-generators.tex) against the [class group formula](sextic.tex). The upper triangular example leaves open a nonzero correction for a minimal full-image residual field with trivial dyadic restriction and trace degree at least three. Unbounded simple quotient multiplicity at prime conductor is also open.
- [ ] **11. Verify the Hilbert orbit pairing, Newton polygons and depth ideals.**
  In [P8](P8.tex), localise the stabiliser pairing and check both end relations after rescaling. Derive the inertia half-traces, transport the divided relation into the curve augmentation ideal and verify the coordinate change before reading either polygon. Count the equations in P8.3, test regularity after every cut and control the difference of the marks when comparing the two depth ideals. At norms 21529 and 27809 check exactly where multiplication modulo four enters. P8.3 gives a defect formula under local hypotheses, leaving a general comparison at arbitrary unramified dyadic degree open.
- [ ] **27. Check the two-prime lemma and the length bound at 212651 times 631.**
  In [Theorem E and the two-direction calculation](icosahedral.tex), check the ray modulus at the first prime, the Frobenius lift in a possibly ramified compositum, the central defect over the degree-fifteen field, all three local defects and inertia cancellation at 631. Test both cases for the linear part of the complementary factor. The lower bound is 48. The exact length remains open.

### Integral lattices and congruences

- [ ] **28. Check saturation and propagation for simultaneous old and new conditions.**
  In [the integral new quotient and Theorem C](old-and-new.tex), verify the fixed-character sequence on the Tate lattice, rank transfer through diamond invariants and the order of imposing the scalar condition. Follow the argument through mixed quotients. Check the type-three simultaneous new image at 39221 and type nine for the image new at 41 at level 17671. The nine binary cuts at 39221 leave the identification of the annihilator generators with inertia to the proof.
- [x] **08. Check the exact pairs with prescribed signs.**
  In [the signed corollary](lattices.tex), derive both exact sequences after sign specialisation and the product formula for integral support. Verify integral freeness of both outside terms before fixing another sign.
  **Internal check.** On imposing newness before the prescribed signs, both the old and new terms at the next prime are free over the other sign group ring. Thus the two sequences split over that ring and stay exact under the chosen character. The new term remains free for its own sign. Pulling the two sign annihilators back along the new quotient gives the third row, and iterating the injections gives the product on the integral lattice and modulo two.
- [ ] **09. Verify the integral sign lattice in Theorem D.**
  Check [ramified translations on the Fricke torsor](lattices.tex), splitting on stabilisers and the lift of the negative lattice. At 5603 and 15947 use the same residual projector for both spaces. At 4119 and 7279 compare the four characteristic-zero ranks before reduction. Binary sign products alone do not determine the integral elementary divisors.
- [x] **03. Check the two regular sequences and the cohomology series.**
  In [P10.c](P10.tex), check both regular parameter sequences and the injection \(k\otimes_A A\to k\otimes_A V\) on tops in the cohomology argument. Follow the [Betti comparison](lattices.tex) through the mixed projections and compare it with the [lattice calculation in P12](P12.tex). Check residue-field and dual resolutions through degree four for the three dyadic cuts, 212651 and both images at 5603. Extension to arbitrary minimal dihedral systems remains open.
  **Internal check.** For the comparison quotient the global equations form parameters by the rank test or the nonsolvable comparison. For the other quotient the four local parameters and the auxiliary variables are regular by freeness. The depth factors cancel in the normalisation of Avramov–Henriques–Şega, Theorem 6.1. In P10.c the top of the middle term has even dimension between three and four, forcing injectivity on the left. This gives the Tor isomorphism also in degree one. In P12.a the old and new kernels are saturated images and the alternating resolutions stay exact after tensoring. The archive replay through degree four gave dual ranks 3, 8, 24, 72, 216 in all six cases. The residue-field ranks at 212651 and both images at 5603 were 1, 4, 13, 40, 121. No extension beyond the hypotheses of the comparison theorems is used.
- [ ] **04. Check both saturations and self-duality after projection.**
  In [P12.a–b](P12.tex), verify the degeneracy basis at the old cut. Test whether the minimum index on the group algebra quotient is attained on the lattice. Separate the Shimura quotient from the boundary and look for additional compact Eisenstein classes. The compact estimate counts only Shimura classes and gives a lower bound.
- [ ] **22. Check the common quotient and the two congruence depths.**
  In [the two-depth theorem](newforms.tex), fix both signs, retain both torsion summands before evaluation and check the cotangent lengths, trace derivation and half-integral valuation on the quadratic embeddings at elliptic depth two. At [13361](../../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#large-coefficient-fields-on-two-prescribed-lines) compare the old and raised calculations separately. Both signs agree at 2 and 3 modulo 64, while at 19 the values are 35 versus 3. Check joint Chebotarev after fixing ray classes. A single orbit on each entire sign space remains open.

Build from this directory with `python3 ../build.py --article I.2` or compile `level-raising.tex` from the [standalone export](../sources.zip) with three passes of pdfLaTeX.
