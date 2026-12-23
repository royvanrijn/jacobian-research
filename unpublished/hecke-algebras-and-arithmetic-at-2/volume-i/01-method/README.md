# Hecke Algebras and Arithmetic at 2. Volume I. Paper 1. Reconstruction from Sign Actions and Local Galois Equations

[Paper 1](reconstruction.pdf) · [TeX](main.tex) · [Volume I](../README.md) · [Series](../../README.md) · [Metadata](metadata.json)

The integral comparison at 431 leads to a prime-level normal form. Paired weight-one forms also give a length-twelve block with even class number.

## Reading guide

The sign and Galois arguments lead to Theorem A. Section 3 gives the real cubic examples. The prime normal form and the defect are in Section 5. Appendices A and B provide the integral calculation at 431 and the modular-symbol certificates. Section 6 treats the missing tame equation and the paired forms giving the length-twelve comparison.

Paper 1 is independent of the other articles. The supplement is P2. The odd-characteristic comparison [P7](../../../../research/arithmetic/hecke-comparison/P7.tex) has its own proof in the research notes. See the [guide to the proofs](../../README.md#where-the-proofs-live).

Topic sources include [prime depth](../../../../research/arithmetic/HECKE_PRIME_DEPTH.md) · [Atkin–Lehner freeness](../../../../research/arithmetic/HECKE_ATKIN_LEHNER_FREENESS.md) · [paired forms](../../../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md).

The [cotangent calculations](../../../../research/arithmetic/HECKE_COTANGENT_DIRECTIONS.md) supply the field tests. [Section 3](local-equations.tex) states the cubic Selmer conjecture with its upper bound, proves the twist grading and computes what a free extension with complete intersection fibre preserves. [Section 5](prime-level.tex) specialises the same Selmer bound to prime level.

## Computations

The [download](../../computations.zip) includes the data, a script index and replay commands. Selected checks for this paper follow.

- [check_prime_depth.py](../../../../research/arithmetic/hecke-slice-profiles/replay/check_prime_depth.py)
- [check_sign_freeness.py](../../../../research/arithmetic/hecke-slice-profiles/replay/check_sign_freeness.py)
- [check_opening_operators.py](../../../../research/arithmetic/hecke-slice-profiles/replay/check_opening_operators.py)
- [check_manin_431.py](../../../../research/arithmetic/hecke-slice-profiles/replay/check_manin_431.py)
- [check_minimal_cubic_twelve.py](../../../../research/arithmetic/hecke-slice-profiles/replay/check_minimal_cubic_twelve.py)

### Rebuilding the two real cubic examples

From the [profile directory](../../../../research/arithmetic/hecke-slice-profiles/) or a fresh extraction of the computations, regenerate the actions at 4481 and 11321 in a temporary directory. The comparisons test the stored tables byte for byte.

~~~sh
work=$(mktemp -d)
mkdir -p "$work/replay"
cp replay/{hecke_vectors.gp,hecke_lattice.gp,ms_tables.py,run_replay.sh} "$work/replay/"
cp check_slice_profiles.py "$work/"
for spec in "4481 3" "11321 12"; do
  read -r level parts <<< "$spec"
  bash "$work/replay/run_replay.sh" "$level" "$parts" "$work/stage_$level" 1
  for file in "hecke_mod2_$level.json.gz" "ms_replay_$level.json"; do
    cmp "$work/data/replay/$file" "data/replay/$file"
  done
done
~~~

## Review

In the [Fricke calculation](fricke.tex) distinguish the projector killing the odd part, averaging over the diamond group of odd order and the separation of the two weight-one images. The [balanced sign argument](balanced-signs.tex) uses (BS) both for the primitive and for the lift of the cubic relation.

[Release scope](../../README.md#release-scope) · Internal mathematical review in progress.

Working draft supported by the Hecke research notes and dependency graph. Independent proof replay, blind reading, formal verification and external review remain outstanding. See the [series review index](../../README.md#review).

### Findings on this edition

The two division polynomials and the dyadic roots in the introduction give connected indices 1 and 2, also recovered on halves by the 431 line check. In B.1 the shallow ideal leaves the ordinary class in the quotient. Killing the full maximal ideal removes it. The resulting eigenspace dimensions are two and one respectively. The two universal top relations are unchanged on replacing the parameter by \(wP+uQ\) because \(u^2=uw^{r-1}=w^r=0\). Item 30 below treats the flat continuation and the integral sign projection separately.

The field replay at 10487 gives the cubic and quartic readings for both orderings. The length-twelve replay gives graded dimensions \(1,4,4,3\) and distinct graded and filtered square ranks. Neither calculation certifies the general lifting argument.

### Internal review of the Section 3 proofs

These checks concern the current [local equations](local-equations.tex) and are separate from the inherited checklist.

- [x] **Cotangent bound before Conjecture I.1.1.** Checked the direction of the dual injection and its kernel ambiguity. Changing a lifting basis adds the discriminant coboundary. Tame inertia excludes odd valuation at the ramified prime and finite flatness gives unit classes at two. Each level prime supplies one free simple valuation. Quotienting by \(D\) removes one dimension and adjoining the mark adds at most one. Equality still requires realisation of all rows, injectivity on trace cotangents and an independent mark.
- [x] **Twist grading, Theorem I.1.3.1.** Checked the adjoint modulo the square of the augmentation ideal, the existence of a unit in every genus degree and the fibre basis after projection. The splitting uses independent derivatives of square-zero shifts. The ramified operator itself need not be homogeneous. In the cubic calculation the class quotient detects squaring modulo fourth powers, and the ramified classes account for the whole kernel. The [genus replay](../../../../research/arithmetic/hecke-slice-profiles/replay/check_genus_splitting.py) checks examples, including 3471.
- [x] **Quotient lengths, Theorem I.1.3.2.** Checked the socle calculation again after base change to a type-bounded quotient. For the other inequality, the monomial basis lifts along the radical filtration. The Jacobian determinant is monic in the added parameter, so the geometric generic fibre splits after lifting idempotents. Vanishing of larger minors then specialises. Over a finite field the lower bound is an equality with the geometric maximum when the base maximum is rationally attained. The binary example in I.3 shows why this qualification matters.

### Proof checklist

- [x] **14. Check trace descent and the inertia test at odd primes.**
  In [P7](../../../../research/arithmetic/hecke-comparison/P7.tex), verify the tame projector, ordinary quotient, weight-\(p\) trace descent and socle bound, then the determinant test. Check the orientation of local reciprocity in the principal idèle calculations at 1031 and 8699. Reproduce the three plus-symbol cuts and the correction at 8699. The integral comparison there remains open. The Kilford–Wiese dimensions serve only as comparisons.
  **Internal check.** The tame idempotent recovers the invariant eigenvalue and the right factor of (1) lands in the ordinary line. Injective inertia bounds the trace socle by two, so the multiplicity bound forces a third direction. In the principal idèle the uniformiser term is \(+7M\). Replaying the field calculation gave quadratic ranks six and four. The Sage symbol run at 8699 gave \(1450,44,14,12\) and ranks \(8,4,0\). The two null directions give \(u,2u+1\) in the correction. The last square excludes depth two without using the published dimensions.
- [x] **19a. Verify the reflection coordinates and the order-eight quotient.**
  In [the field calculation for both depths](prime-level.tex), changing the sign of \(i\) alone or changing both \(i\) and \(\sqrt\eta\) gives the two reflections. Their commutator negates the last radical. The coordinates are \(\chi_\eta,\chi_{-\eta}\), so the central bit of the even word is \(p_{10}+p_{20}\). For a relator, rotation makes the three pair counts equal and the quadratic matrix term makes their sum zero. This permits the second quotient, killing \(\tau_0\) and reading \(p_{12}\). The twelve Hilbert symbols agree with the first decision. Separately, expanding the slope law gives the fourth coboundary \(d_g(d_h+c_h)\). At 10487 both orderings give corrected cubic bit zero and quartic bit one. The field replay verifies the norm, the two corrections and even valuations at all six places.
- [x] **30. Check the prime-level presentation, flat lift and integral sign projection.**
  In [B.1, the contact-order theorem and B.2](prime-level.tex), derive both universal top relations, construct the extra flat lift and verify the projection before reduction. Check the signed and unsigned lifts separately. Distinguish the lower-entry tests on selected fields in [P2](P2.tex) from the general lifting argument.
  **Internal check.** Projecting the order first gives a quotient of \(A/uA\) where the two class forms still distinguish \(T_2\). The lower entry there has order \(r-1\). In the twisted trace ring the lower left equation kills \(uw^{r-1}\), then the upper left kills \(w^r\). Pattern 135 uses the separate square-zero comparison. For the extra flat step the scalar obstruction vanishes by odd class number and the single dyadic place. The valuation corrections precede the unit corrections, with the two extra local coordinates only in the raised case. The lift keeps the tame marks fixed. In B.2 the diagonal sum supplies 2 integrally. P2 and the sample replay test individual fields only.

### Further checks

For [integral comparison](comparison.tex) with no free sign, the empty product in A.1 is one. At norm 40289 the replay gave all fifteen quadrics and rank two for the Fricke shift on the selected quaternionic module. On the regular special fibre the same nonzero shift has rank one because the radical has square zero. The Hilbert argument needs faithful reduction on the selected lattice, not an identification of the lattices.

In the [even class number argument](balanced-signs.tex) the paired order must be reduced as a single lattice. Reducing the factors separately loses \(v^2=(0,-2)\). The replay at 10079 and 36791 checked the field rows, the homogeneous bound and square ranks two and three. The integral trace argument producing the extra cubic class in the full block still merits a separate reading, as do the hypotheses of the Hilbert comparison.

Build from this directory with `python3 ../../build.py --article I.1` or compile `reconstruction.tex` from the [standalone export](../../sources.zip) with three passes of pdfLaTeX.
