# Ramanujan–Petersson in the arithmetic proofs

Axiom's result has the classical unramified coefficient bound as its
conclusion. Its trace comparison recovers that bound from a sequence
of powers of one Frobenius. The applications below also need additive
cancellation, integral eigenvector information, or level-uniform estimates.

## The external proof and its inputs

The inspected AxiomMath revision is
[dd91d581966c5c49e9b1221afe2530e326718dba](https://github.com/AxiomMath/RamanujanPetersson/tree/dd91d581966c5c49e9b1221afe2530e326718dba).
The two theorems in
[Challenge/Basic.lean](https://github.com/AxiomMath/RamanujanPetersson/blob/dd91d581966c5c49e9b1221afe2530e326718dba/Challenge/Basic.lean)
require \(N\ge1\), integral weight \(k\ge2\), cuspidality, \(a_1=1\)
and a simultaneous \(T_p\)-eigenrelation for all primes \(p\nmid N\).
They cover \(\Gamma_0(N)\) and \(\Gamma_1(N)\) with Dirichlet
nebentypus, respectively. Their conclusion for each prime \(p\nmid N\)
is \(|a_p|\le 2p^{(k-1)/2}\). The Lean type named
\(\mathtt{HolomorphicNewform}\) imposes neither primitivity nor minimal
level. The challenge contains statement stubs. The solution imports the
two statement modules, and the comparator config lists propext,
quotient soundness and classical choice as permitted axioms. The report
and source were inspected at the pinned revision. This repository has
no local replay of Axiom's comparator or Lean build.
[Solution](https://github.com/AxiomMath/RamanujanPetersson/blob/dd91d581966c5c49e9b1221afe2530e326718dba/Solution/Basic.lean) ·
[Comparator configuration](https://github.com/AxiomMath/RamanujanPetersson/blob/dd91d581966c5c49e9b1221afe2530e326718dba/Comparator/comparator.json).

| Component | Exact role and transfer |
|---|---|
| Hecke recurrence and modified traces | The local characteristic polynomial is \(T^2-a_pT+\chi(p)p^{k-1}\). The recurrence gives complete symmetric polynomials from prime powers. Subtracting \(\chi(p)p^{k-1}\) times the term two places earlier gives the ordinary two-root power sum for exponents at least two. The identities transfer to unramified Hecke actions with the corresponding operator normalization. |
| Arithmetic trace comparison | Period-polynomial Hecke trace identities and Deuring class counts match modified Hecke traces with elliptic-curve trace moments over \(\mathbb F_{p^j}\), at fixed \(p\). The general character argument uses level structure, parity and character rescaling. Kaplan–Petrow's Theorem 3 uses a group of rank at most two, order prime to \(q\), and \(q\equiv1\bmod n_2\) for the displayed nonzero regime. A new family needs its own arithmetic–geometric trace identity and correction bounds. [Kaplan–Petrow, Theorem 3](https://arxiv.org/abs/1510.03980v3). |
| Elliptic point counts and cohomological trace | Hasse supplies the size \(q^{1/2}\) of the two elliptic roots. The trace on \(\operatorname{Sym}^{k-2} H^1\) is the corresponding complete symmetric polynomial. On the open parameter curve, Grothendieck–Lefschetz gives the alternating cohomological trace, and Weil II bounds the degree-one weights by \(k-1\). The exceptional fibres and degree-zero and degree-two terms require explicit bookkeeping, especially the matched top-degree term in weight two. [Deligne, Weil II, §3.3.1 and §3.7.1](https://www.numdam.org/item/PMIHES_1980__52__137_0/). |
| Root bounds | A finite multiset with positive multiplicities whose power sums are \(O(r^j)\) for all \(j\ge1\) has every root of magnitude at most \(r\). The Lean lemma permits a bounded multiset on the other side and an error of the same exponential growth. The determinant modulus \(p^{k-1}\) gives equality of the two Hecke root moduli. [PowerSumBound.lean](https://github.com/AxiomMath/RamanujanPetersson/blob/dd91d581966c5c49e9b1221afe2530e326718dba/RamanujanPetersson/Analysis/PowerSumBound.lean) · [Technical report, pp. 5–7](https://github.com/AxiomMath/RamanujanPetersson/blob/dd91d581966c5c49e9b1221afe2530e326718dba/TechnicalReport.pdf). |

For the last step, divide by the largest root modulus \(s>r\).
The unit-circle part then decays exponentially. Multiplication by
\(\overline{w}^j\) and Cesàro averaging isolates the multiplicity
of any fixed normalized largest root \(w\), giving a contradiction.
For a difference of two power traces, the same argument isolates
the difference of the multiplicities of each root above \(r\).
Equal roots on both sides cancel. The estimate concerns powers at
one prime. Shifted sums across integers still require a cancellation
argument at the relevant scales.

The alternative arithmetic–geometric assembly retains the classical
bound of Weil I, Theorem 8.2, at the good primes. It supplies no
stronger constants or exponents, no result at primes dividing the
level and no weight-one, Maass, or general \(\mathrm{GL}_3\) Ramanujan
theorem. The \(\mathrm{GL}_3\) local parameters in the level-one
symmetric-square application follow from the specific
\(\mathrm{GL}_2\) parameters. [Deligne, Weil I](https://www.numdam.org/item/PMIHES_1974__43__273_0/).

## Dependency audit

Repeated applications of an imported estimate share a row. Quaternionic
applications identify the character space before the cusp bound is used.

| Existing use and proof location | Hypotheses, normalization and downstream bound | What Axiom supplies |
|---|---|---|
| [Squared Hecke pairs, §§2–5](SQUARED_HECKE_EIGENVALUE_PAIRS.md) and [weighted bank comparison](HECKE_WEIGHTED_BANK_COMPARISON.md) | Fixed normalized holomorphic level-one eigenforms of trivial character and real normalized eigenvalues. All primes are good. The unitary roots give \(|c_f(n)|\le d(n^2)\), local Euler control and \(0\le \lambda_f(p)^2\le4\) for bank weights. | The same good-prime scalar bound. The sharper untwisted sum uses a symmetric-square functional equation and Friedlander–Iwaniec. The mixed-tail proof uses Miller's uniform additive twists. The weighted prime estimate at growing height remains a separate input. |
| [Frey CM orbit, (CO2), (CO4), (CO13a)](ABC_FREY_CM_ORBIT_DENOMINATOR.md) | Definite Eichler class sets over \(\mathbb Q\) with central class stabilizers. At a prime \(\nu\) away from discriminant and level the degree-zero part pairs with weight-two cuspidal forms of trivial character. Its eigenvalues lie in \([-2\sqrt\nu,2\sqrt\nu]\). Chebyshev recurrence controls directed paths. At the added level \(mr\), \(q\) is still a good prime. | The same weight-two bound once the cusp comparison has been established. The two-endpoint test for the dyadic Sylow trace uses a new level and an integral parity argument. The scalar bound gives neither the sharp norm estimate nor an estimate for the odd simultaneous CM depth. |
| [Pair-primitive quaternary counts, (P.1)–(P.5)](PRIMITIVE_NORM_ANALYTIC_BRIDGE.md) and [Waibel audit](PRIMITIVE_NORM_ANALYTIC_AUDIT.md) | The positive rank-four theta series has weight two, quadratic nebentypus and a varying level from square dilates of fixed integral binary forms. Waibel supplies an unnormalized cusp norm estimate. Good-prime Deligne and the Hecke recurrence bound newform coefficients. Bad primes use the local newform factors. Oldform orthogonality and the norm of the first-coefficient functional give an all-index estimate. | The same bound for each normalized newform at its own good primes. The local bad-prime input, norm bound, oldform argument, and product-cutoff proof have additional hypotheses and proofs. |
| [Heegner exact counts and refined bounds](PRIMITIVE_NORM_HEEGNER_REFINED_BOUNDS.md), [uniform prime discriminants](PRIME_DISCRIMINANT_CORE_UNIFORM.md), [quaternionic sieve](PRIMITIVE_NORM_HEEGNER_CORE_SUMSETS.md#quaternionic-sieve) | Definite quaternionic correspondences after removal of the indicated character space. Each Hecke index prime is split for the quaternion algebra and has maximal local level. Trivial infinite type transfers to weight two; the unnormalized all-ideal operator has bound \(\tau(n)\sqrt n\). Dyadic and other excluded primes use their separate local formulas. The exact \(-7,-8,-11,-19,-43,-67,-163\) applications and the \(-23\) effective bounds inherit this input with their own levels and filters. | The same good-prime factor. Strong approximation, Jacquet–Langlands, the treatment of character components, and finite local or ideal counts remain explicit dependencies. |
| [Eisenstein almost-primes](EISENSTEIN_BOUNDED_PRIME_FACTORS.md), [restricted prime sums](../../results/eisenstein-restricted-prime-sums/sections/hecke-transfer.tex), [pointwise semigroup scale](EISENSTEIN_POINTWISE_SEMIGROUP_SCALE.md) | Spherical split maximal places on the transferred cusp spectrum, weight two, with the appropriate character lines removed. Uniform operator bounds and lattice counts feed a sieve. | The same unitary local roots. The sieve remainders, uniform congruence measures and prime-distribution assertions have separate proofs. |
| [Sifted angular distribution](EISENSTEIN_SIFTED_ANGULAR_DISTRIBUTION.md) and [shrinking windows](EISENSTEIN_POWER_SHRINKING_WINDOWS.md) | Fixed-lattice harmonic theta forms of integral weight \(2+d\) with even \(d>0\), trivial character, and separately controlled bad primes. The quaternionic refinement uses nontrivial infinity type transferring to holomorphic weight \(2+2j\) and divides classical coefficients by \(n^j\). Good primes are split and maximal locally. | The same good-prime roots, including at the higher weights. Harmonic projection, angular truncation and the sieve determine the shrinking scale. |
| [Genus-three marked curves](GENUS_THREE_THREE_MARKED_ELLIPTIC_QUOTIENTS.md#frobenius-powers-and-the-three-primary-groups-at-17) | The higher-genus Frobenius roots are those of \(H^1\) for a smooth proper curve. Counts over the first \(g\) extensions and the reciprocal polynomial give the usual zeta reconstruction. The new tower calculation uses prime-to-characteristic torsion, a perfect Weil pairing and an integral splitting. | A power-sum comparison pattern and existing elliptic/Hasse components. The curve Weil bound here is classical. Neither that bound nor the characteristic polynomial alone gives the needed integral torsion hypothesis. |

## Ranked opportunities and exact remaining inputs

The ranking puts the fixed-shift and Frey arithmetic targets first.
Feasibility and difficulty refer to the displayed next step.

| Rank | Opportunity | Significance, feasibility and proof difficulty |
|---:|---|---|
| 1 | Prove the double-large divisor estimate for prescribed shift one. [Exact remaining sum](SQUARED_HECKE_EIGENVALUE_PAIRS.md#5-cancellation-with-one-truncated-endpoint). | High significance, uncertain feasibility, very hard. The mixed terms admit cutoffs just below the square root, and a product range past \(de=X\) has a power saving. The residual region in (H.15i) couples two signed symmetric-square divisor sequences along \(\ell e-kd=1\). Smooth one-variable or averaged-shift estimates need a new uniform bilinear argument at these individual shifts and dilations. |
| 2 | Control the Frey projector norm or the Petersson-normalized exact-conductor denominator. [Frey norm and dual route](ABC_FREY_FIXED_LEVEL_UNWEIGHTED_MONODROMY.md) · [Toric comparison](ABC_FREY_CM_ORBIT_DENOMINATOR.md). | Highest significance, low feasibility, very hard. The target is a uniform \(R^{2+\varepsilon}\)-type estimate on the actual arithmetic norm or equivalent denominator. Identical unmarked power traces can coexist with different integral projector denominator primes. A successful route needs arithmetic information on the integral Hecke module or marked toric periods. |
| 3 | Make odd-prime exact-conductor detection effective at class-number primes. [(CO13) and (CO13a)](ABC_FREY_CM_ORBIT_DENOMINATOR.md#removing-the-odd-class-number-loss-by-simultaneous-cm-surjectivity). | High significance, medium-low feasibility, hard. The effective coefficient-\(2\) result uses the ramified edge for its single involution. Varying the field gives an effective comparison at \(3\). For fixed fields, the level cost of marking odd torsion can exceed the square-root sphere budget. An arithmetic trace estimate on the actual Sylow average would bypass this particular obstruction. |
| 4 | Improve the primitive coordinate asymptotic beyond the product cutoff. [Analytic bridge](PRIMITIVE_NORM_ANALYTIC_BRIDGE.md). | Medium significance, medium feasibility, hard. The \(4/5\) exponent comes from balancing \(N/Z\) and \(N^{1/2}Z^{3/2}\). Further improvement needs a better cusp norm sum, cancellation between Möbius terms, or a stronger representation-tail estimate. Exact exceptional lists for \(-23\) and \(-56\) also need explicit onsets or different finite reductions. |
| 5 | Verify the prime-sum estimate in the weighted marked comparison. [Frequency obligations](SQUARED_HECKE_EIGENVALUE_PAIRS.md#6-what-changes-in-the-graph-argument). | High significance, low feasibility in its current form, hard. The low-frequency fixed-representation Siegel–Walfisz range leaves the subpower bank primes at polynomial heights uncovered. A sufficiently strong integrated frequency estimate would also need to preserve the bank record and control weighted tails. |
| 6 | Use local torsion saturation to test prospective simple genus-three curves. [Marked-norm equations](GENUS_THREE_MARKED_TORSION_DEFORMATIONS.md) · [HG16](GENUS_THREE_THREE_MARKED_ELLIPTIC_QUOTIENTS.md#frobenius-powers-and-the-three-primary-groups-at-17). | Medium significance, high feasibility once a candidate exists, moderate for finite tests and hard for rational construction. The new local result gives full extension-tower groups for the split HG1 example at 17. Rational solutions to the three-direction equations and a geometric-simplicity certificate remain necessary for the simple target. |

The endpoint inventory includes the prescribed shift and weighted
comparison, the Frey norm, small-level projectors and adjoint
congruence, Selmer and division-field bounds, the primitive-norm
\(-23\) and \(-56\) exception lists, least-prime and shrinking-target
Eisenstein questions, the five genus-three construction gaps, and
proof reviews such as the two CM ordinarity audits. The latter use
crystalline comparison, determinant parity and descent.
Archimedean root magnitudes leave the needed \(p\)-adic valuations
undetermined. The primitive-norm pointwise leading term for fixed
quadratic cores has its own local comparison.
[Dependency graph](../DEPENDENCIES.md) · [Scope inventory](../SCOPES.md).

### Endpoint identifiers

These are the relevant entries in the starting unresolved inventory.
The underlying statements and prerequisites remain in the graph.

| Family | Endpoints and proof locations reviewed |
|---|---|
| Hecke squares and shift one | ARITH-SQUARED-HECKE-FIXED-SHIFT, HYP-HECKE-LARGE-DIVISOR-PAIR-REMAINDER, GAP-HECKE-WEIGHTED-FULL-COMPARISON. The twisted analytic continuation and growth input is recorded as HYP-HECKE-AUTOMORPHIC-CONTINUATION-GROWTH. [Hecke proof](SQUARED_HECKE_EIGENVALUE_PAIRS.md). |
| Frey norm and congruence | GAP-ARITH-ABC-FREY-FIXED-LEVEL-UNWEIGHTED-NORM, GAP-ARITH-ABC-SHIMURA-SMALL-LEVEL-PROJECTOR, GAP-ARITH-ABC-FULL-LEVEL-SIGNED-CONGRUENCE-BOUND, and the Frey endpoints with suffixes CLASSICAL-D-NEW-CONGRUENCE-BOUND, FIXED-LEVEL-STRICT-ADJOINT-BOUND, MIXED-ADJOINT-DEGREE-BOUND, MONODROMY-GCD-BOUND, STRICT-ADJOINT-ORDER-BOUND and JOINT-DIVISION-FIELD-DEGREE. [Fixed-level norm](ABC_FREY_FIXED_LEVEL_UNWEIGHTED_MONODROMY.md) · [Strict adjoint congruences](ABC_FREY_STRICT_ADJOINT_CONGRUENCES.md). |
| Frey Galois and deformation bounds | Frey endpoints with suffixes CLASSICAL-ADJOINT-LENGTH, CLASSICAL-DUAL-ORDINARY-CARTAN-BOUND, DUAL-ADJOINT-RAY-CLASS-BOUND, DUAL-ADJOINT-SUBFIELD-CHARACTER-BOUND, ORDINARY-CARTAN-KUMMER-BOUND and RESIDUAL-SUPPORT-ADJOINT-LENGTH. These are bounds on integral or Galois modules. [Strict adjoint congruences](ABC_FREY_STRICT_ADJOINT_CONGRUENCES.md) · [DAG](../DEPENDENCIES.md). |
| Quadratic norms and prime-sum interfaces | GAP-PRIMITIVE-NORM-EXACT-23, GAP-PRIMITIVE-NORM-EXACT-56, GAP-ARITH-EISENSTEIN-LEAST-PRIME-PAIR-POINTWISE, GAP-EISENSTEIN-BALANCED-INERT-CORES, GAP-EISENSTEIN-BALANCED-UNCHECKED-INTERVAL, ERDOS-364-NONFUNDAMENTAL-THETA-OVER-THREE. The related Frobenian binary main-term and exceptional-set obligations lie under GOAL-ARITH-FROBENIAN-UNIFORM-BINARY. [Primitive coordinate proof](PRIMITIVE_NORM_ANALYTIC_BRIDGE.md) · [Angular proof](EISENSTEIN_POWER_SHRINKING_WINDOWS.md) · [Frobenian scope](../SCOPES.md). |
| Genus three | GAP-ARITH-GENUS-THREE-INFINITE-MAXIMAL-THREE-TORSION-FAMILY, GAP-ARITH-GENUS-THREE-SIMPLE-EXACT-SIX-SIX-TORSION, GAP-ARITH-GENUS-THREE-SIMPLE-EXACT-THREE-TORSION, GAP-ARITH-GENUS-THREE-UNBOUNDED-THREE-SHA-GLUING and GAP-ARITH-GENUS-THREE-WEIERSTRASS-THREE-VIRTUAL-DIRECTIONS. The explicit local tower leaves those construction gaps open. [Marked-norm proof](GENUS_THREE_MARKED_TORSION_DEFORMATIONS.md) · [Rank-zero Sha proof](GENUS_THREE_RANK_ZERO_THREE_SHA.md). |
| Review obligations with a Frobenius or modular input | VERIFY-ARITH-GENUS-THREE-MESTRE-DEGENERATION-OBSTRUCTION, VERIFY-ARITH-GENUS-THREE-RANK-ZERO-THREE-SHA, VERIFY-ARITH-GENUS-THREE-RATIONAL-THREE-RANK-THREE-PRIORITY, VERIFY-CM-ADJOINT-TWO-ACTIVE-ORDINARITY, VERIFY-CM-RANK-FOUR-PFAFFIAN-ORDINARITY, GAP-CM-BLACHE-PRESCRIBED-COVER-ORDINARITY-APPLICATION and GAP-CM-SCHUR-INDEX-TWO-ORIGINAL-FIELD-MU-ORDINARY-TRANSFER. [Scope and proof links](../SCOPES.md). |
