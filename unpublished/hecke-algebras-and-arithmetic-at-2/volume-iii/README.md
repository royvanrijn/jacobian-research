# Hecke Algebras and Arithmetic at 2. Volume III. Selmer Groups, Congruences and Rational Points

[Read Volume III](volume-iii.pdf) · [TeX](main.tex) · [Series](../README.md) · [Metadata](metadata.json)

Residual Selmer gaps, inverse congruence laws and the correlation of rational ranks at 5603 link level raising to rational points.

Start with the difference of one in the two Selmer dimensions at 431. Chapter 2 shows how large the difference can become. Chapters 4–6 ask how to recover congruences from joint distributions. Chapters 7–9 turn the question around and locate rational lines.

Volume I supplies the Hecke calculations. Volume II supplies the local Kummer calculation and the squarefree quotient lemma.

## Contents

- [Introduction](introduction.tex)
- [1. Local conditions and Selmer dimensions](connected-lines.tex)
- [2. Scalar raising and unbounded Selmer gaps](scalar-lines.tex)
- [3. Selmer ranks at squarefree levels](graphs.tex)
  - [Rank-zero twists and Tate–Shafarevich groups](rank-zero.tex)
  - [Finite Selmer parity and the depth of inertia](parity.tex)
- [4. Congruence depth and Selmer companionship](companionship.tex)
- [5. Reconstructing congruences from Selmer statistics](inverse-selmer.tex)
- [6. Joint primary distributions](primary.tex)
- [7. From Selmer corank to rational and analytic rank](dyadic-converse.tex)
- [8. Large analytic ranks and joint moments](rank-tails.tex)
- [9. Rational Kummer lines and visibility](visibility.tex)
- [P5 · Rank zero at squarefree levels](P5.tex)
- [P6 · Counting levels by conductor](P6.tex)
- [P11 · Quadratic twists of a fixed newform](P11.tex)

## Proof sources

- [Prime-level depth from the cubic field](../../../research/arithmetic/HECKE_PRIME_DEPTH.md)
- [Scalar level raising and the Selmer ranks of individual forms](../../../research/arithmetic/HECKE_SCALAR_SELMER.md)
- [Selmer companionship at a degree-one dyadic place](../../../research/arithmetic/HECKE_JOINT_PRIMARY.md)
- [What joint Selmer laws remember about congruences](../../../research/arithmetic/HECKE_SELMER_INVERSE.md)
- [What finiteness changes in the Selmer results](../../../research/arithmetic/HECKE_BSD.md)
- [A dyadic converse for a modular factor](../../../research/arithmetic/HECKE_DYADIC_CONVERSE.md)

## Computations

[Computational index](../computations-index.pdf) · [Replay package](../computations.zip) · [References](bibliography.tex)

## Review

Working draft supported by the Hecke research notes and dependency graph. Independent proof replay, blind reading, formal verification and external review remain outstanding. See the [series review index](../README.md#review).

- [ ] **24. Check finite parity over ramified coefficient rings.**
  In [the split-raise theorem](parity.tex), verify the integral trace comparison on the chosen lattices and the annihilator test, including the refinement for nonunits. At 15947 check why the correction changes finite Selmer parity while preserving corank parity.
- [ ] **26. Audit the law of the strict dimension and the global line.**
  In [successive prime selection](graphs.tex), check the auxiliary primes used to remove the initial strict group, the quadratic correction at earlier primes and the order of the iterated limits. Compare with the distinct conductor ordering in [P6](P6.tex).
- [ ] **15. Check the conductor average, parity frequencies and joint dimension count.**
  In [P6.1](P6.tex), verify uniformity of the single-prime estimate, two-prime cancellation, treatment of an exceptional zero and the moment tails. The measure weights levels equally. Counting eigenpoints instead would require a separate law. In P6.2 check diagonal refinements on the finite quotient by the divisible part at positive corank.
  - In P6.3 check the positive-sign trace order, slope character at each quadratic place, scalar ray bit, joint dimension count and the even and odd subset rule. At 749509 check the vanishing with both added units one. The residues 171 and 535 at 17 and 373, the 64 pairs of matrix readings and the 7,444 binary configurations test finite inputs. Review the determinant and density proofs separately.
  - Two questions remain. Determine the [law of \(D(2Y)/16\bmod 2\)](../../../research/arithmetic/HECKE_PRIME_DEPTH.md#a-parity-frequency-from-dyadic-readings) and higher orders in the last row without the selection test. On the negative sign determine the line-agreement frequency at strict dimension one with joint inertia depth below \(e\). The rank-one conclusion there does not determine the finite group.
- [ ] **16. Verify the squarefree construction and the single-orbit depth test.**
  In [P5.1–4](P5.tex), check binary reduction at every old prime, the constant term, sign torsion, and independence over the ray field. At \(7327=431\cdot17\) check why \(T_3,T_5\) leave ten dimensions and the extra \(T_{19}-5\) cut reduces this to six.
  - In P5.5 check the fifth slope character on the extra flat lift, its ramified unit condition, the frame change between the split places and the sixth-degree pairing. Verify the cubic scalar character, the norm to the quadratic field, conjugation coinvariants, the fixed-field argument and the residual projection on the Brandt sign lattice.
  - At strict dimension zero the selected primary group is killed by two. A simultaneous prescription with exponent four needs a different case or hypotheses. The depth-ten example at 13039043 gives eight binary classes on one orbit.
- [ ] **25. Audit the five-prime bound and the old Kummer conditions.**
  In [the rank-zero sieve](rank-zero.tex), check the hypotheses of both analytic inputs, uniformity of the first moment for square auxiliary arguments, the weighted sieve at \(X^{0.249}\) and preservation of old Kummer conditions under twisting. Trace the finiteness input through Kato and its attribution. The certificate for 79 and 113 concerns \(431\cdot79^2\cdot113^2\). At \(431\cdot79\cdot113\) it verifies only the strict classes.
- [ ] **06. Check projected Kummer conditions and parity for ramified twists.**
  In [P11](P11.tex), verify projection to one degree-one place, parity for characters ramified at two and local signs at primes dividing both conductor and discriminant. At 5603 corank one alone allows a divisible primary group. The [individual-twist theorem](dyadic-converse.tex) now gives the rank-one conclusion for a positive proportion of negative-sign twists using the cited finiteness preprint. Verify that input and its application at each of the two places.

### Further checks

Check the [joint primary law](primary.tex), [moment estimates and preprint hypotheses](rank-tails.tex) and [rational Kummer line comparison](visibility.tex), including the projections to degree-one places.
