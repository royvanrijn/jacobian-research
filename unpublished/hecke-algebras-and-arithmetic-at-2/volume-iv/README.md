# Hecke Algebras and Arithmetic at 2. Volume IV. Higher Reciprocity and Tate–Shafarevich Groups

[Read Volume IV](volume-iv.pdf) · [TeX](main.tex) · [Series](../README.md) · [Metadata](metadata.json)

Two fields can agree over every proper subfield and have different primary exponents. A fixed genus-one curve has least obstructing Brauer order four times the field degree in one tower. In another tower every rational two-Selmer group is zero.

For the exponent theorem, read Chapters 1–3, 5 and 10–12. For the two fields in the introduction, follow 19417 from Chapter 4 through Chapters 11 and 13. Chapter 14 counts the possible groups for fixed blocks of primes. Chapter 15 doubles the torsor at 19417. Chapter 16 returns to the untwisted curve of conductor 431. For individual prime twists, read Chapters 4, 7 and 8. The latter distribution uses a short character sum hypothesis. The exponent theorem does not require that estimate.

Volume III supplies the graph construction, the squarefree level results and the ordinary comparison. Earlier local inputs are cited at their use.

## Contents

- [Introduction](introduction.tex)
- [1. Arithmetic graphs and Selmer kernels](kernels.tex)
- [2. Simultaneous Cassels–Tate pairings](pairings.tex)
- [3. Prescribing higher primary groups](prescription.tex)
- [4. Second pairings and random graphs](prime-pairings.tex)
  - [Higher pairings on shared Selmer planes](shared-planes.tex)
- [5. Higher reciprocity on cubes](cubes.tex)
- [6. Growing graphs and extremal laws](growing.tex)
- [7. Prime twists and octic spins](spin.tex)
- [8. Saving a twisting prime](saving.tex)
- [9. Exact Tate–Shafarevich groups at squarefree conductor](squarefree.tex)
  - [Exponent four at squarefree level above 431](exponent-four.tex)
  - [An elliptic primary group of exponent eight](exponent-eight.tex)
  - [Lifting at squarefree conductor](lifting.tex)
- [10. Integral arithmetic over multiquadratic fields](multiquadratic.tex)
- [11. Unbounded exponent with fixed rational groups](equal-four.tex)
- [12. Sharp exponent bounds and Galois actions](actions.tex)
- [13. What all proper subfields miss](subfields.tex)
- [14. The distribution of exponents with fixed rational groups](distribution.tex)
- [15. One genus-one curve in a tower of fields](brauer.tex)
- [16. Maximal exponent with trivial rational Selmer groups](paths.tex)
- [P14 · Theorem H and the limits of prime labels](P14.tex)

## Proof sources

- [Prime-level depth from the cubic field](../../../research/arithmetic/HECKE_PRIME_DEPTH.md)
- [Second Cassels–Tate pairings on primes and their products](../../../research/arithmetic/HECKE_PRIME_PAIRING.md)
- [Shared Selmer planes at higher lifting steps](../../../research/arithmetic/HECKE_SHARED_PLANES.md)
- [Higher reciprocity on a cube of quadratic twists](../../../research/arithmetic/HECKE_PAIRING_CUBES.md)
- [Selmer graphs and surviving cubes in growing dimension](../../../research/arithmetic/HECKE_GROWING_PAIRINGS.md)
- [The individual second pairing as a spin](../../../research/arithmetic/HECKE_PRIME_SPIN.md)
- [Saving a twisting prime in higher descent](../../../research/arithmetic/HECKE_PRIME_SHORTER.md)
- [Exponent four at squarefree level above 431](../../../research/arithmetic/HECKE_SQUAREFREE_FOUR.md)
- [A squarefree elliptic curve with two independent classes of order eight](../../../research/arithmetic/HECKE_SQUAREFREE_EIGHT.md)
- [Testing the exponent after a squarefree raise of the 431 curves](../../../research/arithmetic/HECKE_SQUAREFREE_LIFTING.md)
- [Unbounded exponent with every rational group fixed at four](../../../research/arithmetic/HECKE_EQUAL_FOUR.md)
- [The largest exponent over a totally real multiquadratic field](../../../research/arithmetic/HECKE_SHA_EXPONENT.md)

- [Two full fields above the same proper-subfield diagram](../../../research/arithmetic/HECKE_PROPER_SUBFIELDS.md)
- [Conditional distributions and the sharp exponent](../../../research/arithmetic/HECKE_EQUAL_FOUR_LAW.md)
- [One genus-one curve and two towers](../../../research/arithmetic/HECKE_BRAUER_TOWER.md)
- [Paired primes and elementary divisors in degree eight](../../../research/arithmetic/HECKE_PAIRED_PATHS.md)

## Computations

[Computational index](../computations-index.pdf) · [Replay package](../computations.zip) · [References](bibliography.tex)

## Review

The proper-subfield check evaluates formal modules in ranks two through five. The Brauer calculation verifies the quartic and all 31 nonempty products through degree 32. The paired-prime calculation verifies four sextic readings, both graph families through six pairs and the finite doubling calculation on 2825 subspaces. The distribution calculation tests Smith forms and tensor identities on finite inputs. The prime selections, the order of limits in the exponent law and the infinite tower arguments require mathematical review.

Working draft supported by the Hecke research notes and dependency graph. Independent proof replay, blind reading, formal verification and external review remain outstanding. See the [series review index](../README.md#review).

- [ ] **21. Verify the simultaneous first pairing and the count for a specified flag.**
  In [Theorem G](pairings.tex), check the square primitives, shared exterior relations and minimality relative to the marked field. Derive the count for a specified flag in [Theorem H and its corollary](prescription.tex). Check independence of the exterior squares in the simultaneous prescription and the restriction to admissible products in the density. The twisting primes enter the conductor with exponent two. Compare the [squarefree examples](squarefree.tex) and [lifting results](lifting.tex) with the hypotheses of the prescription. General semistable prescription remains open.
- [ ] **20. Audit the higher pairing comparison, gluing and uniformity in conductor order.**
  - In [Theorem H](prescription.tex), check the adjoint, ambiguity of the orthogonal lift and Morgan's local coboundary terms at every excluded prime. Verify that earlier forms on both twists omit the latest quadratic factor. Translation of the enlarged tuple must preserve these forms and reverse the selected sign on the restriction of scalars. Take each conductor limit before enlarging the prime set.
  - For zero wedges verify the self-dual code on the enlarged list of graph curves, the auxiliary lines, the local conditions at added vertices and the change to a fixed reference twist, including conditions at reference primes.
  - In [P14](P14.tex), check the restriction \(s\ge j\) for exactly \(s\) twisting primes at pairing order \(j\), uniformity as the pairs move, the common abelian subgroup for the two Frobenius classes, the local comparison at the reference prime and cancellation of the exceptional character at the central commutator across paired classes.
  - In P14.a check inertia at nonshared primes despite the shared reference prime, the passage to a quotient of a subgroup of the proposed field group and the variable omitted from each weight after every Cauchy–Schwarz reduction.
  - Compare the [shared-plane relations](shared-planes.tex) and [cube identities](cubes.tex) with the hypotheses on survival before inferring higher zero-sum dependencies. Distinguish the [prime-pair law](prime-pairings.tex) from the conditional individual laws in [octic spins](spin.tex) and [the shorter construction](saving.tex). The unconditional individual prime-twist distribution remains open.

### Scope of the checks

The 111 internal descents test the four-cycle table through the first pairing. Check separately the marked radicals, the isogeny on four-torsion, orthogonal reduction on 64 forms, inertia differences through five pairs and graph gluing through five vertices. The higher pairings on curves and their conductor distribution need a proof review beyond these finite checks.

Review [uniformity in growing dimensions](growing.tex), the short-sum hypotheses and the [integral action](actions.tex) separately.
