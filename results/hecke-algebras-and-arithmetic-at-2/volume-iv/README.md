# Hecke Algebras and Arithmetic at 2. Volume IV. Randomness and Extremes in Arithmetic Families

[Read Volume IV](volume-iv.pdf) · [TeX](main.tex) · [Series](../README.md) · [Metadata](metadata.json)

Two twisting primes agree at the first pairing. At the second, the same plane survives for one and disappears for the other. How often can an entire subspace survive? Chapters 1–6 construct the pairings, Chapters 7–11 study how their labels vary and Chapters 12–15 count the surviving subspaces and exact groups.

For the 16-Selmer threshold and its Poisson law, read Chapters 4–6 and 11–13. Chapter 14 studies exact groups of type (8,8). The individual prime law and the one-prime saving in Chapters 8–9 use a short character sum hypothesis. Volume III supplies the graph construction. Chapter 5 proves the general calculation with two relaxed primes before overlapping supports are introduced.

Build this volume from this directory with `python3 ../build.py --article IV`.

## Contents

- [Introduction](introduction.tex)
- [1. Arithmetic graphs and Selmer kernels](kernels.tex)
- [2. Simultaneous Cassels–Tate pairings](pairings.tex)
- [3. Prescribing higher primary groups](prescription.tex)
  - [Graphs on marked Tate–Shafarevich groups](marked-graphs.tex)
- [4. Second pairings and shared Selmer planes](prime-pairings.tex)
  - [Higher pairings on shared Selmer planes](shared-planes.tex)
- [5. Higher reciprocity on cubes](cubes.tex)
  - [Reading two relaxed primes at arbitrary precision](relaxed.tex)
- [6. Reciprocity with overlapping prime supports](overlap.tex)
- [7. Growing Selmer graphs](growing.tex)
  - [The twenty-ninth twist](growing.tex) gives a six-dimensional example of [partial survival](../../../research/arithmetic/HECKE_PAIRING_FIELDS.md#what-the-other-36-twists-tell-us).
- [8. Prime twists and octic spins](spin.tex)
- [9. Saving a twisting prime](saving.tex)
- [10. Hidden arithmetic in randomly labelled graphs](hidden.tex)
- [11. Changing the origin of a Selmer pairing](origin.tex)
  - [Choosing a mark after observing a row](fixed-marks.tex)
- [12. The largest surviving Selmer subspaces](extremes.tex)
- [13. The 16-Selmer threshold and its Poisson law](sixteen.tex)
  - [The first dependent space and the critical count](critical.tex)
- [14. Counting exact primary groups in a cube](counting.tex)
  - [Two marked primes on the same cube](two-marks.tex)
- [15. Every lifting history at fixed height](histories.tex)
- [P14 · Theorem H and the limits of prime labels](P14.tex)

For fixed directions and a moving common twist, [Theorem 7.4](growing.tex) gives the full-trace test, the polynomial law including partial survival and the minimum Galois degree for the highest coefficients. For the two marks 19417 and 2393 in Chapter 14, on survival and with at least three moving primes, the sum is the only information a fixed field can recover about the four third bits. The field needs degree at least 3,145,728. In (T4) the waiting times after simultaneous survival to height d+1 have independent geometric limits on every fixed d-dimensional cube satisfying the test.

## Proof sources

- [Marked isometries and graph completions](../../../research/arithmetic/HECKE_GRAPH_REALISATION.md)
- [Every fixed height](../../../research/arithmetic/HECKE_LIFTING_UNIVERSALITY.md)

- [Prime-level depth from the cubic field](../../../research/arithmetic/HECKE_PRIME_DEPTH.md)
- [Minimum Galois degrees for pairing differences and translated cubes](../../../research/arithmetic/HECKE_PAIRING_FIELDS.md)
- [Second Cassels–Tate pairings on primes and their products](../../../research/arithmetic/HECKE_PRIME_PAIRING.md)
- [Shared Selmer planes at higher lifting steps](../../../research/arithmetic/HECKE_SHARED_PLANES.md)
- [Higher reciprocity on a cube of quadratic twists](../../../research/arithmetic/HECKE_PAIRING_CUBES.md)
- [Selmer graphs and surviving cubes in growing dimension](../../../research/arithmetic/HECKE_GROWING_PAIRINGS.md)
- [The individual second pairing as a spin](../../../research/arithmetic/HECKE_PRIME_SPIN.md)
- [Saving a twisting prime in higher descent](../../../research/arithmetic/HECKE_PRIME_SHORTER.md)
- [Overlapping prime supports](../../../research/arithmetic/HECKE_OVERLAPPING_CUBES.md)
- [Hidden arithmetic in shuffled graphs](../../../research/arithmetic/HECKE_SHUFFLED_GRAPH.md)
- [Changing the origin](../../../research/arithmetic/HECKE_SELMER_ORIGIN.md)
- [The threshold and the critical law](../../../research/arithmetic/HECKE_EXACT_SIXTEEN.md)
- [Exact groups of type (8,8)](../../../research/arithmetic/HECKE_EIGHT_COUNT.md)
- [Simultaneous stopping and the four-way constraint](../../../research/arithmetic/HECKE_TWO_MARKS.md)
- [Detecting exceptional fixed primes](../../../research/arithmetic/HECKE_FIXED_MARKS.md)
- [The critical window for a sparse basis](../../../research/arithmetic/HECKE_SPARSE_BASIS.md)

## Computations

[Computational index](../computations-index.pdf) · [Replay package](../computations.zip) · [References](bibliography.tex)

## Review

Check the [two graph constructions](marked-graphs.tex) separately. The edgeless first graph supplies the basis. The second gives the leading alternating matrix. Command 136 checked 35,063 leading graph and ambient size pairs and 576 marked isometries for each of three pairs of plane orders.

In [Chapter 15](histories.tex), check the carry on each surviving set, the tail restriction on the joint law, the small-displacement estimate on the whole cube and the fixed-height quantifier. Command 137 checks 129,024 binomial identities, 288 changes of carry and 72 fibre ranks. Its finite model moments are illustrations. In [Chapter 8](spin.tex), distinguish the fixed-divisor power saving from the still needed cancellation on the large conductors. Command 138 checks 15,263 ideal and cutoff triples and nine Selberg squares. Neither computation tests the asymptotic error estimates.

Current revision supported by the Hecke research notes and dependency graph. Independent proof replay, blind reading, formal verification and external review remain outstanding. See the [series review index](../README.md#review).

- [x] **21. Verify the simultaneous first pairing and the count for a specified flag.**
  In [Theorem G](pairings.tex), check the square primitives, shared exterior relations and minimality relative to the marked field. Derive the count for a specified flag in [Theorem H and its corollary](prescription.tex). Check independence of the exterior squares in the simultaneous prescription and the restriction to admissible products in the density. The twisting primes enter the conductor with exponent two. Compare the [squarefree examples](../volume-v/squarefree.tex) and [lifting results](../volume-v/lifting.tex) with the hypotheses of the prescription. General semistable prescription remains open.
  **Internal check.** For Theorem G, the invariant quadratic refinement kills the square tensors. The remaining ambiguity factors through the quadratic field compositum and sums to zero on admissible products. The commutators span the dual of the sum of exterior squares, proving minimality over the marked field. The local hypotheses in [Morgan, Lemma 2.8 and Proposition 3.3](https://arxiv.org/pdf/2309.02374#page=10) hold at the fixed places by local squareness and at new primes by the three-cycle condition. The surjection to the finite abelian label group meets [Bellaïche–Soundararajan, Theorem 6](https://arxiv.org/pdf/1508.02095#page=6). Conductor grows by the square of the multiplier. The two opposite planes contribute the wedges \(13,24\), and the cycle contributes a third independent wedge \((e_1+e_3)\wedge(e_2+e_4)\). The flag count divides the number of nonsingular forms on the quotient by the number of alternating forms on the surviving space. Independence persists on subspaces. This checks the deduction from H. Its analytic estimates are still under review in item 20. The squarefree constructions in V use a different local problem.
- [x] **20. Audit the higher pairing comparison, gluing and uniformity in conductor order.**
  - In [Theorem H](prescription.tex), check the adjoint, ambiguity of the orthogonal lift and Morgan's local coboundary terms at every excluded prime. Verify that earlier forms on both twists omit the latest quadratic factor. Translation of the enlarged tuple must preserve these forms and reverse the selected sign on the restriction of scalars. Take each conductor limit before enlarging the prime set.
  - For zero wedges verify the self-dual code on the enlarged list of graph curves, the auxiliary lines, the local conditions at added vertices and the change to a fixed reference twist, including conditions at reference primes.
  - In [P14](P14.tex), check the restriction \(s\ge j\) for exactly \(s\) twisting primes at pairing order \(j\), uniformity as the pairs move, the common abelian subgroup for the two Frobenius classes, the local comparison at the reference prime and cancellation of the exceptional character at the central commutator across paired classes.
  - In P14.a check inertia at nonshared primes despite the shared reference prime, the normalisation in the compositum with an arbitrary observation field, the lower bound with arbitrary old forms in the top left block, and the equivariant splitting for attainment and the variable omitted from each weight after every Cauchy–Schwarz reduction.
  - Compare the [shared-plane relations](shared-planes.tex) and [cube identities](cubes.tex) with the hypotheses on survival before inferring higher zero-sum dependencies. Distinguish the [prime-pair law](prime-pairings.tex) from the conditional individual laws in [octic spins](spin.tex) and [the shorter construction](saving.tex). The unconditional individual prime-twist distribution remains open.
  **Internal check.** The adjoint composite is multiplication by two. Orthogonality to the kernel removes the ambiguity in the lift by [Morgan–Smith, Theorem 1.3](https://arxiv.org/pdf/2103.08530v3#page=5). At the reference prime the local coboundary calculation in [Morgan, (3.5)–(3.6)](https://arxiv.org/pdf/2309.02374#page=10) also accounts for the ramified term. Both old indicators omit the new pair. Translation reverses the cross term. In the zero-wedge construction the auxiliary rows span the annihilator of the prescribed line, order-three primes preserve the old local conditions and doubling the Gram data permits self-dual extension.
  - P14 uses \(j-1\) small primes and one large prime. The bounded lists and logarithmic discriminant estimate give uniformity via [Thorner–Zaman, Theorems 1.4 and 3.1](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-p.pdf). The two classes use the same abelian subgroup. Uniqueness under conjugation makes the exceptional character trivial on their central commutator. Each residual weight omits a coordinate. In P14.a nonshared inertia gives the individual shears. Over the compositum the old form can only increase the minimum rank, attained by the equivariant splitting. The plane and cube identities require survival. The archive checks covered 28 products, 1,099 graphs and 14,068 auxiliary lines. They do not prove uniformity or the short character sum needed for individual primes.

### The part used in the prescribed tower

[Volume V, Chapter 4](../volume-v/kummer.tex) proves the successive prime assertion used in [Chapter 11](../volume-v/characters.tex). It uses the commutator calculation in G, the adjoint calculation (*) in H and translations (**) in successive prime limits. An internal check of this route imposed pairwise square conditions on the moving primes. After a difference at distinct primes both become fixed square tests for the remaining primes. This keeps Morgan’s local triviality hypothesis at every differenced place. It does not check the conductor-order estimates, the unrestricted correction or the zero-wedge arguments. The independent reviews above remain open.

### The absolute degree calculation

[Proposition P14.1](P14.tex) distinguishes the two problems of reading a first form and reading a difference of two second forms. On a plane the minimum degrees are 192 and 6144. The proof uses fixed lifts because the coordinate-sum kernel is the isotropic diagonal. Its use of Morgan's local formula includes the quadratic correction at each fixed prime. The [finite group calculation](../../../research/arithmetic/HECKE_PAIRING_FIELDS.md#finite-control-on-one-plane) tests all 35 normal quotients before adding the old auxiliary quadratic labels. This internal check does not address the distribution of an individual second bit. The degree argument needs only the algebraic comparison at step two and fixed-field Chebotarev.

### Scope of the checks

At the [original origin](../../../research/arithmetic/HECKE_SELMER_ORIGIN.md#what-remains-at-the-original-origin), check the arbitrary singleton label in the completion step and the truncation for both parities of the row set. For [prime isolation](../../../research/arithmetic/HECKE_PRIME_SPIN.md#a-fixed-divisor-test-for-prime-spins) check complete means at unique prime factors, coprimality in the Selberg square, the product interval and the cutoff identity (8d). In (14)–(16) check the fixed fields, the degree-one multiplicities and the uniform error for all retained rows. The fixed-divisor little-oh improvement for individual primes and the quantitative bound (15) for the table remain open.

For [Chapter 11](fixed-marks.tex) check uniformity in the number of probes and conditioning on their quadratic symbols. In the [fixed-mark note](../../../research/arithmetic/HECKE_FIXED_MARKS.md), check the replacement of the completion prime and the likelihood estimate conditional on the singleton signs. The prescription of a finite row allows the mark to change. Excluding a persistent discrepancy uniformly for all eligible marks up to the cutoff uses the short character sum hypothesis (C).

For [the critical width](../../../research/arithmetic/HECKE_SPARSE_BASIS.md) the first transition concerns the weighted count of zeros. The second test searches over both a block and a nonzero vector in it. The bound attained by the row for 2393 uses synthetic singleton labels. It does not establish that the arithmetic labels have this bias.

For [Chapter 14](two-marks.tex) distinguish the law for a common product with two fixed primes from the law of a whole table after choosing marks at random. The two fixed twists both give type \((8,8)\) with limiting frequency \(1/16\) once at least three primes move in the stated range. The four-way answer depends on the mixed bit. For \(19417,2393\) the value \(1/128\) follows from two first pairings over the quadratic field of discriminant 2393. The rank-zero leading term hypothesis (BSD0) still enters the interpretation of the [finite test](../../../research/arithmetic/HECKE_FIXED_MARKS.md). A perfect run on a selected sample gives no conclusion about persistent bias.

The 111 internal descents test the four-cycle table through the first pairing. Check separately the marked radicals, the isogeny on four-torsion, orthogonal reduction on 64 forms, inertia differences through five pairs and graph gluing through five vertices. The higher pairings on curves and their conductor distribution need a proof review beyond these finite checks.

Review [uniformity in growing dimensions](growing.tex), the short-sum hypotheses and the transition from finite graphs to arithmetic densities separately.

The new finite checks cover the overlap calculation, shuffled labels, quadratic tables, small threshold examples and the exact count (2,592 surviving small columns out of 10,368). Review the growth range, factorial moments, the order of the prime and dimension limits and the discrete and Gaussian terms in Chapter 14 separately.
