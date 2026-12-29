# Literature and proof boundary

Reviewed 29 December 2026. The question is whether one fixed half-integral
weight form, one moving prime and one squarefree coefficient per coordinate
can give every labelled binary linear code with its uniform law. The pool
is chosen before the code. Its cardinality and the maximum number of factors
are separate minimization problems. The paper addresses readers in coding
theory and arithmetic, with the finite argument separated from the arithmetic
proof of its input.

## Closest comparisons

* A. Smith, *The congruent numbers have positive natural density*,
  arXiv:1603.08479v2, Theorems 2.1–2.2, Table 2 and the proof of Theorem 1.2.
  This is a particularly close precedent for converting arithmetic parity
  formulas to determinants. The congruent-number curve has full rational
  2-torsion. The matrices use prime symbols and depend on residue cases.
  Here the residual image is the full symmetric group on three letters.
  We need one alternating matrix compatible under deletion, a normalized
  coefficient identity for each even principal submatrix and a uniform
  fresh column even under fixed congruences. The determinant idea alone
  does not imply any of these simultaneous assertions.
* Cameron, *The random graph*, arXiv:1301.7544, Sections 1.1–1.2. The
  construction on primes 1 modulo 4 realizes finite extensions by prescribing
  quadratic residues. This gives a model for the graph argument. In that
  example a progression can fix the old adjacencies. Here a nonabelian
  extension leaves all patterns available in compatible progressions.
* D. Choi, *Distribution of integral Fourier coefficients of a modular
  form of half integral weight modulo primes*, arXiv:0704.0012v1, Theorem 1.
  For an integral form of weight lambda plus one half with real character,
  a prime at least five and a nonzero coefficient modulo that prime at a
  coprime positive index, the theorem gives a distribution or finite
  square-class alternative after applying a theta operator. The modulus,
  common prime and joint law in our problem are different.
* Alon, Bishnoi, Das and Neri, arXiv:2305.15297v1, Definition 2.6 and
  Theorems 2.8–2.11. The equivalence of nondegenerate minimal codes and
  strong blocking sets, and the linear existence estimate, are known.
  Chubenko and Kurz, *Divisible minimal codes*, arXiv:2312.00885v3,
  Section 4 and Table 2, record the small binary lengths including six
  and nine. The step needed here is to force spanning columns from every
  realizing graph, including vertices on which all the desired rows vanish.
  A systematic blocking set then realizes the same number of vertices.
  The maximum-weight lower bound and paired-triple construction solve a
  separate cost problem. Minimality of a code alone imposes no such cost
  on the size of an induced submatrix.

## Arithmetic inputs audited before drafting

* Wiles, *Modular elliptic curves and Fermat's Last Theorem*, Theorem 0.4,
  supplies modularity of the semistable curve. Twists are modular by
  twisting its newform. Voight, *Quaternion Algebras*, author edition
  1.0.7u, Theorem 25.1.1, supplies the definite maximal-order mass with
  unit weights divided by two. The explicit right ideal enumeration and
  two simultaneous rational eigenspace tests are finite computations.
* Pacetti and Tornaría, arXiv:math/0606578v1, Propositions 1.10–1.11,
  use right orders for left ideals. Conjugation converts the convention.
  Their degree test applies to the vector with entries divided by unit
  weights. Cai, Shu and Tian, *Explicit Gross–Zagier and Waldspurger
  formulae*, Theorem 1.2, pp. 2525–2527, uses conductor one here,
  no common level and discriminant prime, and the nonsplit set consisting
  of 431 and infinity. We checked the two embedding orbits at 431 and
  the stabilizer at discriminant −3. The square of the class sum comes
  with the inverse square of the unit index. Taking the ratio at −3
  eliminates the absolute period and the norm of the line.
* Mazur and Rubin, arXiv:0904.3709v3, Lemmas 2.10–2.11 and 3.5.
  Unramified good reduction suffices even at two. At 431 one uses odd
  discriminant valuation and at the real place negative discriminant.
  Klagsbrun, Mazur and Rubin, arXiv:1111.2321v4, Theorem 3.9 and
  Lemmas 5.2, 5.4 give parity for a single change and the common local
  quadratic form. Merely knowing that each ramified line is transverse
  would leave two choices. Lenstra, *The Chebotarev Density Theorem*,
  Theorem 3.1, gives natural density in the finite Galois compositum.
* Greenberg, arXiv:math/9809206v1, pp. 14–15, identifies the ordinary
  quotient by reduction. Milne, *Arithmetic Duality Theorems*, second
  edition, I.2, I.3.2, I.4.10 and I.5.1, and Nekovář, *Selmer complexes*,
  Sections 4.2, 5.7.1.6–7 and Lemma 8.1.5, cover the duality, real places,
  Euler characteristics and trace in Shapiro. The local corrections,
  their compatibility under corestriction, and exact specialization of
  the auxiliary complex need separate arguments in this application.
* Kato, Astérisque 295 (2004), Sections 14.1, 16.2, 17.1–4 and 17.13.
  Theorem 17.4(2) applies at ordinary primes away from height-one primes
  containing the residue characteristic. Its proof explicitly accounts
  for errors killed by two in (17.13.1). Part (3) excludes two. The proof
  here obtains integral information by matching both degrees and proving
  the absence of a factor of two separately on both sides. A scalar
  ambiguity in the period is harmless only in the rational divisibility.
* For comparison, Burungale and Tian, arXiv:2611.11566v2, Theorem A,
  infer nonvanishing from zero 2-primary Selmer corank. We need the
  valuation including the finite group. Yan and Zhu, arXiv:2412.20078,
  impose an odd ordinary prime in their setting. Neither is used.
  Smith, arXiv:2207.05143v2, Theorem 1.1, treats moments over
  discriminant-ordered cyclic extensions. Averages over all twists
  do not supply joint laws with the same prime in every coordinate.

## Several moving primes

The maximal-minor interpretation for a binary matroid is already a
consequence of the matching law. The nonzero scalar in the binary
field is unique, so basis indicators are Plücker coordinates. Section 7
keeps every minor on the same matrix and identifies the simultaneous
2-Selmer dimensions, with a correction when the moving vertices have
edges. The matrix alone has a product law with arbitrary independent
bounds. Iteration of Theorem 2.1 gives the joint law in successive
limits. Theorem 7.4 needs a further estimate for a common bound.

* J. Pan and Y. Tian, arXiv:2503.21462v1, Theorem 2.8 and the start
  of its proof, give a corank formula in a fixed local equivalence
  class of twists of a curve with full rational 2-torsion. They use
  Rédei matrices. Here a transposition contributes one coordinate,
  and the same two sets of primes control every submatrix.
* A. Smith, arXiv:2207.05674v2, Theorem 5.2, Proposition 5.5 and
  Sections 5.1–5.2, treats bilinear symbol distributions. The second
  moment uses nontrivial products of modified characters for distinct
  primes. Section 7 follows the strategy of taking a high power,
  grouping products of prime ideals and completing a second moment.
  It supplies a periodic estimate for the cubic field and includes
  the fixed places in the modulus. The joint image from Section 6
  proves character separation.
* J. S. Milne, Algebraic Number Theory 3.08, Theorem 4.3 and its proof,
  supplies the ideal-class bound in degree three with one complex pair.
  Class Field Theory 4.03, V.3.5 and V.5.3, with the reciprocity proof
  in VII.8, gives surjectivity of the Artin map and triviality on
  principal idèles. Local squareness for the modulus 8 times 431
  times the variable prime controls all places of possible finite
  ramification. Positivity at the real place and class number one
  ensure a nontrivial character remains nontrivial on the residue
  classes of generators.
* The densities concern fixed matrix sizes and fixed progressions.
  The rank profiles come from one matrix, so they cannot be prescribed
  independently. No common-bound law for growing dimensions or
  general conductor-ordered family is inferred.

Searches covered binary matrices and matroids, simultaneous Selmer ranks,
bilinear symbol estimates, modular forms and binary codes, theta series and weight
enumerators, coefficient congruences, parity of central values and graph
determinants, governing fields for Selmer ranks, prime realizations of the
random graph, ordinary main conjectures at two, minimal codes and strong
blocking sets. Version and correction searches included Kato's ordinary
divisibility and the congruent-number determinant formula. No correction
changing the cited inputs was identified. The comparisons are limited to
the statements inspected. They establish neither priority nor completeness
of the search. No general Birch–Swinnerton-Dyer formula is an input.
