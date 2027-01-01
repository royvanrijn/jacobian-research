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

## Boolean formulas and nonlinear codes

Reviewed 1 January 2027. Corollary 7.5 applies a classical determinant
construction to Theorem 7.1. The proof of Theorem 7.6 also uses two
families of monomials. Both arguments are given in full.

* L. G. Valiant, [*Completeness classes in algebra*](https://doi.org/10.1145/800135.804419),
  STOC 1979, 249–261. In the [conference paper](https://sites.math.washington.edu/~billey/colombia/references/valiant.completeness.1979.pdf)
  the projection convention on p. 250 allows constants and variables.
  Theorem 1 on p. 251 states the formula-size-plus-two bound. Its proof
  represents addition and multiplication by parallel and serial paths,
  then uses cycle covers. Proposition 2 on p. 252 treats Boolean formulas
  on the cube. Over the binary field XOR is addition and negation adds
  one. We allow all affine entries and take a cofactor. This counts only
  binary AND gates in the order bound. The characteristic restriction
  in the later permanent argument plays no role.
* B. Grenet, E. Kaltofen, P. Koiran and N. Portier,
  [*Symmetric Determinantal Representation of Formulas and Weakly Skew Circuits*](https://arxiv.org/pdf/1007.3804v4),
  Section 1.2, pp. 4–5, point out that combining parallel edges in
  the addition step can create sums of labels. Those sums are affine
  here. We use a general square minor and need no symmetric
  representation theorem.
* A. Boralevi, J. van Doornmalen, J. Draisma, M. E. Hochstenbach
  and B. Plestenjak, [*Uniform determinantal representations*](https://arxiv.org/pdf/1607.04873v1),
  Proposition 5.2 and proof, pp. 10–11. For two polynomial spaces
  connected to 1 whose products times affine forms span the required
  polynomials, the construction gives order equal to the sum of their
  dimensions minus one. Theorem 1.3 fixes the number of variables and
  lets degree grow. Here the number of input bits grows. The two trees
  exploit idempotence on the binary cube and a change of variables
  confined to path sums. There is no claim of a formal polynomial
  identity after multilinear reduction without imposing the field
  equations.

The arithmetic step uses the full uniform law of the cross adjacencies.
No prescription of moving edges or common-bound cancellation estimate is
needed. The cost lower bound tests all truth tables as columns of one
code, allowing arbitrary labels and extra free bits. Its scope is one
affine subspace and one fixed minor per reading, with unrestricted word
length. Searches for affine determinants, Boolean functions, branching
programs and coding by modular-form coefficients do not establish priority.
Prime heights and the density cost of selection are separate problems.

## Gray images and prime costs

Reviewed 1 January 2027 for Sections 7.6–7.7. The code names and
parameters are classical. The paper derives the costs for matrices of
prime adjacencies and gives its own distance comparisons at length 16.

* [Sloane's introduction](https://neilsloane.com/doc/Z4.html) gives
  the cubic lift, the zero-sum column and the Gray sequence 00, 01,
  11, 10. For the generator and family identifications see Hammons,
  Kumar, Calderbank, Sloane and Solé,
  [*The ℤ₄-linearity of Kerdock, Preparata, Goethals and related codes*](https://arxiv.org/abs/math/0207208v1).
  In the [full text](https://arxiv.org/pdf/math/0207208v1) equations
  (14)–(15) and Theorem 1 give the Gray isometry, up to interleaving
  the two halves. We reduce the first matrix of (51) on its first
  four columns. Theorem 12 identifies its image. The integer carry
  in (8) applies also to dependent generators or order-two rows.
* For odd d at least three, with n equal to 2 raised to d, (49)–(50)
  and Theorem 10 give the quaternary Kerdock construction of rank
  d+1, binary length 2n and distance n minus 2 raised to (d−1)/2.
  Theorem 14 concerns the Gray image of its quaternary dual of rank
  n−d−1, at distance six. For d at least five, Theorem 15 distinguishes
  that image from Preparata's original code by the span. Theorem 7.8
  needs only the residue columns of (49). Its hypotheses allow other
  lifts without making the same distance claims.
* F. I. Solov'eva, [*Minimum weight bases for quaternary Reed–Muller codes*](https://doi.org/10.33048/semi.2021.18.103),
  pp. 1362–1363, discusses binary minimum-weight bases by the Plotkin
  construction around Corollary 1. Our induction needs an additional
  bound on the number of rows through each coordinate. It keeps two
  lists of unused pairs and proves that bound directly.
* M. Kumar, [*A quadratic lower bound for homogeneous algebraic branching
  programs*](https://eccc.weizmann.ac.il/report/2017/028/revision/1/download/),
  Lemma 3.9 on p. 13. The statement assumes a homogeneous polynomial
  represented as a determinant of affine forms. The proof fixes a
  kernel vector at zero. The same equations apply at a Boolean zero
  under pointwise equality. We combine them with the polar rank and
  the independent high digit. The characteristic restrictions for
  later applications in Kumar's paper are unnecessary here.
* H. Cohn and Y. Zhao, [*Energy-minimizing error-correcting codes*](https://arxiv.org/abs/1212.1913),
  Table I and Section II. The table gives the Nordstrom–Robinson
  distances. We use the binary Krawtchouk convention of (1). The
  degree-four bound after parity extension is proved by expanding
  the polynomial and summing squares directly.

These comparisons do not establish priority. The arithmetic construction
preserves the given binary words. Strict improvement over the linear
bound at length 16 comes from the octacode itself. At this length the
all-code bound leaves no room for an increase in size at distance six.

## Minimal lengths and the complement coset

The comparison fixes the edition of [Chubenko and Kurz, Section 4,
Table 2](https://arxiv.org/html/2312.00885v3#S4). These are the
unrestricted binary lengths, with no divisibility hypothesis. The
first nine are exact. The dimension-ten upper witness is the left
matrix on [p. 17](https://arxiv.org/pdf/2312.00885v3#page=17) with
its identity block moved to the front. The paper includes the columns
and checks the spanning condition directly.

For each lower endpoint b the table below records the upper bound on
the ordinary binary linear distance at length b+1 and dimension k+1
as returned by [Grassl's tables](https://www.codetables.de/) on
29 December 2026. A value strictly below k rules out b. The two
rows marked by the last column's reference to Proposition 2 use the
stronger published exclusion below. The updated intervals retain
the upper endpoints of the specified edition.

| k | b | Ordinary parameters | Distance upper bound | Updated interval and input |
|---:|---:|---:|---:|:---|
| 1 | 1 | 2, 2 | 1 | 1 |
| 2 | 3 | 4, 3 | 2 | 3 |
| 3 | 6 | 7, 4 | 3 | 6 |
| 4 | 9 | 10, 5 | 4 | 9 |
| 5 | 13 | 14, 6 | 5 | 13 |
| 6 | 15 | 16, 7 | 6 | 15 |
| 7 | 20 | 21, 8 | 8 | 20 |
| 8 | 24 | 25, 9 | 8 | 24 |
| 9 | 26 | 27, 10 | 9 | 26 |
| 10 | 28 | [29, 11](https://www.codetables.de/BKLC/BKLC.php?q=2&n=29&k=11) | 9 | 29 by Proposition 4.3 |
| 11 | 31 | [32, 12](https://www.codetables.de/BKLC/BKLC.php?q=2&n=32&k=12) | 10 | 32–35 by Proposition 4.3 |
| 12 | 34 | [35, 13](https://www.codetables.de/BKLC/BKLC.php?q=2&n=35&k=13) | 11 | 35–38 by Proposition 4.3 |
| 13 | 39 | [40, 14](https://www.codetables.de/BKLC/BKLC.php?q=2&n=40&k=14) | 13 | 40–43 by Proposition 2 and parity |
| 14 | 41 | [42, 15](https://www.codetables.de/BKLC/BKLC.php?q=2&n=42&k=15) | 14 | 42–48 by Proposition 2 directly |
| 15 | 45 | [46, 16](https://www.codetables.de/BKLC/BKLC.php?q=2&n=46&k=16) | 15 | 45–52 |
| 16 | 47 | [48, 17](https://www.codetables.de/BKLC/BKLC.php?q=2&n=48&k=17) | 16 | 47–56 |
| 17 | 51 | [52, 18](https://www.codetables.de/BKLC/BKLC.php?q=2&n=52&k=18) | 16 | 52–62 using the tabulated residual bound |

* For dimensions 10–12 the direct arguments use the all-ones word
  and, in even dimension, distinct columns. They exclude the required
  marked codes without reproducing Jaffe's general nonexistence
  results. The length-32 test uses dual weight counts. The other
  two use the common magnitude of the nonzero quadratic character
  sums. A possible zero column of the even subcode has its own case.
* S. Bouyuklieva and I. Bouyukliev, [Classification of Linear Codes
  by Extending Their Residuals](https://pmc.ncbi.nlm.nih.gov/articles/PMC7340893/),
  ICMS 2020, pp. 173–180, Proposition 2 on p. 179. Checked the full
  statement and the reduction to even codes of dual distance six.
  The authors report 209 inequivalent even [35,9,14] codes of dual
  distance at least three and no extension to [41,14,14]. We use their
  result without replaying the classification. Their Remark 1 on
  [40,13,14] is a different question. At dimension 14 the original
  minimum-weight inequality already suffices.
* The entry at length 52 and dimension 18 follows by taking a residual
  at weight 17. The last external input is the upper bound eight for
  [length 35 and dimension 17](https://www.codetables.de/BKLC/BKLC.php?q=2&n=35&k=17).
  Grassl attributes this to D. B. Jaffe, *Binary linear codes: new
  results on nonexistence*, 1996. We checked both entries and the
  residual argument. The cited preprint was unavailable for inspection.
  The dimension-17 conclusion is given explicitly subject to this
  input. The table check in the supplement does not prove that input.
* For k from 10 to 17, the ordinary distance upper bounds checked at
  the next lengths b+2 in dimension k+1 were 10, 11, 12, 14, 14, 16,
  16 and 17 respectively. These give no further exclusion by direct
  comparison. They do not establish that the revised lower endpoints
  are attainable.

The search covered binary minimal and intersecting codes, strong and
affine blocking sets, augmentation by the all-ones word, and the
individual ordinary parameters. The comparison measures changes to
one published table. It establishes no priority for the construction
or the bounds.

## Joint pool size and number of factors

Reviewed 30 December 2026. Section 4 of Chubenko and Kurz,
*Divisible minimal codes*, arXiv:2312.00885v3, gives the binary
lengths for dimensions five through nine used in Theorem 4.4.
In particular page 13 reports uniqueness for the minimal [15,6]
code and displays the generator used in `pools.py`. We take these
lengths and this classification as inputs. We have checked the
transcribed generator but have not rerun their classification.
The lower bound in dimension ten is Proposition 4.3. The two
exclusions of three independent lines use the shorter residual
codes in Appendix C.3 and do not require a list of the shortest
dimension-nine or dimension-ten codes.

For comparison, D. Bartoli and M. Borello, *Small Strong Blocking
Sets by Concatenation*, arXiv:2109.00584v2, Theorem 2.2, concatenate
an outer linear code over $\mathbb F_{q^k}$ with minimum to maximum
nonzero weight ratio greater than $(q-1)/q$ and an inner minimal
code of dimension $k$ over $\mathbb F_q$. The result is minimal.
For $q=k=2$ the inner simplex code gives line blocks. An information
set of the outer code provides independent lines. This supplies
examples for the sufficient condition. It does not decide which
shortest blocking sets have enough independent lines or which can
realize prescribed reading sizes. We make no priority claim for the
finite geometric exclusions or the general criteria.

## The next bit

Reviewed 30 December 2026. A second question requires the matching
parity to vanish for every prime. The next normalized bit then measures
a first Cassels–Tate pairing on a surviving plane.

* Morgan and Smith, *The Cassels–Tate pairing for finite Galois modules*,
  arXiv:2103.08530v3, Theorem 1.3, Example 1.4 and Definition 3.2.
  Apply the two successive multiplication-by-two maps with Kummer
  conditions. The radical on two-Selmer is the image of four-Selmer.
  The cochain definition requires a local cocycle lift.
* Poonen and Stoll, *The Cassels–Tate pairing on polarized abelian
  varieties*, arXiv:math/9911267, §6, Corollary 7. The obstruction
  vanishes for the origin divisor on an elliptic curve.
* Morgan and Smith, *Field change for the Cassels–Tate pairing and
  applications to class groups*, arXiv:2206.13403, Example 4.6 and
  §8.2, (8.2)–(8.4). The comparison of two twists on common inputs
  uses the induced module with Kummer condition over the quadratic
  extension. This also handles the bad place of the reference twist.
* Morgan, *Hasse principle for Kummer varieties in the case of generic
  2-torsion*, arXiv:2309.02374, Proposition 3.3 and (3.5)–(3.6).
  The proposition assumes no fixed vectors at the new ramified primes.
  Here the transpositions have a fixed line. The proof in Section 8
  instead uses local vanishing of the two classes being compared.
  Theorem 1.14 (Theorem 5.8) prescribes an admissible pairing with
  the two-Selmer space unchanged under its hypotheses. The coding
  construction needs a collection of auxiliary vertices cutting
  different planes, each preserving the restriction of one common
  form even after inserting the message prime. Lemma 8.3 proves
  this by comparing the local lifts in the two insertions.

The upper bound 3/4 is for unions of adjacency rows refined by
fixed congruences, with the three-coordinate parity code as witness.
The paper makes no optimality claim for the new pool or factor count.

## Selmer dimensions and complete two-primary groups

Reviewed 1 January 2027 for Theorem 7.9.

* R. van Rijn, [*Hecke Algebras and Arithmetic at 2*, Volume IV](https://doi.org/10.5281/zenodo.25601687),
  Theorems G and H. Checked the current statements in the sections
  on simultaneous Cassels–Tate pairings and prescribing higher primary
  groups, including the lifting rule before G and the fixed-factor
  count in the supplement to H. G treats a fixed finite list with a
  common symplectic marking of the two-torsion of image S₃. All added
  primes are good odd three-cycles. The product is locally square at
  the bad primes and at two. G preserves the marked spaces and
  translates the first forms by restrictions of one functional.
  H tests higher forms on wedges of nonzero sum with the earlier
  history fixed. It gives the same assertion through step h among
  products of exactly h primes. Our new check is the independence
  of the wedges in the common cohomology space, using the specified
  cells of the minors. The hypotheses do not permit taking a common
  growing bound for original primes and multipliers in this deduction.
* The radical and alternating properties use the Morgan–Smith and
  Poonen–Stoll results discussed above. A nonzero coefficient gives
  finite two-primary Selmer length via Proposition 5.1 and Theorem 6.1.
  Kummer then removes the rational rank, and the two-primary group
  has no divisible part. Alternation and nondegeneracy give equal
  pairs of cyclic factors.
* [PARI/GP, ellrank](https://pari.math.u-bordeaux.fr/dochtml/html-stable/Elliptic_curves.html#ellrank)
  describes the rank bounds and the two-part of the Cassels pairing.
  The curve has no rational two-torsion. The third component tests
  the rank of the first form. It cannot certify exponent eight on
  a plane whose first form vanishes.

The group law uses a further common twist. The unmultiplied coefficient
examples use no distributional theorem for higher pairings. None of
these conclusions determines the odd-primary part.
