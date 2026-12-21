# Reconstructing Hecke algebras at 2 by local equations and sign actions

[Manuscript](hecke-blocks.pdf) · [Guide](hecke-blocks.pdf#page=6) · [LaTeX source](main.tex) · [Evidence](#results-and-evidence) · [Replay](#reproduction-and-review)

Local Galois equations predict multiplication. Sign actions and descent
to weight two can show that every predicted dimension survives. Once
the upper and lower bounds meet, the comparison holds integrally.

## Reading the draft

- [Two characters at 354871](hecke-blocks.pdf#page=58) give two length-16 algebras. The same product has radical order two in one presentation and three in the other. The field argument identifies the product. The separate symbol computation checks the Hilbert functions.
- [Which primes detect the multiplication?](hecke-blocks.pdf#page=59) The two ranks differ at primes of density 4/17. The [general law](hecke-blocks.pdf#page=60) gives the least governing field and [recovers a norm bit](hecke-blocks.pdf#page=98) from a rank density.
- [Theorem A](hecke-blocks.pdf#page=37) compares the marked ring with the order after removing free signs. It requires a surjection, agreement in degree zero and a test for every generator of the graded relations in its own degree. The integral multiplication determines the defect.
- [Prime level](hecke-blocks.pdf#page=71) and [a repeated root](hecke-blocks.pdf#page=122) have the same fixed-mark algebra. Their lengths before fixing the marks differ. [Section 8](hecke-blocks.pdf#page=176) explains this difference and gives the prime-level defect.
- [Inert traces](hecke-blocks.pdf#page=77) form a principal ideal in the three reconstructed families. At 354871 the two characters attain maximal inert rank independently, each with probability \(15/16\) conditional on inertness.
- [Fourier support](hecke-blocks.pdf#page=79) gives the leading term for squarefree good indices and all indices. A single coefficient detects the largest exponent, for example `a_663` at 5791.
- [Changing level](hecke-blocks.pdf#page=108) includes two comparisons at 67. Corollary 7.3 treats crystalline points. Corollary 7.11 treats the full finite flat ordinary problem with the chosen unit.
- [One added prime](hecke-blocks.pdf#page=121) gives weak level raising without multiplicity one. [Theorem B](hecke-blocks.pdf#page=156) treats several primes, the integral images and residual multiplicity. [The sign corollary](hecke-blocks.pdf#page=159) retains a whole quotient on each sign.
- [The added signs](hecke-blocks.pdf#page=159) give exact simultaneous congruence exponent \(2^t\). The [change of level formula](hecke-blocks.pdf#page=161) gives identical residue-field Betti numbers on the full and new fibres at transvection primes.
- [Resolutions](hecke-blocks.pdf#page=161) give \(\beta_i=3^i\) throughout Theorem 5.2. The elementary, prime and 212651 cases give the same series after normalising by embedding dimension.
- [Theorem C](hecke-blocks.pdf#page=166) keeps the icosahedral system at 212651 fixed. Each added prime gives a mark and an independent ramified tangent. Both survive on the new quotient. The [two-prime argument](hecke-blocks.pdf#page=166) computes the last trace derivative by reciprocity.
- [Every Betti number at 212651](hecke-blocks.pdf#page=169) follows from the same formula. The two rings have \(4+2t\) generators and \(7+2t\) minimal relations.
- [Theorem D](hecke-blocks.pdf#page=185) determines the integral sign lattice after inert raises. The joint quotient by the sign lattices has a cyclic factor of order \(2^{t+1}\) for every nonempty set of \(t\) inert primes in the families of Theorems 3.2, 4.1 and 5.2.
- [Opposite root numbers](hecke-blocks.pdf#page=184) occur on a pair of lines over \(\mathbf Q_2\) at level 431q for a set of primes q of density 1/8. Each line has [Wiles defect two](hecke-blocks.pdf#page=188) on the q-new order. At [5603](hecke-blocks.pdf#page=189) the two global degrees are 108 and 87.
- [Two independent congruence depths](hecke-blocks.pdf#page=214) force both global degrees to grow at once while both completions stay \(\mathbf Q_2\). For each integer \(B\ge1\) a set of primes of density \(2^{-4B}\) gives both \(a_2\)-degrees greater than \(B\).
- [The Manin index](hecke-blocks.pdf#page=190) has 2-adic valuation one on the dimension-24 quotient at 431 and infinitely many quadratic twists. The affected block has one missing differential, detected by the first two Fourier coefficients.
- [Selmer ranks at scalar restriction](hecke-blocks.pdf#page=195) are unbounded under split level raising. A trace test modulo 4 recovers the connected line that selects between two consecutive ranks.
- [Graphs from ranks](hecke-blocks.pdf#page=197) realises any finite graph above 431. Two-prime ranks 0–1 give an edge and 2–3 a nonedge. The [four-cycle](hecke-blocks.pdf#page=200) uses 73, 79, 239 and 743.
- [Successive prime choices](hecke-blocks.pdf#page=201) give a joint law for the strict Selmer dimension and the global line. The mean strict group size tends to 3/2. The connected line of a particular eigenform is a separate input.
- [Rank zero after bounded extra ramification](hecke-blocks.pdf#page=203) retains a specified subspace of strict classes in the Tate–Shafarevich group. The [elliptic version](hecke-blocks.pdf#page=205) uses published nonvanishing. Two [explicit examples](hecke-blocks.pdf#page=206) have rank zero and two independent classes each.
- [Finite parity at a split raise](hecke-blocks.pdf#page=207) compares the connected and global lines using inertia depth. At [four levels](hecke-blocks.pdf#page=210) the winding symbols also give rank zero on the positive sign. At 15947 one ramified cubic orbit has positive sign but finite Selmer dimension one.
- [Semistable quotients with even Manin index](hecke-blocks.pdf#page=211) occur at infinitely many squarefree levels 8623q in distinct geometric isogeny classes. At [5603](hecke-blocks.pdf#page=212) a separate sign calculation gives an example of dimension 106.
- [How large is a typical block?](hecke-blocks.pdf#page=234) Uniform sampling centres the embedding dimension at log log X. Giving each block weight proportional to the guaranteed dimension doubles the centre. The sum of those guarantees has an explicit leading constant.
- [Appendix F](hecke-blocks.pdf#page=238) constructs an action on modular group cochains. The positive degree in its localised cohomology image comes from the central involution. Passing to the effective group removes this shift. The derived deformation comparison remains open.

## Revision and review

This revision starts from `673049664` on `main`. In §8.13 check
the torsion contribution before projection to the two new lines,
the integral reading of the second coefficient and the joint count
after the ray classes are fixed. The degree estimate concerns these
two lines. Single orbits for both entire sign spaces remain open.

In §8.12 check
the saturation of the image on cohomology, the two dyadic matrices
after division by two and the passage from one quadratic local factor
to a rational orbit. The local index contribution is exactly one.
Unbounded valuations of the global index remain open.

In §8.11 review
the integral trace order before reduction and the extension of the
Morgan–Smith obstruction test from units to all scalar multiples.
The finite Selmer correction at 15947 leaves ordinary corank parity
intact. The comparison is for eligible single split raises above 431.

Section 8.10
uses the Hamdar–Leung first moment and adapts Hua's five-prime
sieve to the raised newforms. Check the uniform square-argument
estimate and the old local conditions at the primes of the original
conductor. Corollary 8.10 gives an elliptic argument with the published
twenty-prime input of Hua–Huang. Two central values are enclosed by
integer bounds. The example using 79 and 113 is a twist of conductor
`431·79²·113²`. At `431·79·113` the strict calculation alone is verified.

The matrix of §§8.8–8.9 still needs review at the auxiliary primes
and in the reciprocity correction to the diagonal. Its transition
law uses iterated prime averages. The conductor-ordered distribution
and the connected lines for general sets of raised primes remain open here.

The proof in
§5.2.1 now serves both the Fourier calculation and the lower bound
for simultaneous signs. Check the action of the ordinary mark on
the scalar quotient and the independence of the rotation characters.
The polygon checker tests four inert primes in the field at 354871.
It does not compute new Hecke operators. Section 7 uses a single
integral matrix calculation for tame transvections. The new
resolution argument in §7.13 applies before changing level.
The finite resolution checks cover degrees through four at 212651
and on the full and new images at 5603.

Theorem D keeps the original Fricke sign and all added signs.
At composite level the individual original signs remain outside
the statement. The symbol checks at 5603, 15947 and 39221 measure
product ranks modulo two. The integral elementary divisors follow
from the proof.

Section 8.4
computes the Wiles defect on the two raised lines. The key checks
are that the mixed sign product survives on a regular
summand and that the integral cotangent module is killed by
two. Keeping both signs gives lengths 4 and 2. Fixing only the
added sign gives 3 and 1. The proof applies throughout the
unequal-pair case of Theorem 7.9.

Theorem E.3
counts cubic fields up to isomorphism and hence distinct residual
blocks. The two points to check are the uniform estimate for divisors
near the square root and the transfer from quartic counts to the
sign-weighted radical layers. The rank and length statistics are
written proofs. The second probability measure uses the guaranteed
dimension. The distribution of the actual length after removing
the free signs remains open. No blind or external review has been
performed for this edition.

Section 8.7
separates the local Kummer condition from the global line.
The cases at 431, 503 and 20623 use actual curves, with
connected lines checked by reduction and by inertia on halves.
The ranks follow by the written descent. For review, check the
integral recovery of the connected line at ramified coefficient
primes and the use of the original quadratic form in the diagonal
test of Section 8.8. Forcing a chosen connected line on a classical form
at the raised level remains open.

Section 8.6
compares the integral Hecke order and the Jacobian lattice.
The level-431 replay gives projector denominator exponents 1 and 3,
a quadratic order of discriminant valuation 7 and normalisation
index four at 2 for the full coefficient order. The two steps needing
expert review are freeness over the twist group ring via the
étale and de Rham quotient comparison, and the simultaneous
projection of the two elliptic lines. The proof uses Theorem 7.2.
As a separate internal check, full modular symbols give cohomology
exponents (1,1,3,3) at 431 and (2,2,4,4) at 3879. They do not
directly compute the Néron lattice.

The earlier calculation in Section 5.2.2
uses the prime-level normal form to count odd coefficients. At
431, 2351, 5791 and 10487 the field checks give the squarefree
indices 13, 377, 663 and 214555. The asymptotic is proved using
Bellaïche and Soundararajan, Theorem 7. The part to audit is
the identification of the ideal of nonunit prime operators and
the separation of the sign and dyadic factors at lower exponents.
No blind reading of this edition, external review or formal
verification has occurred.

Earlier checks at 354871 covered all 952 elements of the class
field group for both orbits inside the cyclic presentation.
The two-factor replay checked field inputs at 165783 and 67802599.
Earlier sign calculations over 431 gave 3, 3, 1, 1 at 5603 and
5, 5, 3, 3 at 15947. The two routes share a residual projector.
Earlier checks of Theorem C covered the base symbols at 212651,
both directions at 631 and 3319 and the excluded prime 3853.
Earlier internal checks at 431, 5603, 15947, 17671 and 39221
confirmed three-dimensional full socles. At 39221 the image new
at both added primes also has type three. At 17671 the image new
at 41 has type nine. These image identifications use Theorem B
and the one-prime lemma. Previous checks also covered the 7223
symbols, the independent cubic readings, arithmetic at 354871,
the level-67 theta identities, the seventeen icosahedral field tests
and the plus symbols at 17831.

Three points for a referee deserve particular attention.

1. Does the weight-lowering argument in Theorem 2.9 supply the entire coefficient algebra used in Theorem 4.1?
2. In Theorem C, check the use of a Frobenius lift in a possibly ramified compositum, the three local defects at each prime and the cancellation of inertia at 631.
3. Check the passage from inertia on the Tate lattice to the ordinary fixed-character sequence, then the order of the scalar and transvection cuts in Theorem B.

### Predictions and controls

The prediction at 17831 is recorded in `3b880b410`, at 546431 in `8fbe53198fe78e87e76c0198d414ca0725a309f8`, and at 59471 in `1287312c9`.
The [83591 prediction](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#prediction-at-83591) at `3bc0e35ce` concerns cubic vanishing. Its exact higher order used symbols.
The [97079 prediction](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#prediction-at-97079) at `809c50f47` and the [degree-24 test](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#a-reciprocity-test-through-degree-six) at `6b1ccca8a` gave lengths 28 at 97079, 28 at 7327 and 32 at 175547 before symbols. The length 36 at 17677 was explained retrospectively.
See the [six symbol tests](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#separate-symbol-checks), [prime-level controls](../../research/arithmetic/HECKE_PRIME_DEPTH.md#replay-and-limits) and [defects at 2351](../../research/arithmetic/HECKE_PRIME_DEPTH.md#two-defects-at-2351).

### Earlier internal review of Theorems 7.10–7.12

Three separate AI readers worked from the PDF at `4b68aff85` and
public references without the repository proofs or checkers. This was
an internal audit of those statements. It gives no review of §7.12 on multiplication chains or of the rest of the paper.

* **Theorem 7.10.** No blocking gap found. The audit checked the
  scalar kernel under strict conjugacy, finite flat binary
  subquotients, the ordered product and recovery of weight one.
  The text now distinguishes coefficient Frobenius from squaring
  the form, following [Wiese, §2](https://arxiv.org/abs/1102.2302).
  [Wiese, Corollaries 4.2 and 4.4](https://arxiv.org/abs/math/0612318)
  uses the full maximal ideal for multiplicity. The multiplicity
  implication from weight one needs that occurrence at 2.
* **Corollary 7.11.** A separate reconstruction checked the two
  resolvents and regulator estimates, the theta identity at 67
  and the relative symbol cuts at 212651. The dimensions were
  35443, 58 and 32, with eight independent binary sign products.
  The text spells out the factorisation and index at 67.
  Khare–Wintenberger supplies weight two. The symbol test
  at 212651 supplied the weight-one input in that version.
  Theorem 7.24 now gives a field argument as well.
* **Theorem 7.12.** The Hilbert reader checked the units, the two
  inertia rows, the crystalline lattice argument and the definite
  calculation with 672 orbits. The rank of the Fricke shift depends
  on the module. The reader found rank two by the permutation
  action. The retained checker recovers it from two good-prime
  rows. Rank one refers to multiplication on the regular special
  fibre. Both ranks rule out freeness. No identification of
  lattices is used.

## Results and evidence

The linked supporting proofs retain some references to the starting edition. The left column uses the current section numbers. In the text, Theorem 4.1 replaces the old general Theorem 13.1. Its cubic and one-factor consequences are 4.2 and 4.3. The old 12.1 and 12.3 become 2.9 and 2.7. The old Corollary 13.5 is split into 4.7 and 6.5.

| Sections | Argument | Reproducible part |
|---|---|---|
| 1–2 | [Residual sign criterion and its cubic specialisation](../../research/arithmetic/HECKE_ATKIN_LEHNER_FREENESS.md) | [Five theta series at 67 and auxiliary prime checks](../../research/arithmetic/hecke-slice-profiles/replay/check_sign_freeness.py) |
| 2, E | [Residual representations, higher weights and exact divisors](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md) | The failure of the implication in characteristic three uses the same polynomial at 67. |
| 3.1–3.2 | [Trace ring, flatness and local equations](../../research/arithmetic/HECKE_SLICE_PROFILES.md) | [Field rows, signs and relation ranks](../../research/arithmetic/hecke-slice-profiles/replay/check_sign_freeness.py) |
| 3.1–3.2, B.1 | The two matrices are dual to the local quadratic quotients | [Named operators and all products](../../research/arithmetic/hecke-slice-profiles/replay/check_opening_operators.py) · [4481](../../research/arithmetic/hecke-slice-profiles/data/replay/hecke_mod2_4481.json.gz) · [11321](../../research/arithmetic/hecke-slice-profiles/data/replay/hecke_mod2_11321.json.gz) |
| 2.4, 3.3–3.4 | [Twists, the dihedral quotient and the elementary case](../../research/arithmetic/HECKE_GENUS_AND_SLICES.md) | [Field examples](../../research/arithmetic/hecke-slice-profiles/replay/check_genus_splitting.py) |
| 5.1.1 | [Thirteen class characters at one prime](../../research/arithmetic/HECKE_COTANGENT_DIRECTIONS.md#certifying-large-embedding-dimension-by-residue-symbols) | [Integer certificate](../../research/arithmetic/hecke-slice-profiles/replay/check_prime_fourteen.py) |
| E.3 | [Statistics across cubic blocks](../../research/arithmetic/HECKE_COTANGENT_DIRECTIONS.md#statistics-of-the-sign-bound-and-the-radical-layers) | Cubic and quartic counts, written proof |
| 5, E | [Squarefree levels and prime-level cotangent directions](../../research/arithmetic/HECKE_COTANGENT_DIRECTIONS.md) | [Arithmetic examples](../../research/arithmetic/hecke-slice-profiles/replay/check_prime_directions.py) |
| 4.3 | [One higher cyclic factor](../../research/arithmetic/HECKE_ONE_CYCLIC_FACTOR.md) | [Field checks and a separate witness at 38519](../../research/arithmetic/hecke-slice-profiles/replay/check_one_cyclic_factor.py) |
| 3.5 | [Integral deformation comparison](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md) | Written proof |
| 7.2–7.4 | [Changing ramification at several primes](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#changing-ramification-at-several-primes) | [One-prime inputs](../../research/arithmetic/hecke-slice-profiles/replay/check_ramification_7.py) · [the level-67 coefficients for the square](../../research/arithmetic/hecke-slice-profiles/replay/check_sign_freeness.py) |
| 6.1, D | [Mixed power, integral comparison and tensor indecomposability](../../research/arithmetic/HECKE_MIXED_PRODUCT.md) | [field checker](../../research/arithmetic/hecke-slice-profiles/replay/check_field_26855.py) · [prediction](../../research/arithmetic/hecke-slice-profiles/data/pilot/prediction_26855.json) |
| 7.5 | [Integral sign control and dual restriction](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#integral-specialisation-and-dual-restriction) | At 37087 and 11 the sign controls the lattice but the dual unit class survives. |
| 7.6 | [Class characters and auxiliary primes](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#class-characters-and-auxiliary-primes) | [Class columns and sign primes at 37087 and 36191](../../research/arithmetic/hecke-slice-profiles/replay/check_separate_primes.py) |
| 6.1.1 | [Multiplication on the dihedral kernel](../../research/arithmetic/HECKE_MIXED_PRODUCT.md#multiplication-on-the-dihedral-kernel) | [Sextic field and abstract algebra checks](../../research/arithmetic/hecke-slice-profiles/replay/check_kernel_26855.py) |
| 4.1–4.2 | [Reconstruction for arbitrary dyadic class](../../research/arithmetic/HECKE_DYADIC_CLASS.md#reconstruction-in-every-position) | [Field-only calculation at 893751](../../research/arithmetic/HECKE_DYADIC_CLASS.md#a-mixed-dyadic-class-at-893751) |
| 6.2 | [Two cyclic factors](../../research/arithmetic/HECKE_TWO_CYCLIC_FACTORS.md) | [Field checks at 26855, 165783 and 231519](../../research/arithmetic/hecke-slice-profiles/replay/check_two_factors.py) |
| C.1 | [Lifting the zero at 231519](../../research/arithmetic/HECKE_TWO_CYCLIC_FACTORS.md#lifting-the-zero-at-231519) | [Projected finite system and one-unit norm test](../../research/arithmetic/hecke-slice-profiles/replay/check_lift_231519.py) |
| C.2 | [Reciprocity at 231519](../../research/arithmetic/HECKE_TWO_CYCLIC_FACTORS.md#reciprocity-at-231519) | [Reciprocity checker](../../research/arithmetic/hecke-slice-profiles/replay/check_reciprocity_231519.py) |
| 3.6 | [Completeness of the reciprocity tests](../../research/arithmetic/HECKE_TWO_CYCLIC_FACTORS.md#completeness-of-the-reciprocity-tests) | [Binary search for the two rows](../../research/arithmetic/hecke-slice-profiles/replay/synthesize_reciprocity_231519.py) |
| C.3 | [Full presentation at 231519](../../research/arithmetic/HECKE_TWO_CYCLIC_FACTORS.md#the-presentation-at-231519) | [Level readings and orientation](../../research/arithmetic/hecke-slice-profiles/replay/check_powers_231519.py) |
| 6.3 | [Recovering the dyadic restrictions](../../research/arithmetic/HECKE_TWO_CYCLIC_FACTORS.md#recovering-the-dyadic-restrictions) | [Matched fields and products](../../research/arithmetic/hecke-slice-profiles/replay/check_two_factors.py) |
| 4.4 | [Transfer from marked finite quotients](../../research/arithmetic/HECKE_DYADIC_CLASS.md#transfer-from-marked-finite-quotients) | The larger quotient uses two elementary abelian steps and the local map at 2. |
| 2.6 | [Opposite signs and the non-dihedral application](../../research/arithmetic/HECKE_COTANGENT_DIRECTIONS.md#common-reductions-of-opposite-signs) | [Level 127, both signs and the integral index](../../research/arithmetic/hecke-slice-profiles/replay/check_fricke_127.py) |
| 2.6, 5 | [Fricke quotient, normal form and conductor](../../research/arithmetic/HECKE_COTANGENT_DIRECTIONS.md#the-fricke-quotient) | [Fricke ranks and conductor quotient](../../research/arithmetic/hecke-slice-profiles/replay/check_index_two_tables.py) |
| 4.7, 6.3 | [Cyclic classification and its limit](../../research/arithmetic/HECKE_DYADIC_CLASS.md#geometric-classification-and-its-limit) | [Relative norm inputs](../../research/arithmetic/hecke-slice-profiles/replay/check_two_factors.py) |
| 5, B.4, D | [Prime-level depth, limitations and prediction](../../research/arithmetic/HECKE_PRIME_DEPTH.md) | [431, 2351 and 5791 fields](../../research/arithmetic/hecke-slice-profiles/replay/check_prime_depth.py) · [59471 field](../../research/arithmetic/hecke-slice-profiles/replay/check_59471_field.py) · [59471 symbols](../../research/arithmetic/hecke-slice-profiles/replay/check_59471_symbols.py) · [Stored sample](../../research/arithmetic/hecke-slice-profiles/replay/check_prime_sample.py) |
| 3.9 | [Dyadic contact](../../research/arithmetic/HECKE_PRIME_DEPTH.md#dyadic-contact) | Local theorem and a two-variable counterexample |
| 8 | [The extra finite flat lift](../../research/arithmetic/HECKE_PRIME_DEPTH.md#one-further-finite-flat-lift) | Written proof for the two specified families |
| 5.2.1 | [Inert traces and joint ranks](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#the-inert-trace-ideal) | [Moving pairs and character readings at 354871](../../research/arithmetic/hecke-slice-profiles/replay/check_order17_orbits.py) |
| 5.2.2 | [Fourier support from the prime depth](../../research/arithmetic/HECKE_PRIME_DEPTH.md#fourier-support-from-the-prime-depth) | [Squarefree indices and quartic fields](../../research/arithmetic/hecke-slice-profiles/replay/check_fourier_support.py) |
| 5.2 | [The fourth reading at 10487](../../research/arithmetic/HECKE_PRIME_DEPTH.md#the-fourth-reading-at-10487) | [Sextic field, dyadic corrections and norm at 10487](../../research/arithmetic/hecke-slice-profiles/replay/check_10487_field.py) |
| 5.3 | [Ramified class criterion](../../research/arithmetic/HECKE_COTANGENT_DIRECTIONS.md#inertia-and-the-conductor) | [3431 and 13823](../../research/arithmetic/hecke-slice-profiles/replay/check_ramified_classes.py) |
| 7.8 | [Distribution at a repeated root](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#distribution-at-a-repeated-root) | [Field and relative norm](../../research/arithmetic/hecke-slice-profiles/replay/check_431_raises_field.py) · [Held-out symbols](../../research/arithmetic/hecke-slice-profiles/replay/check_431_raises_symbols.py) |
| 7.8 | [Degree-24 test](../../research/arithmetic/hecke-slice-profiles/replay/check_raised_reciprocity.py) | Four fields through degree six, including two new predictions |
| 7.8 | [Four further fields](../../research/arithmetic/hecke-slice-profiles/replay/check_raised_primes.py) | [Upper symbols and the radical cube](../../research/arithmetic/hecke-slice-profiles/replay/check_raised_symbols.py) |
| 7.9 | [Integral A5 comparisons and replay](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#integral-comparisons-at-67-and-212651) | [Two degree-15 sieves and the 212651 sign test](../../research/arithmetic/hecke-slice-profiles/replay/check_a5_integral.py) · [ordinary root at 67](../../research/arithmetic/hecke-slice-profiles/replay/check_sign_freeness.py) |
| 7.10 | [Integral order and defect](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#integral-hilbert-comparison-at-norm-40289) | [Divided multiplication](../../research/arithmetic/hecke-slice-profiles/replay/check_hilbert_defect.py) |
| 7.10 | [Integral Hilbert comparison and prediction](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#integral-hilbert-comparison-at-norm-40289) | [Field and quaternion calculations at norm 40289](../../research/arithmetic/hecke-slice-profiles/replay/check_hilbert_40289.py) |
| 7.12 | [Testing more than one direction](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#testing-more-than-one-direction-at-prime-level) | [Seventeen field tests and the three chains at 169019](../../research/arithmetic/hecke-slice-profiles/replay/check_a5_readings.py) |
| 7.7, 7.13 | [Simultaneous level raising](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#simultaneous-level-raising-and-multiplicity) | [Scalar and simultaneous new quotients](../../research/arithmetic/hecke-slice-profiles/replay/check_squarefree_431.py) |
| 7.13 | [Unbounded cotangent dimension](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#unbounded-cotangent-dimension-at-fixed-icosahedral-image) and [integral comparison at a transvection](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#adding-a-prime-with-transvection-frobenius) | [Single raises and the joint test at 631 and 3319](../../research/arithmetic/hecke-slice-profiles/replay/check_a5_transvection.py) |
| 5.1, 7.12.1 | [Multiplicity, cubic obstruction and integral comparison at 3407 and 83591](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#two-nonscalar-directions-at-3407) | [Field tests](../../research/arithmetic/hecke-slice-profiles/replay/check_cubic_parity.py) · [Products and four chains](../../research/arithmetic/hecke-slice-profiles/replay/check_cubic_chains.py) |
| 8.3 | [The sign orders and Wiles defect](../../research/arithmetic/HECKE_PRIME_DEPTH.md#wiles-defect-at-every-prime-depth) | [Two defects at 2351](../../research/arithmetic/hecke-slice-profiles/replay/check_wiles_2351.py) |
| 8.13 | [Two independent congruence depths](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#large-coefficient-fields-on-two-prescribed-lines) | [Field data and four eigenlines](../../research/arithmetic/hecke-slice-profiles/replay/check_431_signs.py) |
| 8.12 | [Semistable Manin quotients](../../research/arithmetic/HECKE_PRIME_DEPTH.md#semistable-quotients-with-even-manin-index) | [Cubic, elliptic seed and orbit of degree 106](../../research/arithmetic/hecke-slice-profiles/replay/check_manin_431.py) |
| 8.11 | [Finite parity](../../research/arithmetic/HECKE_PRIME_DEPTH.md#finite-selmer-parity-and-the-depth-of-inertia) | [Lines, signs and winding symbols](../../research/arithmetic/hecke-slice-profiles/replay/check_selmer_line.py) |
| 8.10 | [Rank zero and Sha](../../research/arithmetic/HECKE_PRIME_DEPTH.md#rank-zero-after-bounded-extra-ramification) | [Two pairs and central values](../../research/arithmetic/hecke-slice-profiles/replay/check_selmer_line.py) |
| 8.9 | [Successive primes](../../research/arithmetic/HECKE_PRIME_DEPTH.md#selmer-ranks-under-successive-prime-selection) | [Binary borders and prime counts at 431](../../research/arithmetic/hecke-slice-profiles/replay/check_selmer_line.py) |
| 8.8 | [Graphs from ranks](../../research/arithmetic/HECKE_PRIME_DEPTH.md#graphs-from-selmer-ranks) | [Cycle, all subsets and diagonal at 7](../../research/arithmetic/hecke-slice-profiles/replay/check_selmer_line.py) |
| 8.7 | [Selmer ranks with scalar restriction at two](../../research/arithmetic/HECKE_PRIME_DEPTH.md#selmer-ranks-with-scalar-restriction-at-two) | [Local lines and cubic descent](../../research/arithmetic/hecke-slice-profiles/replay/check_selmer_line.py) |
| 8.6 | [The Manin index at 431 and its quadratic twists](../../research/arithmetic/HECKE_PRIME_DEPTH.md#the-manin-index-at-431-and-its-quadratic-twists) | [Integral order and elliptic projectors](../../research/arithmetic/hecke-slice-profiles/replay/check_manin_431.py) |
| 8.4 | [Wiles defect of the raised lines](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#wiles-defect-on-the-two-new-lines) | Written proof using the integral sign lattice |
| 7.13 | [Added signs](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#integral-congruences-for-the-added-signs), [prime depths](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#the-series-at-every-prime-depth) and [residue-field series](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#residue-field-resolutions-at-212651) | [First four free covers on symbols](../../research/arithmetic/hecke-slice-profiles/replay/check_hecke_betti.py) |
| 8.4 | [Integral sign lattice](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#the-integral-sign-lattice) | [Product ranks at three levels](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#checking-the-sign-products-on-relative-symbols) |
| 8.4 | [Signs after removing oldforms](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#newforms-with-opposite-root-numbers) | [Local lines and global degrees at 5603, sign ranks at 15947](../../research/arithmetic/hecke-slice-profiles/replay/check_431_signs.py) |
| 8 | [Full type and multiplicity](../../research/arithmetic/HECKE_PRIME_DEPTH.md#full-type-and-multiplicity) · [Raised socle](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#the-full-socle-at-a-repeated-root) | [Two prime-level boundaries](../../research/arithmetic/hecke-slice-profiles/replay/check_prime_boundaries.py) |
| 7.7 | [Squarefree old quotient and repeated roots](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#adding-each-prime-once) | [431, 5603 and 15947](../../research/arithmetic/hecke-slice-profiles/replay/check_squarefree_431.py) |
| 3.5, 6.7 | [Tame markings and the integral order at 7223](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#integral-comparison-at-7223) | [Primary spaces and products from full homology](../../research/arithmetic/hecke-slice-profiles/replay/check_7223_symbols.py) |
| 5, B.2 | [Two prime-level controls](../../research/arithmetic/HECKE_DYADIC_CLASS.md#trivial-dyadic-group-at-5791-and-2351) | [Field and sign-plus symbol checks, also including 6527](../../research/arithmetic/hecke-slice-profiles/replay/check_dyadic_position.py) |
| 4 | [Odd order class characters](../../research/arithmetic/HECKE_DYADIC_CLASS.md#odd-order-class-characters) · [the prediction at 17831](../../research/arithmetic/HECKE_DYADIC_CLASS.md#an-order-seven-prediction-at-17831) | [Field inputs for the four dihedral blocks](../../research/arithmetic/hecke-slice-profiles/replay/check_dihedral_fields.py) |
| 4.5.1, 6.3 | [Prime densities and least fields](../../research/arithmetic/HECKE_DYADIC_CLASS.md#prime-densities-of-squared-traces) | [All 952 Frobenius elements in both orbits](../../research/arithmetic/hecke-slice-profiles/replay/check_354871_ranks.py) |
| 4.5 | [Arithmetic and symbols at 354871](../../research/arithmetic/HECKE_DYADIC_CLASS.md#two-characters-at-354871) | [Field](../../research/arithmetic/hecke-slice-profiles/replay/check_order17_orbits.py) · [symbols](../../research/arithmetic/hecke-slice-profiles/replay/check_354871_symbols.py) |
| 5.4–5.5, 7.11, 7.14 | [One difference](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#the-first-difference-with-the-tangent-data-fixed) · [independent commutators](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#independent-commutators-with-the-abelian-readings-fixed) · [the whole product](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#the-least-field-for-the-whole-product) | [Cubic marks](../../research/arithmetic/hecke-slice-profiles/replay/check_cubic_marks.py) · [independent readings](../../research/arithmetic/hecke-slice-profiles/replay/check_independent_flips.py) |
| 5.1, 7.15 | [Multiplicity from the splitting field](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#multiplicity-from-the-splitting-field) | [Seventeen quintics](../../research/arithmetic/hecke-slice-profiles/replay/check_a5_readings.py) |
| B.3, F | [Symbols, the boundary and the derived action at 17831](../../research/arithmetic/HECKE_DYADIC_CLASS.md#the-symbol-pencil-at-17831) · [group cohomology](../../research/arithmetic/HECKE_DYADIC_CLASS.md#the-full-derived-hecke-image-on-group-cohomology) | [Plus symbols](../../research/arithmetic/hecke-slice-profiles/replay/check_17831_symbols.py) |
| 3, 6, D | [Unit patterns and the tensor bound](../../research/arithmetic/HECKE_GENUS_AND_SLICES.md#the-unit-patterns-and-the-tensor-bound) · [A length criterion at index two](../../research/arithmetic/HECKE_DYADIC_CLASS.md#index-two-in-a-cyclic-group) | [Field checks and prediction inputs](../../research/arithmetic/hecke-slice-profiles/replay/check_residue_patterns.py) |
| 6.5 | [The top layer at 345991](../../research/arithmetic/HECKE_DYADIC_CLASS.md#the-top-layer-at-345991) | [Two-operator certificate](../../research/arithmetic/hecke-slice-profiles/replay/check_index_two_345991.py) · [input masks](../../research/arithmetic/hecke-slice-profiles/replay/masks_345991.txt) · [norm counter](../../research/arithmetic/hecke-slice-profiles/replay/theta_345991.cpp) |
| 2.7 | [Weight lowering by Fricke](../../research/arithmetic/HECKE_DYADIC_CLASS.md#fricke-cancellation-and-survival) | [Field inputs at 546431](../../research/arithmetic/hecke-slice-profiles/replay/check_fricke_546431.py) |
| 6.5 | [A square in a cyclic direct factor](../../research/arithmetic/HECKE_DYADIC_CLASS.md#a-square-in-a-cyclic-direct-factor) | [Field inputs at 433223](../../research/arithmetic/hecke-slice-profiles/replay/check_index_two_complement.py) |
| 2.7 | [Weight lowering at 14351](../../research/arithmetic/HECKE_DYADIC_CLASS.md#supersingular-correction-at-14351) | [Two isogeny correspondences](../../research/arithmetic/hecke-slice-profiles/replay/check_supersingular_14351.py) |
| 6.6 | [Level 14351 and the three index-two tables](../../research/arithmetic/HECKE_DYADIC_CLASS.md#level-14351) | [Field and theta certificate](../../research/arithmetic/hecke-slice-profiles/replay/check_index_two_14351.py) · [separate comparison on stored tables](../../research/arithmetic/hecke-slice-profiles/replay/check_index_two_tables.py) |

## Companion data for Appendix D

The paper uses the existing machine-readable tables in this checkout.
The [153 complete multiplication tables](../../research/arithmetic/hecke-slice-profiles/data/decoded_gf2_lexdesc.json)
are decoded from [parsed records](../../research/arithmetic/hecke-slice-profiles/data/records.json)
using the [decoder](../../research/arithmetic/hecke-slice-profiles/src/decode2.py).
The [22 certificates](../../research/arithmetic/hecke-slice-profiles/data/singular_factor_certificates.json)
pair square-zero ideals with matching functionals. The [stored profiles](../../research/arithmetic/hecke-slice-profiles/data/profiles_gf2.json)
cover 142 tables of length at most 26. The source archive is not bundled.
The rank statements refer to the decoded algebras. Establishing the original
encoding and the modular origin of every table by independent replay remains open.

## Reproduction and review

The manuscript build command is in [metadata.json](metadata.json). From the repository root, the following commands reproduce the companion checks. The recorded environment includes SageMath 10.9, Python 3.12 and PARI/GP 2.15.4. The order-17 calculation also uses python-flint, and the 345991 theta check uses C++17 and OpenMP.

```sh
cd research/arithmetic/hecke-slice-profiles
python3 replay/check_sign_freeness.py
sage -python replay/check_hecke_betti.py
sage -python replay/check_a5_integral.py
sage -python replay/check_a5_integral.py --symbols
sage -python replay/check_a5_readings.py
sage -python replay/check_a5_readings.py --symbols
sage -python replay/check_a5_transvection.py
sage -python replay/check_hilbert_40289.py
sage -python replay/check_hilbert_defect.py
python3 replay/check_10487_field.py
python3 replay/check_7223_symbols.py
python3 replay/check_cubic_marks.py
python3 replay/check_cubic_marks.py --symbols
python3 replay/check_independent_flips.py
python3 replay/check_raised_depth.py
python3 replay/check_raised_reciprocity.py
sage -python replay/check_deep_symbols.py
sage -python replay/check_354871_symbols.py
python3 replay/check_squarefree_431.py
python3 replay/check_431_signs.py
python3 replay/check_431_signs.py --depths
python3 replay/check_manin_431.py --symbols --semistable
python3 replay/check_selmer_line.py
python3 replay/check_selmer_line.py --parity
python3 replay/check_selmer_line.py --sha
python3 replay/check_selmer_line.py --transitions
python3 replay/check_selmer_line.py --graph 0101,1010,0101,1010
python3 replay/check_431_signs.py --new  # same sign counts via msnew, allow 16 GiB
python3 replay/check_431_raises_field.py
sage -python replay/check_431_raises_symbols.py
python3 replay/check_raised_primes.py
sage -python replay/check_raised_symbols.py
python3 replay/check_ramified_classes.py
python3 replay/check_fricke_127.py
python3 replay/check_opening_operators.py
python3 replay/check_genus_splitting.py
python3 replay/check_one_cyclic_factor.py
python3 replay/check_ramification_7.py
python3 replay/check_separate_primes.py
python3 check_slice_profiles.py
python3 replay/check_field_26855.py
python3 replay/check_kernel_26855.py
python3 replay/check_dyadic_position.py
python3 replay/check_two_factors.py
python3 replay/check_reciprocity_231519.py
python3 replay/synthesize_reciprocity_231519.py
python3 replay/check_lift_231519.py
python3 replay/check_powers_231519.py
python3 replay/check_residue_patterns.py
python3 replay/check_dihedral_fields.py
python3 replay/check_order17_orbits.py
python3 replay/check_354871_ranks.py
python3 replay/check_17831_symbols.py
python3 replay/check_prime_directions.py
python3 replay/check_prime_fourteen.py
python3 replay/check_prime_depth.py
python3 replay/check_fourier_support.py
python3 replay/check_cubic_parity.py
python3 replay/check_cubic_chains.py
python3 replay/check_prime_boundaries.py
python3 replay/check_prime_sample.py
python3 replay/check_59471_field.py
python3 replay/check_59471_symbols.py
python3 replay/check_index_two_14351.py
python3 replay/check_supersingular_14351.py
python3 replay/check_index_two_345991.py
python3 replay/check_index_two_complement.py
python3 replay/check_fricke_546431.py
python3 replay/check_index_two_tables.py
```

The sign-plus symbol calculation at 17831 gives ranks 6 and 6 over
the binary field, with pencil ranks 6, 6, 6, 3, 6, 6, 6. Each rank over
the trace field is one third of the binary rank. The symbol checker
at 7223 shares the path and linear algebra routines of the 59471
checker. Earlier negative controls rejected an altered norm and a
false vanishing assertion. At 13823 the conductor calculation uses
a stored table. The 14351 operators were selected using the table
before a separate theta check. The default survey checks all top
ranks and recomputes 134 of the 142 stored distributions. Use the
full flag for the remaining eight.

PARI's `nfisisom` verified that the two polynomial pairs at 5791 and 2351 describe the same respective fields. In the alternate generators used by the existing dyadic-position checker, the roots for the paper's polynomials are \((-x^2+x+10)/8\) and \((-x^2-2x+24)/16\), respectively. The earlier extrapolations of length 10 at both levels failed.

To reproduce the two real-cubic regular actions from modular symbols in a fresh directory, use the following commands from the profile directory.

```sh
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
```
