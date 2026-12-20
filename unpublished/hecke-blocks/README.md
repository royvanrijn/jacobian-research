# Arithmetic reconstruction of dihedral mod 2 Hecke blocks

[Revised manuscript](hecke-blocks.pdf) · [LaTeX source](main.tex) · [Evidence and replay](#results-and-evidence)

## Revision note

### A derived Hecke operator at 17831

From `392ca54a8`, [Appendix F.3](hecke-blocks.pdf#page=186)
constructs the full smooth Ext action on modular group cochains
and computes its image after localisation on cohomology. The
degree-one shift comes from the central involution. Passing to
the group acting effectively on the upper half-plane leaves
cohomology in degree one only.

At 17831 the operator at 3 gives the shift and the squared
trace at 17 gives the [rank-four boundary](hecke-blocks.pdf#page=188).
The new [row test](../../research/arithmetic/HECKE_DYADIC_CLASS.md#the-full-derived-hecke-image-on-group-cohomology)
exhibits the required quotient of one plus space.
The internal PARI/GP replay tests the ordinary coefficient.
The cochain construction and central restriction are written
proofs. For review check the finite-orbit transfer with
stabilisers, the coefficient extraction after localisation
and the passage from relative plus symbols to group cohomology.
A comparison with derived deformation rings is open. This
edition has not had an isolated PDF review.

### The least field and a multiplicity test

From `b4d90fa15`, [Theorem 7.22](hecke-blocks.pdf#page=153)
determines the least relative field for the entire cubic product
in the tower over 431. With \(t\) added primes it has degree
\(2^{t(t+1)/2}\) over the fixed abelian input. Each unordered
pair of inertia parameters, including each square, contributes
one bit. At \(37,9421\) the mixed pair separates eight answers
where the joint old quotient for \(U_Q+1\) gave four. For unrestricted
good primes the least field has degree 24576 over \(\mathbf Q\)
in this example. In general the abelian base comes from all three
conjugates of the fundamental unit and of each chosen generator.
A product of several shifts moves the first difference to any
degree. [Corollary 7.23](hecke-blocks.pdf#page=157) instead keeps
the linear multiplier fixed and delays the change of the probe
itself for degrees four and five. The arbitrary-degree version
of this last assertion is open.

[A single linear cut](hecke-blocks.pdf#page=65) bounds multiplicity
without a presentation or Fricke freeness. It applies to the
rank-one cubic test and to [icosahedral fields](hecke-blocks.pdf#page=157).
Of seventeen field inputs, fourteen certify multiplicity two.
Three have coincident dyadic supports. Ten of the fourteen
also give a rank-eight integral comparison by Theorem 7.10.

The [tower](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#the-least-field-for-the-whole-product)
and [quintic](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#multiplicity-from-the-splitting-field)
checks use field arithmetic. At the first step, [relative symbols](../../research/arithmetic/hecke-slice-profiles/replay/check_squarefree_431.py)
show that 3 and 11 realise both answers. The proofs use Chebotarev
for existence of the upper-level probes. For expert review, check
the simultaneous corrections at the added primes, the weight
filtration for 12653 and the passage from the odd projective
lift to weight one in characteristic two.

### One comparison theorem and two defect calculations

From `64bdbbea0`, [Theorem A](hecke-blocks.pdf#page=38) separates
the comparison of marked rings from the calculation of the defect.
Choose the signs known to act freely, possibly none. Test the minimal
relations on one finite extension, or test their leading terms one
degree at a time. This gives the chain test in §7.12 and also covers
the square-zero calculation at norm 40289. The arithmetic work in
each application supplies the marked map, equations and lower bound.

* [At norm 40289](hecke-blocks.pdf#page=137), dividing five products
  by two identifies the integral order. The defect is four at every
  point and remains four after the allowed square-level twists.
* [The two-sign lemma](hecke-blocks.pdf#page=164) isolates the integral
  index and projection hypotheses giving the prime-depth formula.
  Neither the tangent dimension nor the special fibre determines
  these integral data.

Review priorities are the small-extension test with the marks retained,
the lattice identification modulo four and the sign projection in
§8.3. We replayed the Hilbert calculations, the defect at 2351 and
the cubic parities at 3407 and 83591 internally. This edition has not
had an isolated PDF review.

### Fourteen generators at a single prime

Starting from `35fc115ac`, [§5.1.1](hecke-blocks.pdf#page=66)
gives a residue matrix whose maximum rank is the cubic 2-class
rank. The [example on page 67](hecke-blocks.pdf#page=67)
proves that a prime-level block can require at least fourteen
generators. The proof applies Theorem 5.1 directly to products
of seventeen elements. The integer checker includes the inputs,
so it needs neither the discovery dataset nor modular symbols.
The [quartic count on page 67](hecke-blocks.pdf#page=67) bounds
how many levels can support a block this large. Unboundedness
still requires arbitrarily large independent sets of characters.

### A second icosahedral direction

Starting from `11d7a1cd5`, [Theorem 7.20](hecke-blocks.pdf#page=149)
passes the full refined integral comparison to squarefree raises
with transvection Frobenius. The proof uses the integral
annihilator on the old–new intersection. Check in particular
saturation on the lower Tate lattice and the universal relation
before applying Nakayama.

[Theorem 7.21](hecke-blocks.pdf#page=151) compares two raises
of the same system at 212651. At 631 a second nonscalar
direction multiplies nontrivially with \(T_5+T_5^4\) modulo the
radical cube. At 107 the inertia parameter is already a multiple
of the square of the new mark. The full lengths are at least 40
and exactly 32 respectively. The base symbols and both field
tests were replayed internally. There is no raised symbol input
and no external review of this argument. Check the extraction
of the quadratic coefficient with the added mark forgotten.

### Reading the comparison proof

Revision from `0404cd599`. The [notation guide](hecke-blocks.pdf#page=8)
distinguishes the orders, trace images, local readings and two uses
of the class orders. Four shared lemmas handle [trace descent](hecke-blocks.pdf#page=18),
[the tame mark](hecke-blocks.pdf#page=19), [finite flat characters](hecke-blocks.pdf#page=32)
and [return to the integral rings](hecke-blocks.pdf#page=37).

In [Theorem 5.2](hecke-blocks.pdf#page=69) the Fricke count gives
the length. The integral sign image and parity control the two
entries needed to restore the sign. Check especially the division by
two in the integral sign image. The ordinary trace difference already
vanishes on the sign quotient. [Theorem 8.1](hecke-blocks.pdf#page=159)
uses the extra flat lift to force a nonzero trace ideal.

The [note on level 23](hecke-blocks.pdf#page=68) refers specifically
to Taylor's preprint v1 and dissertation. Checked the definitions
in their introductions to the argument and the statements of
Theorems 1.1 and 4.2, and 2.1.1 and 2.4.2 respectively. The
dissertation PDF matched the checksum in the university record.
No assertion about the wording of the journal edition is needed.
The field and relative-symbol checks were run internally. This
revision has had no isolated reading or external verification.

### Two nonscalar directions without Fricke freeness

[Theorem 7.19](hecke-blocks.pdf#page=148) gives integral ranks 16 and
24 at 3407 and 83591. The [ideal class test](hecke-blocks.pdf#page=145)
predicts that \(XY^2\) disappears in degree three. Its actual orders
are five and seven. The [prediction at 83591](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#prediction-at-83591)
was committed before computing the Hecke action. The orders, full
lengths and product tables use symbols. The [multiplicity test](hecke-blocks.pdf#page=65)
only needs the cubic class rank and two local columns.

Revision from `7ac3ad229`, prediction `3bc0e35ce`. Internal checks
only. Review the corrected slope on the cubic subgroup, the parity
at the exceptional dyadic place and passage through the extension
by the kernel modulo its radical multiple. Higher radical orders
from field data, arbitrary class groups and the case with a free
sign in Theorem 7.16 remain open. No isolated review of this edition.

### Depth as an order of contact

Revision from `e2c861dc0`. The existing theorem numbers are unchanged.

* [Theorem 3.8](hecke-blocks.pdf#page=45) separates the equation
  on the representation from the free choice of an ordinary unit.
  Its [two-variable example](hecke-blocks.pdf#page=47) shows that
  vanishing of every trace difference can miss an ordered product.
* [Theorem 5.2](hecke-blocks.pdf#page=69) uses a separate trace
  parity lemma and one integral sign calculation. The proof still
  needs the socle bound to identify \(uA=uC\). In
  [Theorem 7.9](hecke-blocks.pdf#page=115) the extra trace term
  before fixing the second mark is essential.
* [Theorem 8.1](hecke-blocks.pdf#page=159) proves nonvanishing
  of the trace ideal on the two global flat rings. The preceding
  lemma isolates the exact space of scalar local obstructions.
  [§8.1.1](hecke-blocks.pdf#page=162) stops on a trace computed
  from the previous precision. The distribution beyond the first
  two decisions is an open question.

Check the sufficiency of the ordered equations for arbitrary pairs,
the local-to-global correction at the last flat lift and the old
quotient used in the repeated-root lower bound. The parameter disc
presents finite quotients. The paper does not assume the global
deformation problem is smooth. This edition has had internal
review only, with no isolated PDF reading or external verification.

### Infinite non-Gorenstein comparisons and a Wiles defect

[Theorem 8.2](hecke-blocks.pdf#page=163) computes type three for
the full refined integral orders at prime level and in Theorem 7.9.
The prime-level residual multiplicity on \(J_0(N)\) is exactly two.
Infinitely many squarefree levels \(431q\) have the same absolutely
irreducible residual system and non-Gorenstein \(R=\mathbb T\).
The old space at these levels requires a separate multiplicity argument.

[Theorem 8.3](hecke-blocks.pdf#page=166) gives the Wiles defect at
every depth under Theorem 5.2. It is twice the normalised depth of
triviality of the representation at 2. The sign ranks are
\(r+1,r-1\) and a single divided element completes the trace order.
At [2351](hecke-blocks.pdf#page=167) four eigenpoints have defect
one and two have defect two. Both occur within Fricke sign minus.
The [field and sign checks](../../research/arithmetic/HECKE_PRIME_DEPTH.md#two-defects-at-2351)
were run internally, including a comparison of both lengths by
multiplication matrices using the proved basis. No blind or external
review of this revision has taken place.

[Proposition 8.4](hecke-blocks.pdf#page=167) shows the length
equality fails at 3407 and per ordinary refinement at 23.
An internal symbol calculation also gives socle dimension three
at 431, 5603 and 15947. At 23 the full shallow space has dimension
two. This attains Taylor's main bound and excludes the stronger
wording in Theorem 4.2 of the preprint and Theorem 2.4.2 of the thesis.
The field and relative-symbol checks were run internally. Please
check especially the two lifts of socle vectors in the raised block,
the primitive supported vector at each sign, and the identification
of the odd trace algebra at 3407. The distribution of prime depths
remains open here.

### Prime level and the shallow eigenspace

[Theorem 5.2](hecke-blocks.pdf#page=69) gives the dimensions
\(2,4,\ldots,2r\) for the spaces killed by successive powers
of one shallow maximal ideal. The first step is the doubling of
[Kedlaya and Medvedovsky, Proposition 14](https://doi.org/10.2140/obs.2019.2.325).
Their Table 2 reports frequencies of excess multiplicity at a level.
Appendix D.1 uses [77 stored comparisons](../../research/arithmetic/HECKE_PRIME_DEPTH.md#replay-and-limits)
from Kilford–Wiese instead. The full Hilbert functions were checked
internally. The matches are by level and do not give a population law.

### Audit of Theorem 7.10 through Theorem 7.12

Three separate AI readers worked from the PDF at `4b68aff85` and
public references without the repository proofs or checkers. This was
an internal audit of those statements. It gives no review of the
new §7.12 on multiplication chains or of the rest of the paper.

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
  The new text spells out the factorisation and index at 67.
  Khare–Wintenberger supplies weight two. The infinitesimal test
  at 212651 supplies the further weight-one input.
* **Theorem 7.12.** The Hilbert reader checked the units, the two
  inertia rows, the crystalline lattice argument and the definite
  calculation with 672 orbits. The rank of the Fricke shift depends
  on the module. The reader found rank two by the permutation
  action. The retained checker recovers it from two good-prime
  rows. Rank one refers to multiplication on the regular special
  fibre. Both ranks rule out freeness. No identification of
  lattices is used.

### Testing a second direction

Theorem 7.16 reduces the comparison for a two-dimensional projective
tangent space to four readings under a local independence hypothesis.
Proposition 7.17 gives a boundary case. At 169019 the sign quotient
has chains of lengths 5, 2 and 2, but only one nonscalar tangent.
The [three deformation tests](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#testing-more-than-one-direction-at-prime-level)
are proved in Theorem 7.18, giving the full refined integral
comparison of rank eighteen. The proof uses the second scalar
coefficient to align the dyadic rows and detect tame Frobenius.
The most sensitive points are the binary weight test with changed
determinant and the scalar part of the third cocycle after changing
the W coordinate. The proof uses a modular-symbol input, and is
outside the audit above. None of the 17 tested fields supplies two
directions.
This draft has no external review or formal verification.

### Earlier results in the current draft

Starting from `f6f9f6f78`, Theorem 5.5 gives the commutator
calculation and four explicit probes at 3431. Theorem 7.14 uses
one fixed product to read arbitrarily many independent bits in a
squarefree tower over 431. [Proof guide and scope](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#independent-commutators-with-the-abelian-readings-fixed).
Corollary 7.15 keeps all the old translates together. For \(t\)
added primes the joint quotient has Hilbert series
\((1+tX)(1+X)^t\) and \(t(t-1)\) independent cubic classes.
At 150236687 the four pairs follow from the two old projections.
The 3431 symbol calculation is internal. The simultaneous raises
use field inputs. For review check the
conjugation inside the Galois image, the reciprocity in both
directions and the six-dimensional quotients at the simultaneous
level. This edition has not had an isolated PDF review.

Section 7.10 proves the full refined comparison at a Hilbert modular
level of norm 40289. The special fibre has type five. At `93e20f4f6`
the square-zero presentation was predicted from units before computing
the quaternionic Hecke operators. Read Theorem 7.12 for the comparison
and Corollary 7.13 for propagation to auxiliary levels. Review the
choice of the two inertia readings, finite flatness of the entire
Hecke lattice and the argument that the six-dimensional projection
isolates a single residual system. These are internal results.

Section 7.9 (from `92d644ebf`) distinguishes two uses of the sign.
At 67 the ordinary roots are distinct. At 212651 the residual
representation at 2 is trivial. Theorem 7.10 reduces the full refined
comparison to a single infinitesimal test under sign, local and
tangent hypotheses, with no restriction to a particular image.
In that regime the comparison is equivalent to failure of multiplicity
one. A degree-15 field test handles the tangent hypothesis for A5.
Corollary 7.11 applies it and carries the comparisons
through the simultaneous square-level changes. For review, check
the binary character kernel, the unit-index certificate and the
passage from the ordinary parameter to Katz weight one. The
calculation at 212651 uses a small Hecke projection. This is an
internal proof and computation, with no external review.

The current draft incorporates the structural branch through `16b3b88a6` by fast-forward. The prime-level revision starts from that source. The [field-only prediction](../../research/arithmetic/HECKE_PRIME_DEPTH.md) for 59471 was committed at `1287312c9` before computing modular symbols. The two older controls 2351 and 5791 were already known.

The introduction states the lifting criterion and contrasts the
rank split at 354871 with two blocks that even have the same Hilbert
function. The linked guide leads to the proofs and appendices.
Each running header links back to the guide and the level index.

The Fricke revision starts at `47570f9af`. Theorem 2.7 gives the equivariant fixed-point formula before projecting to one system. Corollary 2.8 measures common reductions of opposite signs. The example on the same page computes an integral local order at 127 by this method. Theorem 2.9 uses the trace-ideal condition for scalar descent. Only the last of these arguments requires that condition.

The squarefree comparison revision starts at `f1b8cc807`. Section 3.5 identifies the tame data on Artinian rings. Section 6.7 proves the integral comparison at 7223, including the case of a nonzero kernel cube. The presentation, lower bound and survival of the kernel cube use modular symbols. The formula for T19 in §6.7 rules out treating both tame shifts as genus invariants. The separate lower bound from sign quotients and a relative norm is withdrawn. The prime-level test in §5.2 instead obtains length ten at 10487 from field arithmetic. This level was selected from a known table.

Section 5.4 gives a field test for the first cubic difference at two good operators. The probes 79 and 163 agree to first order at 5791 and 59471, but the product agrees with the square only at 59471. Review the proof that inertia misses the cyclic centre and that the octic Artin classes up to inversion detect the two traces. The [research note](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#the-first-difference-with-the-tangent-data-fixed) records the prediction revisions. The second octic ideal relation is verified directly. The full class group there is not required. The symbol runs are internal. No isolated review of this revision has taken place.

At composite level Proposition 5.3 counts \(\omega(N)-1\) genus directions and the subspace of cubic class characters realised in the conductor quotient. Full realisation at arbitrary composite levels remains open. The stored quotient at \(13823=23\cdot601\) attains the upper bound with one direction of each kind.

**Main claim.** In the prime family of Theorem 5.2, the first failure
of a marked trace lift determines the full mod-2 Hecke block.
The argument compares integral rings before fixing the sign.

| Part | Purpose |
|---|---|
| §1 | The first failed lift determines the prime block. At 354871 equal length leaves the multiplication undecided. The two real cubic examples show what the Hilbert function can miss. |
| §2 | Prove sign freeness. Lemma 2.6 supplies the fixed-point geometry to the Fricke quotient and scalar descent separately. |
| §3 | Establish the ordered equations, elementary presentation, refined deformation map, reciprocity theorem, sign lemmas and dyadic trace criterion. |
| §4 | Prove reconstruction once for odd-order inductions, then specialise to cubics and give the transfer and cyclic classification results. |
| §5 | Keep the prime-level quotient, normal form and conductor together with the Kilford–Wiese question. |
| §6 | Test the limits of classification with two factors, marked products and boundary examples. |
| §7 | Separate changes of level and integral control from the reconstruction proof. |
| §8 | Compute both depths from the relaxed problem and deduce type, multiplicity and the defect at each prime-level eigenpoint. |
| Appendices A–G | Field certificate, modular symbols, 231519, slice and tensor tests, sign extensions, connecting maps and level index. |

The old Theorems 10.1 and 7.1 become Corollaries 4.2 and 4.3. For the two repeated patterns the unit gives \(a=1,\lambda=0\), and the norm cancels the simple-prime correction in \(b\). This removes the second length proof and the enumeration of smaller presentations. The elementary case needs its own proof because \(m<4\). At 26855 only the coordinate calculation and ramified derivative need separate arguments. The symbol replay at 17831 tests the method on another system. A separate symbol calculation now verifies the two Hilbert functions at 354871. The marked kernel ranks still use the written proof.

**Three expert checks**

1. Audit Lemma 2.6, especially the quaternion exclusion, the different at a fixed point and the count of two generic lattices per class.
2. Check the passage from the binary orbit to one trace component in Theorem 2.9, especially linearity of the half sum. In Proposition 5.3 check the genus summand separately from realisation of cubic class characters.
3. Check the regulator comparison and the common indexing of the two kinds of local readings in Appendix A. These are the field inputs for the rank split at 354871.

This is an internal editorial review. A blind PDF reading and external verification remain outstanding.

The revision from commit c78092448 adds three checks on the scope of the method. Proposition 5.3 detects the cubic class characters obtained by minimal complex lifts. At 3431 it forces a nonzero mixed product, while the stored example at 13823 goes beyond those lifts. The end of §6.7 compares refinements of a fixed Hilbert packet with the doubled weight-two image. Theorem 7.8 treats primes added once. The raises of 431 agree on the old mod-2 trace but differ on a named square. Review the projective decomposition group at a ramified cubic prime, the fixed-packet restriction in the Hilbert calculation, and the rank argument with old forms in §7.7. These additions have internal checks only.

The revision from 2d5b15382 replaces the three residue patterns above 431 by Theorem 7.9 for cubic fields of discriminant \(-p\) with the stated splitting, unit and odd-class-number hypotheses. A trace-form identity gives fixed ray conditions, so the same proof counts the outcomes for a varying prime. The proportions for lengths 16, 20 and at least 24 are one half, one quarter and one quarter. One ordered product calculation serves both higher steps. The norm test gives opposite answers at 15947 and 17677. At the latter the cubic test gives 28 as a lower bound and the quartic test raises it to 32. The measured length is 36.

Starting from 736437a85, the stopping rule in Theorem 7.9
identifies the exact length with the first nonzero normalised
lower Frobenius coefficient. The field search terminates, but
constructing its full tower can be costly. The
[prediction at 97079](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#prediction-at-97079)
was committed at 809c50f47 before computing the block.
Two norms predicted length 28. Symbols give 28 with pure
depth five. The [degree-24 reciprocity calculation](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#a-reciprocity-test-through-degree-six)
now gives length 36 at 17677 retrospectively. It also predicted
lengths 28 at 7327 and 32 at 175547 in 6b1ccca8a. Separate
relative-symbol runs recovered both lengths. For review check
the conjugation relation at the two ramified dyadic places.
The prime-level examples 10567 and 10799 reach depths
six and seven with zero correction.

For review, check lift uniqueness and the trace coefficient in §8.1.1, the
two inertia evaluations in the fourth test, and the use of
the Fricke quotient and relative norm before symbols in §6.7.
The checks are internal. No general density inside the last
quarter is asserted.

The [six recorded predictions and symbol tests](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#separate-symbol-checks) include a nonprincipal prime at 1999. All six matched. The next review should check the local terms of the trace form, cancellation on the filtered sign module, and the use of the Frobenius square to remove the unit ambiguity in the norm test. The internal review covered the written argument, both sets of field and symbol scripts, and the rebuilt PDF. A separate blind reading remains outstanding.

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
| 5.2 | [The fourth reading at 10487](../../research/arithmetic/HECKE_PRIME_DEPTH.md#the-fourth-reading-at-10487) | [Sextic field, dyadic corrections and norm at 10487](../../research/arithmetic/hecke-slice-profiles/replay/check_10487_field.py) |
| 5.3 | [Ramified class criterion](../../research/arithmetic/HECKE_COTANGENT_DIRECTIONS.md#inertia-and-the-conductor) | [3431 and 13823](../../research/arithmetic/hecke-slice-profiles/replay/check_ramified_classes.py) |
| 7.8 | [Distribution at a repeated root](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#distribution-at-a-repeated-root) | [Field and relative norm](../../research/arithmetic/hecke-slice-profiles/replay/check_431_raises_field.py) · [Held-out symbols](../../research/arithmetic/hecke-slice-profiles/replay/check_431_raises_symbols.py) |
| 7.8 | [Degree-24 test](../../research/arithmetic/hecke-slice-profiles/replay/check_raised_reciprocity.py) | Four fields through degree six, including two new predictions |
| 7.8 | [Four further fields](../../research/arithmetic/hecke-slice-profiles/replay/check_raised_primes.py) | [Upper symbols and the radical cube](../../research/arithmetic/hecke-slice-profiles/replay/check_raised_symbols.py) |
| 7.9 | [Integral A5 comparisons and replay](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#integral-comparisons-at-67-and-212651) | [Two degree-15 sieves and the 212651 sign test](../../research/arithmetic/hecke-slice-profiles/replay/check_a5_integral.py) · [ordinary root at 67](../../research/arithmetic/hecke-slice-profiles/replay/check_sign_freeness.py) |
| 7.10 | [Integral order and defect](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#integral-hilbert-comparison-at-norm-40289) | [Divided multiplication](../../research/arithmetic/hecke-slice-profiles/replay/check_hilbert_defect.py) |
| 7.10 | [Integral Hilbert comparison and prediction](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#integral-hilbert-comparison-at-norm-40289) | [Field and quaternion calculations at norm 40289](../../research/arithmetic/hecke-slice-profiles/replay/check_hilbert_40289.py) |
| 7.12 | [Testing more than one direction](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#testing-more-than-one-direction-at-prime-level) | [Seventeen field tests and the three chains at 169019](../../research/arithmetic/hecke-slice-profiles/replay/check_a5_readings.py) |
| 7.13 | [Integral comparison at a transvection](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#adding-a-prime-with-transvection-frobenius) | [Two raises of 212651](../../research/arithmetic/hecke-slice-profiles/replay/check_a5_transvection.py) |
| 5.1, 7.12.1 | [Multiplicity, cubic obstruction and integral comparison at 3407 and 83591](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#two-nonscalar-directions-at-3407) | [Field tests](../../research/arithmetic/hecke-slice-profiles/replay/check_cubic_parity.py) · [Products and four chains](../../research/arithmetic/hecke-slice-profiles/replay/check_cubic_chains.py) |
| 8.3 | [The sign orders and Wiles defect](../../research/arithmetic/HECKE_PRIME_DEPTH.md#wiles-defect-at-every-prime-depth) | [Two defects at 2351](../../research/arithmetic/hecke-slice-profiles/replay/check_wiles_2351.py) |
| 8 | [Full type and multiplicity](../../research/arithmetic/HECKE_PRIME_DEPTH.md#full-type-and-multiplicity) · [Raised socle](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#the-full-socle-at-a-repeated-root) | [Two prime-level boundaries](../../research/arithmetic/hecke-slice-profiles/replay/check_prime_boundaries.py) |
| 7.7 | [Squarefree old quotient and repeated roots](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#adding-each-prime-once) | [431, 5603 and 15947](../../research/arithmetic/hecke-slice-profiles/replay/check_squarefree_431.py) |
| 3.5, 6.7 | [Tame markings and the integral order at 7223](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#integral-comparison-at-7223) | [Primary spaces and products from full homology](../../research/arithmetic/hecke-slice-profiles/replay/check_7223_symbols.py) |
| 5, B.2 | [Two prime-level controls](../../research/arithmetic/HECKE_DYADIC_CLASS.md#trivial-dyadic-group-at-5791-and-2351) | [Field and sign-plus symbol checks, also including 6527](../../research/arithmetic/hecke-slice-profiles/replay/check_dyadic_position.py) |
| 4 | [Odd order class characters](../../research/arithmetic/HECKE_DYADIC_CLASS.md#odd-order-class-characters) · [the prediction at 17831](../../research/arithmetic/HECKE_DYADIC_CLASS.md#an-order-seven-prediction-at-17831) | [Field inputs for the four dihedral blocks](../../research/arithmetic/hecke-slice-profiles/replay/check_dihedral_fields.py) |
| 4.5, B.3, F | [Symbols, the boundary and the derived action at 17831](../../research/arithmetic/HECKE_DYADIC_CLASS.md#the-symbol-pencil-at-17831) · [two characters at 354871](../../research/arithmetic/HECKE_DYADIC_CLASS.md#two-characters-at-354871) | [Plus symbols](../../research/arithmetic/hecke-slice-profiles/replay/check_17831_symbols.py) · [order-17 field checker](../../research/arithmetic/hecke-slice-profiles/replay/check_order17_orbits.py) |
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
sage -python replay/check_a5_integral.py
sage -python replay/check_a5_integral.py --symbols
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
python3 replay/check_17831_symbols.py
python3 replay/check_prime_directions.py
python3 replay/check_prime_fourteen.py
python3 replay/check_prime_depth.py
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

The referee pass reran the three stored tables, the dihedral field checks, the order-17 certificate and the 17831 symbols. At 13823 the stored block gives Fricke rank 22 and a conductor quotient of dimension eight. The replay checks the stored multiplication, including the relation \(b^2=y^4\ne0\).

For the structural revision the scripts for the two dihedral field tests, residue patterns, one cyclic factor, the 26855 field, the dyadic positions, the opening operators and the 17831 symbols passed locally. The symbol ranks at 17831 over the binary field are 6 and 6. The seven pencil ranks are 6, 6, 6, 3, 6, 6, 6. Each rank over the trace field is one third of the binary rank.

For the new proofs, check the trace division in the torsion-free 233-sign quotient, and the coordinate swap and odd-valuation corrections over the sextic normal closure at 10487. The symbol checker at 7223 shares the path and linear algebra routines of the 59471 checker. An altered norm and a false vanishing assertion were both rejected in internal negative controls.

The prime-level revision reran every checker listed in Appendix G, including the field and symbol checks at 59471. The order-17 script requires Python with python-flint. For §5.2, an expert reader should check nonscalarity after sign projection, the use of inertia characters after twisting and the ambiguity of the cubic cochain. The comparison at 59471 is internal. It does not answer the general question of higher depth for 117.

PARI's `nfisisom` verified that the two polynomial pairs at 5791 and 2351 describe the same respective fields. In the alternate generators used by the existing dyadic-position checker, the roots for the paper's polynomials are \((-x^2+x+10)/8\) and \((-x^2-2x+24)/16\), respectively. The earlier extrapolations of length 10 at both levels failed.

Earlier internal runs included the 231519 norm, row and power calculations, the 26855 kernel and theta controls, and the index-two field, theta and table checks. The 14351 operators were selected using the table. The separate theta verification does not use it. The default survey checks all top ranks and recomputes 134 of the 142 stored distributions. Use the full flag for the remaining eight. The prime-level comparison in §5.2 assumes negative discriminant, complete splitting at 2 and odd cubic class number. The auxiliary-prime example at 193 in the [supporting note](../../research/arithmetic/HECKE_DEFORMATION_COMPARISON.md#the-unrestricted-prime-at-37087) concerns modular points.

The 17831 prediction is recorded in revision 3b880b410 and the 546431 prediction in 8fbe53198fe78e87e76c0198d414ca0725a309f8. An earlier internal reader checked the nonprimitive sign argument. These checks do not constitute an independent review of the revised proof.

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
