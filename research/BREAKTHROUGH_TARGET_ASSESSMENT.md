# Breakthrough target assessment

Updated 14 December 2026.

- **Primary target.** Prove the unrestricted Strong Factorial Conjecture.
  The internal univariate binomial theorem covers every terminal order.
  The first unresolved two-monomial milestone is uniform coprimality
  at terminal fifteen, for moments of orders fourteen and fifteen in
  the remaining ordinary profiles of arbitrary dimension.
  [Strong Factorial assessment](#strong-factorial-conjecture-primary-target)
- **Secondary target.** Test whether every Gaussian phase with unit
  period \(1-t\) has a nonpolynomial period for some canonical Wick-power
  marker fixed for that phase. A proof would establish unrestricted
  safety-to-purity.
  [Gaussian assessment](#gaussian-safety-to-purity)
- **Other frontiers.** The current candidates are plane Keller boundary
  geometry, regular witnesses on the remaining compact Mathieu spaces,
  every-target prime-semigroup counts in power-short windows, and a
  quantitative improvement at the unit radical budget.
- **Deferred.** Both fixed knot inputs have exact meridional-rank
  certificates. The three-meridian implication remains the target if this
  programme resumes.
  [Meridional-rank assessment](#meridional-rank-deferred-after-the-current-checkpoint)

## What transfers across the eight topics

The [graph](DEPENDENCIES.md) records implications and the
[bounds table](BOUNDS.md) records domains. This review covers specific
theorem statements available by 14 December 2026. A question here
describes a gap in our argument. Priority and the status of other
approaches require separate review.

### Gaussian moments and partitions

[Wilson, Theorem 1](https://arxiv.org/pdf/2607.23887) forces strictly
one-sided rotation weights for a complex polynomial of two independent
standard real Gaussians when **all** its positive moments vanish.
For the ternary cubic prefix problem use the third variable \(Z\)
as a marker. The conditional moment \(E_{X,Y}P(X,Y,Z)^m\) has degree
at most \(3m\). By orthogonality its vanishing is equivalent to that
of the mixed tests with Hermite indices \(0,\ldots,3m\) in \(Z\).
If these hold for every \(m\), Wilson applies at every specialization.
Opposite weights with nonzero polynomial coefficients would coexist
away from finitely many values of \(Z\), so the side is uniform.
For **GAP-TERNARY-PURE-PREFIX** reduce the first mixed tests modulo
the radical of the prefix ideal on a chosen rotation chart. A change
of axis may be necessary. Conditioning alone cannot supply these
identities from unmixed moments.

For balanced three-cell stability the [unrestricted gap](plurality-stability/THREE_CELL_COVERAGE.md#unrestricted-intervals) is
\(23/25<\rho<1-2\cdot10^{-48}\). The repaired \(39/50\) theorem
proves earlier interval statements by restriction. The old weighted
\(1/400\) reserve needs its own arithmetic. For the next extension,
constrain measurements at adjacent radii to come from one partition.
Test whether an extremizer for the angular bound can simultaneously
saturate its radial price. A stronger cutoff for restricted arcs alone
leaves the unrestricted interval open.

### Plane Jacobian maps

The [small Orevkov profiles](jacobian/monodromy-theory/OREVKOV_SMALL_BOUNDARY_DATA.md)
give a conditional lower bound of fifteen sheets under the boundary
theorem and relations of Adachi I. The [pencil arguments](jacobian/monodromy-theory/OREVKOV_TWO_SMALL_PENCILS.md)
exclude the marked rows at twelve and fourteen. The [quartic square](jacobian/monodromy-theory/OREVKOV_INDEX_THREE_SQUARE.md)
excludes profile F at fifteen. The remaining fifteen-sheet profile
and the surviving sixteen-sheet row are excluded under the additional
degree formula and conditional plane inversion through 124. The
[ruled surface argument](jacobian/monodromy-theory/OREVKOV_EIGHTEEN_RULED_SURFACE.md)
eliminates both labelings at eighteen. The [common-axis formula](jacobian/monodromy-theory/OREVKOV_PARTIAL_DEGREES.md)
turns the row at twenty into partial degrees \(21,14\), within the
internal inversion range even though its total degrees are \(126,84\).
Thus the same assumptions give at least twenty-one sheets.
At twenty-one the pencil minimum of Adachi IV would leave G and H.
Their common-axis primitive corners are \((4,12)\) and \((7,21)\).

[Enrich Lucas and Planas-Vilanova, Theorem 2.4](https://arxiv.org/pdf/2611.29705)
bounds the number of rational base points by the number of maximal
components, then by the quotient dimension and finally the function-field
degree. Apply it in characteristic zero to \(F-b\) for each target \(b\).
Over \(\mathbb C\), étaleness makes every nonempty fibre reduced of
dimension zero, so the first three counts agree. The deficit at a cusp is a length identity by finite flatness of the
normalization. The [coupled coordinate slices](jacobian/monodromy-theory/PLANE_COUPLED_SLICE_ROTATION.md)
give an internal exclusion through six sheets. In every frame reduced
on both sides the sheet count is at least twice the larger coprime
degree. At six sheets the two remaining lists of poles contradict
the genus constraints on a degree-two pencil.
[Jaswal, Theorem 1.1 and Corollary 1.2](https://hexagonmath.org/pdf/2612.01596v1)
claims exclusion through eight sheets. The [shorter six-sheet route](jacobian/monodromy-theory/SIX_SHEET_BOUNDARY_BUDGET_AND_MONODROMY.md#a-shorter-six-sheet-reduction-using-primitivity)
combines his earlier pole and genus data with the repository's
primitivity theorem. Check the edge propagation and approximate-root
estimates before relying on this input. At nine sheets the
[pole-divisor test](jacobian/monodromy-theory/SIX_SHEET_BOUNDARY_BUDGET_AND_MONODROMY.md#a-nine-sheet-test-and-the-ratio-three-to-eight)
conditionally excludes the normalized ratio \(3/8\), already
excluded by the reduced ratio bound. The
[three-vertex argument](jacobian/monodromy-theory/SIX_SHEET_BOUNDARY_BUDGET_AND_MONODROMY.md#separation-for-three-pole-vertices-at-nine-sheets)
gives separation in the last row using the pole and split
data. The same separation follows directly from the closest
separation estimate for identical groups. With the additional ramification, approximate-root and
factorization inputs, the genus is at most seven and \(k-l\le48\)
across all six rows. For the three equal vertices impose this last
bound at each merge and trace the surviving splits to the terminal
condition \(z<1\).

[Gao, Theorem 1.1](https://arxiv.org/pdf/2608.00222) gives useful
higher-dimensional controls. In particular \(F_6\) splits off an
identity coordinate and leaves a **four**-dimensional degree-six
example. The theorem excludes a further stable splitting there.

### Four-variable Hessians

[Adamus and Hajto, Theorems 1.1, 1.2 and Corollary 12.1(a)](https://arxiv.org/pdf/2611.37416)
give another route to the structural alternative. Over \(\mathbb C\)
there is a common isotropic direction for every Hessian in the family.
A direction of potential degree at most two suffices for the dichotomy.
In the nonautomorphism case the potential has linear coordinates giving
\(E(x,y)+zC(x,y)+wA(x,y)\) with a noninjective planar Keller map
of component degrees at most the potential degree minus one.
Consequently any planar inversion bound \(d\) excludes that alternative
through potential degree \(d+1\). This also works without a degree cap
given JC2. The preprint route is recorded separately pending review.
The current unconditional internal cutoffs in this chain are 104 and
105. The 107/108 and 124/125 pairs still carry assumptions about the
plane degree census. Corollary 12.1(c) retains the pair \((72,108)\).
Compare the common zero set of the coefficient quadrics
\(v^t\mathrm{Hess}(f)v\) with the line furnished by the two doubling
coordinates, first on the quintic potential strata where Theorem 1.3
avoids the general affine-direction argument.

### Factorial windows and exceptional scales

[Edo and van den Essen, §2.1](https://arxiv.org/pdf/1304.3956)
give the relevant quantifiers. Taking \(n=1\) in Strong Factorial
gives a nonzero moment among the first \(s\) for every nonzero
polynomial of support size \(s\). Hence **FACTORIAL-GENERAL-SFC**
implies **FACTORIAL-GENERAL-FC**. Restricting to two monomials in
arbitrary dimension or to the polynomial monomial-linear frames gives
the respective window statements over any characteristic-zero field.
Indeed the field generated over \(\mathbb Q\) by the finitely many
coefficients embeds into \(\mathbb C\) by choosing a transcendence
basis and extending over its finite algebraic extension. The embedding
preserves the support and commutes with the integral factorial functional.
A failure of either restricted statement would survive over \(\mathbb C\).
At terminal fifteen the private total five has already been excluded.
Test the positive-contact equations for the two orders using the
same retained rows and integer drift.

The [complex Schanuel application](factorial/image-rigidity/ELLIPTIC_TRIANGLE_POLYNOMIAL_PERIOD_RELATIONS.md#the-complex-schanuel-input-and-a-restriction-on-exceptional-scales)
bounds exceptional scales in rank \(\rho\) by \(\rho+2\).
A possible way to reach scale one is to propagate a hypothetical
dependence at one to three distinct positive powers of a single real
algebraic \(a>1\). The four exceptions would belong to a rank-one
group. Even different polynomial relations at the four arguments
would suffice. Such propagation is the missing step.

### Dixmier

[Kanel-Belov and Fedorov, Theorem 1.6](https://arxiv.org/pdf/2610.33919)
prove JC2 implies generalized \(\mathrm{DC}'_1\). Their converse assumes
Conjecture 1.5. For **DIX-GAP-PLANE-KELLER-DENSE-OPEN-GRAPH-LIFT**,
try gluing local graph lifts across one boundary divisor of a Keller
map. Track the scheme structure of the arithmetic \(p\)-support and
normalized multiplicity one after shrinking a single integral base.
Matching reduced supports or proving uniqueness of an existing lift
leaves existence at every closed point of that open set to prove.
[Zheglov, Theorem 1.1](https://arxiv.org/pdf/2410.06959) concerns
ordinary DC1. The repository's reconstruction and averaging checks
remain outstanding even for that statement.

### Meridional rank

[Gao, Gu, Li and Wang, Theorems 1.1 and 1.3](https://arxiv.org/pdf/2611.15673)
give \(ar=mr=b=2^{N+1}\) for iterated untwisted Whitehead doubles of
a nontrivial two-bridge knot. Their square-knot calculation limits the
use of maximal augmentation rank as a general induction hypothesis.
For the torus application start at \(T(3,4)\), outside the two-bridge
case. Test whether a maximal-rank peripheral family has a component
that survives **two** successive Whitehead gluings with the required
dominance and nondegeneracy. A rank computation at a single point
cannot verify the iterable-branch hypothesis.

### Arithmetic

* The [joint radical estimate](arithmetic/ERDOS_943_TRUNCATED_VOJTA.md#actual-kernel-graphs-and-six-cycles)
  acts on actual summands. It controls all seventeen registered cycle
  residuals for one coefficient pair at a time. How many coefficient
  pairs can be active at the same target after identifying equal
  summands? A count of compatible kernels without realized edges
  would need a different argument.
* [Pagano's imaginary first moment and the signed second moment](arithmetic/GENERALIZED_DIHEDRAL_COUNTS_FROM_QUADRATIC_TORSION.md#stronger-moments-from-paganos-inputs)
  lead to different field counts. The first test for a ramified
  asymptotic is the exact-conductor character average at one tame prime.
* [Roulleau, Theorem 1 and Proposition 7](https://arxiv.org/pdf/2612.15853)
  reduce rational \(abc\) to \(x^3+y^2=z^2\) with \(x\) even,
  positive entries and \((x,y)=1\). The construction has height
  comparable to \(c^{18}\) and radical at most a constant times
  \(c^{17}\operatorname{rad}(abc)\). A fixed budget \(\lambda\)
  becomes \((17+\lambda)/18\) up to constants. Thus a test at the
  unit budget needs explicit constants and control of the image
  multiplicity. There is no automatic saving at \(\lambda=1\).
* [Alpöge's 7 December statement archive](https://alpo.ge/statements_only.tar.gz)
  contains Lean specifications for effective Mordell, sharp uniform
  point counts and Szpiro. The inspected target declarations use
  `sorry`. For Hall, compare the height of the chosen plane model and
  the discriminant of the field before importing any effective result.
  The weaker first-height bound already follows from the retained
  effective \(abc\) input.
* In the normalization \(a_3T(\log T)^9/9!\),
  [O'Neill, Kirkby, Astra and Fable, Theorem 2 and Proposition 3](https://charlesponeill.com/maths-releases/zeta-sixth-moment/zeta-sixth-moment.pdf)
  give a liminf lower bound \(41.6406029094\ldots\) and a ceiling
  \(41.9462895683\ldots\) for their specified enlarged projection
  family. The predicted coefficient is 42. For
  **GAP-ZETA-SIXTH-MOMENT-AVERAGED-REMAINDER**, isolate a test in
  the complement of that span and check whether signed shift
  cancellation survives its weight. The ceiling concerns that method.
  [Anthropic's Theorem A](https://assets.claude.com/95c246936988e43127bc6b2ceb7077c1dad2d68e.pdf)
  bounds proportions of simple critical-line and distinct zeros.
  Neither estimate supplies the signed small-oh remainder.

### Foundations

The [prescribed quintic test](foundations/extended-geometry/CM_NEWTON_MU_ORDINARY_SELECTED_PATHS.md#a-test-at-the-prescribed-point)
identifies a single coefficient controlling the interior Newton
vertex, including the specialization \(t=3\). A further problem is to
count its distinct roots for \(t\in\mathbb F_p\setminus\{0,1,2\}\)
as \(p\equiv3\bmod5\) varies. Start with the gcd of the coefficient
polynomial and \(t^p-t\) after removing the excluded points.
The balanced characters are nonconsecutive here, so one cannot
apply a lower bound requiring consecutive balanced characters.
This problem across rational branch parameters differs from the
density question for one fixed characteristic-zero cover.

## Plane Jacobian conjecture

**Quantifiers.** For every characteristic-zero field k and every P,Q in k[x,y],
does Jac(P,Q) in k* force k[P,Q]=k[x,y]? One verified noninvertible pair
disproves it.

**External frontier.** There is no single strongest partial theorem: component
degree, generic degree, symmetry and boundary hypotheses are distinct.
Domrina's published general four-sheet theorem excludes generic degree four;
the primary statement and limitations are recorded in
[the plane A4 source audit](jacobian/monodromy-theory/PLANE_A4_MONODROMY_EXCLUSION.md).
Gao's November revision of
[arXiv:2608.00222](https://arxiv.org/html/2608.00222v2) explains actual
counterexamples in dimensions at least three and explicitly leaves the plane
open. This is a preprint. Borisov--Gabber--Vasiu's September
[arXiv:2609.05746v1](https://arxiv.org/html/2609.05746v1), Theorem 28.6,
constructs plane counterexamples to the prime-to-characteristic formulation
over every algebraically closed positive-characteristic field. These do not
by themselves settle characteristic zero.
The [planar degree bounds](#four-variable-hessian-conjecture-and-planar-degree-bounds)
track the conditional $(72,108)$ exclusion and the newer exclusions of
specified normalized Newton shapes.

**Repository evidence.** The explicit characteristic-zero Keller collision
in dimension three has an internal proof. In the plane, birational inversion
and the coupled slice proof force at least seven generic sheets
for any counterexample. The improvement to nine remains conditional.
Cotangent doubling preserves the whole scheme
fibres, finite locus, normalization and geometric permutation action. The
same lower bound transfers to positional rank-two Weyl assignments and,
under Tang's structural alternative, complex four-variable Hessian gradients.
[Dimension-three construction](jacobian/cubic-reduction/PROOF12.md) ·
[Cotangent transfer](jacobian/monodromy-theory/COTANGENT_MONODROMY_TRANSFER.md)

**Using both deck cases for plane inversion.** If any complex plane Keller counterexample exists, choose one of
smallest generic degree and scale one target coordinate to make the
Jacobian one. The [common-pencil theorem](hessian/hc4-triangular-graphs/COMMON_UNRAMIFIED_PENCIL_AND_AUTOMATIC_ADDITIVE_COMPLETION.md)
gives a cyclic generic rational deck group. In the nontrivial case
the actual target is covered by the [rational pole atlas](jacobian/affine-complements/CANONICAL_DECK_JET_FIELDS_AND_RATIONAL_POLE_ATLAS_COVERAGE.md), so an exclusion of
all actual cyclic targets would rule out that case. The other input
needed for inversion is exclusion of a minimal counterexample with
trivial deck group. A complete normal form in that case would satisfy
the weaker coverage question. It could still contain counterexamples
and therefore cannot serve as this exclusion. Together the two
exclusions imply plane inversion. Generic degree minimization does
not minimize either component degree.

**Canonical finite étale receivers.** The two atomic construction questions share the same presentation-free
input and prescribed complete fibre. A canonical atomic receiver with
bounds on both generic degree and dimension supplies the degree-controlled
coupling by forgetting the dimension estimate. A degree estimate by
itself does not supply dimension control. The stable factorization in
[Section 5 of the filter proof](jacobian/universal-keller-canonical-filter/PROOF.md) rules out this particular filter as a solution to either.

The repository also establishes a
[uniform radial lifting mechanism](jacobian/mixed-characteristic-lifting/BGV_ODD_PRIME_LIFTING.md):
the selected odd-prime BGV maps have a compatible determinant-one polynomial
lift modulo every p^n, but the constructed exact p-adic lift is provably
nonpolynomial. Its truncation degrees are necessarily unbounded. The proof
is uniform and the finite replays check its formulas. For arbitrary
nonautomorphic reductions the [depth criterion](jacobian/mixed-characteristic-lifting/BGV_ODD_PRIME_LIFTING.md#a-uniform-depth-bound-for-a-fixed-degree-cap)
is equivalent to plane inversion at the same cap. In particular every
determinant-one lift has degree at least 105 once \(n\log p>H(104)\).
This cutoff is too large to decide the degree-81 question modulo 81.

**Single obstruction on this route.** Construct a bounded-degree polynomial
lift through a different deformation, or prove a universal obstruction to
such algebraization. Higher congruence compatibility alone supplies neither.
The radial construction is excluded by an exact function-field degree
comparison. The stronger [critical-genus obstruction](jacobian/mixed-characteristic-lifting/BGV_CRITICAL_GENUS_AND_RATIONAL_CORRECTIONS.md)
now excludes EVERY dominant rational source correction of the fixed integer
seed, even with an arbitrary dominant rational target correction. Its unique
critical curve has positive genus and ramification index two. This is an
all-degree field-geometric obstruction, not a bounded ansatz search.
The next useful action must change the seed's finite extension or use an
algebraic correction with a proved polynomial landing; another rational
normalization of that seed cannot resolve JC2.

**Impact test.** An actual plane pair or a universal impossibility theorem
would settle the remaining characteristic-zero conjecture. The radial
lifting theorem is useful route evidence, not achievement of that impact.
Further digits or optimal finite-lift degrees are not the next objective.

### Four-variable Hessian conjecture and planar degree bounds

**Tang's structural alternative.** For a complex four-variable polynomial
$f$ with nonzero constant Hessian determinant, Tang's Theorem 1.1 gives
either an invertible gradient or constant linear coordinates in which

$$
f=R(x,y)+zA(x,y)+wB(x,y),\qquad \det D(A,B)\in\mathbb C^\times.
$$

The repository's v1 reproduction records this alternative as HCTANG2, and
the Ricci-flat HC4 theorem uses it. The extracted v1 and v2 PDF texts agree
after normalizing the version stamps.
[Tang v1](https://hexagonmath.org/2611.00156v1),
[Tang v2](https://hexagonmath.org/2611.00156v2),
[HCTANG2](hessian/tang-hc4-audit/STRUCTURAL_REVIEW.md),
[Ricci-flat HC4](hessian/hc4-triangular-graphs/RICCI_FLAT_HC4_AND_ONE_DIMENSIONAL_JACOBIAN_IMAGES.md).

**Conditional corollary (HC4 through total degree 101).** Assume Tang's
structural alternative. An invertible linear change preserves total degree
and gradient invertibility, since $\nabla(f\circ L)=L^T(\nabla f)\circ L$.
For a hypothetical counterexample of degree at most 101, the alternative
therefore gives $\max(\deg A,\deg B)\le\deg f-1\le100$, since the
$zA$ and $wB$ monomials cannot cancel. The classical planar bound
implies that $G=(A,B)$ has a polynomial inverse. The last two gradient
outputs recover $b=(x,y)$ by $G^{-1}$. The first two recover
$v=(z,w)^T$ by solving

$$
D G(b)^T v=(f_x,f_y)^T-\nabla R(b).
$$

The matrix has a nonzero constant determinant, so its inverse has
polynomial entries. This contradicts the assumed counterexample.
[Tang v2, Lemma 1.2](https://hexagonmath.org/pdf/2611.00156v2),
[Moh's degree-100 result](https://doi.org/10.1515/crll.1983.340.140),
[Moh's statement of the bound](https://www.math.purdue.edu/~ttm/jacobian),
[Wang's revision of Moh's algorithm](https://doi.org/10.11650/twjm/1500407850).

The transfer takes any planar component-degree bound $d$ to potential
degree $d+1$. In particular, Nguyen's published degree-104 theorem
gives a conditional HC4 bound of 105 using Tang. The degree-108 lower
bound claimed in the Guccione–Guccione–Horruitiner–Valqui preprint would
give HC4 through 108, since it excludes planar counterexamples of degree
at most 107. In the reverse direction, cotangent doubling
$f=zA+wB$ gives a potential of degree exactly $1+\max(\deg A,\deg B)$
whose gradient is invertible exactly when $G$ is. Under Tang's
structural alternative, HC4 through degree $d+1$ and JC2 through
degree $d$ are equivalent over $\mathbb C$ for each $d\ge 1$.
The same reduction identifies JC2 as the remaining unrestricted
problem for HC4.

**Degree restriction and the residual Laurent systems.** Use the
Guccione–Guccione–Horruitiner–Valqui reduction in its existential form.
If a counterexample of maximum component degree below 125 exists, a
reduced candidate has degrees 72 and 108 and reaches the remaining
\((8,28)\) case of their Section 2. An unordered degree pair in the
reduction describes a chosen representative. Indeed, composing an
unequal-degree pair \((P,Q)\) with the target shear giving \((P+Q,Q)\)
preserves the Keller property, invertibility and maximum degree while
making both component degrees equal to \(\deg Q\) when \(\deg Q>\deg P\).

Assume Tang's structural alternative. A four-variable Hessian
counterexample of potential degree at most 125 gives a planar
counterexample of maximum component degree at most 124. Under the
planar reduction, existence in this range therefore supplies a planar
candidate of degrees 72 and 108. Conversely a planar counterexample
with these degrees gives, by cotangent doubling, a Hessian
counterexample of degree exactly 109, without a structural assumption.
Under both inputs, the existence question through potential degree 125
is equivalent to existence at degree 109, and the bounds through
potential degree 108 and planar degree 107 follow.
[Guccione–Guccione–Horruitiner–Valqui, arXiv:2204.14178v1, Theorem 2.1 and Section 2](https://arxiv.org/abs/2204.14178).

Proposition 4.3 sends the remaining case to two explicit Newton
configurations in \(\mathbb C[x,x^{-1},y]\) with bracket \(x^2\).
Helali reports characteristic-zero unit-ideal identities excluding the
two transcribed coefficient systems. In the harder configuration a
sign split and an involution reduce the exclusion to a forced
specialization followed by exact identities. Strinz gives a different
valuation argument with a separate hypothesis on its alpha-strip
normalization. If the GGHV reduction is exhaustive and the Helali
transcription and exclusions hold for the actual Laurent configurations,
then planar inversion holds through degree 124. Under Tang, the same
inputs give Hessian inversion through potential degree 125.
Independently, any proof of HC4 through potential degree 125 gives
planar inversion through degree 124 by doubling. The coefficient
identities and their normalization have an explicit verification
obligation in the graph.
[Helali's report and exact certificates](https://github.com/bilLkarkariy/jc2-72-108-exact-certificates)
and [Strinz's conditional valuation proof](https://github.com/wstrinz/plane-jacobian-72-108).

**Santibáñez-Leal's coefficient-system exclusions.** Version 0.38,
Section 6.6, reports separate proofs of emptiness for the two coefficient
systems with Laurent bracket $x^2$. Case 2 uses an exact Singular standard
basis over the degree-35 coefficient field $\mathbb Q[a_7]/(H)$
(EXP-137). Theorem 6.2 handles Case 1 by reducing to a quintic field,
splitting into two branch ideals and obtaining a nonzero constant at
each leaf of a resultant-chain certificate (EXP-146). The degree bounds
in Proposition 4.19 and the specialization argument in Theorem 4.21
are what make the single-prime calculation a characteristic-zero
certificate. The paper credits Helali with the earlier exclusion.

Theorem 6.3 assumes that GGHV Proposition 4.3 is exhaustive and that
the band equations encode its polygons. With those premises and
GGHV Theorem 2.1, a complex plane counterexample must have maximum
component degree at least 125. Section 6.1 checks the hypotheses of
GGHV Theorem 5.1 for the three printed $(9,24)$ polygon classes
(EXP-147). The proof of that imported theorem and the coverage of the
class list still require review. The existing verification obligation
also requires matching the band encoding, the Case 1 field and branch
reductions, and the exact certificate inputs and degree bounds.
The preprint provides an additional route for that audit.
[Zenodo v0.38](https://zenodo.org/records/24358296) ·
[Retained preprint, Sections 4.4, 6.1–6.2, 6.6 and 9](jacobian/planar-degree-frontier/sources/santibanez-leal-planar-keller-v0.38.pdf).

[Nguyen, Theorem 3.6](https://doi.org/10.2989/16073606.2025.2482655)
gives the published planar bound through degree 104.

**Niedbala Giraudin's normalized Newton exclusions.** Theorem 1.2 of
the $F_2$ preprint excludes the standard $(m,2m-1)$ pairs over an
algebraically closed characteristic-zero field, for every $m\ge2$, with
nonzero constant bracket and Standing Data 1.1. The component degrees
are $(25m,25(2m-1))$. The standing data prescribe the starting triple
$((5,20),(1,0),(5,-1))$, the successor-direction normalization and a
first-edge root of multiplicity two giving the final corner $(7/5,2)$.
The generic-fibre residue calculation uses an algebraic coefficient
constraint from Lemma 5.1. For $m=3$ it recovers the stated $(75,125)$
exclusion. Other shapes of degrees $(50,75)$ and $(125,225)$ fall outside
Standing Data 1.1.
[Hexagon 2611.00685v1](https://hexagonmath.org/2611.00685v1) ·
[Retained preprint, Standing Data 1.1, Theorem 1.2 and Sections 5–7](jacobian/planar-degree-frontier/sources/niedbala-giraudin-f2-2611.00685v1.pdf).

Theorem 1.2 of the degree-147 preprint excludes both normalized
$(147,98)$ and $(98,147)$ shapes with starting corner $(7,42)$ and
final corner $(13/7,6)$. Standing Data 1.1 prescribe the starting
triple $((7,42),(1,0),(7,-1))$ and successor direction. Lemma 1.3
derives the single-root first edge from those conditions. Lemma 5.1
classifies the leading degree-18 and degree-12 polynomials by the
Davenport–Zannier equality $\deg(u_3^2-w_2^3)=7$ and counts six classes
up to the stated symmetries. Proposition 5.2 reports the remaining
unit-ideal calculation over the sextic coefficient field. This is a
precedent for using the equality-case classification in a Keller
chart, alongside the repository's separate
[marked quadratic calculation](jacobian/affine-complements/MARKED_QUADRATIC_DAVENPORT_ZANNIER_EXCLUSION.md).
The degrees in the preprint's Laurent chart and the ruling degrees
of the marked quadratic model have separate hypotheses.
[Hexagon 2611.00897v1](https://hexagonmath.org/2611.00897v1) ·
[Retained preprint, Standing Data 1.1, Theorem 1.2 and Sections 5–6](jacobian/planar-degree-frontier/sources/niedbala-giraudin-dz147-2611.00897v1.pdf).

Both exclusions rely on the GGV normalization results and the specified
exact calculations. A bound covering all component degrees through 150
would require exclusions covering the whole relevant census. In particular,
the later GGHV intersection-number paper uses an inequality where the
early preprint used an equality to claim a wider exclusion.
[GGHV, arXiv:1708.09367v2](https://arxiv.org/abs/1708.09367v2).

**Giraudin's total-degree-five theorem.** The unrefereed preprint gives a
separate low-degree argument using weighted Hessian-determinant layers,
Schur complements, partial Legendre transforms, and exact Gröbner-basis
and radical-membership certificates. Its five ancillary verifiers report
247 checks, with the ternary top handled in a separate preprint. The
dead-direction lemma treats $f=P(u_1,u_2,w)+sR(u_1,u_2)$. If $P_{ww}\ne0$
as a polynomial, constant Hessian
determinant forces $R$ to be affine after a linear change in the base,
and the proof uses fibrewise HC2. If $P_{ww}=0$, write $P=P_0+wP_1$.
Then $\det\operatorname{Hess} f=\det D(R,P_1)^2$, and the proof uses
planar inversion through degree four. The repository already records
the preprint's scope. In the exact quintic Meng–Yang graph exclusion,
the graph has degree five and the pulled-back potential has total
degree sixteen, outside the preprint's hypothesis.
[Giraudin v1, Lemma 4 and Section 6](https://hexagonmath.org/pdf/2611.00161v1),
[ternary-top preprint](https://hexagonmath.org/2611.00134),
[graph-degree comparison](jacobian/affine-complements/NORMAL_FORM_COVERAGE_AND_COMMON_LEADING_DIVISORS.md#8-the-november-preprint-and-the-graph-degree-convention),
[quintic graph exclusion](jacobian/affine-complements/FULL_COMPLEX_QUINTIC_GRAPH_EXCLUSION_AND_CUBIC_NILPOTENCE.md).

**Four-body central configurations.** Tomar's mass map is proper and its
critical loci include folds and cusps. The interval certificates,
reported Lean formalization, and treatment of exceptional parameter
strata may inform certification at the boundary of compactified Keller
maps. A complex Keller map is étale on the affine source. If it were
proper, it would be a finite étale cover of a simply connected target
and hence an automorphism. For HC4, the potential application is to
certification within the existing work on nonproperness at infinity.
[Tomar v1](https://hexagonmath.org/2611.00378v1).

**HC4 research priorities**

1. Independently audit Tang v2, concentrating on the weighted-wall
   termination and the exceptional cases in Sections 3–4. Formalize
   the degree-bound transfer with the structural theorem as an explicit
   hypothesis.
2. Independently reproduce Giraudin's quintic proof. Replay the ancillary
   verifiers, including the separate ternary-top verifier, and check that
   the unary, binary and ternary normal forms cover every complex coefficient
   stratum, including the exceptional branches.
3. Keep global polynomial termination and nonproper planar Keller maps
   as the main breakthrough targets for this programme. The live
   implications are automatic first-velocity membership in the ordinary
   codifferent in a source-finite frame, automatic sixth-moment trace
   perfection, and elimination or realization of the remaining ramified
   polar folds with the full finite target normalization and trace pairing.
   In the exceptional index-two chart \((t,s)\), a candidate pair with
   Jacobian \(Js\) must give polynomials in the original coordinates
   \((a,b)\) after substituting \(s=b\) and \(t=(a-b^{-2})/b\). The marked
   quadratic ruling-six model has already been excluded.
   [Exceptional whole charts](hessian/hc4-triangular-graphs/EXCEPTIONAL_POLAR_FOLD_WHOLE_CHARTS_AND_BIRATIONAL_IMAGES.md),
   [marked ruling-six exclusion](jacobian/affine-complements/RULING_SIX_SQUARE_DEFORMATION_AND_MARKED_QUADRATIC_EXCLUSION.md),
   [Codifferent criterion](hessian/hc4-triangular-graphs/CODIFFERENT_PREIMAGES_UNDER_TARGET_DERIVATIONS.md),
   [trace criterion](hessian/hc4-triangular-graphs/EVEN_MOMENT_LATTICES_AND_SIXTH_MOMENT_TRACE_TEST.md),
   [ramified polar folds](hessian/hc4-triangular-graphs/RAMIFIED_FOLD_VALUATIONS_AND_COMMON_COORDINATE_POLES.md).

### Rejected transfer shortcuts: formal boundary data

A different JC2 proposal asks for a global polynomial Darboux pair on
`A_m=C[y,u,v]/(y^m v-u(u-1))`, for some `m>=2`. Its nowhere-vanishing
form is `Omega=dy wedge du/y^m`; the corresponding brackets are
`{y,u}=y^m`, `{y,v}=2u-1`, `{u,v}=m y^(m-1)v`.
The issue is a SINGLE global pair with `{F,G}=1`. Exactness of the form,
a sum of brackets equal to one, and solvability of all boundary jets
do not supply that pair. Such a pair would disprove JC2: the chart
`j(y,s)=(y,sy^m,s(sy^m-1))` pulls `Omega` back to `dy wedge ds`.
If the restricted Keller map were an automorphism, `s` would belong to
`j* A_m`. Its global extension would satisfy `y^m s=u`, impossible on
the omitted line `y=0,u=1`.

Here is an explicit internal countercheck against the boundary-jet
shortcut, uniform in `m`. Work in the y-adic completion of `A_m` and set

```text
q=2u-1,  B=1+4y^m v=q^2,
epsilon=q B^(-1/2),
R=sum_(k>=0) binom(-1/2,k) 4^k v^k y^(mk+1)/(mk+1),
r=epsilon R,
h=(2/3)(sqrt(1+3r)-1),
F=v^2-1-h,  G=v^3-v-(3/2)vh.
```

All square roots have constant term one. Since `epsilon^2=1`,
`d epsilon=0`, and `R_y=B^(-1/2)`, one has
`dr wedge dv=dy wedge dv/q=Omega`. Also
`r=h+3h^2/4`, and direct differentiation gives
`dF wedge dG=(1+3h/2)dh wedge dv=Omega`.
Thus `{F,G}=1` as a formal identity.

On BOTH boundary components `y=0,u=0` and `y=0,u=1`, the pair restricts
to `gamma(v)=(v^2-1,v^3-v)`. This is an immersion because its derivatives
`2v` and `3v^2-1` have no common zero, but
`gamma(1)=gamma(-1)=(0,0)`. For every `N>=1`, choose compatible global
representatives `F_N,G_N` modulo `y^(N+1)`. They exist by the definition
of completion, and satisfy `{F_N,G_N}=1 mod y^N`: the bracket lowers
y-adic order by at most one. Nevertheless this particular formal `F`
is not in `A_m`. On the closed line `v=0,u=0` it becomes
`-1-(2/3)(sqrt(1-3y)-1)`, which is not a polynomial, since a square
polynomial cannot have the simple zero of `1-3y`.

For `m=2` the same check also tests a proposed invariance shortcut.
The conformally symplectic self-map
`H(y,u,v)=(y(2u-1),(2u-1)^2,4v)` has `H*Omega=4Omega`.
Its boundary action is `u -> 1, v -> 4v`. If `H*G` belonged to
`C[F,G]`, evaluation at the boundary points `v=1,-1` would give
the same value. Its actual values are `60,-60`. So even this exact
formal Darboux pair need not generate an H-stable subalgebra.
No assertion about automatic stability of GLOBAL polynomial pairs
follows from this formal countercheck.

The displayed all-order identities are a written argument; exact
truncation checks at `(m,N)=(2,3),(2,5),(3,4),(5,4)` are finite controls
only. They do not exclude another formal pair that terminates, another
global polynomial pair, or JC2 counterexamples. The missing step remains
a GLOBAL polynomial construction or obstruction. Further boundary jets,
or a stability claim based only on these local data, do not remove it.
No new full-conjecture result or independent review is claimed here.

A separate source check also prevents importing a general
rational-component inversion theorem from
[Assi's arXiv:1807.03991](https://arxiv.org/abs/1807.03991):
the author withdrew it in 2019 because the main argument was incomplete.
Any use of a valid rational-fibration inversion theorem must retain its
additional hypotheses.

## Restricted-prime sums

**Quantifiers.** Let C={n>=1: every prime divisor of n is 1 mod 12}, including 1.
For every sufficiently large N=2 mod 12 the repository proves N=a+b with
a,b in C, including the fixed interval N/3<=a,b<=2N/3. The short-window
target asks for every sufficiently large admissible N to have such a pair with
|a-N/2|<=N^(1-epsilon) for some fixed epsilon>0. A separate target asks
for pointwise correlations with three dependent factors.

**External frontier.** The directly inspected published inputs include
Loughran--Matthiesen's JEMS 2024 Frobenian correlation theorem, BGLM's GAFA
2023 signed dispersion estimate, Iwaniec's half-dimensional sieve and
Henriot's corrected upper bound. They give substantial averaged or
one-sided tools. The [full Iwaniec--Pomykała comparison](arithmetic/SIMULTANEOUS_GAUSSIAN_EISENSTEIN_SUMS.md#full-iwaniec--pomykała-theorem-audit)
is now complete. Theorem 1 proves unconditional quartic differences.
Theorem 2 already gives the exact \(C_{12}\) sum problem, with coprime
summands and the expected logarithmic order, conditionally on its
growing-shift convolution estimate. It supplies no leading constant.
The present unrestricted leading asymptotic must be compared against
that direct antecedent; later deconditioning, balanced adaptations
and historical priority have not been exhausted.

**Repository evidence.** The [subgroup correlation theorem](arithmetic/SPLITTING_SEMIGROUP_LOCAL_GLOBAL.md)
gives the unweighted pointwise leading asymptotic for every sufficiently
large admissible target, including fixed macroscopic intervals. The proof
uses the retained ZF and G imports applied in
[PointwiseBinaryCorrelations](arithmetic/PRIMITIVE_NORM_BINARY_CORRELATION.md#6-discharging-the-imported-inputs).
The internal proof status carries the review limits stated in those sources.

**Alternative switching route.** The [critical switching criterion](arithmetic/ASYMMETRIC_CRITICAL_SWITCHING.md)
still needs its signed or absolute remainder estimate. Its companion
divisor sum produces weighted combined moduli near N^(3/4), outside the
applicable BGLM and Fouvry--Tenenbaum estimates. A finite integer-character
convolution misses the half-integer exponents of tau*1_C. Fractional
coefficients retain medium bilinear boxes and lose the existing periodic
fallback. The retained local checks cover the finite identities used by
this route.

**Current priorities.** For \(C_{12}\), obtain a lower bound of the expected
logarithmic size in the central window of radius \(N^\theta\), for some
fixed \(0<\theta<1\) and every sufficiently large admissible \(N\). The
Eisenstein semigroup already has matching lower and upper orders for fixed
\(2/3<\theta<1\). For the dependent system \(a+b=N,\ b+c=N+12\) with
\(a,b,c\in C_{12}\), obtain an every-target joint asymptotic. Its upper bound
is uniform and the natural-scale lower bound currently holds for a positive
proportion of targets.
[Binary window frontier](arithmetic/BINARY_SUMS_WITH_PRESCRIBED_PRIME_FACTORS.md#the-central-binary-conjecture) ·
[Shared-summand completion target](arithmetic/SHARED_SUMMAND_C12_CORRELATION.md#8-precise-completion-target)

## Arithmetic exception bounds

For primitive positive \(a+b=c\) with \(\operatorname{rad}(abc)\le c^\lambda\)
and a fixed \(\lambda<1\), the retained [effective abc input](arithmetic/EFFECTIVE_ABC_POWERFUL_NUMBERS.md)
already gives finiteness. Choose \(\max(0,\lambda)<\lambda'<1\)
to absorb equality, then use an exponent \(1+\delta\) with
\((1+\delta)\lambda'<1\). This gives a height bound and hence
a constant counting bound. The earlier small-budget estimates remain
useful for approaches independent of that input. At \(\lambda=1\)
or when the budget approaches one with the height, the preceding
choice gives no fixed saving. Test the actual degree-three atom
constraints against the broad symmetric profile in that regime.
[Small-budget bound](arithmetic/ABC_OMITTED_COORDINATE_GRAPH.md#a-limiting-small-budget-coefficient-of-13) ·
[Surviving symmetric profile](arithmetic/ABC_QUANTITATIVE_DEGREE_WINDOWS.md#the-broad-symmetric-profile-under-the-improved-chart-budget) ·
[Atomic common factors](arithmetic/ABC_DIFFUSE_FACTOR_GRAPH.md#atomic-common-factors-at-the-broad-symmetric-endpoint)

For \(k=y^2-x^3\ne0\) the effective weak Hall bound controls even
the first height, including nonprimitive points. The next questions
are the lossless endpoint and useful explicit constants in individual
descent branches.
[Hall cubic fields and Padé approximation](arithmetic/HALL_CUBIC_FIELDS_AND_PADE.md)

## Mathieu property over ground fields

The ground-field manuscript classifies normalized Reynolds kernels for
geometrically homogeneous spaces with split reductive identity component
in characteristic zero, including spaces without rational points. The
quadratic-complement manuscript proves that the kernel of the normalized
rotation-and-scaling trace is Mathieu–Zhao exactly in dimensions one and
two, with sharp witness bounds in higher dimension. Both manuscripts are
under review at Hexagon.
[Ground-field manuscript](../results/mathieu-ground-fields/) ·
[Quadratic-complement manuscript](../results/mathieu-quadratic-complements/)

For connected homogeneous spaces over real closed fields, the next targets
are the traces on the two exceptional compact Laurent products
\((\mathrm{SU}_2/2O)\times\mathbb G_m\) and
\((\mathrm{SU}_2/2I)\times\mathbb G_m\), and on individual compact twists
without rational points in the remaining compact commuting-group case.
The required witnesses must lie in the original regular function rings.
The general anisotropic nonsplit ground-field problem remains open.
[Reduction of the mixed real-closed case](foundations/extended-geometry/MATHIEU_CLASSIFICATION_FIELD_AND_COMPACT_EXTENSIONS.md#reduction-of-the-mixed-real-closed-case-without-rational-points)

## Meridional rank: deferred after the current checkpoint

**Quantifiers.** For every classical knot K, is mr(K)=b(K)? The immediate
universal frontier is mr(K)<=3 => b(K)<=3. A certified triple generating
the original knot group together with an independent bridge-four bound
would be a counterexample.

**External frontier.** Boileau--Jang--Weidmann,
[Pacific J. Math. 292 (2018)](https://doi.org/10.2140/pjm.2018.292.61),
prove the three-meridian implication when the double branched cover is a
graph manifold. Recent positive knot families are not a general solution.
The November [Gao--Gu--Li--Wang Whitehead preprint](https://arxiv.org/abs/2611.15673)
is already cited in the repository and remains distinct from a refereed
publication. The detailed [frontier audit](meridional-rank/representations/THREE_MERIDIAN_FRONTIER_AUDIT.md)
records the geometric and source qualifications.

**Repository evidence.** Its prime four-bridge augmentation-gap family
satisfies MRC and has double-cover group rank three, which already
excludes three original meridians. It cannot test the premise above.

**Single obstruction.** Three meridians give a specific deck-inverted
generating pair of the double-cover group. Realizing that marked inversion
by an equivariant genus-two Heegaard splitting is the missing geometric
step. Dropping the marking is false, as T(4,7) demonstrates.

**Impact test.** Proving this universal marked transfer settles the first
meridional-rank frontier; an actual knot counterexample disproves MRC.
Additional augmentation-gap families do neither.

The former test input T(4,5;2,2), the closure of sigma1^4
(sigma1 sigma2 sigma3)^5, is now EXCLUDED as a counterexample:
a direct F_13 braid-colouring certificate proves mr(K)=b(K)=4.
The [frontier audit](meridional-rank/representations/THREE_MERIDIAN_FRONTIER_AUDIT.md)
gives the complete trace argument and four small matrix colours.
They satisfy all nineteen literal braid crossings. An even word has
two determinant-one blocks with traces 2 and 4, exchanged by a meridian.
Any deck-inverted generating pair would preserve every two-dimensional
trace over every field, contradicting this witness. This excludes ALL
meridian triples, including the 309 survivors of the earlier finite
panel. The four-braid supplies the upper bound, so this particular
equality needs neither Himeno's preprint nor a software-derived group.

The closed double cover separately passes interval hyperbolicity after
permanent filling and retriangulation. Its ordinary rank and Heegaard
genus are exactly two. The trace witness excludes cyclicity, and the
(1,1)-presentation supplies the upper bounds. The actual deck action
admits no inverted generating pair, and the least genus of a splitting
with trivial-tangle quotients is three. The same obstruction gives
meridional generating number four in every even-order orbifold quotient.
The universal three-meridian implication remains open.


For the fixed input \(T(5,19;2,1)\), the finite-field certificate
proves \(\operatorname{mr}=b=5\). It verifies all 78 crossings
over \(\mathbb F_{37}\). Meridian images fix hyperplanes in dimension
five and the image has zero common fixed space, so four meridians
cannot generate. The five-strand presentation gives the upper bound.
The meridian images are involutions, so the lower bound also holds
in the order-two orbifold group.
[Rank-five proof and replay](meridional-rank/representations/THREE_MERIDIAN_FRONTIER_AUDIT.md#an-exact-rank-five-certificate-for-t51921).

For \(T(5,19;2,1)\), the independent seven-sheet cover argument rules out
three meridional involutions in the order-two orbifold group and every
inverted generating pair in the actual deck class. Its double branched
cover has ordinary rank and Heegaard genus two, and its deck action fixes
every two-dimensional word trace over every field.

The two fixed-input certificates complete the checkpoint. If work resumes,
the target is the universal marked implication or an actual generating
triple for a knot of bridge number four.
[Three-meridian frontier](meridional-rank/representations/THREE_MERIDIAN_FRONTIER_AUDIT.md#exact-available-transfer-and-missing-step)


## Gaussian safety-to-purity

**Quantifiers.** For every n>=1 and P in C[x1,...,xn], does
[for every Q there exists M_Q such that E(QP^m)=0 for all m>=M_Q]
imply [E(P^m)=0 for all m>=1], for independent standard real Gaussians?

**External frontier.** This reverses the usual Gaussian Moments Conjecture.
It must not inherit the status of that different implication.
[Long's 2026 preprint](https://arxiv.org/abs/2607.18186) disproves the usual
forward implication in dimensions at least three.
[Wilson's two-variable preprint](https://arxiv.org/abs/2607.23887)
addresses pure moments and one-sided support. A strongest published theorem
for the unrestricted reverse implication was not located; its independent
standing as a longstanding named problem has lower confidence.

**Repository evidence.** Extensive quadratic-fibre, invariant-core and
closure classes have safety-to-purity proofs. The unrestricted actual
original-marker image can be C[t] with a distinguished polynomial vacuum
f(t)=E(exp(tP)); the remaining assertion is f=1.

**Single obstruction.** Exclude a nonconstant polynomial vacuum in the
unweighted Gaussian model. Polynomial tilts do not preserve the desired
conclusion: the known positive tilted model has vacuum 1+t/2.
Thus module finiteness and positivity of tilted integrals are insufficient.

A selected-saddle approach also fails the universal significance test.
Let Z,W be an independent Wick pair with E[Z^a W^b]=delta_ab a!,
and put R=P(X) ZW. For every original marker A(X)Z^a W^b,

```text
E[A Z^a W^b R^m]=delta_ab (m+a)! E[A P^m].
```

Expansion of an arbitrary marker into these monomials proves that P and R
have EXACTLY equivalent safety and purity. The factorials are nonzero in
characteristic zero; the converse uses a=b=0. Over C this stays within
ordinary real Gaussian variables with complex polynomial coefficients,
using Z=(U+iV)/sqrt(2), W=(U-iV)/sqrt(2).

The known necessary condition P(0)=0 for safety makes R vanish to order
at least three. Its selected critical branch g=t C grad R(g), g(0)=0,
is then identically zero and I-t C Hess R(g)=I. Thus an EQUIVALENT
unrestricted problem already has trivial selected critical branch, action
and quadratic response. Multiplication by (ZW)^k raises the vanishing
order arbitrarily with the same equivalence. Correct universal saddle
constraints cannot by themselves remove the nonconstant-vacuum gap.
The reviewed exploratory saddle packet is not promoted to a DAG result.

The vacuum can first be normalized WITHOUT weakening the unrestricted
question. If a safe nonpure P has last nonzero pure moment mu_L, then
R=-P^L/mu_L remains safe and has unit period 1-t. Thus it suffices to
exclude this linear-vacuum case; higher multiplicities are not essential.

Even Wick powers of an ARBITRARY Stein eigenmarker do not supply that
exclusion. Start with the actual
[unweighted seed R](moments/vanishing/POLYNOMIAL_SEEDS_AND_PURE_MARKER_DELAY.md)
with f_R=1-t. Add an independent null pair U,V and set S=(1-U)R, A=1+V.
Exact Wick contraction gives, for EVERY k>=0,

```text
Phi_S[exp(sV)]=f_R(t(1-s))=1-t+st,
Phi_S[A^k]=1+(k-1)t.
```

Since A is affine in a null variable, its Gaussian Wick powers equal its
ordinary powers. Phi_S[A]=1 is a genuine marked Stein eigenclass with
eigenvalue one, but the full Stein orbit of ALL these Wick powers stays
in span{1,t}. Other old markers still have poles, so S is unsafe.
This is an all-order counterexample to the proposed eigenmarker-power
construction, not a safe nonpure Gaussian example.

The same reparametrization preserves the complete actual image and safety:
for an old original marker B, the exact general identity is

```text
Phi_S[B U^a V^b]
  = b!/(b-a)! (-t)^(b-a) D_t^(b-a) Phi_R[B]   if b>=a,
  = 0                                        if b<a.
```

Both inclusions follow because the old image is a time-Weyl module and old
markers are retained. Consequently this construction also equips ANY
hypothetical safe linear-vacuum counterexample with such a bounded-Wick
eigenmarker. A useful global theorem must use further source correlations,
or a distinguished canonical marker, rather than powers of an arbitrary
supplied eigenmarker. Direct exact controls at m<=5,k<=8 confirm the
displayed moment identities and retain an old bad marker with moment m!;
the all-order conclusion uses the contraction formulas above.

The canonical-marker variant remains a separate, unresolved sufficient
lemma: does f=1-t force some Phi[P^(Wick k)] to be nonpolynomial?
The null wrapper does not refute it. For G(X,U) independent of V,
Gaussian heat commutes with evaluation U=0, so
Phi_G[G^(Wick k)]=Phi_(G|U=0)[(G|U=0)^(Wick k)] for every k.
Finite successful examples do not prove this universal assertion.

The same test survives radial padding, unlike the earlier saddle
constraints. Write R=ZW, H_R=exp(partial_Z partial_W), and for a>=1 put

```text
S_a(R)=H_R(R^a)
      =sum_(j=0)^a (a!)^2/[j!^2(a-j)!] R^j.
```

For Q=P R^a, heat factorization gives
Q^(Wick k)=P^(Wick k) H_R^-1(S_a^k). The corresponding m-th correlation
is the old canonical correlation multiplied by

```text
(am)! sum_j [R^j]S_a^k (am)_j,
```

where (n)_j is falling factorial, zero for j>n. This multiplier is strictly
positive for EVERY integer m>=0: all coefficients are nonnegative and the
constant term is (a!)^k. Hence polynomiality of each fixed canonical
response is preserved and reflected. Rescaling Q by 1/a! keeps its vacuum
1-t when the old vacuum is 1-t. The test therefore retains its full
unrestricted content even on phases with arbitrarily high vanishing order.
Exact controls at a<=4,k<=5,m<=6 checked 168 multipliers; the formula
proves the unbounded assertion.

For standard covariance, the classical imaginary-Gaussian formula
([Hu--Yan, Theorem 5.3](https://arxiv.org/html/0901.4911v1)) gives, with
H=exp(Delta/2) and an independent Gaussian copy Y,

```text
Phi_P[P^(Wick k)]
  =E[(HP)(X+iY)^k exp(tP(X))].
```

All expressions are finite polynomial Wick operations before extracting
the time coefficients; no analytic Wick exponential is needed.

A tempting closure shortcut fails. Even when P is safe, one cannot infer
safety of S=P(X)-(HP)(X+iY) from polynomiality of the fixed-k responses.
For an explicit safe input use a Witt pair Z,W and an ordinary Gaussian T,
put q=2ZW+T^2 and P=W-qT-q^2 Z/2. It is the image of W under the
Gaussian-preserving polynomial automorphism exp(q(Z partial_T-T partial_W)).
Direct heat calculation gives

```text
HP=W-(q+5)T-(q^2+14q+35)Z/2.
```

For the coupled phase S, the squared Gaussian gradient at the origin is
35, so its selected critical action starts 35t^2/2. The retained
[critical-action obstruction](moments/vanishing/GAUSSIAN_G_FUNCTIONS_AND_GLOBAL_REGULAR_CORE.md)
therefore makes its UNIT period nonpolynomial. This proves unsafety
without assuming the target reverse implication. Fixed-k polynomiality
cannot be promoted to polynomiality of the coupled diagonal series.
The special hypothesis f_P=1-t, rather than that invalid closure, must
supply any proof of the canonical detection claim.

The ordinary marked Cauchy transform C_B=sum_m E[B P^m]t^m has the same
polynomiality condition as the exponential transform. With
B_0(h)=(h-h(0))/t and L_0=t^2 D_t+t, one has [B_0,L_0]=1 and the exact
unweighted source relation C_((X_i-partial_i)B)=L_0 C_(P_i B) in standard
covariance. The abstract Weyl relation alone also holds for the positive
tilted model with nonpure vacuum. It does not replace these full spatial
relations or prove that the distinguished unit is primitive.

Two more shortcuts fail before the vacuum gap. With H=exp(Delta/2),
safety is exactly ord_0 H(P^m)->infinity: Hermite markers recover every
Taylor coefficient. The transported product
A*B=H((H^-1 A)(H^-1 B)) is NOT continuous in this order topology:
for a Wick pair Z,W, both Z^m and W^m tend to zero in order, whereas
their transported product has constant coefficient m!.
Consequently topological nilpotence does not justify treating evaluation
at zero as a multiplicative residue map. Nor does H preserve safety.
For the safe nonlinear phase P=W-qT-q^2 Z/2 above, exact contraction gives
E[(HP)^2]=-30 and the squared gradient of HP at zero is -10.
Its selected action begins -5t^2, so the retained critical-action theorem
makes HP unsafe. Applying the known safe-phase origin condition to HP
would therefore assume a false closure property.

A nonconstant polynomial tilt also cannot be removed by any stable
invertible polynomial coordinate change preserving the COMPLETE moment
functional. Here is the intrinsic obstruction, valid after adjoining
independent Gaussian variables. For D=sum_i A_i partial_i, preservation
of E[rho Q] for every Q is equivalent, by Gaussian integration by parts
and nondegeneracy, to

```text
D(rho)=rho (X.A-div A).
```

Every such D is tangent to each irreducible divisor of rho; hence their
evaluation span drops rank at a smooth point of any nonconstant factor.
For rho=1 in dimension at least two the span is full at EVERY point p:
choose j!=i, R=X_j-p_j, A_i=partial_j R-X_j R and
A_j=X_i R-partial_i R, with other components zero. Then div A=X.A
and D(p)=e_i. A polynomial automorphism conjugating the complete
functionals must identify these rank loci, which is impossible.
Dimension one reduces to dimension two by adjoining a fixed Gaussian.
A constant tilt must be one by evaluation on Q=1. This excludes
coordinate untwisting of the positive tilted model, while leaving
phase-specific suspensions and noninvertible maps outside the argument.

Even the normalized vacuum 1-t does not permit an exact reduction of
the FULL embedded marked image to cubic phases. Independently add its
known polynomial seed to a pure power phase Q_(0,k) from the
[seed construction](moments/vanishing/POLYNOMIAL_SEEDS_AND_PURE_MARKER_DELAY.md).
The unit stays 1-t, while a fixed marker has period (1-t)h_k(t), where
h_k=sum_m (km)!t^m/m!. For m>=1 its m-th raw moment is
(km)!-m(k(m-1))!, asymptotic to (km)! for k>=2.
For every cubic phase in any fixed finite Gaussian dimension and every
fixed polynomial marker A, absolute moments are at most
C^m Gamma((3m+deg A+dimension)/2), up to a fixed factor.
Polynomial time coefficients and finitely many time derivatives preserve
this growth order.
The factorial growth orders differ when k>=2. Thus these normalized
inputs cannot share a cubic phase's full embedded image, even after
finite Gaussian stabilization. These witnesses are unsafe, so this
does not exclude a reduction restricted to safe inputs, a time change,
or an implication that retains only safety and purity.

**Secondary work.** Prove that every complex polynomial phase with unit
\(1-t\) has a nonpolynomial period for some fixed canonical Wick-power
marker, or exhibit a phase with unit \(1-t\) for which every one of those
periods is polynomial. Such a phase would refute the proposed detection test.
To refute safety-to-purity it would also have to be safe against every
original polynomial marker. The computable Gaussian purity prefix answers
whether all pure moments vanish in a fixed degree and dimension. The
canonical-marker question concerns eventual mixed-moment vanishing.
[Linear-vacuum and marker examples](moments/vanishing/POLYNOMIAL_SEEDS_AND_PURE_MARKER_DELAY.md) ·
[Computable purity prefix](foundations/extended-geometry/GAUSSIAN_COMPUTABLE_UNIFORM_PURITY_PREFIX.md)

## Strong Factorial Conjecture: primary target

**Quantifiers.** For every d>=1, nonzero F in C[x1,...,xd] with s nonzero
monomials, and every n>=1, at least one of
L(F^n),...,L(F^(n+s-1)) is nonzero, where L(x^alpha)=alpha!.

**External frontier.** Edo--van den Essen's
[original paper](https://arxiv.org/abs/1304.3956) links SFC to factorial
vanishing and Furter rigidity. Rocks, J. Algebra 478 (2017), 341--352,
proves powers of linear forms, sums of prime powers and constructions;
its [author preprint](https://people.math.sc.edu/rocks/BradyRocksSFC2015.pdf)
also distinguishes complete cases from partial binomial results.
The audit found no general support-independent consecutive-moment theorem.

**Repository evidence.** The internal theorem covers every univariate
binomial \(X^a(A+BX^d)\) over every characteristic-zero field, for all
terminal orders \(N\ge2\). The proof combines the theorem through
\(N=24\), exact certificates for \(25\le N\le3149\), and a uniform Padé
cutoff from \(N=3150\). The manuscript is ready for mathematical review.
External specialist review and independent replay remain open.
[Univariate binomial proof](factorial/image-rigidity/ORDINARY_BINOMIAL_RESIDUAL_REGION.md) ·
[Manuscript and verification](../results/strong-factorial-binomials/)

**Next milestone.** Prove coprimality at terminal fifteen on the remaining
ordinary two-monomial profiles. The general pair is covered through
terminal fourteen and at or above a computable, unevaluated absolute
cutoff. At a possible collision with fully shared rows, the shared
curvature is below \(12\). With exactly one private side, only private
totals \(P\le4\) remain, with shared curvature strictly below
\(73/9,37/6,38/9\) for \(P=2,3,4\), respectively. Retain the
constraints linking both moment polynomials to the same exponent rows.
[Multivariate reduction](factorial/image-rigidity/MULTIVARIATE_ALL_DEGREE_REDUCTION.md) ·
[Sharper one-private reserve](factorial/image-rigidity/MULTIVARIATE_ONE_PRIVATE_ENTROPY_SHARPER_RESERVE.md)

For the Factorial Conjecture, every nonzero phase of total degree at most
two in \(m\) variables has a nonzero factorial moment in every positive
window of length \(W_m=R+(R+1)R(R+3)/2\), where \(R=2^m\).
In particular \(W_2=74\) and \(W_3=404\). For each positive integer \(d\),
infinitely many multiples \(dk\) have nonzero moments. The sharp
actual-support window for general binary quadratics remains open.
[Coefficient-uniform quadratic theorem](factorial/image-rigidity/FACTORIAL_QUADRATIC_EVENTUAL_NONVANISHING.md)

For an all-terminal argument, the shared-support saddle analysis gives
local results for a fixed exponent profile. A uniform proof must identify
which saddles contribute on the original contour through changes of
dominance and account for all common-root candidates as the exponents vary.
Full Furter rigidity has a credited internal reproduction of liqsweep's
critical-value proof, with a factorial transfer for a specific
all-dimensional family.
[Shared-support saddle analysis](factorial/image-rigidity/MULTIVARIATE_SHARED_SUPPORT_CONDITIONAL_SADDLE.md)

The [unrestricted-mechanism audit](factorial/image-rigidity/UNRESTRICTED_SFC_MECHANISMS.tex)
proves two route obstructions: even a two-term phase can require scalar
homogeneous recurrence order three, and every polynomial automorphism
preserving the entire factorial functional is a variable permutation.
The sharp root-of-unity linear examples also defeat a universal
unique-minimum valuation argument. These are method checks, not an SFC
solution. The exact Gamma-factorization route has two further limits:
arbitrary positive Euler factors can create forbidden zero blocks, while
the actual finite Gamma/Beta blocks lose moment-Gram coercivity at toric
relations in the ordinary limit. The audit gives the exact operator
counterexample and the degeneration for support {1,X,X^2}. Neither is an
SFC counterexample. Finite-block separation and direct control of its
limiting nonvanishing are both missing. Gamma-product Appell simplicity
remains an unproved narrower possibility, with no arbitrary-support
transfer.

Two further direct transfers now have exact counterexamples in the audit.
For F=c0+c1X^2 at orders two and three, no prime and diagonal valuations
produce a regular pair of monomials or rescaled complete homogeneous
forms, despite the original pair being regular. Also
(XYZ)^7(X^5+Y^5+Z^5) has four strict maxima on the positive simplex,
exceeding its three monomials. Thus neither those diagonal targets nor
an ungrouped saddle count supplies the general support-size window.

The proposed raw Gamma-resultant coefficient certificate is now
**falsified**. For the primitive row A={0,1,3,7}, n=1, the exact
resultant has degree 238, order 72 at zero, 162 positive coefficients,
and five negative coefficients at powers 93 through 97. Thus neither
orientation has nonnegative coefficients. Integer-only fraction-free
elimination and a separate polynomial-matrix determinant calculation
agree on all 239 coefficients. The replay is retained in the existing
mechanism checker as --gamma-resultant-counterexample.

This is a counterexample to the proposed coefficient formula, not SFC:
the ordinary specialization R(1) is positive. The earlier {0,1,3},
window 2,3,4 calculation remains a positive calibration only. Connected
row-permutation diagrams still give nonnegative joint cumulants,
but the new calculation shows that their positivity does not survive
resultant elimination.

The row-coalescence identity and primitive positive-product rigidity
lemma remain valid. They constrain that proposed method; they cannot
repair the false coefficient assertion, whose counterexample row is
already primitive. A general SFC argument must prove strict nonvanishing
by a different representation or mechanism. No replacement general
certificate is currently established.

Two different general transfers have now been ruled out. Even for
the fixed support {1,X}, no single nonzero scalar normalization sequence
can turn the moment series of both 1+X and 2+X into algebraic germs.
Thus a direct transfer to the credited polynomial-inverse rigidity theorem
cannot use a common coefficient-independent moment normalization.
Separately, an exact positive-measure example has three regular consecutive
moment forms that cease to be regular after a factorial Borel transform.
Both the original and transformed measures have strict polynomial Gram
positivity. These are proof-route obstructions, not SFC counterexamples.

Even Fock orthogonality and homogeneous holomorphic features do not
replace the actual monomials. An exact three-feature example with
nonzero coefficients has its first five Gaussian moments zero and
sixth moment -259200. Its features mix occupation-number monomials
and have angular cross terms. This falsifies that broader transfer,
while leaving ordinary SFC open.


Positive real Mellin multiplicities do not provide a replacement transfer.
The existing mechanism audit constructs positive variables with moments
(k!)^tau, retaining the canonical log-Gamma negative-jump kernel. There is
a unique tau* in (1/4,1/3) for which two independent copies, together with
a constant feature, have their first three phase moments zero. Increasing
only one fractional multiplicity from 1/4 to tau* changes a regular frame
to that nonregular frame. Thus continuous Mellin positivity and strict
polynomial Gram positivity do not preserve the required window.
The exceptional multiplicity is below one; no actual integer-row inflation
or interpolation already anchored at multiplicity at least one is refuted.
The next transfer argument must retain a condition that excludes this
fractional example.


**Single obstruction.** Exclude a common nonzero projective zero of s
consecutive homogeneous moment forms uniformly over arbitrary exponent
matrices and every starting n. A concrete discrete transfer scheme would
suffice: preserve regularity when adjoining a row e_j to a nonconstant
column, and when identifying two exponent rows by their sum while
columns stay distinct. Independent affine-linear supports provide the
base; token inflation and row identification produce every ordinary
support. Both preservation statements remain unproved for actual factorial
moment frames. The positive-measure counterexample inflates a constant
feature and therefore does not refute the restricted first statement.
The missing step must retain joint integer-toric moment structure:
Stein conjugation of differential operators does not yet yield exactness
of the multiplication Koszul complex after evaluation on the vacuum.
A faithful row-identification interpolation is available through squared
moduli of two correlated complex Gaussians: its moments are
p!q! sum_j binom(p,j)binom(q,j)rho^j, with independent and identified
rows at rho=0 and rho=1. It retains the integer Wick couplings but
does not yet supply strict nonvanishing of the consecutive resultant.

The stronger complex-correlation-disk certificate is false on the actual
integer source features (Y_rho,X Y_rho): their first two forms have
resultant 2(1+4rho-rho^2), vanishing at 2-sqrt(5) in (-1,0).
The merged features X,X^2 remain distinct, and the physical endpoints
have resultants 2 and 8. Thus complex analytic zero-freeness cannot supply
the missing physical row-merge theorem; real rho in [0,1] remains open.

An all-moment alternative was tested through polynomial infinitesimal
symmetries of a simplex. It is now excluded in every degree for planar
polygons: every polynomial derivation preserving the entire uniform
polygon integral has no nonzero constant eigenvalue on rational
functions, even with complex coefficients. More generally, every rational
logarithmic derivative Dr/r that is polynomial has integral zero.
Its polynomial logarithmic primitive vanishes on each edge; Stokes
therefore excludes a nonzero constant cofactor. This closes the entire constant-cofactor Hamiltonian construction
on the triangle, not the general triangle moment problem.
Positive-moment vanishing alone does not provide such an eigenfunction.

**Impact test.** General SFC would imply FC in every dimension and supply
a support-independent consecutive-window principle. The existing rigidity
proof does not supply that principle. Further terminal-index families,
bounded discriminant positivity or a reproof of rigidity would not achieve
the requested breakthrough.
