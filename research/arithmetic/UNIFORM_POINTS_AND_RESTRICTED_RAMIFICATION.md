# Uniform point counts with restricted ramification

A point on a varying elliptic curve can be lifted to a higher-genus curve
over a field of bounded degree. To count the lifts we need the support of
the field discriminant to be fixed before the point is chosen. We give an
intrinsic version below that allows arbitrary short Weierstrass coordinates.
The [application to powerful progressions](ERDOS_937_POWERFUL_PROGRESSIONS.md#a-bounded-degree-lift-for-lemma-31)
also has a smaller lift when a single model is given.

## Source and verification scope

We use three results of Alpöge, Anonymous and Claude in A. V. Sutherland's
[readable edition](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/VERIFICATION.md). The [input manifest](sources/alpoge-statements/UniformityRelease.txt)
identifies the commit, project trees, inspected modules and reported export
hashes. For each of the three challenges retained here, the solution statement
file deletes just the final placeholder theorem and a blank line. The proof
modules are separate. The project reports record successful challenge
comparisons by con-leche and con-ron with the standard axioms, kernel
replays and comparator checks. These are external results. No local Lean
build or independent replay of their exports was performed here. The
applications in this note are written arguments.

**Curves (U).** For a smooth proper geometrically integral curve \(C/K\)
of genus \(g\ge2\) over a number field of degree \(d\), we use
\[
             \#C(K)\le G(g+d).
\]
Here \(G\) is the function `degreeBound` in the
[challenge](sources/alpoge-statements/UniformMordellCount.lean).
Its points are sections over the base field. The space spanned locally
by \(a\,db\) for \(a,b\) in the local ring is the stalk of regular
differentials inside the rational differentials, since the curve is smooth.
The intersection over all points is therefore the space of global regular
differentials of dimension \(g\). The [comparison of curve structures](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/projects/08-uniform-mordell-count/src/Statements/UniformMordellCountDefinitions.lean)
keeps the scheme, map, smoothness, properness and geometric integrality,
and identifies the genera and point predicates in both directions. The
[solution](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/projects/08-uniform-mordell-count/src/Statements/UniformMordellCountProved.lean) uses
`UniformMordellCountProof.statement_eq_proof_type` and
[uniformPoints_degreeBound](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/projects/08-uniform-mordell-count/src/P/PointedCurveHeights/CurvesDiscsAndForms/UniformModelStrongBound.lean).
See the [project 08 target](https://math.mit.edu/~drew/alpoge-anon-claude/projects/08-uniform-mordell-count/).
For any finite range of \(g,d\) take the maximum of \(G(g+d)\)
over that range. No monotonicity of \(G\) is necessary. For \(\mathbb Q\)
use \(d=1\).

**Fields (F).** Put \(T_0(x)=x,\ T_{i+1}(x)=2^{T_i(x)}\) and
\[
 C(d,h)=T_5\!\left(2^{7(d+4)^4}(h+1)^6\right).
\]
For \(d,m\ge1\) and \(h\ge0\) integral, the number of degree-\(d\)
subfields of a fixed \(\overline{\mathbb Q}\) whose discriminant primes
all divide \(m\) is at most \(C(d,h)m^{1/(h+1)}\). These are embedded
fields. In the [challenge](sources/alpoge-statements/ClassGroupsAndFields.lean)
use the first conjunct of `CountsFiveExponentials`, namely the variant of
`UnramifiedOutsideWith` with separate degree and exponent parameters.
The [solution](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/projects/11-abc-roth-subspace-class-groups/src/Statements/ClassGroupsAndFieldsProved.lean)
identifies the definitions and theorem type by reflexivity. It invokes
[countsFiveExponentials_unconditional](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/projects/11-abc-roth-subspace-class-groups/src/P/AbcPolynomialMethod/TangentProximityBounds/CountsSixExponentials.lean).
See the [project 11 target](https://math.mit.edu/~drew/alpoge-anon-claude/projects/11-abc-roth-subspace-class-groups/).
Choosing \(1/(h+1)\le\varepsilon\) proves the subpower bound, including
\(m=1\). Taking \(m=D\) also proves discriminant multiplicity in every
fixed degree for absolute discriminant \(D\). Each isomorphism class has
at least one such embedding. This recovers the second conjunct directly
from the first. See the [fixed-cover consequences](ABC_MISMATCHED_GRID_NUMBER_FIELDS.md#the-specialization-fields).

**Surfaces (BL).** For [the collision argument](LEVIN_YAN_WILJANEN_FIXED_DENOMINATOR_FIFTH_CLASS.md#collisions-in-the-parameter-box)
we use only the first conjunct of `BombieriLangBound` in the
[challenge](sources/alpoge-statements/BombieriLangConjecture.lean).
For a projective variety over a number field of positive dimension
satisfying `IsGeneralType` in its function field, the points over a
number field extension satisfy a homogeneous equation outside the
defining ideal. The [solution A](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/projects/05-szpiro-fueter-polya-faltings-cosets/src/Statements/BombieriLangConjectureProvedA.lean)
identifies the projective models by inverse maps on the same homogeneous
ideal and uses [bombieriLang](https://github.com/AndrewVSutherland/alpoge-anon-claude/blob/d4095ece07abc1a29b3b774a14932f72dc158b13/projects/05-szpiro-fueter-polya-faltings-cosets/src/P/BombieriLangHeights/DivisorialModels/SchemeSetting2.lean).
See the [project 05 target](https://math.mit.edu/~drew/alpoge-anon-claude/projects/05-szpiro-fueter-polya-faltings-cosets/).
The separate `LangVojtaFiniteness` conjunct of the full challenge is
unused. The general-type hypothesis on the particular resolution is
verified in the proof of LY15.

## Counting through an extension

Suppose \(K\subset\overline{\mathbb Q}\), \(C/K\) is as in (U), and a
set of objects is covered by images under a fixed map of points on \(C\)
defined over extensions \(L/K\) with \([L:\mathbb Q]\le b\) and all
discriminant primes dividing a **common** \(m\). Then its cardinality is
at most
\[
       B(g,b,m,h)=m^{1/(h+1)}
                      \sum_{d=1}^{b} G(g+d) C(d,h).              \tag{R}
\]
Indeed sum over the embedded fields of each degree containing \(K\),
using (F) for their number and (U) on \(C_L\), whose genus does not
change. Overcounting objects with several lifts is harmless. For fixed
\(b,g\) this gives \(O_{b,g,\varepsilon}(m^\varepsilon)\) for every
\(\varepsilon>0\). Both the curve and the ground field may vary between
applications.

## Avoiding the origin on an elliptic curve

**Theorem R1.** Let \(E/K\) be any elliptic curve with \([K:\mathbb Q]=d\).
Let \(S\) be any finite set of finite places of \(K\). Put \(m\) equal
to the product of the distinct rational primes dividing \(6\operatorname{disc}K\)
or lying under \(S\) or any place of bad reduction of \(E\).
The number of \(P\in E(K)\setminus\{O\}\) avoiding \(O\) on reduction
at every good place outside \(S\) is at most \(B(4,12d,m,h)\) for every
integer \(h\ge0\). No point height or choice of global minimal model enters.

Choose a short equation \(y^2=x^3+Ax+B_0\) over \(K\). On \(E\), \(y\)
has simple zeros at the three nonidentity two-torsion points and a triple
pole at \(O\). The smooth projective model of \(w^3=y\) is geometrically
integral by the simple zeros. The cubic cover has precisely those three
zeros as branch points, each with index three. At the pole the order is
divisible by three, so there is no geometric ramification there.
Riemann–Hurwitz gives \(2g-2=6\). Compose this cover with multiplication
by two on \(E\).

Given a counted point, choose \(2Q=P\) and \(w^3=y(Q)\). The extension
\(L=K(Q,w)\) has relative degree at most twelve. Fix a place over any
\(p\nmid m\). The good elliptic scheme has finite étale multiplication
by two, so all halves are defined over unramified local extensions.
No half reduces to a two-torsion point, since \(P\) avoids \(O\).
Choose a local integral short equation with unit discriminant, possible
since \(p>3\). On it the half has unit ordinate. Two short equations
for the same pointed curve in characteristic zero differ by
\(x=a^2 x',\ y=a^3 y'\), as the general Weierstrass coordinate change
has no translation or shear when both equations are short. Consequently
adjoining a cube root of the original ordinate is equivalent locally to
adjoining a cube root of a unit. The latter is unramified because
\(3\) is invertible. This holds at every place over \(p\), and \(K\)
is unramified there. Thus the discriminant of \(L\) is supported on \(m\).
The chosen lift is on the smooth finite chart since \(y(Q)\ne0\).
Now apply (R).

Using a square root instead gives a genus-three cover and relative degree
eight when the chosen short model is integral with unit discriminant
away from the specified primes, as in AP-Lift. The cube root in R1
removes the dependence on the scaling of the model. In either version
\(m\) still charges bad primes and the field discriminant.
[Goel, Theorem 1.1, (1.1)–(1.2)](https://hexagonmath.org/pdf/2612.01636v1#page=4)
bounds the same set under premise (VA) by a constant depending on
\(d,\eta\) times \(\exp(\eta |S|)\). R1 does not give that dependence.

## Three missing points

**Corollary R2.** Let \(S\) be as above and let \(m\) be the product of
the rational primes dividing \(2\operatorname{disc} K\) or lying under \(S\).
The number of \(t\in K\) with both \(t,1-t\) units outside \(S\)
is at most \(B(3,16d,m,h)\) for every \(h\ge0\).

Choose fourth roots of \(t,1-t\). Their field over \(K\) has degree at
most sixteen and is unramified outside the indicated primes by the same
unit argument. These roots give a point on the smooth Fermat quartic
\(X^4+Y^4=Z^4\), of genus three. The map \(t=(X/Z)^4\) on its finite
chart recovers the parameter. Apply (R). This supplies a count without
a height restriction for the three-pole case of the integral-value lemma.
It would fail for the twice-punctured line, whose integral points may
form an infinite group of units.
