# Brauer classes and the parity of simultaneous points

On the [431 Kummer surfaces](HECKE_KUMMER_NORMS.md) there are two
distinct questions. Can the two prescribed classes come from points?
Can they do so with **both** twists of rank one and finite primary
Tate–Shafarevich group? The answers differ, even on locally soluble
surfaces where the entire Brauer group modulo constants has order two.

We compute that group for products of any number of independently
marked coverings of twists of the 431 curve, with labels distinct
modulo the discriminant. Its generators are exactly the pairs of
marks. This gives a finite test on the local twist parameters. For
the two quartics we determine the Brauer–Manin obstruction for **every**
nonzero rational parameter, including negative inputs and odd valuation
at 431. We give explicit points missed by the rank-one test and a
construction for the remaining parity at three-cycle primes.
On the rank-one locus two cubic norms detect the smallest possible
primary groups on both twists. Each of the four resulting patterns
and its complement have existential polynomial descriptions.

For a direct construction start with [the prime sets in (10)](#one-set-of-prime-multipliers-for-arbitrarily-many-lines).
The same set of primes of density \(1/6\) supplies positive common
multipliers for every line, even with arbitrarily many labels.

The Brauer calculations and explicit examples use no rank converse.
For the general production of rational points from corank one we use
[Theorem 1.1 of the low-corank converse preprint](https://raw.githubusercontent.com/openai/math/301488868beec11bfd897168433b0a64f5258559/preprints/The-Selmer-converse-for-elliptic-curves-at-every-prime-October-7-2026/main.pdf#page=3).
No rank-two converse is assumed.

## All the pair classes

Use the [product construction and notation](HECKE_KUMMER_VARIETIES.md#the-setting)
with \(l\ge2\), \(E=[1,-1,1,-9,-8]\), \(V=E[2]\), and **independent**
marks \(a_i\in H^1(\mathbb Q,V)\). The factors of \(Y\) are the
two-coverings of the twists \(E^{m_i}\) marked by \(a_i\). Put
\(X=\operatorname{Kum}(Y)\) and \(\Delta=-431\).
All equalities between labels are modulo squares.

**Theorem (The full Brauer group for distinct labels).**
If \(m_i/m_j\notin\{1,\Delta\}\) for \(i\ne j\), then
\[
 \operatorname{Br}X/\operatorname{Br}_0X
   =\operatorname{Br}_1X/\operatorname{Br}_0X
   =\bigoplus_{i<j}\mathbb F_2\,\mathcal B_{ij},
\]
where the generators are the [exceptional-divisor classes](HECKE_KUMMER_VARIETIES.md#brauer-classes-from-pairs-of-factors).
More generally, without any condition on the labels the algebraic
quotient is the direct sum over pairs of
\[
 \begin{array}{c|ccc}
 m_i/m_j &1&\Delta&\text{other}\\ \hline
 \text{summand}&0&\mathbb Z/4&\mathbb Z/2 .
 \end{array}                                                       \tag{1}
\]
In each nonzero summand the pair class is its element of order two.
The vanishing of the transcendental quotient requires only the
exclusion of ratios \(\Delta\) in this proof.

**Proof of the algebraic calculation.**
The fixed scheme has geometric points \(Z=V^l\) after choosing
origins. Its Galois image is \(V^l\rtimes S_3\). Indeed restriction
of the span of the \(a_i\) to the residual splitting field is injective
by \(H^1(S_3,V)=0\), using the normal three-cycle subgroup. The
translation image must be all of \(V^l\) by simplicity and
\(\operatorname{End}_{S_3}V=\mathbb F_2\). The only quadratic character
of this affine group other than the identity is the sign of the linear
part, cutting out \(\mathbb Q(\sqrt{\Delta})\).

Write \(P=\operatorname{Pic}\bar X\), \(N=\operatorname{NS}\bar Y\).
Since \(v_{431}(j(E))=-1\), the geometric endomorphism ring is
\(\mathbb Z\), by [Kedlaya, Theorem 4](https://kskedlaya.org/18.727/tate-curve.pdf#page=5).
Thus \(N\) has the coordinate classes \(H_i\) and mixed classes
\(H_{ij}\), the diagonal minus the two coordinate classes after
geometric identification. The former are fixed and the latter
transform by \(\chi_{m_i/m_j}\). Indeed restricting to factors gives
the degrees and the remaining line bundles modulo algebraic
equivalence are the homomorphisms from each factor to the duals
of the later ones, by the product Picard formula. Translations
do not affect these classes.

Use [Skorobogatov–Zarhin, (7), (8) and Proposition 2.3](https://arxiv.org/pdf/1612.05993#page=6).
In \(0\to\Pi\to P\to N\to0\), the saturation \(\Pi\) of the
exceptional lattice \(\mathbb Z[Z]\) consists of half-divisors
with affine numerator modulo two. In fact these are present by
[Harpaz, Lemma 3.12](https://www.math.univ-paris13.fr/~harpaz/Kummer_second_descent.pdf#page=16)
and they exhaust the lattice since
\([\Pi:\mathbb Z[Z]]=2^{2l+1}\).

Here is the gluing to \(N\). Pullback to the blow-up splits the
rational Picard space into exceptional and Néron–Severi coordinates.
In these coordinates write a class as \((f/2,H)\), normalising
the exceptional divisors **downstairs** as the integral basis, so
their pullbacks are twice the upstairs exceptional divisors.
Then \(H\in N,\ f\in\mathbb Z[Z]\), and the exact integrality
condition modulo affine binary functions is
\[
  f\bmod 2\ \equiv\ Q_H,\qquad
  Q_{H_i}=q(z_i),\quad Q_{H_{ij}}=e(z_i,z_j),                      \tag{2}
\]
extended linearly. Here \(q\) is one off zero on \(V\) and vanishes
at zero, and \(e\) is the binary Weil pairing. Indeed the strict
transform of the coordinate divisor descends and subtracts the
exceptional divisors over \(z_i=0\) upstairs. This gives
\(1+q(z_i)\). The diagonal similarly gives \(1+q(z_i+z_j)\).
Both divisors are generically away from the branch locus, so the
pullback of the quotient divisor has multiplicity one. Subtracting
the two coordinates gives the mixed rule. These lifts of a basis,
together with \(\Pi\), give the whole lattice.

By transitivity on \(Z\), taking cohomology in
\[
 0\longrightarrow\Pi\longrightarrow\tfrac12\mathbb Z[Z]
 \longrightarrow\mathbb F_2[Z]/\mathrm{Aff}\longrightarrow0
\]
identifies \(H^1(\mathbb Q,\Pi)\) with the invariants of the last
term. Indeed invariant half-divisors have constant numerator and
the permutation lattice has zero first cohomology. Translation
differences being affine means the function is quadratic at most,
by taking differences of squarefree monomials in binary coordinates.
The quadratic parts are alternating forms by polarisation. Those
invariant under \(S_3\) have exactly the basis in (2), by uniqueness
of the invariant bilinear form on \(V\) up to scalar. The boundary
from \(N^{G_{\mathbb Q}}\) therefore deletes the coordinate terms
and exactly the mixed terms of equal labels.

It remains to determine the image in \(H^1(\mathbb Q,N)\), one
binary coordinate for each nontrivial sign module. Represent a
candidate by the cocycle with entries \((1-\chi)/2\) in the selected
positions. If it lifts to \(P\), write its exceptional coordinate
as \((\sigma f-f)/2\) with **integral** \(f\), again by vanishing
for the permutation lattice. On the kernel of the affine action
this difference is zero. By (2) each selected sign must vanish
there in additive notation, so only \(\chi_\Delta\) can occur.

Conversely choose a three-cycle \(\omega\) on \(V\). For a ratio
\(\Delta\) take the zero-one lift \(f=e(z_i,\omega z_j)\).
Modulo affine functions its difference is zero on even linear
parts and \(e(z_i,z_j)\) on odd ones, since
\(\omega+\omega^{-1}=1\). Hence
\[
    \left((\sigma f-f)/2,\ ((1-\chi_\Delta(\sigma))/2)H_{ij}\right)
\]
is an integral cocycle by (2). Its double represents
\(\mathcal B_{ij}\). Indeed the doubled exceptional term is a
coboundary of an integral exceptional divisor, and the doubled
second term is the coboundary of \(-H_{ij}\) in \(N\), whose
connecting class is precisely the mixed term in (2).
This gives independent cyclic factors as claimed. Hochschild–Serre
identifies this calculation with the algebraic quotient over
\(\mathbb Q\).

**Proof that the remaining quotient vanishes away from the discriminant ratio.**
Pullback identifies the geometric Brauer groups of \(X\) and \(Y\)
by [Skorobogatov–Zarhin, Proposition 2.7](https://arxiv.org/pdf/1612.05993#page=9).
For torsion of order dividing \(n\), the latter group is the sum
of the pair modules
\[
  \big(\operatorname{End}(E[n])/(\mathbb Z/n)I\big)
              \otimes\chi_{m_i/m_j}.
\]
This follows from [Skorobogatov–Zarhin, Proposition 3.3](https://arxiv.org/pdf/0911.2261#page=14)
on each pair. The pair restrictions detect the whole geometric
class by Künneth in degree two and the Kummer sequence. Degree-two
terms from single factors are divisor classes and every mixed term
uses just two factors. Origins do not affect the geometric action.

At an odd prime \(\ell\), an invariant of order \(\ell\) in a pair
has a unique trace-zero representative \(M\), conjugated to
\(\pm M\). Inertia at 431 contains a transvection on \(E[\ell]\)
by [Kedlaya, Proposition 3](https://kskedlaya.org/18.727/tate-curve.pdf#page=5),
including \(\ell=431\) since the valuation is \(-1\). Its action by
conjugation has odd order, hence fixes \(M\). A trace-zero matrix
commuting with a transvection is nilpotent. But Frobenius at two
has trace \(-1\) and discriminant \(-7\). For \(\ell\ne7\) it
cannot negate a nonzero matrix by conjugation, since its two
eigenvalues are not opposites, and its centraliser contains no
nonzero nilpotent. At seven use Frobenius at three, of trace 3
and discriminant \(-3\). This excludes all odd primary invariants.

At two we must consider actual Brauer representatives. A matrix
invariant **modulo scalars** need not lift to an invariant matrix.
Pass to the field fixing a chosen tuple of geometric origins in
\(Z\). Its residual image is still \(S_3\) by the full affine
action. For the pair \(i,j\) adjoin also \(\sqrt{m_i/m_j}\).
The residual image remains full, since the nontrivial ratios here
cut out quadratic extensions disjoint from the affine splitting
field. Now \(Y\) is a product of elliptic curves with origins, and
the two selected factors are isomorphic. Pull a Brauer class of
\(2\)-power order back to the blow-up, descend by birational
invariance to \(Y\), then restrict to this pair with all other
coordinates fixed at the chosen origins. The **arithmetic** assertion
of Proposition 3.3 identifies its geometric image with a class
represented by an equivariant endomorphism modulo \(2^k\), for
\(2^k\) killing the original class. This endomorphism is scalar.
Reduce modulo two, subtract a scalar and divide by two to induct,
using the full residual image at each step. This kills every pair
component and completes the proof.

## A finite test on the local parameters

**Proposition (Adelic and rank-one tests).**
Keep the independent marks and the distinctness assumption of the
theorem. Take the old places to contain infinity, two, 431 and
all ramification of the labels and marks. At each finite old place
choose the squareclass of a common multiplier so that each mark
meets its own local Kummer condition. Complete these choices by
one auxiliary prime where all marks vanish, as below. Write
\(S_i=\operatorname{Sel}_2(E^{dm_i})\) and \(\beta_i\) for the
resulting pairings. Test
\[
  \sum_i\beta_i(a_i,b_i)=0,\qquad
  b_i=\sum_j R_{ij}a_j,
  \quad R=R^t,\quad R_{ii}=0,\quad b_i\in S_i\ \text{for all }i.  \tag{3}
\]
The test runs over all indicated binary matrices.

* A choice passes (3) if and only if it gives an adelic point
  orthogonal to the full Brauer group with those finite old lift
  classes on the free open.
* It can give simultaneous rank-one rational marks with finite
  primary Sha if and only if it passes and all the dimensions
  \(\dim S_i\) have **equal parity**. Sufficiency uses the
  low-corank converse. In that case infinitely many common
  multipliers work.

**Proof.** The [matching construction](HECKE_KUMMER_VARIETIES.md#an-adelic-test-for-rational-points)
chooses the signed product of the required ramified primes times
one fresh prime, matching the finite unit parts by congruences.
The marks can all be made locally zero at the fresh prime. This
part uses no restriction on the ratios. At infinity both signs
work with identical Brauer evaluations. Changing the sign flips
the transposition bit of the fresh prime, hence every dimension
parity. Outside the old places every ramification change has the
same parity cost on all factors. The parity **differences** thus
depend just on the finite choices.

For fixed \(d\), take one lifted adelic point. As the local
points move, the vector of sums of invariants of the pair classes
ranges over a translate of a binary vector space, identifying
\(1/2\) with one. Indeed on the product a linear combination
pulls back modulo constants to the tuple \(b_i\) in the duals,
as in the [cross-term proof](HECKE_KUMMER_VARIETIES.md#brauer-classes-from-pairs-of-factors).
At a place its changes under translations are exactly the local
Tate pairings against the images of \(b_i\) in \(H^1(\mathbb Q_v,E^{dm_i})\).
See [Creutz, (4.1) and Corollaries 16–17](https://arxiv.org/pdf/1711.01541#page=8).
One can move off the finite centres by local constancy and density.
Thus the annihilator of the space of changes consists exactly of
the matrices tested in (3). On these combinations the initial
vector has values given by the left side of (3). This proves the
criterion for lifted points for this \(d\).

Here are details ensuring independence of the completion. For
any completion carrying the marks, all marks vanish at every
new ramified prime by transversality. Thus the list of matrices
tested depends only on the finite old data. At fixed sign, if
the ratio of two completions is square also at the extra primes
of the first, the variation argument of [test (11)](HECKE_SELMER_SPECTRUM.md#the-obstruction-when-other-old-classes-must-stay)
applies directly, since \(\sum_i a_i\wedge b_i=0\). To compare
two completions with disjoint extra supports, make a third matching
each on its extra support, by the same fresh-prime construction.
At the union of the supports all marks are zero. If the supports
overlap, first compare each with a fresh completion avoiding both.
This proves invariance at fixed sign.

Conversely match any orthogonal adelic point with the prescribed
finite old lift classes, keeping those lifts and using an enlarged
finite set for all possibly nonzero evaluations. We can demand
either sign, so (3) passes for either sign by the preceding argument.
Testing the whole adelic set loses nothing by requiring the free
open at the old places, by local constancy for the finite list.
This proves the first assertion.

For the second, finite primary Sha and rank one force odd binary
Selmer dimension, and rational lifts are orthogonal. Conversely
choose the sign making every dimension odd. In the independent
basis the wedge relations of (11) are exactly symmetric matrices,
with diagonal removable by alternation. Thus (3) suffices by (11),
including the prescribed square conditions at the old places.

## A sign test for all rational parameters

Return to the [quartics and the local table](HECKE_KUMMER_NORMS.md#the-two-marks-and-the-local-test).
Write \(A=E^{-17447}\), \(g_1=-239F,\ g_3=-73G\). A point on
\(X_t\) amounts to \(z^2=t g_1(x)g_3(y)\), with \(a\) rational on
\(A^d\), \(b\) on \(A^{dt}\), where \(d=g_1(x)\) modulo squares.
Use signed squarefree representatives throughout. First require
the [sextic norm test](HECKE_KUMMER_NORMS.md#the-two-marks-and-the-local-test)
for local points everywhere.

Set \(p=431,\ u=-1,\ w=-431\) as local squareclasses at 431,
and put
\[
 e=v_{431}(t),\qquad \tau=[t]_{431}\in\{1,u,p,w\},\qquad
 h=\left(\frac{|t|/431^e}{431}\right).
\]
Call the condition
\[
 t\equiv1\bmod4,\qquad (t,73\cdot239)=1,\qquad
 \text{every prime of \(t\) outside \(2,73,239,431\) is common}       \tag{4}
\]
the common support condition. A common prime has projective roots
of both quartics. On (4) define
\[
 \eta(t)=(-1)^e\left(\frac{t}{239}\right)
              \prod_{\ell\mid t,\ \ell\ne431}\lambda_\ell ,
 \qquad
 B(x)=52603020x^2+499770936x+1001493943 ,                           \tag{5}
\]
with \(\lambda_5=1\) and otherwise the quadratic character of \(B\)
at any projective root of \(F\bmod\ell\), homogenising in degree two.

**Lemma (The factor at the conductor).**
If both marks belong to \(S(s)=\operatorname{Sel}_2(A^s)\), then
\((-1)^{\beta_s(a,b)}=\eta(s)\). If they belong on both \(d,dt\),
the product of those two signs is \(\eta(t)\).

Indeed (4) is necessary by the local table and transversality.
The [residue product proof](HECKE_KUMMER_NORMS.md#an-exact-test-for-the-two-surfaces)
evaluates all factors of the pairing except infinity and 431
separately for a single \(s\). The real factor is one. For negative
\(s\) take \(x=1\), where \(g_1<0<B\). At 431 only \(1,u,p\) are
possible for \(s\). The unit nonsquare uses \(x=0\), with \(g_1(0)\)
a nonsquare unit and \(B(0)\) a unit. For \(p\) take 191, with
\(g_1(191)/431\equiv90\) square and \(B(191)\equiv203\) nonsquare.
This gives the minus sign. Multiplicativity on the subgroup (4)
gives the second assertion, including when \(\tau=w\).

**Theorem (All signed Brauer obstructions).**
Among locally soluble \(X_t\) the **full Brauer–Manin set is empty**
exactly when
\[
                    \tau=1,\quad (4),\quad\eta(t)=-1.              \tag{6}
\]

**Proof.** For a local choice, call the marks shared if both lie
on both sides. Away from 431 they are necessarily shared exactly
under (4). Indeed at two the permitted first multiplier is \(1,5\)
and the second can be any unit. At 73 the first must be a unit,
and at 239 the second must be a unit. At a new prime of \(t\) the
ramified side needs a zero mark, and sharing requires both to be
zero. At other good odd primes the two sides are unramified or
both marks vanish. These arguments also show that if (4) fails,
every allowed system breaks sharing somewhere.

At 431 choose \(d\) from \(1,u,p\). These give the same Kummer
line since they contain the nonzero local \(a\). The second
parameter \(dt\) is unrestricted there because \(b\) vanishes.
Write \(c=1\) if \(dt=w\) locally, \(c=0\) otherwise. This is
both the failure of sharing at 431 and the local distance. For
\(\tau=1\) only \(c=0\) is possible. For every other \(\tau\)
both values occur.

Outside the two exceptional ratios there is just one Brauer
generator. If sharing can fail, the local translation argument
of (3) gives both values at that place, so there is no obstruction.
If sharing is forced, match any adelic point by one common twist
as in the [matching proof](HECKE_KUMMER_VARIETIES.md#an-adelic-test-for-rational-points)
up to the parity step. The cross-class evaluation and (5) now
give the same sum on every adelic point, namely zero for
\(\eta(t)=1\) and one half otherwise.

For the remaining Brauer assertion \(t=-431\), the local
conditions on \(A^{-431}\) coincide with those of \(A\)
except for the line at 431. At that prime \(b\) is zero and
\(a\) is nonzero. Hence the new Selmer group is exactly
\(\langle b\rangle\). Indeed the unchanged strict group has
dimension one and the absolute change is one by
[quadratic distance](HECKE_SELMER_SPECTRUM.md#the-two-local-choices).
Consequently the finite quotient of primary Sha by its divisible
part vanishes. Its binary rank is at most one and must be even
by the perfect alternating Cassels–Tate pairing. The torsor
marked by \(b\) is thus divisible in Sha and has a Brauer–Manin
point by [Creutz, Theorem 6](https://arxiv.org/pdf/1711.01541#page=3).
Indeed emptiness would already be witnessed by a finite group
by compactness. Fix a rational nonfixed point on the first
covering with \(d=1\) and map this second covering to \(X_t\).
The image of the Brauer–Manin point proves nonemptiness without
a converse. The case \(t=1\) follows directly from the rational
points. This completes (6).

**Theorem (The rank-one obstruction).**
Assume local solubility everywhere.
For \(t\notin\{1,-431\}\), simultaneous rank-one rational marks
with finite primary Sha exist exactly when **neither** of the
following holds, with the converse input for existence.
\[
 \begin{array}{ll}
 h=-1,\quad \tau=1 & \text{incompatible parities},\\
 h=+1,\quad (4),\quad\eta(t)=-1 & \text{pairing obstruction at equal parity}.
 \end{array}                                                       \tag{7}
\]
In each positive case one obtains infinitely many multipliers
and Zariski density. At \(t=1\) the original two points already
work on \(A\), of rank two. At \(t=-431\) we give points below
using the converse. The rank-one question at the discriminant
ratio is outside (7).

**Proof.** There is just one nonzero matrix to consider in (3).
It must be tested precisely for (4) and \(c=0\), when it passes
exactly for \(\eta(t)=1\). The difference of the two dimension parities
has sign
\[
 (-1)^{\dim S(d)+\dim S(dt)}
      =(-1)^c\prod_{\ell\mid t,\ \ell\ne431}
                    \left(\frac{-431}{\ell}\right)=(-1)^c h .
\]
Indeed the distance at two is even. At the other odd primes
away from 431 the odd distances are exactly ramification
changes at transpositions on the good base curve \(E\), including
at 73 and 239. The absolute value in \(h\) matters for negative
parameters. Equal parity therefore forces \(c=0\) for \(h=+1\)
and \(c=1\) for \(h=-1\), giving exactly (7).

## Using the opposite parity

**Theorem (A rank-two starting curve and two further witnesses).**
Suppose (4) holds, \(\tau\ne1\), and every prime of \(t\) away
from 431 has three-cycle Frobenius on \(V\). Then \(X_t\) has
Zariski dense rational points, using the low-corank converse.
In particular
\[
               t=-q,\quad 431q,\quad -431q
\]
all give points for **every** good odd three-cycle prime \(q\)
outside the old set. This last assertion includes parameters
failing (4), by (7).

**Proof.** Force \(dt=w\) at 431. Use the indicated first
point, where \(g_1(x)=dL^2\) as an exact identity.

| \(\tau\) | \(d\) | \(x\) | \(L\) |
|---|---:|---:|---:|
| \(w\) | 1 | \(-101349/14555\) | \(218278352733/42369605\) |
| \(p\) | \(-83227\) | \(38/15\) | \(239/45\) |
| \(u\) | \(431\cdot163\cdot877\) | \(-2843/635\) | \(17447/80645\) |

All \(d\) are \(1\bmod4\) and use only three-cycles away from
431. Thus \(S(d)=\langle a,b\rangle\) and \(S(dt)=\langle b\rangle\).
Indeed the local cohomology vanishes at three-cycles, the conditions
at two are unchanged by unramified twists and the ramified lines
at 73 and 239 are unique. At 431 use the preceding one-line
change. The second curve has primary Selmer corank one by
alternation and hence \(b\) is rational by the converse. The first
curve already has the required point. We use its known rank two
only in the first row and need no rank assertion for the first
curve in the other rows.

There is a direct check on the distinction in (7). Put
\(q_*=11461049\). Then
\[
 g_3(107/185)=-431q_*(292/34225)^2,\qquad
 \eta(-431q_*)=-1.
\]
Use any of the three rows and take \(t=-431q_*/d\) as a rational
number. The displayed coordinates give \(z=431q_*L(292/34225)\).
Here \(h=+1\), and \(\eta(d)=1\) since \(a\) is rational and the
marks coexist. Thus the equal-parity construction fails for
**every** multiplier, while the point works with opposite
parities. For the first row the two ranks are exactly two and
one and both primary groups vanish, by the explicit points and
the Selmer bounds alone. In particular at the negative parameter
\(-4939712119\) the rank-one obstruction would give the wrong
answer to the unrestricted point question. No preprint is needed
for these three witnesses.

## Prime densities and a finite supply of first points

**Corollary (Signed prime families).**
For \(q\) prime the following are natural densities, in units of
\(1/128\). The rank-one column uses the low-corank converse. The
last column counts cases that require another construction, even
if they already have a point.

| \(t\) | Local points everywhere | Nonempty full Brauer–Manin set | Both rank one with finite primary Sha and the marks | Pass Brauer but fail the rank-one test |
|---|---:|---:|---:|---:|
| \(q\) | 100 | 89 | 89 | 0 |
| \(-q\) | 100 | 96 | 41 | 55 |
| \(431q\) | 100 | 100 | 89 | 11 |
| \(-431q\) | 100 | 100 | 89 | 11 |

Indeed use the [balanced residue sign](HECKE_KUMMER_NORMS.md#counting-the-exceptional-parameters).
The common primes of even permutation type have density
\(1/3+1/96=11/32\), and those of odd type \(1/8\).
The sign modulo four and the residue sign each halve the mass.
Thus the second line of (7) costs \(11/128\) in each row.
For \(-q\) the first line costs the entire allowed transposition
mass \(3/8\), of which \(4/128\) fails (6). In the other rows
the first line never applies. Only in the first row does the
second line cost Brauer–Manin points.

**Proposition (A bound for the unsolved part at odd conductor valuation).**
For either sign the set of primes \(q\) for which \(X_{\pm431q}\)
has local points everywhere but no rational point has upper natural
density among primes at most
\[
                            \frac{2^{-255}}{192}.                    \tag{8}
\]
This bound uses the converse. It is not a density-zero assertion.

Here is a general sufficient test. Assume (4) and \(\tau\ne1\),
and allow, in addition to three-cycles, \(k\) common split primes
\(q_i\) in the support, with no transpositions. Collect rational
values \(g_1(x)=dL^2\) as in the table, with \(d\) prime to
\(2\cdot73\cdot239\), congruent to \(1\bmod4\), of local class
\(w/\tau\) at 431 and supported elsewhere only on three-cycles.
It suffices that the vectors
\[
              \left(\left(\frac d{q_i}\right)\right)_{1\le i\le k}
\]
cover all \(2^k\) possibilities.

Indeed begin with the Selmer conditions of \(A^{-431}\) and
its sole class \(b\). Change the unramified plane at one \(q_i\)
at a time. Since \(b\) vanishes there, the strict group still has
dimension one. With all other conditions held fixed, the image of
the relaxed group is a singular Lagrangian by [global duality](HECKE_SELMER_SPECTRUM.md#the-two-local-choices).
It meets the unramified plane trivially because strict and current
dimensions agree. It is thus one of the two transverse ramified
planes. Choose the **other**, which meets it trivially by the
[split-prime formula](HECKE_SELMER_SPECTRUM.md#the-two-local-choices).
This retains precisely \(\langle b\rangle\) at each step.
The required ramified choices for \(A^{dt}\) are exactly one
vector of unit-part signs of \(d\), since \(t\) is fixed. A
witness for that vector finishes as in the preceding proof.

For (8), (7) and the three-cycle argument leave only common split
\(q\) with the required residue modulo four. Their density is
\(1/192\). For each of the three rows we certify 256 first points
with \(d\) equal to a fixed factor \(1,-1,431\), respectively,
times a distinct positive prime of three-cycle type. For fixed
row the 255 ratios to the first are independent even over the
joint affine splitting field with \(i=\sqrt{-1}\) adjoined.
Indeed that field is unramified at every one of the new primes
by the quartic discriminants, while every nonempty product of
the ratios has odd valuation at a new prime. Chebotarev gives
relative density \(2^{-255}\) for the failure to see both signs.
This proves (8) without treating the residue sign as independent
of these additional tests.

More generally for \(k\) independent split prime selections
conditioned on the common-root and fixed modulo-four conditions,
the same certificate bounds the relative upper density of missing
a vector by \(2^k(1-2^{-k})^{256}\). After normalising by the
first vector we have the all-positive vector and 255 independent
uniform vectors, giving the bound
\((2^k-1)(1-2^{-k})^{255}\) for \(k\ge1\). The first bound also
follows directly since the 256 individual prime characters are
independent over the same field. These are fixed-\(k\) prime
densities in boxes, with diagonal repetitions negligible.
The proof gives neither infinitely many independent first
points of the required form nor solubility for every remaining
prime. In particular it leaves the opposite-parity transpositions
in the negative-prime row as a separate problem.

## When can both Tate–Shafarevich groups have odd order?

[Bhargava–Burungale, Theorem 2.3](https://arxiv.org/pdf/2611.16130v2#page=5)
produce two rank-one twists of a split two-torsion curve with
prescribed abscissa squareclass and finite Sha of odd order on
both. For the irreducible 431 module one can compute exactly
what the two different marks cost. A mark intended for one
twist can be forced into the other Selmer group even when it
cannot be rational there.

**Theorem (The least primary groups on the two twists).**
On the rank-one success locus of (7), write \(K=\mathbb Q(\theta)\)
with \(\theta^3-\theta-8=0\). Use
\(a=73(9-4\theta)\) and \(b=239(2\theta^2+2\theta-13)\), and let
\(N_j(t)\) mean solvability of \(U^2-jV^2=t\) in \(K\).
Use the indicators
\[
 \begin{split}
 \epsilon_1 &= {\bf1}\{239\nmid t,\ N_b(t)\},\\
 \epsilon_2 &= {\bf1}\{73\nmid t,\ N_a(t),\
                       t\equiv1\bmod4,\ h=+1\}.
 \end{split}                                                       \tag{9}
\]
Every simultaneous rank-one solution with finite primary Sha
has binary Sha dimensions at least \(2\epsilon_1,2\epsilon_2\)
on \(A^d,A^{dt}\), respectively. Infinitely many solutions attain
both minima with exact groups
\[
            (\mathbb Z/2)^{2\epsilon_1},\qquad
            (\mathbb Z/2)^{2\epsilon_2}.
\]
Here the existence and finiteness of the entire Sha groups use
the low-corank converse. Thus both orders can be odd precisely
for \((0,0)\).

**Proof.** The indicators are exactly
\({\bf1}\{b\in S(d)\}\) and \({\bf1}\{a\in S(dt)\}\).
At a good odd prime dividing \(t\), a nonzero local mark has to
stay on the unramified side and fails on the ramified side.
So each indicator separately requires local vanishing of the
corresponding mark there. This is the norm condition outside
the old places by the [cubic norm test](HECKE_KUMMER_NORMS.md#a-diophantine-certificate-of-failure).
At the mark's own prime, 239 or 73 respectively, sharing requires
even valuation of \(t\), and then the rational unit passes the
local norm test there. At the other of these primes the mark
is zero. At two both norm tests accept odd units, and the
Kummer table adds the congruence only for \(a\). At 431 the
mark \(b\) vanishes. For \(a\) the only nonsquare component
is a unit in the ramified quadratic factor of the cubic algebra.
Rational inputs have even valuation there so the unramified norm
test passes. The Kummer condition for \(a\) requires \(c=0\),
equivalent to \(h=+1\) at equal parity. At infinity both pass.
The cyclic norm theorem finishes the indicator calculation.

Since the marks are independent, a second mark costs a second
Selmer dimension, and odd parity then forces at least three.
Rank one leaves at least two binary Sha dimensions. Conversely
in [test (11)](HECKE_SELMER_SPECTRUM.md#the-obstruction-when-other-old-classes-must-stay)
the two excess dimensions \(\dim M_i-\dim L_i\) are exactly
\(\epsilon_i\). Its construction attains the stated groups.

In particular the prime densities for **the minimal pair** are
as follows, in units of \(1/128\) among all primes. Omitted
cases have no simultaneous rank-one solution of the specified kind.

| \(t\) | \((0,0)\) | \((0,1)\) | \((1,0)\) | \((1,1)\) |
|---|---:|---:|---:|---:|
| \(q,431q,-431q\) each | 18 | 2 | 58 | 11 |
| \(-q\) | 2 | 2 | 26 | 11 |

Indeed even permutations give four units for each case of
exactly one vanishing local mark, and 44 with both vanishing.
If only \(a\) vanishes the sign modulo four divides the four
units equally between the first two columns. If only \(b\)
vanishes all four enter the third. Of the 44 common units, 22
enter the third and the residue sign admits 11 to the fourth.
Transpositions add nothing for \(-q\). In the other rows they
force \(c=1\), adding 16 with only \(a\) zero to the first
column and 32 with \(b\) zero to the third.

## Polynomial certificates without a sign restriction

**Corollary (A change of parameter).**
Each of the following loci and its complement in \(\mathbb Q\)
is Diophantine, with the low-corank converse as in the
[positive-parameter predicate](HECKE_KUMMER_NORMS.md#a-diophantine-certificate-of-failure).

* Nonzero \(t\) for which \(X_t\) has a Brauer–Manin point.
* Nonzero \(t\) outside the squareclasses \(1,-431\) for which
  there is a simultaneous rank-one solution with finite primary
  Sha and the two prescribed rational marks.
* Any one of the four minimum patterns (9) within that second locus.

In fact the success tests use just local squareclasses, signs,
the sextic norm, and the original polynomial
\(z^2=t g_1(x)g_3(y)\) with a rescaled input, apart from the two
squareclass exclusions in the second test. For the third test
add the two cubic-field norm predicates and their complements.

To test the first locus use the sextic norm when \(\tau\ne1\).
Otherwise use \(\Phi(st)\), taking \(s\) from the first two
rows below. To test the second locus, on its stated domain, use
the following rule. For \(h=-1\) require \(\tau\ne1\) and the
sextic norm. For \(h=+1\) use \(\Phi(st)\) with the table.
The sign and the local class determine \(h\) since
\((-1/431)=-1\).

| \(\tau\) | Sign of \(t\) | \(s\) |
|---|---|---:|
| \(1\) | positive | 1 |
| \(1\) | negative | \(-71\cdot937\) |
| \(u\) | negative | \(-11\) |
| \(p\) | positive | \(431\cdot11\) |
| \(w\) | negative | \(-431\) |

Indeed \(s\) satisfies (4), has the same local class and real
sign as \(t\), and \(\eta(s)=+1\). For the three auxiliary primes
\(11,71,937\), take respectively \(\infty,2,303\) as roots of
\(F\), and \(3,32,679\) for \(G\). The three \(\lambda\)'s are
\(-1,+1,-1\) and all three primes are squares modulo 239.
Thus \(st\) is positive and square at 431. Multiplication by
\(s\) preserves the local solubility test, membership in (4),
and on that subgroup the value of (5). The
[four outcomes](HECKE_KUMMER_NORMS.md#an-exact-test-for-the-two-surfaces)
therefore give exactly (6) and (7) on their respective branches.

Both signs, fixed local squareclasses, the sextic norm and the
positive-parameter point test have existential complements by
the same positive-parameter argument. For a global squareclass
exclusion apply [Eisenträger–Morrison, Theorem 1.4](https://arxiv.org/pdf/1609.09787#page=3)
to a quotient. This gives both polarities also for the domain
conditions. For (9), the norm equations in a fixed cubic basis
give three quadratic equations each. Their failures are Diophantine
by [Eisenträger–Morrison, Theorem 1.3](https://arxiv.org/pdf/1609.09787#page=2).
Parity of valuation and the signed congruence in (9) are fixed
local squareclass conditions.

The rescaled point certifies a verdict. Its coordinates need not
furnish the desired ranks at the original parameter. In particular these tests neither
decide unrestricted
points in the remaining cases nor distinguish denominators within
one squareclass. See the [denominator issue in the comparison](HECKE_SELMER_SPECTRUM.md#checks-and-comparison).

## One set of prime multipliers for arbitrarily many lines

There is a direct way to obtain the odd-Sha conclusion on large
lists when we are free to choose the ratios. In this direction
we can use every line of a fixed old Selmer space simultaneously.
The argument needs neither G nor H. Those pairing prescriptions
matter when surplus classes must remain, as in (9).

**Theorem (Prime sets selecting the rational lines).**
Let \(C=E^D\), where \(D\) is a signed squarefree product of
good odd transposition primes, with \(D\equiv1\bmod4\). Allow
\(D=1\). Put \(U=\operatorname{Sel}_2(C)\) of dimension \(g\).
For an odd prime write \(p^*=(-1/p)p\), using the Legendre symbol.
Omit primes dividing \(2\cdot431D\).

There are pairwise disjoint prime sets indexed by the
\(\lambda\in U^\vee\), with \(\mathcal P_\lambda\) of density \(2^{-g-1}\). There is also
one set \(\mathcal T\) of density \(1/3\), common to all the
choices. For **any** independent \(\lambda_1,\ldots,\lambda_s\),
**any** \(p_i\in\mathcal P_{\lambda_i}\) and **any** finite subset
\(J\subset\mathcal T\) one has equality of marked subspaces
\[
 \operatorname{Sel}_2\left(C^{\prod_i p_i^*\prod_{r\in J} r^*}\right)
                 =\bigcap_{i=1}^s\ker\lambda_i\ \subseteq U.        \tag{10}
\]
Restricting each prime set to \(1\bmod4\) halves its density and
makes all multipliers positive.

**Proof.** At a transposition the unramified line is canonically
binary. Use its localisation on \(U\) as \(\lambda\). Over the
residual field the \(g\) independent classes have joint translation
image \(V^g\) by the affine argument in the first theorem.
Hence each binary row occurs in proportion \(2^{-g}\) over
transpositions. The affine extension has just one quadratic
subfield, of discriminant \(-431\), even for \(g=0\). Thus the
sign modulo four is independent. Take all three-cycles for
\(\mathcal T\). This proves the density assertions by Chebotarev.

The local conditions at two do not change under an unramified
quadratic twist of a good curve. At 431 both unit choices give
the same line by the local table, since \(A\) differs from \(E\)
by a unit there. At infinity \(H^1(\mathbb R,V)=0\). At every
already ramified transposition the ramified line is unique.
Three-cycles have zero local cohomology. Thus the next selected
transposition changes only its own condition. By independence
its row on the current intersection is nonzero. The strict
kernel has codimension one. Under relaxation at this one place
the localisation image is a line by global duality, already
filled by the old unramified image. Replacing it by the transverse
line therefore gives precisely the strict kernel, proving (10)
by induction.

**Corollary (A common set for every line).**
In particular choose a basis of the annihilator of each desired
line. With the converse input, **all** the resulting curves have
rank one with the prescribed rational class and finite Sha of
odd order. This works over the entire infinite array including
the empty \(J\), with no choice depending on a later prime.
One may take \(g\) arbitrarily large by the
[isolated-vertex construction](HECKE_SELMER_SPECTRUM.md#a-graph-for-any-list-of-binary-vectors).
This gives arbitrary finite lists of binary dependencies between
marks. The [cubic equations (9)](HECKE_SELMER_SPECTRUM.md#a-polynomial-test-at-431)
describe the individual rational witnesses. The prime sets here
index a family of solutions, without imposing primality in the
polynomial point tests.

A final line gives corank one by alternation,
and the converse makes it rational and Sha finite. The Kummer
sequence then gives odd order.

**Proposition (512 rank-one twists without the converse).**
On \(C=A\) take the positive transposition primes where \(F\)
has a projective root and \(G\) does not, or vice versa, always
requiring \(1\bmod4\). These sets each have density \(1/16\)
by (10). They select \(\langle a\rangle\) and \(\langle b\rangle\),
respectively. For example
\[
 g_1(-1072/65)=133349(73373/845)^2,\qquad
 g_3(-159/11)=11777(1460/121)^2.
\]
The checks below produce 256 distinct primes with such coordinates
in each set. For the selected prime, the nonzero mark therefore
comes from a point on the twist. This proves rank one and trivial
two-primary Sha directly for all 512 curves by (10), and gives
\(256^2\) distinct ratios with points by pairing the two lists.
Here no conclusion on the odd part is needed. The condition on
the *other* quartic is essential for this rank argument.

## Exact sign and point checks

PARI/GP 2.15.4. In the first search the coordinates are sought near roots of
\(F\) modulo 239 and, in the third row, also modulo 431. Each
prime in this search is proved prime and tested for three-cycle type.
The lists are built as sets, stopping once they have 256 elements
each. In row order the prime sums are 739121975014756,
4082389303357948 and 73280998648810802012. The final search uses \(F\)
modulo 239 or \(G\) modulo 73 and tests transpositions, including
absence of projective roots of the other form. Its two sets have
prime sums 415049861355144 and 16558889375622344.
The first search does not supply the second point for an arbitrary
prime. Neither search is used to estimate a density.

```gp
ck(t)=if(!t,error("failed sign check"))
E=ellinit([1,-1,1,-9,-8]);
ck([E.disc,valuation(E.j,431),ellap(E,2),ellap(E,3)]==[-431,-1,-1,3])
f=y^3-y-8;
F=-55*x^4+106*x^3+1323*x^2+1262*x-1323;
G=-23*x^4-537*x^3-2274*x^2+11435*x-821;
g1=-239*F; g3=-73*G;
B=52603020*x^2+499770936*x+1001493943;
ev(g,r)=subst(g,x,r)
ck(ev(g1,1)<0&&ev(B,1)>0)
ck(kronecker(ev(g1,0),431)==-1&&ev(B,0)%431==362)
ck(ev(g1,191)/431%431==90&&kronecker(90,431)==1)
ck(ev(B,191)%431==203&&kronecker(203,431)==-1)
three(p)=isprime(p)&&gcd(p,2*17447*431)==1&&#polrootsmod(f,p)==0
loc(d)=if(d%431,kronecker(d,431),431*kronecker(d/431,431))
q=11461049; H=292/34225;
ck(three(q)&&ev(g3,107/185)==-431*q*H^2)
ck(lift(polrootsmod(F,q))==[5532324]~)
ck(kronecker(ev(B,5532324),q)==1&&kronecker(-431*q,239)==1)
ck(-431*q==-4939712119&&q%4==1)
ck(polcoef(F,4)%11==0&&ev(G,3)%11==0&&kronecker(polcoef(B,2),11)==-1)
ck(ev(F,2)%71==0&&ev(G,32)%71==0&&kronecker(ev(B,2),71)==1)
ck(ev(F,303)%937==0&&ev(G,679)%937==0&&kronecker(ev(B,303),937)==-1)
ck(apply(p->kronecker(p,239),[11,71,937])==[1,1,1])
ck(apply(p->kronecker(p,431),[11,71,937])==[1,-1,1])
ck(kronecker(-431,239)==-1)
xs=[-101349/14555,38/15,-2843/635];
ds=[1,-83227,431*163*877]; units431=[1,-1,431];
ls=[218278352733/42369605,239/45,17447/80645];
ck(three(83227)&&three(163)&&three(877))
{for(j=1,3,
  d=ds[j]; t=-431*q/d; z=431*q*ls[j]*H;
  ck(d%4==1&&loc(d)==units431[j]&&ev(g1,xs[j])==d*ls[j]^2);
  ck(z^2==t*ev(g1,xs[j])*ev(g3,107/185)))}
{batch(j)=my(P=Set([]),R=if(j==3,239*431,239),r,k0,m,d,p);
 for(v=1,1500,
  if(gcd(v,R)>1,next);
  for(l=1,2,
   r=[130,160][l];
   if(j==3,r=lift(chinese(Mod(r,239),Mod(191,431))));
   r=r*v%R; if(r>R/2,r-=R);
   k0=if(j==2,v+(r-v)%R,r-2*R);
   forstep(k=k0,if(j==2,4*v,r+2*R),R,
    if(gcd(k,v)>1,next);
    m=ev(g1,k/v)*v^4; d=core(m); p=d/units431[j];
    if(denominator(p)!=1||p<3||d%4!=1||!three(p),next);
    ck(loc(d)==units431[j]&&issquare(m/d));
    P=setunion(P,[p]); if(#P==256,return(P)))));
 error("too few witnesses")}
for(j=1,3,P=batch(j);print([j,#P,P[1],P[#P],sum(i=1,#P,P[i])]))

ck(ev(g1,-1072/65)==133349*(73373/845)^2)
ck(ev(g3,-159/11)==11777*(1460/121)^2)
{single(j)=my(P=Set([]),R=if(j==1,239,73),r,k0,m,p,T=if(j==1,g1,g3),H=if(j==1,G,F));
 for(v=1,3000,
  if(v%R==0,next);
  for(l=1,2,
   r=if(j==1,[130,160],[32,72])[l];
   r=r*v%R;
   forstep(k=r-5*R,r+4*R,R,
    if(gcd(k,v)>1,next);
    m=ev(T,k/v)*v^4; if(m<=0,next);p=core(m);
    if(p%4!=1||gcd(p,2*17447*431)>1||kronecker(p,431)!=-1||!isprime(p),next);
    if(polcoef(H,4)%p==0||#polrootsmod(H,p),next);
    ck(issquare(m/p)&&#polrootsmod(f,p)==1);
    P=setunion(P,[p]); if(#P==256,return(P)))));
 error("too few witnesses")}
for(j=1,2,P=single(j);print([j,#P,P[1],P[#P],sum(i=1,#P,P[i])]))
```
