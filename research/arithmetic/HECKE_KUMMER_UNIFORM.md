# A positive-density family of large Kummer orbits

Let \(X=\operatorname{Kum}(E\times A)\) for the curves of conductors
\(431,228442499\). Use the [core, sign and translation](HECKE_KUMMER_PERMUTATIONS.md#the-supported-cycles).
Write \(D\) for the non-axis directions **on the sign quotient**,
\(B=T(D)\) and \(M=([2],1)\). A direction has coordinate \(r=s^2\)
where \(s=k/h\) is the ratio of the odd parameters at the origins.
Thus \(D\) consists of the nonzero squares. The affine quotient uses
the two abscissae, with the same unit twist on both sides.

**Theorem (Single intersections).**
After deleting the boundary and singular parameters, the affine incidence for \(B\cap MB\) is finite
étale of degree 339 over an open of \(\operatorname{Spec}\mathbb Z\)
containing 19. There is a positive natural density Chebotarev class
of primes on which the cubics of both elliptic curves are irreducible,
all nonzero pencil members are smooth and
\[
                   |B\cap MB|=|D\cap B|=1.
\]
There are three rational affine parameter pairs at 19 before testing
squares. The single surviving point is fixed by \(M\).

**Theorem (Uniform direction orbit).**
There are sets \(S_1,S_0\) of positive natural density among primes. On both, \(D\cap B\) is a
singleton. On \(S_1\) the first theorem applies in full. Let \(C_p\)
be the orbit of \(D\) under \(T^{\pm1}\) and all unit multipliers
on the quotient. Then
\[
             |C_p|=p^2/2+o(p^{3/2}).
\]
On every finite selection from either set the group contains the
product of the alternating groups on the \(C_p\), and the kernel
on these quotients contains all independent even sign flips.
The joint action here is restricted to the indicated orbits.
Both orders at every missed affine point must be at most \(p^{1/2+o(1)}\).
No cyclicity of a whole elliptic reduction group is required.

Write \(Y_p\) for the full inverse image of \(C_p\) on the resolved
local surface (both signs and whole residue disks), enlarged by
**all** chart points with both factors reducing to the origins over
the common twist extension. In particular both ramified twist charts
are included. At the two old places use the [nonzero diagonal](HECKE_KUMMER_DIAGONAL.md)
for \(Y^1\) and the [simultaneous zero regions](HECKE_KUMMER_ZERO.md)
for \(Y^0\), including their extra case with square twist at 61.

**Theorem (Simultaneous local regions).**
For \(i=0,1\), every basic open of the ambient product meeting
\[
                Y^i\times X(\mathbb R)\times\prod_{p\in S_i}Y_p
\]
is met by rational chart points on infinitely many distinct common
twists of positive rank on both sides. Only the finitely many
places constrained in the open impose conditions on those points.
One may take closures of
the indicated regions. This gives unrestricted precision on a
proportion tending to one of the residue disks. Without Dedekind ERH,
[the boundary theorem](HECKE_KUMMER_BOUNDARY.md) replaces every
\(Y_p\) by \(X(\mathbb Q_p)\) after a density-zero deletion.

The key simplification is to intersect the original directions
with their translate. This simultaneously gives three-cycles and
stability under every multiplier. A count on a fixed curve then
replaces the finite search for a connected component. It does not
exclude additional small components.

## The incidence over the rationals

Use \(F(x)=x^3+ax+b,\ G(v)=v^3+cv+e\) in
[depressed coordinates](HECKE_KUMMER_INFINITE.md#three-curves-over-the-exceptional-line).
In this section write \(X(r),V(r)\) for the abscissae of the
translation row there. They are even in \(s\) and have degree nine
in \(r\), with
\[
   G(V(r))=r^{-3}F(X(r)),\qquad
   \operatorname{den}(X)=rH(r),\qquad
   \operatorname{den}(V)\sim r^2 H(r)
\]
for a separable sextic \(H\) with nonzero constant term. Here
\(\sim\) allows a nonzero constant. The notation \(H\) is local to
this section. A nonzero pole on a smooth member means that the
translated point is at infinity. These evaluations follow by
extension on the smooth family, including at a failed chord formula.

Take \(r\) on the source of \(MB\) and \(w\) on the source of \(B\).
Form the two cross differences of numerator and denominator for
\[
 X(w)=L_2(X(r)),\quad V(w)=V(r),\qquad
 L_2(x)=\frac{x^4-2ax^2-8bx+a^2}{4F(x)}.
\]
Call them \(U,W\) in this order. The [exact check](#replay) gives
\[
 \operatorname{Res}_w(U,W)\sim r^9 H(r)^8 Q(r),\qquad
                    \deg Q=339.
\]
The two maps and the duplication composite retain degrees \(9,9,36\)
at 19. The primitive \(Q\) retains its degree, is squarefree modulo
19 and is coprime there to \(rH\) and the numerator of \(F(X)\).
It also avoids the two singular-parameter tests. The critical-value
polynomial in \(z=t^2\) is
\[
             ((e-zb)^2 27+4c^3+4z^2a^3)^2-64c^3z^2a^3.
\]
Test at \(r^{-3}\) and exclude even a common root of \(U\) with
the numerator of the test at \(w^{-3}\).

Here are details on scheme length. Over the local ring at 19,
invert the excluded input factors. The leading coefficient of \(W\)
in \(w\) is a unit there since \(V\) has numerator degree nine
and denominator degree eight. Thus \(W\) gives a free algebra of
rank nine, and the determinant of multiplication by \(U\) is the
displayed resultant up to a unit. The identity up to constants
has unit scalar with primitive factors at 19, as witnessed also
by the full resultant degrees modulo 19. The cokernel is the
incidence algebra. A simple zero of the determinant gives corank
one, since corank at least two kills every cofactor. Locally an
invertible minor reduces the presentation to one entry, the
determinant up to a unit. The algebra over the zero scheme is
therefore free of rank one locally, generated by its identity
by reduction to residue fields. This identifies it with \(Q=0\).
No solution has \(w=0,\infty\) or another pole, by the second
equation. Both ordinates are nonzero by the ratio identity.
For the reverse projection the resultant modulo 19 also has
339 simple roots away from the pole factors. For each of these
roots the second equation forces the other parameter to be
finite and off its poles. A branch value on the input side
would force the doubled abscissa to infinity, which is impossible
here. Hence all 339 occur in the incidence. Distinctness lifts
over the local ring by finite étaleness. Thus there
are no repeated output parameters either. On the smooth affine
chart the parametrization by \(w\) is an embedding on its image
via inverse translation to the direction, and duplication is
étale away from branch and critical points (a critical value is
a branch value). This also gives transverse intersections on this
open. All these conditions persist after excluding finitely many
primes other than 19. Equivalently one can work throughout with
the incidence of the two parametrizations.

| \(r\bmod19\) | \(w\bmod19\) | characters of \(r,w\) |
|---:|---:|:---:|
| 2 | 2 | −,− |
| 14 | 8 | −,− |
| 17 | 17 | +,+ |

For example \(X(17)=6,\ V(17)=15\) modulo 19 and
\(L_2(6)=6\). The degrees of the remaining factors of \(Q\) are
\(5,7,12,15,44,100,153\). Adjoining both square roots to each
incidence pair is a finite étale cover of rank four. At any good
prime the number of rational points upstairs divided by four counts
the required pairs. Testing just the number of roots of \(Q\)
would give a wrong answer.

## Two Frobenius conditions

For the directions alone use \(H\). Modulo 19 it has the simple
root 16, double root 12 and a cubic without rational roots.
Only 16 is square. The possible ramification here matters. In
a common splitting field, at a prime over 19 choose **any lift**
of residue Frobenius in the decomposition group. A fixed root
with a fixed square root must reduce to a square root datum over
\(\mathbb F_{19}\). Over 16 both choices lift uniquely by Hensel.
Over 12 neither can be fixed. This proves there is exactly one
eligible pole for the lift, without assuming the sextic is étale
at 19. Under \(M\) the coordinate \(r\) becomes \(r/4\). The two
pole sets are disjoint in characteristic zero by the gcd check,
hence away from finitely many primes. In fact one eligible pole
alone suffices for disjointness on rational directions when
\(4\ne1\). There is no missing contribution to \(B\cap MB\)
from infinity. An affine rational point cannot double to an origin
here by irreducibility.

For the second class use 4861 in place of 19. The sextic has
rational roots \(1332,3004,4779\) there, only 3004 square.
We require only the direction intersection for this class.
Use the following finite Galois data for each template.

* Include the sextic roots and their square roots, the two elliptic
  root sets and the roots of the critical-value polynomial evaluated
  at \(t^2\). The latter polynomial has full degree and no rational
  roots at the template, so no fixed geometric root for the lift.
  For 19 include also the incidence pairs and their square roots.
* In order \(E_+,E_-,A_+,A_-\) the template orders are
  \((13,27,17,23)\) and \((4997,4727,4757,4967)\).
  Include the residual division fields for the prime factors of
  these orders and of the respective old return moduli on each side.
  For 19 use \(61\cdot8689\) times \(8608,173760\) respectively.
  For 4861 multiply the first modulus further by \(60\cdot64\cdot8772\)
  and the second by \(4\cdot62\cdot60\cdot8690\cdot8688\).
  These are the [old twist bounds](HECKE_KUMMER_PERMUTATIONS.md#keeping-three-cores-during-the-zero-construction),
  overestimates allowed. Each template is prime to its levels.
  For a residue matrix \(g\) the two divisibilities are read from
  \(\det(1-g),\det(1+g)\). Thus each of the four new orders
  has a fixed prime divisor and avoids its own old modulus.

Apply [Chebotarev, Fact 2.1 and Theorem 3.1](sources/lenstra-chebotarev-density-notes.pdf#page=3)
to the conjugacy class of the chosen lift in each compositum.
The same lift imposes all restrictions, with no field independence
assumption. At unramified primes outside the finite bad set these
are literal fixed-point counts. By Hasse, at sufficiently large
primes each order is composite and less than \(2p\), so every
prime factor is strictly smaller than \(p\). This last inequality
will allow a larger characteristic to occur in none of the
smaller return moduli. A smaller characteristic may divide many
larger orders.

## The component and its size

At one prime the scalars which are 1 modulo the two group orders
on each side and have arbitrary nonzero ratio modulo \(p\) act
regularly on \(D\) after taking the effective quotient, and fix
the affine part. Call this supported group \(U_p\). Its conjugate
by \(T\) does the same on \(B\). The commutators are three-cycles
through the unique crossing and any additional point from each
set. By the [intersecting triples argument](HECKE_KUMMER_PERMUTATIONS.md#the-supported-cycles)
the normal closure contains the alternating group on \(D\cup B\).
Join points belonging to any translate of this union. The component
containing it is stable under every scalar, since each preserves
\(D\), and under \(T\), since \(T(D)=B\). It is therefore \(C_p\).
In particular its alternating group is supported there. On the
undivided orbit the ratio \(-1\) flips exactly the pairs in \(D\).
Conjugate and multiply two subsets differing by one exchange to
obtain any two flips.

We now bound the complement geometrically. In each of the four
groups write the invariant factors \(m\mid n\), including \(m=1\).
For \(p\in[x,2x)\) put
\[
           L=\exp(\log x/\sqrt{\log\log x}).
\]
Outside a set of relative density zero all four satisfy
\(m<x^{1/4}/L\). Indeed for \(m>x^{1/4}L\) sum over integer
traces \(a\) with the appropriate twist sign. The conditions
\(m\mid p-1,\ a\equiv2\bmod m,\ p\equiv a-1\bmod m^2\)
follow from the Weil pairing and group order. Since \(m\ll\sqrt x\),
there are \(O(\sqrt x/m)\) trace choices and \(O(x/m^2)\)
integers per trace. The sum is \(O(x/L^2)\).
In the intervening range \(p-1\) has a divisor in
\[
               (y,z]=(x^{1/4}/(2L),x^{1/4}L].
\]
Use [Ford, Theorems 6 and 1(v)](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf#page=12)
with shift \(-1\), upper bound \(2x\), \(y\le\sqrt{2x}\),
\(2y\le z\le y^2\). The count is bounded by a constant times
\(H(2x,y,z)/\log(2x)\), where \(H\) here counts ordinary integers
with such a divisor. Its ratio to \(2x\) is
\(O(u^\delta(\log(2/u))^{-3/2})\) for \(u=\log(z/y)/\log y=o(1)\)
and Ford's positive \(\delta\). This is \(o(x/\log x)\) shifted
primes. Summing dyadically proves the assertion. Take \(S_i\)
to be the corresponding class with these exceptions and finitely
many small or bad primes removed, using dyadic \(x\). Its natural
density is unchanged.

For an element of order \(k\) put \(b=mn/k\). Every pair on
one unit twist with \(b_E b_A\le\sqrt{x}/L\) is in \(C_p\).
Indeed apply [the direction-curve count (2)](HECKE_KUMMER_INFINITE.md#counting-in-cyclic-subgroups)
to its actual two cyclic subgroups, with the translation row.
The main term is at least \(\gg\sqrt{x}L\) times the two totient
ratios. The error is \(O(\sqrt x\,2^{\omega(k_E)+\omega(k_A)})\).
The reciprocal ratios and powers of two together cost
\(\exp(O(\log x/\log\log x))\), since \(j\) distinct prime factors
have product at least \(j!\). Hence one direction gives generators
of both subgroups, even excluding poles and zero derivatives.
Any generator can be carried to the prescribed generator by a unit
scalar, lifting modulo the other orders by avoiding their remaining
prime divisors. This uses the connected-kernel theorem for a fixed
curve of genus 32. It applies also to noncyclic ambient groups.

For clarity on the size loss, take orders \(k\ge n/L^{1/2}\)
on each side. Their indices are at most \(mL^{1/2}\), so all
such pairs qualify. For each divisor \(k\mid n\), at most \(mk\)
points are killed by \(k\). The excluded fraction in each group
is at most \(\tau(n)/L^{1/2}=o(1)\) by the elementary divisor
bound. For example the primes up to \(\sqrt{\log x}\) cost
\(\exp(O(\sqrt{\log x}\log\log x))\) and for the others bound
each \(a+1\) by \(2^a\). The whole sign quotient has
\[
  \frac14\sum_{\pm}(\#E_\pm-1)(\#A_\pm-1)+(p-1)/2=p^2/2+O(p)
\]
points by cancellation of the linear trace terms. This already
proves a relative error tending to zero. The full surface adds only \(O(p)\) boundary
points to the undivided core.

### Varying just one coordinate

In fact only \(o(p^{3/2})\) points of the quotient can be left
outside \(C_p\). Both orders of any missed affine point must be
less than \(\sqrt{x}L^{1/4}\). We give the argument since the
whole-group count alone does not give this improvement.

Fix the second point \((v_0,w_0)\) on twist \(d\) and vary the
first, writing \(z\) for its abscissa to distinguish it from
the dyadic bound. Put \((z',v')=T^{-1}(z,v_0)\).
We strengthen the [fixed-line argument](HECKE_KUMMER_INFINITE.md#reaching-arbitrary-cyclic-subgroups)
to **every** \(v_0\in\mathbb F_p\). Work over the function field
in \(z\) and put \(\rho=G(v_0)/F(z)\). This is not a cube, by
the simple poles, so there is no rational point at infinity on
the generic member \(G(v)=\rho F(x)\) over that field.
Translation is defined over the field using only \(\rho\).
Its output has finite rational function coordinates, neither
of which can be a root of its cubic by irreducibility. Degrees
are bounded uniformly, since the translation on the smooth
family is given on finitely many charts by fixed formulas.
In particular at the generic point of each line one can use
a chart defined there, even if a particular chord fails.

If \(z'\) were constant, \(G(v')\) would have a simple pole,
impossible for a cubic of a rational function. If \(v'\) were
constant, \(F(z')\) would be a nonzero constant times \(F(z)\).
The poles force \(z'\) to be affine linear. Comparing the quadratic,
constant and linear coefficients in this depressed cubic with both
lower coefficients nonzero forces \(z'=z\). Moreover \(v'=v_0\).
Indeed as \(z\) tends to infinity, scale the first coordinate by
\(\rho^{1/3}\) over the local extension. The reduction
\(G(v)=X_0^3\) is smooth, the matches are collinear and the input
has finite reduction. Translation thus preserves the second
coordinate on reduction. Since this coordinate was assumed constant
it equals \(v_0\) identically. A fixed point would make the
translation class zero after the dominant base change by \(\rho\),
hence already generically zero, contradicting the affine translated
direction. This proves nonconstancy on both sides.

Now neither \(F(z')\) nor \(G(v')\) can be a geometric square.
Otherwise there would be a nonconstant rational map from the
projective line to the corresponding elliptic curve over the
algebraic closure, impossible by Lüroth's theorem. Since
\(G(v')=G(v_0)F(z')/F(z)\), this proves independence of
\(F(z)\) and \(F(z')\) without any transversality exception.
Consequently the smooth projective model of
\[
             d y^2=F(z),\qquad y'^2=F(z')
\]
is geometrically connected of bounded genus. The maps to \(E^d\)
and to either **one** of \(E,A\) are
\[
       f_1=(z,y),\qquad f_2=(z',y')\quad\text{or}\quad
       f_2=(v',(w_0/y)y').
\]
They have degrees 2 and \(D_2=O(1)\). Changing the sign of \(y'\)
negates only the second map, hence both mixed push-pulls vanish
(the groups of homomorphisms have no torsion). All these assertions
also hold with sides interchanged, by using the inverse ratio and
scaling the other abscissa at infinity.

For subgroups of indices \(b_1,b_2\) in the two finite groups the
number of rational curve points satisfying both conditions is
\[
             \ll (p+1)/(b_1b_2)+\sqrt p.                       \tag{2}
\]
The bounded constant here allows even a disconnected pullback.
To see this, use the product of the two quotients of Frobenius
minus identity as in the [subgroup count](HECKE_KUMMER_INFINITE.md#counting-in-cyclic-subgroups).
Its finite constant kernel has order \(b_1b_2\) prime to \(p\).
On pullback to the curve the number of geometric components is
the index of the geometric monodromy subgroup. This equals the
number of kernel characters trivial on that subgroup. Their
associated line bundles are distinct in the dual isogeny kernel
and become trivial on the curve. Indeed pushing out the torsor
by a character gives its character line bundle, and trivial
geometric monodromy gives the trivial torsor there. Any such pair
of classes is killed on the first side by 2 and on the second by
\(D_2\), by pushing their pullback sum to the two factors. Thus
there are at most \(4D_2^2\) components. Each Frobenius-stable
component of degree \(h\) has genus \(1+h(g-1)\) for base genus
\(g\), and the other components have no rational points. Sum the
Hasse–Weil bounds and divide by \(b_1b_2\), the number of rational
lifts of a satisfying point. This proves (2). For an input subgroup
alone of odd index the component count is one by the same argument
and the main term is exact up to \(O(\sqrt p)\).

Take the first point's cyclic subgroup of order
\(k\ge\sqrt{x}L^{1/4}\). Inclusion-exclusion for its generators
alone gives
\[
     \frac{(p+1)k}{\#E^d(\mathbb F_p)}
          \frac{\varphi(k)}{k}+O(2^{\omega(k)}\sqrt p)
                   \gg k L^{-o(1)}
\]
rational curve points. For either output let \(m'\mid n'\)
be its invariant factors. To exclude output orders below
\(n'/\sqrt L\), take the union of subgroups killed by
\(j\mid n'\), \(j<n'/\sqrt L\). Each has index at least
\(n'/j>\sqrt L\). Discarding the input generator requirement
but retaining its subgroup, (2) bounds the loss per output by
\[
                O\big(\tau(n')(k/\sqrt L+\sqrt p)\big)
                   =k\,O(L^{-1/4+o(1)}),
\]
where the ratio to the generator main term is
\(O(L^{-1/4+o(1)})\). Delete also boundedly many points at poles
and excluded chart values. The surviving input differs from
the proposed first point by a unit scalar, and both outputs
belong together to \(C_p\) by the direction count. Stability under
\(T\) and the scalars now puts the original pair in \(C_p\).

On either side there
are at most \(m\sqrt{x}L^{1/4}\tau(n)\le x^{3/4}L^{-3/4+o(1)}\)
elements of smaller order. Taking the product proves the claimed
bound. In particular every remaining component has this same
restriction on its points, regardless of how its twist changes.

## Separation and precision

There is a general affirmative answer about Goursat's lemma.
On any finite list of invariant quotients of pairwise distinct
sizes at least five, suppose every projection of the simultaneous
group contains the alternating group. Its derived group is a
subdirect product of the alternating groups by perfectness.
Induct on the list. A proper subdirect product with the last
simple group would give a surjection from the preceding product
to that group by taking the common quotient of the two projections.
The images of the individual factors are normal and commute,
so one would have to be isomorphic to the last group. This proves
independence. Here the local projections are full because any
local unit lifts to simultaneous units. An index shared by several
orders does not prevent this lifting. The argument alone neither
separates equal degrees nor proves the assertion about the signs
or the higher digits.

For our two families we do not need distinct degrees. In a finite
list take the largest \(p\). Implement \(U_p\) by scalars equal
to 1 modulo every smaller order and characteristic, also returning
at the old places. This is possible by the strict inequality on
prime divisors proved above. Conjugate by any lifted local word to
realize the whole supported normal closure at \(p\) with trivial
action on smaller cores. Induct on the remaining list.
For a precise cancellation argument, choose a sign labelling.
On each orbit the group
\[
             W_q=(\mathbb F_2^{C_q})_{\rm even}\rtimes
                          \operatorname{Alt}(C_q)
\]
is perfect. Indeed commutators of even flips with even permutations
give all pair flips by retaining one entry and moving the other.
The signed lifts just constructed contain \(W_p\) at the largest
prime alone. To see this, take commutators of lifts of alternating
permutations, which have even total flip parity and still project
onto the alternating group, and use the pair flips. By induction
the projection to the remaining list contains its product of
\(W_q\). The derived simultaneous group still projects onto that
product in the sense of containment, and its last component is
in \(W_p\) by the two parity homomorphisms. Cancel that component.
This makes no assertion about permutations on small leftover orbits.

### Local lifting

We detail the argument because independence on finite sets by
itself would not imply approximation. Use the closure of rational
chart points at the finitely many places in question. Initially
we have the full old region times arbitrary simultaneous directions
at the new places. Indeed approximate the old targets first by a
rational point with both coordinates nontorsion. This is possible
by the two old theorems with infinitely many twists, since only
finitely many torsion abscissae occur on quadratic twists
([finiteness argument](HECKE_KUMMER_LOCALIZATION.md#precision-real-points-and-infinitude)).
On each side take one multiple divisible by all new group orders
on that side and equal to 1 to the required old precision using
the old return moduli. These conditions are coprime by construction.
At the new places both coordinates are now in their formal groups.
For a ramified twist this was automatic by inertia and the absence
of rational nonzero two-torsion. Their nonzero parameters generate
open subgroups in the integer or half-integer filtrations. Further
multipliers can approximate arbitrarily small nonzero values with
any prescribed unit ratios simultaneously by CRT on the distinct
characteristics, still returning at the old places. Take limits
in \(b=h^2,s=k/h\). At this stage no return to an ordinary new
reduction is needed.

Work first with the products of the full disks over the \(C_p\).
Process primes in **decreasing** order. Already treated primes have
all these disks available. At each smaller prime retain a chosen
direction. At the active prime the conjugated supported words may
be used with old and smaller places fixed in the limit. In detail,
use a fixed conjugator, lift its scalar letters to units also on
all old twist groups, and prescribe the central scalar to be 1
modulo all active orders on its side and arbitrarily close to the
identity on all smaller and old groups. Its active characteristic
digits are free among units. Undo the conjugator in reverse order,
using inverse integer units to growing precision on the finite
elliptic quotients and \(T^{-1}\) for \(T\). The same procedure
works for the opposite orientation of conjugation. At larger
places every approximating word bijects the union of the available
disks. Take preimages there after fixing the word, without imposing
any congruence on the central scalar beyond being a unit there.
This is why a smaller characteristic dividing a larger order is
harmless.

All statements about inversion at the old places can be made on
dense chart opens. For a fixed finite conjugator discard the
proper closed sets of intermediate indeterminacy or chart failure.
The maps are dominant in characteristic zero and the fixed forward
word can use ordinary integer multipliers. Its inverse along these
inputs is obtained by the limiting unit procedure just described.
Approximate the desired old point on this open before choosing
the inverse precision, then use closedness. On the active and
smaller disks all intermediate maps are regular local bijections,
including at directions by the resolved coordinates. For each
fixed rational word apply it first to approximants in its domain.
If necessary keep the old inputs on the dense open for that word.
Equivalently one may work to fixed finite depth at the new primes
and then take limits. These are the
[supported return arguments](HECKE_KUMMER_PERMUTATIONS.md#from-permutations-to-full-factors)
with preimages at the larger places. Only finitely many words are
needed to prescribe a finite permutation.

Move an arbitrary input lift to the translated disk of a direction
where both derivatives in \(s\) are units and the image is affine.
Such directions exist since both rational functions are nonconstant
of fixed degree and we omit finitely many bad characteristics.
Apply \(T[1+pc]_{A}T^{-1}\) with the central scalar specified
modulo \(p^2\) and 1 modulo the active orders. Over the direction
this changes \(s\) by \(pcs\bmod p^2\) and fixes \(b\). Indeed
the reduced multiplication series for \(p\) starts in degree at
least \(p\), and dividing the odd series by the parameter at
\(b\equiv0\bmod p\) gives the stated digit
([digit calculation](HECKE_KUMMER_19.md#starting-at-every-lift)).
After translation the two abscissa changes thus have nonzero
slopes in \(c\). Multiplication by the respective reduction orders
is étale, so at most two values of \(c\) fail a first formal
generator test. Independent scalar digits, returning modulo the
active orders, now fill the two formal cosets. This supplies one
whole disk. The supported permutations and signs give the whole
claimed union, completing the induction.

### Unequal formal valuations

To prescribe any collection of chart targets with both coordinates
formal and unequal valuations, first take preimages with equal
valuations by dividing the deeper formal parameter in its group
by the necessary power of its characteristic. The difference
is integral on either type of twist. Equal valuations are already
in a direction disk. Use independent multipliers with these
prescribed local valuations and unit parts, returning at the old
places. At the remaining new places wait on direction disks, which
are preserved as a collection since both multipliers are units at
those characteristics. We obtain the whole product of the
unequal-valuation regions at the specified places with direction
disks at the others.

Restore the other orbits by the preceding decreasing induction.
For this it suffices that the unequal-valuation region admits
preimages for \(T^{\pm1}\) and unit multipliers. Here is a check
on a dense chart open. If \(v_p(t)>0\), adjoin a cube root and put
\(X_0=t^{2/3}x\). The limiting smooth cubic is \(G(v)=X_0^3\)
and the three matches specialize to the line \(X_0=0\). Translation
therefore specializes to the identity. Both \(X_0,v\) have the
same negative valuation on the input, so reduction is at infinity
and remains there. At a chart output both abscissae are again
nonintegral, with the strict ordering preserved since \(t\) is
fixed. For \(v_p(t)<0\) exchange sides, using \(t^{-2/3}v\).
This works in either direction and also with ramified lifts.
Thus one takes preimages at these places throughout. Inertia
shows that on a ramified twist both reductions must be the origins,
so the argument includes the entire ramified chart. The
[real and infinitude arguments](HECKE_KUMMER_LOCALIZATION.md#precision-real-points-and-infinitude)
inside finite opens finish the proof.

## A second pencil and the mixed ramified regions

There is a second rational construction using the same matching.
It provides a way into mixed disks, but also has a specific
obstruction when the two places demand opposite moves.

**Proposition (Mixed ramified targets).**
In the simultaneous
local regions theorem for \(i=0\) one may also prescribe arbitrary
ramified chart targets at **both** old primes except for the two
ordered combinations of finite–\(O\) and \(O\)–close, one of each.
For these opposite combinations neither orientation of the graph
pencil below admits a common last even multiplication at minimal
parameters. This is a restriction on those operations only.

At a sufficiently large good prime with a rational finite root
of \(F\), the graph pencil gives the following local implication.
Starting with all ordinary affine disks with both ordinates units
on both unit twists, one can reach the entire ramified chart of
type finite–\(O\) by rational operations and limits. Reversing the
pencil gives \(O\)–finite. This implication requires the indicated
supply of disks. It does not assert transitivity at split primes.

### The graph and its local inverse calculation

Use the original second abscissa \(u\). Put
\[
 c_0=-19321/2536,\quad f=F(c_0),\quad
 q=(u-75313433/10144)/634,\quad J(x)=(F(x)-f)/(x-c_0).
\]
With roots \(\alpha_i\) of \(F\), put \(q_i=f/(\alpha_i-c_0)\).
The original second cubic is \(634^3\prod(q-q_i)\).
The graphs
\[
        q=\frac{f+dJ(x)}{x-\lambda},\qquad d=\lambda-c_0,
        \qquad (q+J(x))(x-\lambda)=F(x)
\]
pass through the three matches and the pair of origins. Factoring
\(q-q_i=d(x-\alpha_i)(x-\xi_i)/(x-\lambda)\) gives
\[
 \xi_i=-c_0-\alpha_i+q_i/d,\qquad
 \xi_i-\lambda=-\frac{(\lambda-\alpha_j)(\lambda-\alpha_k)}d
 \quad(\{i,j,k\}=\{1,2,3\}).
\]
After cancelling squares in the double cover the generic fibre is
\[
       Z^2=L X(X-a)(X-b)(X-c),\quad X=x-\lambda,\quad
       L=(634d)^3,\quad \{a,b,c\}=\{\xi_i-\lambda\}_i.
\]
These four roots are generically distinct by the formulas.
The point at \(X=0\) is the rational origin, on the second-origin
curve. The inverse parameter is rational by the graph identity,
so fibre multiplication is a rational operation on the surface.
For the reverse orientation put \(P(q)=\prod(q-q_i)\).
Then \(P(0)=f^2\), and the same construction takes first variable
\(q\), centre 0, parameter \(\kappa\), and output
\(f(x-c_0)\), with \(J_*(q)=(P(q)-f^2)/q\). In the quartic
use \(X=q-\kappa,\ L=(634\kappa/f)^3\) and replace the
\(\alpha_i\) by \(q_i\) in the difference formula.

For a target near \(X=0\), use the monic cubic coordinate
\(w=-Labc/X\) with ordinate \(-Labc Z/X^2\). Its three roots are
\(e_a=-Lbc,e_b=-Lac,e_c=-Lab\). Suppose all three have positive
valuation and \(w\) is a unit. The reduction is a smooth point
of the cuspidal cubic \(y^2=w^3\). On its smooth locus the parameter
\(w/y\) is additive, so there is a half with abscissa \(w_h\)
reducing to \(4w\). It lifts to a half on the given fibre by
Hensel, since doubling has invertible derivative there. Translate
the half by the rational two-torsion section at \(e_c\), taking
\(c=\xi_i-\lambda\) for the chosen rational root. Its new coordinate
is given by
\[
       \frac1{X'}=\frac1c-
                \frac{L(c-a)(c-b)}{c(w_h-e_c)}.                 \tag{1}
\]
Indeed the translated abscissa on the monic cubic is
\(e_c+(e_c-e_a)(e_c-e_b)/(w_h-e_c)\).
This preimage still doubles to the target. All denominators below
are used off their zero loci. We can work with minimal parameters,
meaning valuation \(1/2\) after translation by the torsion
representative in the original odd formal coordinates. Their
arbitrary odd multiples fill both formal translates independently
by the [ramified calculation](HECKE_KUMMER_ZERO.md#valuation-one-and-ramified-targets).

At a good prime consider a minimal finite–\(O\) target at
\(\alpha_i\). Then \(x-\alpha_i,q\) have valuations \(1,-1\).
Thus \(X,\lambda-\alpha_i\) have valuations \(2,1\), and
\[
          (v(L),v(a),v(b),v(c),v(X))=(0,1,1,0,2).
\]
In particular \(w\) is a unit. Its residue varies over a fixed
nonzero multiple of the squares when varying the second minimal
parameter with first fixed. Indeed \(X\) has leading term \(F(x)/q\),
\(\lambda-\alpha_i\) has leading term \(x-\alpha_i\),
and \(a,b\) are units times \(\lambda-\alpha_i\) with fixed leading
coefficients. The leading term of the pole \(u\) is the inverse
square of the second formal parameter. In (1) the reduced right
side is a nonconstant fractional linear function of that residue.
Hence \(x'\) can avoid the poles and finite branch values on
both sides. At \(\lambda=\alpha_i\) cancellation gives an affine
linear function of \(x'\) of slope \(\alpha_i-c_0\) for \(q'\).
The preimage therefore belongs to the asserted ordinary region.
The argument only uses a rational \(\alpha_i\), as the other
two roots enter symmetrically. Away from the finite bad set all
the same unit and distinctness conditions hold on reversing the
construction. This proves the good-prime implication.

### What changes at the two old places

Use the [local roots and formal parameters](HECKE_KUMMER_ZERO.md#valuation-one-and-ramified-targets).
Here \(v(f)=2\). The starred \(\alpha_*\) has
\(v(\alpha_*-c_0)=2\), and \(q_*\) is a unit. The two other
\(q_i\) and their difference have valuation two. For a nonstarred
finite–\(O\) target the preceding calculation still applies, since
\(d\) is a unit. At most the pole and the excluded zero or branch
values for two affine coordinates have to be avoided among at
least 30 possible residues. The resulting unit target lies outside
valuation one. For the starred root the valuation tuple instead is
\((3,0,0,-1,2)\). The three \(e\)'s still have positive valuation
and \(w\) is a unit. In (1) the first term has valuation one and
the second two. Hence \(x'\) has valuation \(-1\),
\(X'-c\) has valuation zero, and \(q'-q_*\) has valuation one by
the factored graph equation. This is a ramified \(O\)–simple input.

For minimal \(O\)–close take the reverse orientation with \(q_i\)
the chosen close root. Then \(v(q-q_i)=3\), \(v(x)=-1\) and
\[
           X=q-\kappa=\frac{P(q)}{f(x-c_0)+J_*(q)}.
\]
The denominator has valuation one and the numerator five. Thus
\(\kappa\) has valuation two, \(\kappa-q_i\) has valuation three
and the tuple is \((0,3,1,0,4)\) up to exchanging \(a,b\).
Again \(w\) is a unit. With \(q\) fixed, its residue ranges over
a multiple of the squares by varying the first minimal parameter.
Indeed \(X\) has leading term \(P(q)/(fx)\), and the leading
terms in the three differences and \(L\) are fixed by \(q\).
Equation (1) gives a varying \(q'\). For unit \(q'\), reduction
of \(x'-c_0\) is a nonconstant affine function of \(q'\), since
\(\kappa/f\) is a unit and \(P\bmod p=q^2(q-\bar q_*)\).
Avoid the finitely many pole and branch values as before.
These are again ordinary inputs outside valuation one.

Consequently two finite–\(O\) demands can be met together from
the known zero regions by one graph doubling, and two \(O\)–close
demands by its reverse. Fix the two local preimages before applying
the same rational map. Minimal parameters can afterwards be varied
independently by odd multipliers using CRT. These same-type cases
also follow by doubling the appropriate original factor at both
places from finite–finite inputs.

For the other new cases, process the missing 8689 type first
as in the [reverse order construction](HECKE_KUMMER_ZERO.md#coordinating-the-two-places).
At 61 the types finite–finite, \(O,O\), \(O\)–simple require
only the two \(s=11\) rows and odd multipliers, by the explicit
ramified inputs in that proof. Hence they admit exactly the
same returns as the square case there. The 8689 minimal input
has formal \(B_R\) by the flex argument at \(t\)-valuation
\(-2\) or 4. Take cubic indices divisible by growing powers of
8689 and odd elliptic multipliers returning at 8689. Finally vary
the minimal parameters there with returns at 61. This proves
the old-place enlargement before adding any new primes. It
provides dense rational inputs with nontorsion coordinates by
shrinking the old opens as above, and all old return moduli remain
valid. Thus the same proof adds \(S_0\), the real place and
infinitely many twists.

### An obstruction to opposite demands

On the monic model a double with finite abscissa \(w\) has
\(w-e_j\) square for every root. This follows by evaluating the
tangent line at that root in the cubic intersection identity.
For an \(O\)–close minimal target in the **forward** pencil,
\(v(x)=-1,\ v(q)=2\) give \(v(d)=3\) from
\(d=(q(x-c_0)-f)/(q+J(x))\). With \(a\) the starred difference
the tuple is \((9,-3,-1,-1,-1)\). Hence
\(v(w)=5,\ v(e_a)=7\), excluding a double.
In the **reverse** pencil a finite–\(O\) minimal target has
\(v(q)=-1\) and
\[
      \kappa=\frac{f(x-c_0)q-f^2}{f(x-c_0)+J_*(q)} .
\]
For a nonstarred first root the tuple with \(a\) starred is
\((3,1,-1,-1,-1)\), giving \(v(w)=3,\ v(e_a)=1\).
For a starred first root the tuple is \((6,0,-2,-2,-1)\),
giving \(v(w)=3,\ v(e_b)=4\). Both exclude doubling.
This prevents a common even final fibre multiplier in either
orientation. It gives no obstruction to rational points or to
more general words.

## Comparison and open questions

[Goel, v2, main theorem and §§2, 4–9](https://hexagonmath.org/pdf/2612.04117v2)
proves simultaneous transitivity at every depth and independent
alternating actions on the entire reductions of the self-product
for \(y^2=x^3-x\), with a power-saving exceptional prime count.
His linear group gives shears, there is a projective action on
exceptional lines, and the proof forces small and intermediate
orbits to reach large orders. Here geometric nonisogeny rules out
those shears. We use a cyclic action on non-axis directions, a
single crossing on the sign quotient and the connected-kernel
count. The two large actions are on pairs and their sign flips.
The multipliers vary with the local problems. There is no claim
of a finitely generated automorphism group with every orbit dense.

The [small-order escape argument](HECKE_KUMMER_ESCAPE.md) gives
a full factor at each prime of positive-density subfamilies and
simultaneous full factors under a bound on the shared parts of
the orders. One orientation of one-origin targets can be prescribed
simultaneously without that bound. The bound still forces density
zero for an infinite list. The [boundary theorem](HECKE_KUMMER_BOUNDARY.md)
removes that bound on sets of the same densities without Dedekind ERH.
The separate problem at primes with rational two-torsion includes supplying the
ordinary disks used in the graph argument and controlling the
other exceptional lines. At the old places the
[gluing pencil](HECKE_KUMMER_TRACE.md) handles both opposite
ramified combinations by odd multipliers. The [two-place theorem](HECKE_KUMMER_FOUR.md)
also covers the unit combinations at the old places, including
valuation-one cases such as \(2G+T\).
The positive-density regions and the earlier density-zero
[full factors](HECKE_KUMMER_PERMUTATIONS.md) have different scopes.

## Replay

Run the [checker](hecke-slice-profiles/replay/kummer_intersection_431.gp)
with PARI/GP 2.15.4 from the repository root.

    gp -q -f -s 512M < research/arithmetic/hecke-slice-profiles/replay/kummer_intersection_431.gp

It reads the [direction formulas](hecke-slice-profiles/replay/kummer_infinite_431.gp)
and runs their checks too. Require no errors and all terminal
messages, since GP may continue after an error. The cross differences
use exact rational polynomials, with squarefreeness, separation
and exclusion certificates modulo 19. The template checks use
finite fields and the integral elliptic models. The last two
messages check the valuation tuples on examples in both orientations
at 61 and 8689. They use roots to 50 digits and test the monic
identity to at least 12 digits. The valuation proof itself is above.

The internal run returned degree 339, all three pairs in the table,
both template order lists and both local checks. Changing the
expected degree to 338, the last partner to 16 or the second
template's square pole to 1332 led to rejection in separate tests.
This calculation does not certify the estimates, the orbit proof
or the passage to local limits. Independent review and replay
remain open.
