# Infinitely many full local factors for the 431 Kummer surface

**Theorem (Simultaneous approximation at infinitely many places).**
For the surface \(X=\operatorname{Kum}(E\times A)\) of conductors
\(431,228442499\), the recursive construction below gives an infinite
computable set \(S\) of good primes beginning with \(19,9491\).
Every nonempty open in the product topology on
\[
 X_{61}^{1/2}\times X_{8689}^{1/2}\times X(\mathbb R)
                   \times\prod_{p\in S}X(\mathbb Q_p)
\]
contains rational chart points on infinitely many distinct common
quadratic twists of positive rank on both sides. The superscripts refer
to the [normalized invariant](HECKE_KUMMER_BRAUER_DEPTH.md#the-brauermanin-set).
Only finitely many places are constrained in any basic open.
After any finite stage there are \(\gg X_0/(\log X_0)^2\) admissible
next primes in \([X_0,2X_0)\) for all sufficiently large \(X_0\),
with constants depending on the stage.

The two tangent curves give simultaneous generators whenever the two
reductions on the chosen twist are cyclic, for large primes. For the
infinite set we use a third curve supplied by **translation** on the
same cubic. Translation has an inverse over the rationals. This removes
the cubic return modulus altogether. The second use of the inverse
is to reach short cyclic subgroups in noncyclic groups. A sieve on
\(p-1\) controls how much this costs.

[Konstantinou, Navone and Spencer, v2](https://arxiv.org/pdf/2612.02165),
Theorem 1.7 and (H0)–(H3), use two maps to one non-CM elliptic curve
for individual primes. Their Theorem 1.2 and §7.3 give an infinite set
for a self-product with trivial rational two-torsion. We use the idea
of their Lemma 4.1 and Proposition 4.3 with two different elliptic
curves. Here a single point on each factor cannot generally generate
its reduction, even when the two Jacobian projections are independent.

## Three curves over the exceptional line

**Proposition (Connected kernels and simultaneous generators).**
For each of the three rows below, the map from the auxiliary Jacobian
to \(E\times A\) is onto with geometrically connected kernel over
\(\mathbb Q\) and at all sufficiently large primes. On either unit
twist, for sufficiently large \(p\) with both groups cyclic, one
direction gives generators of both groups. The direction may depend
on the twist. If neither order is divisible by \(p\), at least
\(p-2\) of its lifts modulo \(p^2\) give both first formal steps.

Use the [models and pencil](HECKE_KUMMER_19.md#operations-and-separation-of-places),
writing \(v=u+5/12\), \(G(v)=H(v-5/12)=v^3+cv+e\),
\(F(x)=x^3+ax+b\). At direction \(s\) put \(r=s^2,\ t=s^{-3}\).
On \(C_t:G(v)=t^2F(x)\) take \(I=[1:1/r:0]\). Write \(L\) for the
line class. The three points are as follows.

* The first tangent gives \(X_1=(er^3-b)/(a-cr^2),\ V_1=X_1/r\).
* Take the tangent there, \(v=mx+h\) with
  \(m=t^2F'(X_1)/G'(V_1)\). Then
  \(X_2=-3m^2h/(m^3-t^2)-2X_1,\ V_2=mX_2+h\).
* Let \(D_i=(\alpha_i,\beta_i)\) be the three
  [matched root pairs](HECKE_KUMMER_BRAUER_DEPTH.md#the-conductors-431-and-228442499)
  in depressed coordinates, so the second roots have been shifted by
  \(5/12\). Translate by \([\sum D_i-L]\), calling the map \(T\).
  Put \((X_3,V_3)=T(I)\). To compute it, join \(D_2,D_3\) and take
  the residual intersection \(U\), then do the same for \(I,D_1\)
  to obtain \(W\). The residual point on \(UW\) has class
  \(L-U-W=I+\sum D_i-L\). This explains descent and gives a rational
  formula using just one cubic root. Both \(T\) and \(T^{-1}\)
  are isomorphisms on the smooth cubic family and depend only on
  \(t^2\) in the two abscissae.

In a row write \(X_i=X_*,V_i=V_*\). Take the smooth projective model
of \(Y^2=F(X_*(s))\). The maps are \((X_*,Y),(V_*,tY)\), extended
by properness. For twist \(d\) put \(dY^2=F(X_*)\) and use the same
formulas on the twisted targets. The two degrees are both \(D\),
by composition with the degree-two abscissae.

| row | \(D\) | simple zeros | odd poles | genus | per matched pair | per other pair |
|---|---:|---:|---:|---:|---:|---:|
| first tangent | 6 | 18 | 4 | 10 | 2 | 2 |
| second tangent | 30 | 90 | 28 | 58 | 10 | 10 |
| translation | 18 | 54 | 12 | 32 | 2 | 8 |

Here zeros are those of \(F(X_*)\), all simple, finite and away from
zero, also exactly the zeros of \(G(V_*)\). For the last columns count
zeros mapping to each root pair. The [exact check](#exact-inputs)
takes the gcd of the numerators of \(X_*-\alpha_1,V_*-\beta_1\)
in the cubic field. The other entries follow by the full \(S_3\)
action and row sums. Odd poles come from the simple nonzero
denominator roots of \(X_*\). Riemann–Hurwitz gives the genera.

Write \(f_i\) for the two maps in a fixed row and \(J\) for its
Jacobian. The composite of \(f_1^*+f_2^*\) with the two pushforwards
is diagonal multiplication by \(D\). The mixed terms vanish by
[geometric nonisogeny](HECKE_KUMMER_BRAUER_DEPTH.md#the-conductors-431-and-228442499).
It suffices by duality to exclude prime-order points in the kernel of
the pullback sum. Indeed the dual of the isogeny remaining after
quotienting by the connected kernel would otherwise give such a point.

At two represent the three nonzero classes by the differences of a
root and the origin. On the auxiliary curve their functions are
\(X_*-\alpha_i\) or \(V_*-\beta_j\), with divisor twice the pulled
back class. A product representing any nonzero pair of such classes
has odd valuation on a nonempty proper subset of the simple zeros
downstairs. For two nontrivial entries this subset is the symmetric
difference of one row and one column of the root grid. All nine cells
occur. A rational function of \(s\) becomes square over
\(\overline{\mathbb Q}(s,Y)\) only if it or its quotient by
\(F(X_*)\) was already square. This excludes every such class.

The only odd possibilities are 3 and 5. On each, the two Galois
modules are irreducible by Frobenius at 2 (trace \(-1\), discriminant
\(-7\)), and nonisomorphic by traces \(2,-2\) at 7. A nonzero
Galois-stable kernel would thus contain a whole summand. In fact
neither individual pullback kills even one odd prime-order class.
Otherwise the corresponding connected cyclic étale isogeny of the
target would split on pullback to the curve. This follows by adjoining
an \(\ell\)-th root of a function with divisor \(\ell\) times the
class, over the algebraic closure. The resulting unramified genus-one
cover is an isogeny after choosing an origin. A lift of the map can
be made odd under the hyperelliptic involution, since its sum with
its conjugate is constant in the odd kernel and can be removed by
translation. But every point above a nonzero two-torsion point is a
branch point of the hyperelliptic map, by simplicity of the zeros.
The lift would have to hit all \(\ell\) preimages, only one of which
is fixed by negation. This proves the assertion in characteristic zero.
The diagonal identity specializes, and injectivity on \(D\)-torsion
persists away from finitely many primes by good reduction of the
curves and finite étale torsion. Twisting does not change the geometric
argument.

### Counting in cyclic subgroups

For a smooth geometrically connected curve of bounded genus over
\(\mathbb F_p\) mapping to an abelian variety \(B\), let
\(H\le B(\mathbb F_p)\) have index \(h\) prime to \(p\). If the dual
pullback on Jacobians is injective on the relevant torsion, then
\[
          \#\{c\in C(\mathbb F_p):f(c)\in H\}
                  =(p+1)/h+O_g(\sqrt p).                         \tag{1}
\]
Indeed quotient Frobenius minus identity by the subgroup \(H\) of its
kernel. The resulting isogeny onto \(B\) has constant kernel of size
\(h\). Its pullback is geometrically connected. Otherwise a proper
monodromy subgroup is killed by a nontrivial prime-order character,
so the corresponding cyclic isogeny splits over the curve. Its
nonzero dual kernel class in \(\operatorname{Pic}^0(B)\) would pull
back trivially (equivalently use the character eigensheaf). On a
rational fibre Frobenius translates by \(f(c)\bmod H\), directly
from the defining equation. Thus the rational count upstairs is
\(h\) times the desired count. Its genus is \(1+h(g-1)\) by étaleness,
giving (1) by Hasse–Weil. This is the subgroup version of the
character estimate. For a product subgroup one only needs injectivity
on the characters used, supported on the factors where the quotient
has that prime divisor.

For cyclic subgroups \(K_i\) of orders \(k_i\) and indices \(b_i\) in
the two groups, inclusion-exclusion over \(\ell K_i\) for
\(\ell\mid k_i\) now counts simultaneous generators of these subgroups:
\[
 \frac{p+1}{b_1b_2}\prod_i\frac{\varphi(k_i)}{k_i}
       +O\left(2^{\omega(k_1)+\omega(k_2)}\sqrt p\right).          \tag{2}
\]
Here and below discard boundedly many points at poles, zero ordinates,
zero derivatives of either abscissa, \(s=0,\infty\), or singular cubics.
The derivatives are nonzero rational functions, and only finitely many
parameters give singular cubics by the critical values. For (2) assume
orders prime to \(p\). For cyclic full groups of order divisible by
\(p\), Hasse implies the order equals \(p\) at large \(p\), and one
just omits this factor from the sieve and excludes the origin.
The loss from the totients and the number of terms is \(p^{o(1)}\)
by the elementary divisor bound. In particular (2) is positive
for \(b_1b_2\le p^{1/2-\epsilon}\) at fixed \(\epsilon>0\).

On any retained direction a chosen square root lifts uniquely after
its sign is fixed. If a reduction has order \(k_i\) prime to \(p\),
multiplication by \(k_i\) is étale. The abscissa is a parameter at
the point and has nonzero derivative in \(s\). Thus the first formal
digit of the multiple is an affine function with nonzero slope in
the next digit of \(s\). The two tests forbid at most two digits in
total. As in the [formal group argument](HECKE_KUMMER_19.md#two-directions-modulo-361),
each surviving lift generates the full inverse image of its cyclic
subgroup. Independent multipliers fill the product. At order \(p\)
the derivative argument for that factor makes no formal claim.

## A finite test for adding a prime

Start with the [19-adic theorem](HECKE_KUMMER_19.md). For a finite
list of extra primes including 19 set
\[
 N_q=\prod_{B=E,A}((q+1)^2-a_q(B)^2),\qquad
 M=61\cdot8689\cdot8608\cdot173760\prod_{q\ \mathrm{extra}} qN_q .
\]
This deliberately overestimates the two scalar moduli. Test a new
good prime \(p>8689\), larger than all previous primes and prime
divisors of \(M\), with
\[
                   \gcd(N_p,pM)=1.                              \tag{3}
\]
In particular the two cubics are irreducible modulo \(p\). Use
integral models with all fixed coordinate and matching denominators
units and distinct roots on both sides.

Perform the following finite tests over the residue field, identifying
pairs up to common negation. A unit row refers to either of the two
unit squareclasses.

1. For every nonzero direction with smooth cubic compute \(T(I)\).
   Retain affine outputs with nonzero ordinates and both abscissa
   derivatives nonzero. Mark in their unit row the entire product of
   the two cyclic subgroups generated by the output. Require at least
   one retained direction.
2. From **first-step** marked pairs with nonzero ordinates on smooth
   cubics, apply \(T\) once more. When the result is affine with
   nonzero ordinates, mark the product of its cyclic subgroups in the
   resulting unit row, which can differ from the input row.
   Require that the union of both steps covers both complete rows,
   including origins.

All operations in the tests are finite, for example use the divisor
law on each cubic, or chords on the smooth family with the derivatives
computed over dual numbers. We prescribe \(9491\) first after 19.
Subsequently take the least prime passing the tests and (3) above
the indicated bound. The proof of termination below uses no effective
threshold for the prime estimates.

### Why these tests suffice

Take the closure of rational chart points at the old finite places
and \(p\). Write \(Y_0\) for the desired product at the old places.
By induction the projection contains \(Y_0\), by compactness, and
we can approximate each of its points by rational chart points with
both old invariants nonzero. At every such rational point the two
elliptic coordinates are nontorsion by the
[cup product argument](HECKE_KUMMER_DIAGONAL.md#the-cubic-and-infinitely-many-twists).

For scalar operations we can simultaneously return to arbitrary
precision at all old chart points and prescribe either multiplier
at \(p\). Indeed use \(1\) modulo sufficiently high powers of \(M\)
for each old return, and prescribe the multiplier modulo \(N_p p^a\)
at the new place. At 61 and 8689 the bounds are those in
[the return table](HECKE_KUMMER_19.md#operations-and-separation-of-places).
At the other primes the unit reduction orders suffice, and ramified
twists are pro-residue-characteristic by irreducibility. More
explicitly, over the ramified quadratic extension inertia forces
reduction to rational two-torsion, hence to the origin. Odd formal
parameters range over \(\sqrt d\,\mathbb Z_p\) for \(v_p(d)=1\).
Multiplication by \(p\) increases valuation by one at every valuation
at least \(1/2\), since the reduced series starts in degree at least
\(p\), by vanishing of the differential. Each minimal parameter
therefore generates its group. The same proof applies with any old
extra prime in place of \(p\).

Starting at a rational point as above, multiply into both formal
groups at \(p\), keeping both parameters nonzero. Each generates its
filtration subgroup. Thus we can approach the origins with any unit
ratio \(s=k/h\) of the odd parameters \(h=-x/Y,\ k=-u/W\) on the
original curves. For example choose \(h\) arbitrarily small and
approximate \(sh\) to arbitrarily high relative precision. This is
valid in the integer or half-integer valuation filtration. By the
[resolved coordinates](HECKE_KUMMER_19.md#the-non-axis-directions)
we obtain \(Y_0\) times every such direction in the closure. On the
smooth cubic disks \(b=h^2,s\) identify with \(1/x,t\) by the unit
Jacobian at infinity. During entry take limits at nonzero parameters
first, so no scalar map at an indeterminacy is needed.

For \(T\) and its inverse we use a different argument. Whenever
\(Y_0\times Z\) lies in the closure, so does \(Y_0\times T(Z)\)
where the maps used at the new place are regular on the smooth
family. Indeed at the old places use **preimages**. At 61 and 8689
translation adds the starred two-torsion point on reduction, preserving
the odd index in both directions by the
[matched-root calculation](HECKE_KUMMER_DIAGONAL.md#moving-between-disks).
At the remaining old places birationality gives preimages on a dense
open, which suffices by local smoothness and closedness. This proves
the assertion also for \(T^{-1}\). For each fixed rational operation
apply it to approximants in its domain. Requiring chart output at an
old place ensures chart output globally. Scalar moves fixing the old
places use (3) on the dense old chart and then closedness in the
same way. No orders of any old pencil fibres enter (3).

Now the first-step marks give all unit chart lifts above those pairs
by the digit argument, including targets reducing to origins by
taking limits at chart lifts. Smooth translation bijects whole disks,
so the second step gives full disks at its outputs. Within either
factor of a full disk above order \(k\), a lift with nonzero first
digit after multiplication by \(k\) exists by étaleness. Hence both
steps allow all the indicated scalar multiples with arbitrary lifts.

Return one first-step output disk to infinity by \(T^{-1}\).
For either ramified class take \(h=\sqrt d,\ k=s\sqrt d\) in the
resulting disk. Independent multiplication fills the ramified chart.
This proves the induction by chart density. For each finite list
the [real sign change](HECKE_KUMMER_DIAGONAL.md#adding-the-real-place)
and the [genus-seven argument](HECKE_KUMMER_DIAGONAL.md#the-cubic-and-infinitely-many-twists)
apply with all finite opens retained. These give the asserted real
factor and infinitely many twists. Doubling either elliptic factor
also gives the earlier [zero-diagonal images](HECKE_KUMMER_DIAGONAL.md#the-zero-diagonal)
with every extra factor intact, since all the extra local groups
admit division by two.

## Reaching arbitrary cyclic subgroups

For each of the four reduction groups write
\[
 G_0\simeq\mathbb Z/m\times\mathbb Z/n,\quad m\mid n,\qquad
 e_0=\prod_{\ell\mid m}\ell^{v_\ell(n)}.
\]
We have \(m\mid p-1\) by the Weil pairing. For fixed \(\eta,\delta>0\)
the finite marking tests pass for all sufficiently large primes
satisfying (3) and, for all four groups,
\[
 m\le p^{1/4-\eta},\qquad e_0\le p^{1/2-\eta},\qquad
               \ell\mid m\ \Longrightarrow\ \ell>p^\delta.      \tag{4}
\]
Indeed every product of cyclic subgroups of **maximal order** \(n\)
in the corresponding factors is marked by step one, by (2) with
\(b_i=m_i\) and the translation row.

A target need not belong to a cyclic subgroup of maximal order.
For example \((1,\ell)\) in
\(\mathbb Z/\ell\times\mathbb Z/\ell^2\) does not. In each factor
choose a cyclic subgroup containing the target of index at most
\(e_0\). At primes away from \(m\) take the whole primary group.
At \(\ell\mid m\), enlarge the cyclic subgroup as long as possible.
A generator then lies outside \(\ell G_0\), so has order at least
\(\ell^{v_\ell(m)}\). The claimed bound follows by multiplication.

Fix these two subgroups \(K_E,K_A\) on the target unit row \(d\).
We seek generators \(P,Q\) of them whose image by \(T^{-1}\) is
already marked. We can choose \(Q=(v_0,w_0)\) avoiding any bounded
exceptional set, because there are \(p^{1/2+\eta-o(1)}\) or more
generators. Vary the first abscissa \(x\) on the line \(v=v_0\).
Write \((x',v')\) for the abscissae after \(T^{-1}\), rational in
\(x,v_0\) because \(t^2=G(v_0)/F(x)\).

**Independence on the line.** The curve in the abscissa plane
parametrized by \((X_3,V_3)\) dominates both axes. Along it \(x'\)
and \(v'\) both have simple poles. Indeed above the chart the map
forgetting the sign of \(t\) is étale, and inverse translation on
the family carries the curve back to infinity. There \(1/x'\)
is a local equation with \(v'/x'\) a unit. Thus on a generic line
\(v=v_0\) there is a simple pole of both away from zeros and poles
of \(F(x)\). To see uniformity, discard the finitely many bad points
of this plane curve, including singularities, intersections with
other divisor components and ramification of projection to \(v\).
The projection is separable for large \(p\) by its bounded degree.
The same exclusions cost \(O(1)\) values of \(v_0\) in every large
characteristic by spreading out the fixed rational functions and
the nonzero discriminants or resultants. Equivalently intersect the
good parameter open in \(s\) with \(V_3(s)=v_0,\ V_3'(s)\ne0\).
In particular both output functions are nonconstant.

It follows that \(F(x)\) and \(F(x')\) have independent geometric
squareclasses, by the odd pole and the simple roots of \(F\).
Take the smooth projective model of
\[
             d y^2=F(x),\qquad y'^2=F(x').
\]
It is geometrically connected of bounded genus by the bounded
degrees and Riemann–Hurwitz. Its maps to \(E^d,E,A\) are
\[
            (x,y),\quad (x',y'),\quad (v',(w_0/y)y').
\]
Their degrees are bounded and the first has degree two. Each
output is orthogonal to the input under push-pull, since changing
only \(y'\) fixes the input and negates both outputs. Thus (1) holds
for a subgroup condition of odd index on the input alone, or
jointly with **one** output condition of prime index larger than
the degree bound. Indeed on a putative dual relation, push to the
input to kill its odd character by injectivity of multiplication by
two, then push to the chosen output. There is no need to separate
the two output maps from one another.

Sieve the input for generators of \(K_E\) as in (2). The main term
is
\[
             L_0=\frac{p+1}{[G_E:K_E]}
                      \frac{\varphi(|K_E|)}{|K_E|}
                   \ge p^{1/2+\eta-o(1)}
\]
where \(G_E=E^d(\mathbb F_p)\), with error \(O(p^{1/2+o(1)})\).
For each output group and \(\ell\mid m\) there, exclude points
whose projection to the long cyclic component is zero modulo \(\ell\).
Each exclusion costs \(L_0/\ell+O(p^{1/2+o(1)})\) by the joint
estimate. There are \(O_\delta(1)\) exclusions, with total main
term \(o(L_0)\), and only boundedly many points to discard for
chart, pole and smoothness restrictions. Thus a pair survives.
At bad rank-two primes the long coordinate now generates, and at
the other primes the primary group is cyclic. Each output therefore
lies in a subgroup of maximal cyclic order on the square unit row.
Step one covers the inverse image, and step two covers the target.
This proves (4) suffices.

## Supplying the primes

**Proposition (Many choices at each finite stage).**
For each fixed preceding list there exist \(\eta,\delta>0\) such
that \(\gg X_0/(\log X_0)^2\) primes in \([X_0,2X_0)\) satisfy
(3) and (4) for all large \(X_0\).

### A compatible Chebotarev class

Let \(\Lambda\) contain all prime divisors of \(M\), the primes
\(2,3,5,7,113,431,61,8689\) and
\[
                        J_0=\{1531,1571,1583,1597,1637\}.
\]
Take just these primes. In the compositum of both residual division
fields for every \(\ell\in\Lambda\) choose a class with neither
eigenvalue \(1\) nor \(-1\) in **either** representation at **any**
of these primes. Here is why the class exists even with entanglement.

Start with a lift of Frobenius at 1583. The traces there are \(13,53\)
and the four orders are \(1571,1597,1531,1637\). Thus at every
\(\ell\notin J_0\) in the list it already works. The restriction
modulo 5 also excludes either trace being \(1\) or \(-1\) as an
integer at primes in the class. By Hasse this excludes \(p\mid N_p\)
for large \(p\).

For each \(\ell\in J_0\), both residual images are full
\(\mathrm{GL}_2(\mathbb F_\ell)\). Indeed Frobenius at 2 has
irreducible characteristic polynomial for \(1531,1571,1637\),
and at 5 for \(1583,1597\), by the [trace checks](#exact-inputs).
At 431 both \(j\)-valuations are \(-1\), giving a transvection by
[Kedlaya, Proposition 3](https://kskedlaya.org/18.727/tate-curve.pdf#page=5).
Irreducibility gives a conjugate with a different fixed line. Powers
of the two give the two elementary subgroups in the basis of these
lines, and the cyclotomic determinant is onto.

The subgroup fixing the other levels has full projection on each
of these two representations separately. It is normal and contains
inertia at \(\ell\), since the curves have good reduction there and
the other torsion is prime to \(\ell\). Its determinant is therefore
onto, so it contains a nonscalar. A normal subgroup of
\(\mathrm{GL}_2(\mathbb F_\ell)\) containing a nonscalar contains
\(\mathrm{SL}_2\) for \(\ell\ge5\). Indeed commutation with elementary
matrices gives a noncentral element of \(\mathrm{SL}_2\) (commuting
projectively with every transvection would preserve every line).
Use simplicity of \(\mathrm{PSL}_2\) and perfectness of
\(\mathrm{SL}_2\). Thus on the coset of possible corrections each
individual projection is uniform. The chance of eigenvalue \(1\)
is at most \(1/(\ell-1)\) by counting expected nonzero fixed vectors,
and likewise for \(-1\). The union bound \(4/(\ell-1)<1\) supplies
a correction, without any independence between the two curves.
Correct each exceptional level separately.

The resulting conjugacy class gives (3) and excludes every prime
of \(\Lambda\) from all four orders. All ramification of the
compositum is in \(\Lambda\) by good reduction outside the conductors
and division levels. Its Galois group has order at least six by
the common \(S_3\) field.

### Sifting and removing a short range of divisors

Write \(x=X_0\). For primes of this fixed class in \([x,2x)\) use
the Murty–Murty theorem in the form of
[Thorner, Lemma 4.1 and (4.1)–(4.4)](https://arxiv.org/pdf/1401.6677#page=8).
Their number \(P\) is asymptotic to a positive constant times
\(x/\log x\). For squarefree \(d\le x^\theta\) supported outside
\(\Lambda\), counts with \(d\mid p-1\) equal \(P/\varphi(d)+R_d\)
with \(\sum |R_d|\ll_A x/(\log x)^A\) for every fixed \(A\)
and some fixed \(\theta>0\). Indeed these moduli are coprime to
the field discriminant and we may take \(0<\theta<2/[K:\mathbb Q]\)
for the compositum \(K\).

Consequently for a sufficiently small fixed \(\rho>0\) we retain
\(\gg x/(\log x)^2\) primes by forbidding
\(q\mid p-1\) for every prime \(q<x^\rho\) outside \(\Lambda\).
We give the sieve details also for an upper bound used below.
To count survivors from local excluded fractions \(g(q)\), group
the sieving primes into intervals
\([z^{2^{-j-1}},z^{2^{-j}})\), \(j\ge0,\ z=x^\rho\).
Here \(g(q)=1/(q-1)\), and below \(g(q)=2/q\) or \(1/q\) for
\(q>2\). On each block the sum of fractions is bounded by an
absolute \(C\) by Mertens' estimate, and the product \(V_j\) of
\(1-g(q)\) is bounded below absolutely. Use the even Bonferroni
truncation \(U_j\) of order \(2(b+j)\) and the next odd one \(L_j\).
An upper and a lower polynomial for the survivor indicator are
\[
        \prod U_j,\qquad
        \prod U_j-\sum_j(U_j-L_j)\prod_{i\ne j}U_i .
\]
This follows by telescoping against the exact block indicators.
Under multiplicative local densities the expected block differences
are at most \(C^{2(b+j)+1}/(2(b+j)+1)!\). Choose \(b\) so large
that their sum after division by \(V_j\) is below \(1/2\).
Thus the main terms are comparable to the product of the \(V_j\).
The expanded coefficients have absolute value at most one since
each subtracted term uses the next degree on just its own block.
The moduli are at most \(z^{\sum_{j\ge0}(2(b+j)+1)2^{-j}}\).
Choose \(\rho\) to put this below \(x^{\min(\theta,1/8)}\).
For \(g(q)=1/(q-1)\) the product is of order \(1/\log x\),
and summing the errors proves the lower bound.

For fixed small \(\epsilon>0\) discard primes with a divisor \(d\)
of \(p-1\) supported on primes at least \(x^\rho\) and satisfying
\[
                  x^{1/4-\epsilon}\le d\le x^{1/4+\epsilon}.
\]
For each such \(d\), write \(p=1+dk\). Sieve \(k\) by excluding
\(k=0\) and \(1+dk=0\) modulo primes below \(z\) outside \(\Lambda\).
These are two distinct classes. The preceding upper polynomial gives
\(O_\Lambda(x/(d\log^2 x))\) possibilities, with constants also
depending on \(\rho\). Indeed the density product is of order
\(1/\log^2 x\) and the total rounding error is
\(O(\sum_{h\le x^{1/8}}2^{\omega(h)})=O(x^{1/8}\log x)\),
absorbed for \(\epsilon<1/16\).

The sum of \(1/d\) over these possible divisors is
\(O_\rho(\epsilon+1/\log x)\). There are boundedly many prime factors
with multiplicity. Fix all but the last, whose allowed interval lies
above \(x^\rho\) and has endpoint ratio at most \(x^{2\epsilon}\).
Mertens' reciprocal-prime estimate gives the bound for this last
sum, and the unrestricted reciprocal sums from \(x^\rho\) to \(2x\)
are bounded. Thus choosing \(\epsilon>0\) small enough leaves
\(\gg x/(\log x)^2\) primes.

### Two size estimates

All prime factors of \(m\) are now at least \(x^\rho\). For
\(m>x^{1/4+\epsilon}\) count possible traces \(a\) and primes using
\[
 |a|\le 2\sqrt{2x},\quad m\mid p-1,\quad
 a\equiv2\bmod m,\quad p\equiv a-1\bmod m^2 .
\]
The trace includes the twist sign. Since \(m\ll\sqrt x\), the
count summed over these integers \(m\) is
\(\ll\sum x^{3/2}/m^3\ll x^{1-2\epsilon}\). Together with the
discarded interval this gives \(m<x^{1/4-\epsilon}\).

If \(m>1\), the integer \(h=me_0\) divides \(p+1-a\) and is
supported on the primes of \(m\). For each \(m\) there are only
\(O_\rho(1)\) possibilities for \(h\ll x\), since all prime factors
are at least \(x^\rho\). For \(h>x^{1/2+\rho/2}\) use the same
trace congruence and \(p\equiv a-1\bmod h\). The count is
\[
       \ll_\rho \sum_{m\ll\sqrt x}\frac{\sqrt x}{m}
                           \frac{x}{x^{1/2+\rho/2}}
           \ll_\rho x^{1-\rho/2}\log x.
\]
Thus \(e_0\le x^{1/2-\rho/2}\) on the remaining primes by
\(m\ge x^\rho\), and \(m=1\) gives \(e_0=1\). These negligible
losses work for all four groups. Taking
\(\eta=\min(\epsilon/2,\rho/4)\) and \(\delta=\rho/2\) proves
(4) and the proposition. This completes the infinite-set proof.

## Density limitation

Even requiring that **each fixed sufficiently large prime**
\(\ell\) divide \(\#E(\mathbb F_p)\) for only finitely many
selected \(p\) forces upper relative prime density zero. Indeed
take \(\ell>7,\ \ell\ne431\) with \((-7/\ell)=-1\).
Their reciprocal sum diverges by the prime number theorem in
progressions. Each residual image is full by the same Frobenius
at two and transvection argument. For any finite collection they
are independent by the same normal-subgroup argument using inertia
at each good \(\ell\). The fraction with eigenvalue one is at least
\((\ell-2)/(\ell-1)^2\) by the distinct-eigenvalue classes
\(\operatorname{diag}(1,a)\) with \(a\ne0,1\). Chebotarev bounds
the upper density by the product of the complementary fractions,
which tends to zero. This applies also to separation outside any
fixed finite set of shared divisors.

In particular the many choices at each stage do not give a
positive-density simultaneous set. Such a proof must allow recurring
divisors on the same elliptic factor or use different operations.
For density one, three-cycle primes alone also miss two thirds of
the primes by the common \(S_3\) action. The
[boundary theorem](HECKE_KUMMER_BOUNDARY.md) gives positive-density
sets allowing recurring divisors without Dedekind ERH. Density one, the
remaining zero diagonal and full Brauer–Manin density are open.

## Exact inputs

Run the [checker](hecke-slice-profiles/replay/kummer_infinite_431.gp)
from the root with PARI/GP 2.15.4.

    gp -q -f -s 256M < research/arithmetic/hecke-slice-profiles/replay/kummer_infinite_431.gp

Require no GP error and all output rows, since GP may continue after
an error. The rational function identities use \(\mathbb Q(s)\)
and the cubic root field. For the residual chord joining the other
two roots the slope is \(634(\alpha_1+19321/2536)\) by the matching,
and their abscissae sum to \(-\alpha_1\). The checker verifies the
line identity modulo their quadratic, descent, the three degree and
branch tables and the traces and nonsquare witnesses in the sieve.
For example at 2 both integral models have four points and hence
trace \(-1\). The three output tuples of degree, matched count,
other count and genus are \((6,2,2,10),(30,10,10,58),(18,2,8,32)\).

At \(9491\) the first marking step alone suffices. Here are the
translated outputs with \(d=F(X_3)\) modulo \(9491\).

| \(s\) | \(X_3,V_3\) | \(d\) | derivatives | orders |
|---:|:---|---:|:---|:---|
| 1 | 7714, 8118 | 3172 | 7357, 4259 | 9527, 9511 |
| 4 | 3530, 1637 | 119 | 4650, 1715 | 9457, 9473 |

The checker tests smoothness by eliminating both critical coordinates,
the two different unit classes, (3), the group counts and full orders
by multiplication at each prime divisor. It uses short models with
coordinates \((dX_3,d^2),(dV_3,td^2)\). The internal run passed.
Separately changing the matched count, a group order, a template
prime and an output abscissa caused errors. The calculation supplies
finite inputs only. Independent replay, external review and formal
verification remain outstanding.
