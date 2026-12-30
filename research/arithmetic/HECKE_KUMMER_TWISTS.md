# Two generators on both factors of the 431 Kummer surface

Let \(X=\operatorname{Kum}(E\times A)\) for the
[nonisogenous pair of conductors 431 and 228442499](HECKE_KUMMER_BRAUER_DEPTH.md#the-conductors-431-and-228442499).
The two cubic factors of the sextic of the
[gluing curve](HECKE_KUMMER_GLUING.md#two-explicit-curves) give a
degree-three function. Ordering the points of a fibre gives three
points on the same twist, with sum zero on **each** elliptic curve.

**Theorem (Simultaneous rank and a split local factor).**
There are infinitely many rational squareclasses giving rank at least
two on both \(E\) and \(A\). At \(p=12373\), on each unit squareclass
one can in addition take infinitely many such twists with dense rational
points on both local elliptic groups. In particular
\[
                       \overline{X(\mathbb Q)}=X(\mathbb Q_{12373}).
\]
Here the closure is at this one place. Both reductions on both unit
classes are noncyclic. The rank of the auxiliary elliptic curve uses
the [low-corank Selmer converse, Theorem 1.1](sources/openai-selmer-converse-every-prime-2026-10-07.pdf#page=3)
at two, with the same external input as the
[exceptional-place theorem](HECKE_KUMMER_FOUR.md).

The parameter curve is elliptic. The double cover carrying the four
maps has genus seven and is **not hyperelliptic**. We give an obstruction
to replacing the base by a rational line with one projection of degree
two. The [cubic classification](HECKE_KUMMER_CUBIC.md) excludes degree
three as well. We also give a sufficient condition for other individual primes
and show precisely what a rational parametrization with primitive
maps would imply. These results leave the all-large-prime prediction
and simultaneous density in the full Brauer–Manin set open. No assertion
about membership of 12373 in the set of the
[density-one theorem](HECKE_KUMMER_DENSITY.md) is needed.

[Konstantinou–Navone–Spencer, Theorem 1.7 and §§5–7](https://arxiv.org/pdf/2612.02165)
use a connected kernel onto the square of a single non-CM curve,
with a rational twist parameter. [Alaa–Sadek, Theorem 3.2 and §5](https://arxiv.org/pdf/1610.07967)
use a multiquadratic base and, for their explicit pairs, permutations
of rational Legendre roots. Here both cubic root sets have full
\(S_3\) action. The genus-two families in
[Chan et al., Theorems 1.4–1.5](https://arxiv.org/pdf/2612.01623)
have rational branch points and seek rank two in one Jacobian.
Here we need two copies of that Jacobian in a quotient.

## The ordered fibre

Write
\[
\begin{gathered}
 F(x)=x^3-139x-634,\quad
 H(u)=u^3+\tfrac54u^2-\tfrac{14279023}2u-\tfrac{1122817707359}4,\\
 c=-19321/2536,\quad b=634F(c),\quad
 x(s)=c+s^2/634,\quad u(s)=b/(x(s)-c)+75313433/10144,\\
 f(s)=8s^3-556s^2-38642s-530029,\quad g(s)=-f(-s),\\
 D:\quad Y^2=F(x(s))=\frac{f(s)g(s)}{64\cdot634^3}.
\end{gathered}
\]
On a twist \(\delta Y^2=F(x(s))\) use the maps
\[
 (x(s),Y),\qquad (u(s),bsY/(x(s)-c)^2)
\]
to \(\delta y^2=F(x)\) and \(\delta w^2=H(u)\). Let \(L\) be the
smooth projective model of
\[
 \frac{f(s)g(t)-g(s)f(t)}{4(s-t)}
 =2224s^2t^2+2120116(s^2+t^2)+12862592st-10240690309=0.       \tag{1}
\]
Set \(s_1=s,s_2=t\), and take \(s_3\) to be the remaining root of
\(f(z)-f(s)g(z)/g(s)=0\). For the generic point of \(L\) put
\[
 \delta=F(x(s)),\qquad (s_i,Y_i)=(s_i,g(s_i)/g(s)).
                                                               \tag{2}
\]
These are three points on \(D^\delta\).
On \(D\) the function \(Y/g(s)\) has degree three, with three
simple poles over the zeros of \(g\). On the twist its value is
the same at the three points in (2). The pushforward of this
pencil to either elliptic curve has constant sum since a projective
line has only constant maps to an elliptic curve. Negation preserves
the pencil, so that sum is two-torsion. More explicitly the pole
fibre maps to the three different nonzero points of order two on
each factor, so its sum is zero.

Put \(d=73674031,\ h=1863811613543,\ B=(h^2+d^3)/4\).
The discriminant in \(t\) in (1) is 16 times the right side of the
squarefree quartic model
\[
       W^2=d^2+8hs^2-16ds^4,\qquad
       4W=2(2224s^2+2120116)t+12862592s .
\]
Thus \(L\) is elliptic with origin \((s,W)=(0,d)\). Its model is
\[
 M:\quad V^2=U(U^2-hU+B),\quad
 U=\frac{2d(W+d)/s^2+8h}{16},\quad V=\frac{dU}{2s}.             \tag{3}
\]
The inverse uses \(s=dU/(2V)\) and \(W=(16U-8h)s^2/(2d)-d\).

## The exact kernel

**Proposition (A primitive pair above the elliptic base).**
Let \(Z\) be the normalization over \(L\) obtained by adjoining
\(Y^2=F(x(s))\). It has genus seven. With \(p_i:Z\to D\) given by
\((s_i,Yg(s_i)/g(s))\) and \(\pi:Z\to L\), the map
\[
          JZ\longrightarrow JD\times JD\times L,\qquad
          (p_{1*},p_{2*},\pi_*)
                                                               \tag{4}
\]
is onto with geometrically connected kernel. After projecting the
two copies of \(JD\) to the four elliptic factors, the dual kernel
of the resulting surjection to \(E^2\times A^2\) is exactly two
copies of the matched two-torsion graph. These statements persist
on the common twists and at all sufficiently large good primes.

*Proof.* The map \(f/g\) on the line has four distinct simple branch
values, by the quartic discriminant of \(f-yg\). It is unramified at
the two fibres over zero and infinity. Equation (1) orders the other
two roots once one is given. It gives the \(S_3\) closure since it
is an irreducible quadratic over the first line. Thus \(\pi\) is
branched at the twelve orderings over zero and infinity. This gives
genus seven. A hyperelliptic map would give, together with \(\pi\),
a birational image in \(\mathbb P^1\times L\) of bidegree \((2,2)\),
since the two index-two subfields are distinct. Such a divisor has
arithmetic genus three by adjunction (the Picard group splits by
the projective bundle formula). This excludes hyperellipticity.

The group \(S_3\) permutes the \(s_i\) fixing \(Y/g(s)\). Its quotient
is the line of that function, and \(p_i\) is the degree-two quotient
by the stabilizer of \(i\). For the pullback sum dual to (4) the
push-pull matrix is
\[
                 \begin{pmatrix}2&-1&0\\-1&2&0\\0&0&2\end{pmatrix}.
\]
Indeed the three maps have constant sum in the Picard group.
Dualizing gives zero sum of pullbacks. Pushing this sum
down by the first cover gives zero with first term twice the
identity and equal remaining terms by the stabilizer. The deck involution of
\(\pi\) acts by negation on each \(JD\). Only a kernel on \(L[2]\)
or a relation \(p_1^*a=p_2^*a\) with \(3a=0\) can remain. Pullback
by the ramified double covers is injective, since a killed nonzero
two-torsion class would factor the cover through an étale double
cover. In the latter relation the common class is fixed by both
stabilizers. It descends to the quotient line as a line bundle.
Indeed the action on the line bundle can be linearized here as
follows. Lift a three-cycle and a transposition to bundle maps,
rescaling to make their orders three and two. Conjugation of the
first by the second equals its inverse times a cube root of unity.
Rescale the first by a cube root to remove this discrepancy.
The only nontrivial inertia groups are transpositions, since the
quadratic base change ramifies away from the original four branch
values. The cube of this linearized bundle is trivial as an ordinary
bundle, with action a character. Twist the linearization by its
inverse character (of order at most two). Now the cube has trivial
action and every inertia group acts trivially on the fibres.
Locally averaging a nonzero fibre generator gives an invariant frame
at a stabilizer, so the invariant direct image pulls back to the
bundle. Degree zero on the line gives triviality. This proves
injectivity and hence (4) by duality.

The [degree-two gluing](HECKE_KUMMER_GLUING.md#two-explicit-curves)
has dual kernel the graph of the root matching. For instance the
pullbacks of matched two-torsion points are both represented by the
two opposite Weierstrass points above the root minus a hyperelliptic
fibre. Composing with an injection introduces no other kernel.
In particular **any** two maps through \(D\) giving a surjection
onto the four factors necessarily give a disconnected kernel there.
The same calculations apply geometrically after twisting and after
good reduction away from finitely many primes, keeping the covers,
branch data and prime-to-characteristic torsion. \(\square\)

## Why a quadratic first parametrization cannot work

**Proposition (Exclusion in degree two).**
Suppose a hyperelliptic curve over \(\mathbb Q\) has two maps
\(a,b_1\) to \(D\) commuting with the hyperelliptic involutions.
If \(a\) has degree two, the four induced elliptic maps cannot
give a surjection to \(E^2\times A^2\), whatever the second degree.
This applies to two points on a common twist over \(\mathbb Q(z)\)
when the first parameter has degree two.

*Proof.* Write \(s(z),t(z)\) for the descended functions of degrees
two and \(k\). Neither critical value of \(s\) can be among the
six branch points, since they are two Galois orbits of size three.
The upstairs double cover of the \(z\)-line is determined by the
pullback squareclass, hence has twelve branch points and genus five.
Riemann–Hurwitz gives \(k\le4\). Write \(\sigma\) for the deck
involution over \(s\), lifted by keeping the ordinate on \(D\) fixed.

Let \(\alpha=b_{1*}a^*\) on \(JD\). It acts by integers \(m,n\)
on the two elliptic subvarieties, which are nonisogenous and have
only scalar rational endomorphisms. They intersect in the common
two-torsion, so \(m\equiv n\bmod 2\). Under the asserted independence
\(m^2,n^2<2k\). Indeed for the two maps to one elliptic curve the
degree pairing (pushforward times pullback) has diagonal \(4,2k\)
and mixed entry \(2m\) or \(2n\). It is positive definite since a
nonzero integral combination has positive degree, and its matrix is
rational.

Over a point \(P\) of \(D\), the two images under \(b_1\) form a
divisor \(S(P)\) of degree two. Its class varies by \(\alpha\) on
differences. At each Weierstrass point \(W_i^\pm\) both images are
Weierstrass points. Here the labels are the two opposite parameters
over root \(i\). If \(m,n\) are even, then
\(S(W_i^+)\sim S(W_i^-)\) because the difference of the two source
points belongs to the common subgroup \(V_2\) of order four. More
generally \(\alpha(JD[2])\subset V_2\). Indeed a lift to \(E\times A\)
of a two-torsion point doubles into the gluing graph, and applying
even scalars gives a point in the image of \(E[2]\times A[2]\).
The classes \(S(W_i^\pm)-K\), with \(K\) canonical, are therefore
constant modulo \(V_2\) and this constant is rational. The quotient
\(JD[2]/V_2\) is isomorphic to \(E[2]\) by projection of \(JD\) to
\(E\) (use the same doubled lift), with no rational invariants.
The six classes are thus in \(V_2\), and are either all zero or
all nonzero by the pair equality and transitivity on the three roots.

In the nonzero case the image divisors are opposite pairs, since
these represent the three nonzero classes and a noncanonical
degree-two class has a unique effective representative by
Riemann–Roch. Then \(t(\sigma z)=-t(z)\) at twelve points, more
than \(2k\), hence identically. The second ordinate on \(D\) is
preserved or negated by \(\sigma\), so exactly one of its two
elliptic maps is invariant. It descends to \(D\), contradicting
independence on that factor. In the zero case each image divisor
is repeated, so similarly \(t(\sigma z)=t(z)\) identically.
Write \(t=q(s)\). If \(\deg q=2\), the pullback of the six branch
values has twelve distinct points by the same critical-value
argument. Thus \(F(x(q(s)))/F(x(s))\) has at least six odd places.
It cannot become square under a quadratic base change ramified at
just two places. If \(\deg q=1\), it permutes the branch set,
so this quotient is already a square geometrically and both maps
descend over the algebraic closure.

If \(m,n\) are odd they are both signs. The two involutions
\(Y\mapsto-Y,\ s\mapsto-s\) realize all sign choices on the
factors. Postcompose to arrange \(\alpha=-1\). Then \(S(P)+P\)
has a constant rational class \(B_3\) of degree three. At a
Weierstrass point we see \(2B_3=3K\). There is only one rational
class with this property. Indeed \(JD[2](\mathbb Q)=0\), since
each nonzero class corresponds uniquely to an unordered pair of
distinct Weierstrass points, and no such pair is stable. Thus
\(B_3\) is the pole class of \(Y/g(s)\). Its pencil is complete
by Riemann–Roch and base point free. Generically \(S(P)\) must
be the two residual points in the fibre, giving a nonconstant
map of the \(z\)-line to (1). This is impossible by Riemann–Hurwitz.
\(\square\)

Degree one already forces the source to have genus two. For a
[cubic first parameter](HECKE_KUMMER_CUBIC.md), the only solutions are
\(t=\pm s\), whatever the second degree. Thus both maps through \(D\)
must have degree at least four for independence, and
[equal quartic degrees](HECKE_KUMMER_QUARTIC.md) again force \(t=\pm s\).

## The rational points of the parameter curve

**Lemma (Rank and a descent class on the base).**
With the stated converse input, \(M(\mathbb Q)\) has rank one and
contains a point with \(U\) of squareclass 5.

*Proof.* The integral model and its discriminant are
\[
 [1,0,0,-11844354815242671721341,1907178278875117968179858704138225],
 \qquad -2^{12}5^2 d^3 317^{12}186397^2 .
\]
The invariant \(c_4\) is coprime to this discriminant. At the bad
primes in increasing order \(2,5,61,139,317,8689,186397\) the
multiplicative traces are \(1,-1,1,1,1,1,1\), so the global sign
is negative.

For the isogeny with kernel generated by \((0,0)\), the two equations
\(V^2=U(U^2+aU+b_0)\) have
\[
 (a,b_0)=(-h,B),\ (2h,-d^3),\quad
 d=61\cdot139\cdot8689,\quad B=2^{10}5\cdot317^6\cdot186397 .
\]
Recall the elementary descent. The isogeny has first coordinate
\(V^2/U^2\) on the other model with coefficients
\((-2a,a^2-4b_0)\). The return includes the scale by four on
abscissae. Thus the connecting map on either target is the
squareclass of \(U\), with values \(1,b_0\) at infinity and
\((0,0)\), respectively. Indeed solving for a preimage requires
a square root of the abscissa and the remaining quadratic splits
using the ordinate divided by this root. For a squarefree integer
representative \(e\) local solubility requires
\[
        r^2=e i^4+a i^2 j^2+(b_0/e) j^4 .                       \tag{5}
\]
Only primes dividing \(b_0\) can occur, since otherwise the
valuation of a point's abscissa is even when nonzero. Use primitive
local pairs \(i,j\).

On the first target \(e\) must be square at \(61,139,8689\).
If nonsquare, use
\(4e r^2=(2e i^2+a j^2)^2-(a^2-4b_0)j^4\).
The discriminant has odd valuation three. For unit \(j\) the right
side has odd valuation or square leading unit, and for nonunit \(j\)
it is a unit square. This leaves \(1,5,186397,931985\).
On the second target a nonsquare at 317 is impossible since reduction
would force \(ei^2=-h j^2\) with \(-h\) a unit square there.
Checking (5) modulo 128 with either \(i\) or \(j\) normalized to one
leaves just \(1,-d\) after the 317 condition.

Consequently the two isogeny Selmer groups have sizes at most four
and two. The exact sequence for the composite \([2]\) subtracts
a factor of two from their product. Indeed the dual kernel on the
second curve has order two over \(\mathbb Q\) and the image of
\(M[2](\mathbb Q)\) there is trivial. The sequence comes from the
exact sequence of kernels, with local Kummer images mapping to the
next local Kummer images. Thus \(\#\mathrm{Sel}_2(M)\le4\).
The kernel of the map from this group onto
\(\mathrm{Sel}_{2^\infty}(M)[2]\) has size two, from rational
two-primary torsion by the Kummer sequences. The corank is at most
one. The imported converse applies for either possible corank and
the functional equation rules out analytic rank zero. Hence the rank
is one. Now \(\#M(\mathbb Q)/2M(\mathbb Q)=4\). The same exact
sequence on rational cokernels forces both upper lists to be
attained. This gives the class 5 without needing coordinates of a
Mordell–Weil generator. \(\square\)

To specialize (2), measure the heights on the two **fixed** curves
after untwisting over the quadratic field. For each of the three
points on either factor the canonical height is
\(\tfrac12 h_{\rm abs}(x(s_i))+O(1)\), since \(u\) is fractional
linear in \(x\). Each function \(x(s_i)\) has degree four on \(M\).
Their heights are asymptotic to twice the height of \(U\) as the
latter tends to infinity. For example, for arbitrarily large fixed
\(n\), the divisors
\((2n+1)(U)_\infty-n(x(s_i))_\infty\) and
\(n(x(s_i))_\infty-(2n-1)(U)_\infty\) have degree two on an
elliptic curve, hence are base point free. Their heights are bounded
below by functoriality and additivity of Weil heights. Divide by
\(n h_{\rm abs}(U)\) and then let \(n\) grow. The canonical height
estimate itself follows by iterating the degree-four duplication
map. Since the three points sum to zero, the height matrix for the
first two divided by \(h_{\rm abs}(U)\) tends on each side to the
matrix with diagonal 1 and off-diagonal \(-1/2\). This proves
simultaneous independence outside a finite set by Northcott.
Each fixed squareclass occurs only finitely often by
[Faltings, Satz 7](sources/faltings-1983-endlichkeitssaetze.pdf)
on its smooth genus-seven twist of \(Z\).

## From unit twists to the full local factor

Use the following elementary observation for the two unit squareclasses
at an odd good prime \(p>3\). Suppose neither group order is divisible
by \(p\). If at some parameter a pair generates each reduction and on
each side one point times its reduction order has nonzero first formal
digit, then the two global subgroups are dense in the two local
groups. Indeed the formal logarithm identifies the kernel of reduction
with \(p\mathbb Z_p\). A primitive element generates it topologically.
Take integral combinations of the two points on each side
independently over the same rational twist. Both tests are open in the parameter on the
unit chart, after locally choosing the square root to identify twists.
Thus one can use parameters in the closure of \(L(\mathbb Q)\)
provided by (3). Every such neighborhood contains infinitely many
rational parameters, since a nontorsion rational point has nonzero
multiples approaching zero. The height and finiteness arguments
above then give infinitely many squareclasses.

We explain the ramified step explicitly. In the ratio pencil
\[
         H(u)=\lambda^2 F(x),\qquad \lambda=w/y,
\]
let \(D_i=(\alpha_i,\beta_i)\) be the matched roots, let \(J_0\)
denote a line section and translate by \(\sum D_i-J_0\), denoting
this operation by \(T\). This is a rational operation with rational
inverse on the smooth family. The
[translation calculation](HECKE_KUMMER_INFINITE.md#three-curves-over-the-exceptional-line)
gives the image of the direction through the two origins and its
incidences with every finite pair of roots.

Suppose all ordinary affine disks with both ordinates units are
available on both unit twists. For sufficiently large \(p\), over
each rational finite pair of roots and over the two origins there
is a non-axis direction whose entire disk is available. Indeed
\(T\) takes the origin line generically into the ordinary chart.
The inverse image of each finite-pair line by \(T\) meets the
origin line geometrically and is distinct from it by the positive
cell counts of the translation. It therefore is no exceptional
line, since these are disjoint, and is no branch curve since \(T\)
commutes with sign. Here we use the extension to the smooth K3 as in
[the two presentations](HECKE_KUMMER_ESCAPE.md#the-second-presentation-of-the-surface).
Only boundedly many points of each line are excluded, by spreading
out the fixed maps and intersections. Translation in either direction
on a smooth fibre neighborhood bijects the residue disks. Rational
maps are applied to rational approximants on their domains and then
one takes limits.

For clarity, over \(\mathbb Q_p(\sqrt{\delta})\) with
\(v_p(\delta)=1\) the anti-invariant lifts reduce to rational
two-torsion by inertia. Relative to these centres the odd formal
parameters take values in \(\sqrt\delta\,\mathbb Z_p\).
For a non-axis direction with equal minimal valuations \(1/2\)
the ratio of parameters mod \(p\) can be prescribed by units, for
either ramified class. The resolved local coordinates are the square
of one parameter and their ratio. Thus a single whole direction disk
contains a pair with both logarithms primitive for each class. The
formal logarithm is an isometry at valuation \(1/2>1/(p-1)\).
Independent odd integer multipliers preserve both centres and are
dense in \(\mathbb Z_p\), giving all lifts. If a mixed centre is
needed, start with a finite pair and use even multipliers on the
coordinate that must reduce to the origin. A rational finite root
on either side guarantees one on the other. The four twist charts
are dense together by smoothness, which completes the ramified step.

## A split prime with two noncyclic groups on each row

At \(p=12373\) put \(K_p=M(\mathbb F_p)\). It has invariant
factors \(4,3072\). The image of \(M(\mathbb Q)\) contains
\(4K_p\). Indeed the descent class 5 gives a nonsquare character
on reduction, and the character is trivial on all sixteen points
of \(K_p[4]\), as checked by enumerating the abscissae. At the
two special abscissae the values are \(1\) and \(B\), both square
here. The character commutes with reduction by the same isogeny
over the good integral model (or use even valuations near zero and
infinity). Therefore a rational point has odd long coordinate.
Its fourth multiple generates the two-part of \(4K_p\) after
projection there. The three-part is supplied by the double of the
rational point of order six
\((1498467850640,794231416406868560)\). Coprime components separate
by integer multiplication.

For any reduction in this subgroup its unique prime-to-\(p\) torsion
lift is in the closure of \(M(\mathbb Q)\). Take multiples of a
rational lift congruent to one on the reduction group and tending
to zero \(p\)-adically. Uniqueness follows from the formal group.
In particular use multiples 4 and 52 of the torsion lift of
\((5306,5858)\) of order 3072. Modulo \(p^2\) the latter lift is
\((105014957,77782536)\), checked by multiplication. Inverting (3)
gives the following data. The middle column is modulo \(p^2\).
The group columns list the larger invariant factor \(n\), the two
orders, and the first formal test, respectively. The smaller
invariant factor is two throughout.

| multiplier | \((s,t,\delta)\) | \(E\) | \(A\) |
|---:|---|---|---|
| 4 | \(84724107,51781107,29951532\) | \(6142,(6142,6142),1959\) | \(6250,(6250,6250),1641\) |
| 52 | \(71019355,136967286,51753116\) | \(6232,(6232,82),10668\) | \(6124,(6124,3062),10039\) |

The respective classes are nonsquare and square. In monic twist
coordinates \((x',y')=(\delta x,\delta^2 y)\) and likewise for \(A\),
the two columns of binary characters are obtained by subtracting
the first two roots in increasing residue order from \(x'\).
They detect the quotient by doubling, since adjoining their square
roots gives the two independent unramified double covers attached
to these roots minus the origin, split above the origin. With points
as rows, writing nonsquare as 1, the matrices in table order are
\[
  I_2,\ I_2,\ \begin{pmatrix}1&1\\1&0\end{pmatrix},\
                \begin{pmatrix}0&1\\1&0\end{pmatrix}.
\]
Thus both two-parts are generated. The first point alone supplies
the cyclic odd part. The last number in each entry is
\((x'([n-1]P)-x'(P))/p\bmod p\) for the first point. This tests
\([n]P\) since \(x'\) is a local coordinate at \(-P\) on reduction.
All are nonzero. There is also a direct rank check for these two
open sets of parameters. The independent reductions modulo doubling
force rank at least two on each rational twist, since neither factor
has rational two-torsion on any twist.

For the ramified step we check the disk exits directly, avoiding
any unspecified large-prime threshold. The cubic at \(\lambda=1\)
is smooth by the disjoint critical values and smoothness at infinity.
In order of first roots the matches are
\((633,10099),(2135,228),(9605,5138)\).
For a matched input \(D_i\), use \(T^{-1}\), which gives the third
point on the line through the other two matches. For an unmatched
input \(R=(\alpha_i,\beta_j)\), use \(T\). Take the residuals on
\(RD_k\) and \(D_iD_j\), \(k\ne i,j\), then the residual on the line
through these two. The resulting class is \(R+\sum D_i-J_0\).
The first output abscissae are
\[
 \begin{pmatrix}4291&6911&9842\\11043&6104&630\\11995&11824&2541\end{pmatrix}.
\]
For \(R=[1:1:0]\) use \(T\) with \(k=1\) and the other two matches.
This gives \((2970,6568)\). All ten outputs are ordinary. These are
disk calculations on the smooth cubic family. At finite roots the
local coordinates on the resolution are \(x-\alpha_i,\lambda\),
since \(H'(\beta_j)\ne0\) and \(z=\lambda F(x)\) for \(z=\delta yw\).
At the origins the odd parameters \(h_1=-x/y,h_2=-u/w\) on the
untwisted lifts give \(1/x=h_1^2+\cdots\) and
\(\lambda=(h_2/h_1)^{-3}+\cdots\) along the exceptional line.
At ratio one the change to \(1/x,\lambda\) has unit Jacobian.
Translation and its inverse are defined over this good disk by
the degree-one divisor law on a smooth proper genus-one curve.
This proves the local claim and completes the theorem.

## A criterion for other primes

**Theorem (A sufficient parameter image).**
For all sufficiently large good \(p\), put
\(H_p=\operatorname{red}_p M(\mathbb Q)\), \(I_p=[K_p:H_p]\).
If
\[
             I_p\le\sqrt{\log p},\qquad
             \overline{M(\mathbb Q)}\supseteq M_1(\mathbb Q_p)
                                                               \tag{6}
\]
where the subscript denotes the kernel of reduction, then \(X(\mathbb Q)\)
is dense in \(X(\mathbb Q_p)\). Without either hypothesis there
is still simultaneous generation on both non-anomalous unit rows
over the finite field using the full parameter curve. Here a row
is called non-anomalous if neither group has order \(p\).

There is also a rational-base version. Suppose a fixed hyperelliptic
curve over \(\mathbb Q\) with quotient \(\mathbb P^1\) admits two
maps to \(D\) commuting with the involutions and inducing a surjection
onto \(JD^2\) with geometrically connected kernel. Then the same local
density conclusion holds for **every** sufficiently large prime,
with no (6). The same is true with four odd maps giving a surjection
with geometrically connected kernel directly onto \(E^2\times A^2\).

### The simultaneous count

In the elliptic-base case use the twist
\(Z^\delta:\delta Y^2=F(x(s))\) over \(L\) with \(\delta\) a unit
representative. Use the maps of (4), twisted on the two genus-two
factors. In the rational-base versions drop the \(L\) factor and
take index one. All required injectivity on duals persists for
large primes. For a fixed injection of abelian varieties the
quotient is an abelian variety, and the exact sequence spreads out
after inverting finitely many primes.

On each of the two pairs from \(D\), the classes modulo doubling
match exactly. To see the absence of an affine offset, use each
Frobenius-stable pair of distinct finite roots \(i,j\). On the
first side the character is the squareclass of
\((x-\alpha_i)(x-\alpha_j)\). On the second side substitution of
\(u\) gives the same class since
\[
 \frac{(u-\beta_i)(u-\beta_j)}{(x-\alpha_i)(x-\alpha_j)}
 =\frac{b^2}{(x-c)^2(\alpha_i-c)(\alpha_j-c)},\qquad
 634(\alpha_i-c)=(\alpha_i^2-139/2)^2.
\]
The product of the two displayed root square roots is rational
over the residue field even for an exchanged pair. Twisting adds
only a square to the ratio. These tests span the characters of the
doubling quotient by the same double-cover argument as at 12373,
with dimensions zero, one or two according to the splitting.
Thus impose the binary generation test on \(E\) alone in the glued
case. In the direct connected case impose both tests.

For each remaining prime \(\ell\) dividing a group order let
\(V=G/\ell G\) for that factor. Use the two images in \(V\).
Any conjunction of subgroup tests on these pairs, including the
binary tests just specified in their subgroup expansions, and the
test of membership in \(H_p\), has count
\[
             (p+1)/(I_p j)+O(\sqrt p),                           \tag{7}
\]
where \(j\) is the joint index of the output tests. Indeed the
relevant characters pull back injectively. At odd primes this is
(4) and the two-power gluing, and at two we retain only \(E^2\)
and the base in the glued case. The direct version has no relation.
Explicitly, quotient the Lang isogeny Frobenius minus identity by
the subgroup tested and pull back to the source curve. Its geometric
monodromy is full since a missing prime-order character would give
a nonzero dual class with zero pullback. The order of the quotient
is prime to \(p\) by (6) and the non-anomalous condition. Rational
fibres over accepted points have \(I_p j\) points and all others
have none. Riemann–Hurwitz and Hasse–Weil give (7), as in the
[connected-kernel count](HECKE_KUMMER_INFINITE.md#counting-in-cyclic-subgroups).
For the unrestricted finite-field statement use \(H_p=K_p\).
Remove a bounded set at poles, branch points and ramification
of the maps in use.

Here are the sieve losses for **two** groups. For dimension one the
indicator of spanning is one minus the indicator of the zero pair.
For dimension two it is one minus the sum of the indicators of
belonging to \(W^2\) over the \(\ell+1\) lines \(W\), plus \(\ell\)
times the zero-pair indicator. The local main factors are
\(1-\ell^{-2}\) and \((1-\ell^{-2})(1-\ell^{-1})\), respectively.
Include all dimension-one tests, and dimension-two tests up to
\(y=(\log p)/32\). Multiplying out (7) gives main term
\[
             \gg p/(I_p(\log\log p)^2)
\]
by Mertens' product estimate. The error is at most
\(\sqrt p\,p^{o(1)}\prod_{\ell\le y}(2\ell+2)^2\ll p^{2/3}\),
using \(\sum_{\ell\le y}\log\ell\sim y\) and the divisor bound.
At a remaining dimension-two prime the loss on one side is
\(O(p/(I_p\ell)+\ell\sqrt p)\) by the line union bound.
For \(y<\ell\le p^{1/8}\) intersect the bad-line tests with
**all the retained tests** before subtracting. Each loss is at most
\(O(1/\ell)\) times the retained main term plus \(O(\ell p^{2/3})\).
The sum of these reciprocals is \(O(\log p/(y\log y))=o(1)\)
by counting prime divisors, and the sum of errors is negligible.

For the bounded number above \(p^{1/8}\) use the unrestricted loss.
Both curves are non-CM by their multiplicative reduction. By
[Schoof, edited version, Corollary 2.4 and proof of Theorem 1.1](https://citeseerx.ist.psu.edu/document?doi=a54363160c44bcc64b84dd7ef3e817cf66354797&repid=rep1&type=pdf#page=5)
the smaller invariant factor is
\(O(\sqrt p(\log\log p)^2/\log p)\) on either row. Indeed the
endomorphism ring over the finite field is unchanged by quadratic
twist, since the two Frobenii differ by a sign. For smaller factor
\(m\), Frobenius minus one is divisible by \(m\) in that order.
The nonscalar quotient has norm at least one quarter of the
absolute discriminant, which is
\(\gg(\log p)^2/(\log\log p)^4\) by the corollary.
Use Hasse for the norm before division. This is the use of
[Schoof in Konstantinou–Navone–Spencer, Lemma 6.9](https://arxiv.org/pdf/2612.02165).
Each remaining prime divides such an \(m\). Thus the total final
error is \(O(p(\log\log p)^2/\log p)\), still negligible under (6).
A simultaneous generating pair on each side remains.

At a retained parameter the base projection is étale. Fix the
local unit twist and lift the source point by varying the base
digit. For one of the two maps on each side, multiply by the
order of its reduction, prime to \(p\). This is étale, so its
first formal digit is affine of nonzero slope in the base digit.
At most two choices are excluded. Hypothesis (6) makes all these
base digits available. On a rational base use weak approximation
on the line. In either case a nearby rational parameter supplies
a rational point on a common twist by evaluating the double-cover
equation there, and oddness gives the four rational images.
The unit argument now gives the entire non-anomalous row.

### An order equal to the characteristic

For completeness the remaining row can be reached by operations
on this particular surface. If one order equals \(p\), there is no
rational finite root on either side modulo \(p\). The traces are
congruent modulo four by the [four-torsion isomorphism](HECKE_KUMMER_GLUING.md#the-sign-for-431-and-228442499),
so a trace 1 on this row precludes trace \(-1\) on the other
factor of the same row. The opposite row is non-anomalous and
already available by Hasse and the preceding count.

Call the order-\(p\) side the first side for this paragraph.
Fix any nonorigin second reduction on the anomalous row and vary
the first. There is a nonorigin first reduction taken by \(T^{-1}\)
with this second reduction to an ordinary pair on the opposite
row. Indeed the [fixed-line calculation](HECKE_KUMMER_UNIFORM.md#varying-just-one-coordinate)
applies because the cubics are irreducible. If \(z,z'\) are
the variable input and translated first abscissae, the first
cubic evaluated at \(z,z'\) gives two geometrically independent
squareclasses. Both translated coordinates are nonconstant, and
the ratio is a constant times the other cubic at the translated
second coordinate, also nonsquare by the absence of rational
parametrizations of elliptic curves. Hasse–Weil on the two prescribed
square roots gives \(p+O(\sqrt p)\) points before bounded exclusions.
Applying \(T\) back supplies a whole disk. Integer scalars prime to
\(p\) on the first side biject it onto every nonzero first disk
with that second reduction, since the first reduction group has
order \(p\). This argument does not require the group of local
points to be procyclic.

For one origin on reduction, if the side at the origin has order
prime to \(p\), multiply that side by its order from a nonzero disk.
If it has order \(p\) and the surviving side has order prime to
\(p\), apply the [graph involution](HECKE_KUMMER_DENSITY.md#the-regions-on-a-split-or-nonsplit-reduction).
It exchanges the origin branches, so in the other presentation
either the row is already covered or the origin is on the side
of order prime to \(p\). This uses the branch isomorphism on the
resolution, including the disk over the pair of origins if the
image lands there. The latter disks are available by the direction
argument below.

If both orders are \(p\), move the survivor by a unit scalar so
that the graph sends the disk to the opposite row. On the origin
branches the abscissae are identified by \(u=b/(x-c)+75313433/10144\).
The two cubic squareclasses there differ by \(634(x-c)\), so
each choice of the two signs occurs by the same two-square-root
count. Any nonzero survivor can be moved to the selected value,
and one undoes the unit scalar on the whole disk. Finally, for
two origins the direction argument above works also on unit
lifts. A whole non-axis disk comes from ordinary pairs under
inverse translation. In formal parameters of positive integer
valuation choose equal minimal depths one, then multiply independently
to arbitrary depths with arbitrary units. Since there are no
other rational centres, this also handles both ramified classes.
This proves the criterion.

## Checks and remaining question

Run from the root with PARI/GP 2.15.4 and Python 3.12.3 with assertions.

    python3 research/arithmetic/hecke-slice-profiles/replay/check_kummer_brauer_431.py
    gp -qf research/arithmetic/hecke-slice-profiles/replay/check_kummer_gluing_431.gp
    gp -qf research/arithmetic/hecke-slice-profiles/replay/kummer_twists_431.gp
    gp -q -f -s 256M < research/arithmetic/hecke-slice-profiles/replay/kummer_infinite_431.gp

Require no errors and the final pass messages. The
[twist checker](hecke-slice-profiles/replay/kummer_twists_431.gp)
uses exact rational functions, finite fields and
\(\mathbb Z/12373^2\). The Selmer sieves check only necessary
conditions. The proof of attainment uses the converse, not a
successful search for a generator. The formal test uses affine
multiples strictly below the point order and checks the negative
point on reduction. As controls, substituting 24 for 52 with its
actual reduced parameters fails the binary independence test, and
moving the base lift one digit fails the torsion test.
The checks were run internally. Independent replay, external review
and formal verification remain outstanding.

The elliptic-base criterion does not give (6) at every large
prime. Positive rank alone does not give that bound on the
reduction index or guarantee the first lift digit. The example
at 12373 bypasses the digit hypothesis by testing torsion lifts.
For a rational base the remaining geometric task is to find maps
satisfying the stated primitivity condition, or to handle further
finite gluing relations explicitly. Neither individual local
density nor the rank statement provides the independent returns
needed at arbitrary finite sets of places.

For the rational base, [separate independence on the branch
points](HECKE_KUMMER_DIRECT.md) now suffices. The two pairs can
even have identical images modulo doubling. Genus at least seven
is necessary for any surjection, including one with disconnected
kernel. The [individual local density proof](HECKE_KUMMER_ORDERS.md)
uses the two unit twists and a count on the gluing curve to treat
every sufficiently large prime. It leaves the construction problem
and simultaneous approximation at arbitrary finite sets open.
