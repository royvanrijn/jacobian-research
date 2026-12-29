# Two gains with zero loss and a bound for every subsequent switch

Keep a rational Weierstrass fibre at infinity and split fibres at
\(0,1\). Use smooth projective double covers and normalized fibre
products over \(\mathbb Q\). The three cubic maps below preserve
all three labels. Each is totally ramified at two of them.
\[
 A(z)=z^3,\qquad B(z)=1-(1-z)^3,\qquad
 C(z)=\frac{z^3}{z^3+(1-z)^3}.
\]
The branch pairs are respectively \(0,\infty\), \(1,\infty\) and
\(0,1\). These are all the choices of a cubic map with this
ramification and the three specified lifts, in coordinates marking
the same labels on both lines. Indeed put the two ramified labels
at zero and infinity and the remaining label at one on both sides.
The map then has divisor \(3[0]-3[\infty]\) and takes 1 to 1.

The [previous two gains](VARYING_CUBIC_BRANCH_FIBRES.md#the-two-identities)
left only one direction after local valuation conditions. Here both
survive. For an explicit seed and an infinite family around it the
rank depends only on the first two letters. A word lists maps in order of application, so
\(AB\) means \(t=A(B(v))\). Write \(K=\mathbb Q(\zeta_3)\).

| Word | Genus | Three-rank over both \(\mathbb Q\) and \(K\) | Valuation loss |
|---|---:|---:|---:|
| Empty | 2 | 0 | 0 |
| \(A\) | 7 | 1 | 0 |
| Any word starting with \(B\) or \(AA\) | varies | 1 | 0 |
| Any word starting with \(C\), \(AB\) or \(AC\) | varies | 2 | 0 |

The last two rows include the prefixes themselves. In particular
\(AB\) gives two successive gains in genera seven and 22, while
\(C\) gives two directions at once in genus eight.

There are two distinct restrictions on extending this construction.
The first applies to every initial curve, but controls only classes
fixed by the current deck group. The second controls all classes for
the displayed family. Neither rules out unbounded growth in general.

## A split fibre cannot supply an individual gain twice

Write \(J_X\) for the Jacobian of a curve \(X\) and
\(\delta_a=[P_a^+-P_a^-]\) for a split fibre difference, transporting
the signs under lifts. We use the [evaluation in VF1](VARYING_CUBIC_BRANCH_FIBRES.md#detecting-new-classes-and-testing-the-next-branch).
In particular, for a function with divisor divisible by three, the
ratio of its leading coefficients at the two points is a cube if
\(\delta_a\) is three-divisible over the ground field. The unit
ambiguity from changing parameters is a cube. The same proof works
over \(K\) and its local extensions. In the applications all curves
have a rational point.

**Proposition NS1 (nondivisibility after ramification).**

Let a cubic change of parameter be totally ramified at two distinct
rational values, at least one of which is split. On the new curve
\(X\) the difference over each ramified split value lies outside
\(3J_X(K)\). The same holds for any later rational split lift.
With two split values, normalized to zero and infinity, the kernel
of the map
\[
  (a,b)\longmapsto a\delta_0+b\delta_\infty
        \quad\text{in } J_X(K)/3J_X(K)
\]
is totally isotropic for \(aa'-bb'\) on \(\mathbb F_3^2\).

*Proof.* Write the line map as \(x=d z^3\), take
\(\tau:z\mapsto\zeta_3 z\), and first suppose the split value is zero.
If its difference is a triple, take a function \(f\) over \(K\)
with divisor \(P_0^+-P_0^- -3D\), for a degree-zero divisor \(D\).
One can represent the third by a divisor over \(K\) using a rational
point, and a principal divisor over \(K\) has a defining function
over \(K\) by descent. Then \(h=\tau^*f/f\) has divisor divisible
by three. As \(z\) is a uniformizer at both points,
\[
                 h(P_0^\pm)=\zeta_3^{\pm1}.
\]
The evaluation on the difference is \(\zeta_3^2\), which is not
a cube in \(K\) since \(K\) contains no primitive ninth root of unity.
This contradicts three-divisibility. The pole works by inversion.
For two split values start instead from the divisor with coefficients
\(a,-a,b,-b\) minus a triple. The local parameter at infinity is
\(1/z\), so evaluation on the second relation \((a',b')\) gives
\(\zeta_3^{2(aa'-bb')}\). This proves the assertion. Finally,
pushforward of a difference of lifted rational points is the old
difference, proving persistence. \(\square\)

In particular, **any word using just \(A,B\) has at most two steps
with a new deck-fixed direction**, at most one from each label.
A split fibre paired with a Weierstrass fibre gives a one-dimensional
geometric boundary quotient, and it contributes precisely when the
split difference downstairs is three-divisible. This is the one-fibre
calculation of VF1, or follows directly by recording invariant divisor
coefficients modulo three at the three ramification points and
quotienting by the order vector \((1,1,-2)\). The eigenfunction
calculation also gives injectivity of pullback, since the order one
at a split point forces the exponent of a principal eigenfunction to
be a multiple of three if its divisor is pulled back. With two split
fibres there are two generators and the kernel test is VF1.
These calculations apply over \(K\), where the boundary points in
these cases are individually rational.

More generally, if every step pairs a rational Weierstrass fibre
with a split fibre, the number of such deck-fixed gains is at most
the number of split rational fibres on the initial curve. Cubing
with rational branch values is injective on the rational parameter
line after coordinate changes. Rational split fibres project to split
fibres, and a label once used cannot be used again for a gain.
The initial count is finite in genus at least two by
[Faltings, Satz 7](sources/faltings-1983-endlichkeitssaetze.pdf#page=17).
This bound depends on the initial curve. NS1 leaves two possible
joint lines \(a=\pm b\) when the branch values both split.

## Putting the second triple on the first cover

**Theorem NS2 (two gains, zero loss).**

Put
\[
 g(t)=t\left(\frac{2-t}{2t-1}\right)^3,\qquad
 S(u)=u\frac{2-u^3}{2u^3-1}.
\]
Take \(k\in\mathbb Q^\times\), an elliptic curve
\(E:Y^2=X^3+k^2\) and a rational point \(R\) with
\(3R=P=(b,kw)\), \(bw\ne0\). Set
\(a=b^3/k^2=w^2-1\). For any integer \(n\ge1\) start at
\[
             X_0:\quad y^2=1+a g^{\circ n}(t).
\]
Make first the substitution \(t=u^3\), then \(u=1+(v-1)^3\),
obtaining \(X_1,X_2\). At each step the deck-fixed rational
three-torsion gains exactly one dimension over pullback. The full
rational three-rank therefore increases by at least one at each
step. With \(d=4^n\) the genera are
\[
                 2(d-1)/3,\qquad 2d-1,\qquad 6d-2 .
\]
The valuation loss of [R2](QUADRATIC_THREE_RANK_GROWTH.md#specialization-without-a-rational-branch-point)
is zero at every level and remains zero after any word in \(A,B,C\).

*Proof.* The map \(g\) has three fixed values \(0,1,\infty\),
each with one simple preimage at itself and one triple preimage.
This follows by inspection and from
\[
 g(t)-1=-(t-1)\left(\frac{t+1}{2t-1}\right)^3,\qquad
 g'(t)=-2\frac{(t-2)^2(t+1)^2}{(2t-1)^4}.
\]
The triple pole supplies the remaining ramification. This is the
type \((3,3,3)\) of [Milnor, Corollary 4.8](https://people.math.harvard.edu/~demarco/Math295/Milnor_Lattes.pdf).
Only the displayed identities and their counterparts for \(S\)
are needed here. Under iteration, above each of the three fixed values
all other preimages still have multiplicity three. After leaving the
fixed point in a backward orbit one cannot encounter a critical value
again. The \(d\) preimages of \(-1/a\) are simple since
\(a\ne0,-1\). There are \(1+(d-1)/3\) odd poles. This proves smooth
geometric connectedness after normalization and gives the first
genus by Riemann–Hurwitz. Each of the next two line maps has one
split and one Weierstrass branch fibre, so the genus transforms as
\(g_X\mapsto3g_X+1\) by total ramification at three points.

The reason for the choice of \(g\) is the pair of identities
\[
              g(u^3)=S(u)^3,\qquad
              S(u)-1=-\frac{(u-1)(u+1)^3}{2u^3-1}.             \tag{1}
\]
On \(X_0\) the ratio \(h_1=(y+1)/(y-1)\) has orders divisible by
three off the two points over zero. At these two points the orders
are \(-1,1\). It follows that \(\delta_0\) is divisible downstairs
and that the divided divisor of \(h_1\) on \(X_1\) is a new class.
Indeed it is invariant with unequal residues at the two ramified
points, by the boundary calculation above.

Write \(s=S^{\circ n}(u)\). By (1) there is a map
\[
                  X_1\longrightarrow E,\qquad (X,Y)=(b s,k y).
\]
The preimages of \(s=1\) consist of \(u=1\) with multiplicity one
and other values with multiplicity three, by (1) and
\(S'(u)=-2(u^3+1)^2/(2u^3-1)^2\). Indeed \(S(\zeta_3 u)=\zeta_3 S(u)\)
so all three critical values are fixed cube roots of unity.
Neither point of \(E\) over \(X=b\) is Weierstrass. Pulling back
the difference \(P-(-P)\) thus gives the split difference over
\(u=1\) modulo three. On \(E\) it represents \(2P=6R\).
The second split difference is therefore divisible on \(X_1\).
This gives the second gain. Equivalently pull back a function on
\(E\) with divisor \(3[R]-3[-R]-[P]+[-P]\), whose existence follows
from the group law. Its divided divisor after \(B\) has opposite
nonzero residues over \(v=1\).

Infinity stays a rational Weierstrass point, with odd local degree
one or three through the chosen lift. Thus [R3](QUADRATIC_THREE_RANK_GROWTH.md#how-to-choose-the-next-family)
gives zero loss throughout. \(\square\)

For \(C\) the genus transforms as \(g_X\mapsto3g_X+2\) by the
same count with four ramified points. The integer \(n\) changes the **starting genus**. It does not count
successive gains. For each fixed \(n\), the two gains exhaust the
individual branch mechanism in the alphabet \(A,B\) by NS1.

## Testing torsion moved by the deck group

**Proposition NS3 (a local test stable under switching).**

Let \(K=\mathbb Q(\zeta_3)\). In the marked setting above, let \(T\)
be a class in \(J_X(K)[3]\) represented by the divided divisor of
\(h\) over \(K\). Suppose a completion of \(K\) of residue
characteristic different from three, or a finite extension of it,
has a point \(Q\) of \(X\) with finite parameter \(x\), such that

* \(x,1-x\) are units, and the residues of \(x,1-x,x/(1-x)\)
  are all noncubes,
* \(h\) has neither zero nor pole at \(Q\), and the normalized
  valuation of \(h(Q)\) is nonzero modulo three.

Assume \(h\) has norm one for the double cover. For every nonempty
word in \(A,B,C\), the pullback of \(T\) to the last level does not
belong to
\[
           (\tau^*-1)J_{\rm last}(K)[3],
\]
where \(\tau\) is a generator at the **last** step.

*Proof.* The three equations in the next parameter \(z\) are
\[
        z^3-x,\qquad 1-(1-z)^3-x,\qquad
        z^3-x(z^3+(1-z)^3)
\]
set equal to zero. Each polynomial is monic of degree three with
values \(-x,1-x\) at zero and one. Their reductions are irreducible
by the three noncube tests, using \(z/(1-z)\) for the third. The
root generates an unramified cubic extension and gives a lift of
\(Q\). The three lifts are conjugate and permuted by the deck group.
In the residue field extension the norms of \(z,1-z,z/(1-z)\)
are respectively \(x,1-x,x/(1-x)\). A cube has cube norm, so all
tests persist. The valuation of the pulled-back function is unchanged.

At the last lift \(Q'\), evaluate on \(Q'-\iota Q'\), where \(\iota\)
is the hyperelliptic involution. This gives valuation twice the
original one for \(h\). For \(U\in J_{\rm last}(K)[3]\),
the evaluation of \((\tau^*-1)U\)
has valuation zero modulo three, since \(Q'\) and \(\tau Q'\)
are conjugate over the preceding local field and \(\tau\) commutes
with \(\iota\). More explicitly, take a function for \(U\in J(K)[3]\)
on the last curve with divisor away from these points and their
conjugates, moving its divided divisor by weak approximation.
The two evaluations before taking the quotient have equal valuation.
This contradiction proves the assertion. \(\square\)

Here is the linear algebra used with this test. Write
\(V=J_{\rm last}(K)[3]\), \(N=\tau^*-1\). Since \(N^3=0\),
\[
         V=\ker N\quad\Longleftrightarrow\quad
                    \ker N\cap NV=0 .                         \tag{2}
\]
Indeed a vector not fixed gives a nonzero vector in the intersection
by taking its last nonzero iterate. Evaluation on a difference of
points fixed by \(\tau\) kills \(NV\) by functoriality, as in VF1.
This handles fixed classes detected at the current branch. NS3 can
detect classes whose evaluation there is trivial.

## Exact ranks for an infinite family

**Theorem NS4 (classification of every word).**

In NS2 take \(n=1\) and
\[
 k=q^2-1,\qquad R=(k,qk),\qquad q=30 .
\]
Then the introductory table holds, including the full three-torsion
over \(K\). It also holds for all rational \(q\) sufficiently close to
30 simultaneously at \(2,5,13,17,19,31,41,229\). This gives infinitely many
geometrically distinct initial curves.

*Proof.* Use \(P=3R=(b,kw)\) as above. At the specified parameter
\[
 k=899,\qquad b=\frac{8012699}{90601},\qquad
 w=\frac{33399143910}{24516539999}.
\]
The curve \(X_0\) has the genus-two polynomial model
\[
        Y_0^2=(2t-1)((2t-1)^3+a t(2-t)^3)
\]
by multiplying \(y\) by \((2t-1)^2\). At 13 it is squarefree of
degree five and the Frobenius polynomial is \(X^4-22X^2+169\),
giving Jacobian order 148. Since 13 splits in \(K\), specialization
of prime-to-13 torsion at a degree-one prime shows \(J_0(K)[3]=0\).

**Evaluation coefficients.** Use the two functions of NS2. For the
second take \(m(X,Y)\) equal to the product of the tangent at \(R\)
and the line through \(R,2R\), both written with \(Y\)-coefficient
one. Put
\[
 h_2=\frac{m(bS(u),ky)}{m(bS(u),-ky)} .
\]
Their intersection divisors with \(E\) are \(2[R]+[-2R]\) and
\([R]+[2R]+[-P]\), so the ratio has the required divisor on \(E\).
Write \(U_1,U_2\) for the classes of the divided divisors wherever
defined. Choose \(y=1\) at zero and \(y=w\) at one. The following
table gives the leading coefficients modulo cubes on \(X_2\) in
the positive branches. The first row already applies on \(X_1\).
\[
 \begin{array}{c|cc}
     &0&1\\\hline
 h_1 & 4/a & (w+1)/(w-1)=(53\cdot73/(19\cdot109))^3\\
 h_2 & \alpha &\beta
 \end{array}                                                    \tag{3}
\]
In fact \(S'(0)=-2\), so the omitted derivative factor in the first
entry is a cube. At zero \(\alpha=m(0,k)/m(0,-k)\). At one,
write \(m'_-\) for the derivative with respect to \(X\) on the
branch through \(-P\), so the derivative of \(Y\) there is
\(-3b^2/(2kw)\). Then
\[
        \beta=\frac{m(b,kw)}{-8b\,m'_-(b)}
\]
since \(S'(1)=-8\) and \(u-1=(v-1)^3\). Direct substitution gives
\[
\begin{array}{c|rr}
       &4/a &\alpha\\\hline
 v_2   &2&0\\
 v_{19}&-3&-1
\end{array}
\qquad v_5(\beta)=2 .
\]
Consequently the entries over zero are independent, and only the
second entry over one is nontrivial. These tests hold also over
\(K\), since a rational cube class injects by the quadratic norm.
For evaluation on the signed differences the entries are squared.
Changing to a subsequent marked parameter raises the local parameter
to order one or three times a unit. The order of each function once
marked is divisible by three, so the unit factor is a cube in the
leading coefficient. Equivalently use pushforward of differences.

**The persistent local test.** At a degree-one prime above 31 take
\(u=20\) on \(X_1\). Here \(v_{31}(a)=-2,\ v_{31}(S(20))=1\).
Hensel gives \(y\equiv1\bmod31\) with \(v_{31}(y-1)=1\), hence
\(v_{31}(h_1)=-1\). The tenth powers in \(\mathbb F_{31}\) of
\(20,1-20,20/(1-20)\) are \(5,25,25\). Apply NS3 to \(U_1\)
on \(X_1\) for every continuation, including the first \(B\).

**The other initial branch choices.** Since \(g(1-t)=1-g(t)\),
the coordinate change
\[
  t'=1-t,\qquad y'=y/w,\qquad a'=-a/(1+a)
\]
puts \(X_0\) in the same form \(y'^2=1+a'g(t')\). In particular
\[
               h_*=\frac{y+w}{y-w}
\]
has orders divisible by three except at one, just as \(h_1\) does
except at zero. After ramification there denote its divided class
by \(U_*\). At one its leading coefficient modulo cubes is \(4/a'\)
up to sign, and at zero its value is a cube by (3). The valuations
of \(4/a'\) at 5 and 19 are \(2,-3\). The coefficient \(4/a\)
has valuation zero at 5.

We need the NS3 tests for all three possible first letters. For
\(A\) use the test at 31 above. For \(B\) take the complementary
coordinate \(r=1-v\), so \(t'=r^3\). The data
\[
\begin{array}{c|c|c|c}
 p&r&\text{coefficient }e& \text{function}\\\hline
 31&20&a&h_1\\
 229&79&a'&h_*
\end{array}
\]
satisfy \(v_p(e)=-2,\ v_p(r^3-2)=1\) and \(v_p(S(r))=1\).
Both primes split in \(K\). Thus the second row gives the same
nonzero valuation for \(h_*\) after \(B\) as the first does for
\(h_1\) after \(A\).

For \(C\), put \(z=1/(1-r)\) in each row. Then
\[
        C(z)=1/(1-r^3),\qquad v_p(1-C(z)-2)=1 .
\]
Use the parameter \(1-z\) in the first row and \(z\) in the second.
Since \(C(1-z)=1-C(z)\), the argument of \(g\) in the corresponding
original or complementary model is \(1-C(z)\) in each case.
Its image has valuation three. This again gives a split local
point with function valuation \(-1\). In each row, for every
\(x\in\{r,1-r,z,1-z\}\) the residues of \(x,1-x,x/(1-x)\) are
noncubes, by raising to the power \((p-1)/3\). Thus after \(C\) the
two lines \(U_1,U_*\) have separate persistent local tests.

**Words starting with \(AB\).** All fixed spaces below are on three-torsion over \(K\).

* On \(X_1\) the fixed space is precisely \(\langle U_1\rangle\)
  by the boundary quotient and the calculation at 13.
  The first entry of (3) detects \(U_1\) on the ramified difference
  at zero. Thus (2) gives the full space.
* On \(X_2\) the fixed space is \(\langle U_1,U_2\rangle\) by NS2
  and the one-dimensional boundary quotient. Evaluation at the
  ramified difference at one shows that any element of the
  intersection in (2) is a multiple of \(U_1\). NS3 excludes that
  line, so the full space is again fixed.
* On every subsequent step the boundary map is injective. For \(A,B\)
  this follows from the respective noncube entries of (3). For \(C\)
  the two columns are independent as evaluations on the two
  differences, first using the row of \(h_1\), then that of \(h_2\).
  Thus the fixed space consists precisely of pullbacks. For \(A,C\)
  evaluation at the ramified difference at zero kills every
  possibility in (2) by independence of the two entries there.
  For \(B\) use the second column and NS3 exactly as at \(X_2\).

**The remaining words.** For \(AC\) the second ramification includes
one and zero. On \(X_1\) the first difference (at one) is divisible
by NS2, the other is detected by \(h_1\). The kernel therefore has
dimension one and \(h_2\) gives the gain. At one the leading
coefficient of \(C(v)-1\) in \(v-1\) is again 1, so (3) is
unchanged. The preceding argument for \(AB\) applies to \(AC\)
and every suffix.

If the first letter is \(C\), both boundary differences on \(X_0\)
are divisible by the functions \(h_1,h_*\). The two new classes
span the fixed space and their evaluations on the two ramified
differences form a diagonal matrix of nontrivial cube classes.
This proves the full rank two by (2). Both tests persist under
pullback, so every later boundary map is injective. For a later
\(C\), the same diagonal test handles (2). For \(A\), the evaluation
at zero leaves only \(U_*\), excluded by NS3 at 229. For \(B\),
the evaluation at one leaves only \(U_1\), excluded at 31.
Thus no further direction occurs.

If the first letter is \(B\), there is exactly one fixed direction
\(U_*\), which the evaluation at one detects. By (2) this gives the full space. The difference at
zero is also nondivisible on this curve. Indeed the complementary
model maps to
\[
              Y^2=X^3+(a')^2,\qquad
              X=a'S(1-v),\quad Y=a'y/w ,
\]
where \(t=B(v)\). The positive point over zero maps to
\((a',a'/w)\). At 17 the good reduction has order 18 and that
point has order nine. Its double cannot be a triple. Nondivisibility
of a rational class over \(\mathbb Q\) persists over \(K\), by
taking the trace of a putative third and using that two is invertible
modulo three. There is no joint relation since \(h_*\) detects one
and vanishes as a cube class at zero. All these exclusions persist
by pushforward. At every further step the fixed space is therefore
just the inherited line, which NS3 at 229 excludes from \(NV\).

Finally consider \(AA\). The second \(A\) has no fixed gain by NS1,
and NS3 at 31 handles (2). We must now exclude divisibility over one.
In the parameter \(x\) with \(t=x^9\) take
\[
 D=2x^9-1,\qquad F=x^3(2-x^9),\qquad
                 (D^2y)^2=D(D^3+a F^3).
\]
At 41 this is a squarefree polynomial of degree 45. The Jacobian
has order
\[
   M=277854750140808010319518862868480000,\qquad v_3(M)=3 .
\]
Write \(m=M/27\) and take all point classes relative to the unique
infinity \(W\) in the displayed model. The checked elements
\[
       U=m[(1,w)-W],\qquad
       V_0=m[(0,1)-W]-2U
\]
have orders nine and three, with \(V_0\notin\langle3U\rangle\).
Their cyclic subgroups are disjoint and exhaust the three-part.
Thus \(2U\) cannot be a triple. This excludes divisibility of
the difference over one, again also over \(K\). The evaluation
of \(h_1\) at zero and the trivial cube class at one exclude any
joint relation. As for \(B\), every subsequent boundary map is
injective, and the sole inherited line is excluded from \(NV\)
by NS3 at 31. This completes the classification of every word.

All resulting generators are rational over \(\mathbb Q\). Infinity
remains Weierstrass even for \(C\), where its indicated lift is
unramified. The genus increases by Riemann–Hurwitz.

**Variation of the seed.** All nonvanishing conditions used for
the lines and points are open near 30. The reductions and valuations
just used persist on sufficiently small balls at the stated primes.
The cube at one in (3) persists by the group law, independently
of these balls. On \(E\) the function \((Y+k)/(Y-k)\) has divided
divisor \([(0,-k)]-[(0,k)]\). Its evaluation on \(P-(-P)\) is
trivial since \(P=3R\), so the displayed unsquared value is a cube.
All arguments therefore apply to the same words on the full
neighborhood.

The rational function \(a(q)\) is nonconstant, for instance \(q=2\)
gives \(a=-248858189/771895089\). Thus the infinitely many rational
parameters in these balls give infinitely many \(a\). To check
geometric variation, the six branch points on the genus-two line
are \(\infty,1/2\) and the four roots of \(g(t)=-1/a\).
If they gave only finitely many projective configurations, the
ratios \((t_i-1/2)/(t_j-1/2)\) for distinct roots would take
finitely many values. The coefficients of the monic polynomial with
these twelve ratios as roots are rational functions of \(a\) by
symmetry, and so would be constant on the parameter line. As
\(a\to\infty\), three of the four roots tend to 2, forcing a ratio
to tend to 1. No such ratio is 1 on a smooth fibre. This contradiction
and uniqueness of the hyperelliptic pencil prove the claim. \(\square\)

## Scope and evidence

NS1 eliminates an infinite sequence of individual gains with a
Weierstrass branch. NS4 bounds the full three-rank by two for all words on
the stated seeds with these three marked branch choices. A different
seed could have torsion moved by the deck group. With two split
branches, a joint relation can survive the test of NS1. Neither
phenomenon has been excluded in general. One remaining search is for a
seed where a fixed class lifts through \(\tau^*-1\) and the valuation
test of NS3 cannot separate it. Failure of the test would only be a
necessary condition for that lift.

Run from the root with SageMath 10.9.

~~~sh
sage -python research/arithmetic/verify_normalized_cubic_switch.py
~~~

The [checker](verify_normalized_cubic_switch.py) verifies the map
identities, the elliptic triple and evaluation coefficients, the
reductions at 13, 17 and 41 and the local inputs at 31 and 229. As a control, the residue
7 at 31 passes the first two noncube tests and fails the ratio test.
The persistence under arbitrary words, the nondivisibility argument
and the family assertion are written proofs. Independent audit remains
open.
