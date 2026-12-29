# Plane double pencils with an exceptional pole

Let \(A,B,H\in\mathbb C[x,y]\), \(J(A,B)\in\mathbb C^\times\),
\(L=\mathbb C(x,y)\), \(N=[L:\mathbb C(A,B)]>1\) and
\(K=\mathbb C(B)\). Use the smooth projective **full** curve over
\(K\). Degrees on a component of a special level mean degrees on
its smooth completion. We use the notation and equation numbers of
[the coupled slices](PLANE_COUPLED_SLICE_ROTATION.md).

The important distinction for a double pencil is whether \((B,H)\)
contracts an affine curve. A pole of \(A\) over finite \(H\) permits
such contractions without forcing a pole in the differential
\(dH/Z\) on the generic curve. With exactly one extra simple pole we
can locate all the factors lost in (14).

For \(p>q\ge2\) coprime, the results below give

* \(N\ge3p\) if every component of every finite \(B\)-level has
  \(A\)-degree at least \(p\). In particular irreducible fibres suffice.
* At \(N=2p+1\) a reducible level must have a component of
  \(A\)-degree one. The single-group case forces \(g_B=(q-1)/2\)
  and an explicit double surface linear in \(b\). The two-group case
  forces odd \(g_B\le p-2\).

On every component forced by a root of \(W_0\) there is exactly
one ramified missing point. Formula (31) distinguishes it from
unramified losses. The single-group counts (38)–(39) exclude
some multiplicity patterns. Both configurations remain open in general.
[Jaswal v1](sources/jaswal-hexagon-2612.01596v1.pdf), Lemma 6.5 and
§9, counts fixed points for the degree-seven instance, using a separate
lower genus estimate. Proposition 7.2 treats a rational expression
for the opposite coordinate with denominator at most linear in the
pencil. Here the opposite coordinate has field degree two over the
pencil. We use the contour method of his Proposition 6.2 as developed
in PlaneSeparatedPencil, with extra cancellations for close groups.

## The differential and the exceptional divisor

Write \(\partial=J(-,B)/J(A,B)\). It preserves the polynomial ring,
kills \(B\), and sends \(A\) to one. Suppose \([L:K(H)]=2\).
Use the squarefree model of (13),
\[
 Z^2=D(B,H),\qquad D\in\mathbb C[b,h],\quad Z\in\mathbb C[x,y].
\]
It exists without any integrality assumption on \(A\), by clearing
squares and normality. By
[PlanePositiveSliceGenus](PLANE_RATIONAL_TARGET_CURVES.md),
the curve is geometrically integral of positive genus. In particular
\(D\) has positive \(h\)-degree. Over \(K\) the finite chart of the
smooth curve is \(Z^2=D(B,h)\), with \(D\) squarefree in \(h\).
The differential \(dh/Z\) is a unit at every finite point, including
the branch points by \(dh/Z=2\,dZ/D_h\). It is holomorphic at
infinity by positive genus. Indeed for degree \(2g+2\) it has
order \(g-1\) at each infinity, and for degree \(2g+1\) order
\(2g-2\) at the single infinity, using the pole orders of \(h,Z\).
These degrees follow by Riemann–Hurwitz, with infinity branched
exactly in odd degree.

**Lemma PlaneDoublePencilContraction.**
Every such polynomial double pencil contracts an affine component
of a finite \(B\)-level. In fact some finite level of \(B\) must
be reducible, even if the original pencil is constant on whole levels.

Put
\[
 U=\partial H/Z,\qquad U\,dA=dH/Z.                              \tag{18}
\]
At the generic point of any affine divisor with \(H\) or \(B\)
nonconstant, \(U\) is a unit provided \(D\) has no vertical factor.
Indeed if \(Z\) vanishes there then \(D_h\) is generically nonzero
since \(D,D_h\) have only finitely many common zeros. Use
\(U=2\partial Z/D_h\) there. For the inverse, on a divisor dominating
\(B\) use the finite chart and \(dA\) regular. On a vertical
noncontracted divisor use \(Z\) generically nonzero and \(\partial H\)
nonzero in the residue field, since \(\partial\) induces a derivation
sending \(A\) to one and \(H\) is nonconstant.

If there are no contractions then \(D\) has no vertical factor.
Otherwise \(B-b_0\) occurs with order one on each component by
smoothness and the other factors survive at a general point of each,
contrary to the square identity. Now \(U\) is a polynomial unit,
which is impossible in (18) at a pole of \(A\).
If all \(B\)-levels were irreducible, whenever \(H=h_0\) on
\(B=b_0\) replace \(H\) by \((H-h_0)/(B-b_0)\). This is polynomial
by reducedness, preserves \(K(H)\) and decreases total degree.
Termination gives a pencil without contractions.

### The exact factor in the simple-pole case

**Theorem PlaneExceptionalDoublePencil.**
Suppose there are distinct points \(P_1,P_2,E\) with
\[
 (H)_\infty=P_1+P_2,\qquad (A)_\infty=p(P_1+P_2)+E,\qquad
 (A/H^p)(P_i)=\lambda_i\in\mathbb C^\times,\qquad p\ge1.          \tag{19}
\]
Here the notation for the quotient means its limit. After subtracting
a polynomial in \(B\) from \(H\), one has \(H(E)=0\) and a primitive
equation
\[
 F(a,b,h)=ha^2+u(b,h)a+v(b,h),\qquad
 u^2-4hv=W^2D,\qquad 2HA+u(B,H)=W(B,H)Z.                        \tag{20}
\]
The polynomials \(u,v,W,D\) are over \(\mathbb C\), with \(D\)
squarefree. Write \(u_0=u(b,0)\), and similarly for the others.
Then \(W_0\ne0\) is **nonconstant**. The contracted curves are
exactly one component \(G_\beta=0\) of each \(B=\beta\) with
\(u_0(\beta)=v_0(\beta)=0\). Each has \(A\)-degree one and \(H=0\).
With irreducible plane equations \(G_\beta\), the correction to (14)
is
\[
 \begin{split}
  1&=U V,\qquad V=-F_h(A,B,H)/W(B,H),\\
  U&=c_0\prod_{W_0(\beta)=0}G_\beta^{\operatorname{ord}_\beta W_0},
       \qquad c_0\in\mathbb C^\times,\qquad U\mid H .
 \end{split}                                                     \tag{21}
\]
Thus a squarefree discriminant in (20), or even \(W_0\) constant,
is impossible. In the split case \(u_0\ne0\), \(D_0\) is a square
and the other point over zero has \(A=-v_0/u_0\). In the ramified
case \(u_0=0\), \(h\mid D\) and \(U^2\mid H\).

**Deriving the equation.**
The characteristic polynomial of \(H\) over \(\mathbb C(A,B)\)
has coefficients in \(\mathbb C[a,b]\). As in
[PlaneFullPencilIntegrality](PLANE_COUPLED_SLICE_ROTATION.md#from-the-two-pole-divisors-to-integrality),
finite \(A\) gives no poles of \(H\) on the generic curve.
A vertical denominator would contradict boundedness on the inverse
sheets near a general point of the corresponding line, by
[PlaneCriticalScale](PLANE_RATIONAL_TARGET_CURVES.md#the-scale-of-the-nonproper-values).
Since \(N=2p+1\) is odd, \(A,H\) generate over \(K\) by the tower law.
Thus this polynomial is irreducible by monicity and Gauss's lemma.
Viewed over \(K(h)\), it has degree two in \(a\) since it defines
the field of the full curve and \(H\) has degree two.
For \(a\to\infty\), divide its product of factors \(h-H\) by \(a^2\).
The \(p\) sheets at each \(P_i\) contribute a nonzero constant
independent of \(b\) after division by \(a\), by (19) and the
\(p\) distinct local determinations of \(a^{-1/p}\).
The remaining factor tends to \(h-H(E)\). Thus \(H(E)\) is polynomial
in \(b\), and translation and constant rescaling give (20).
In particular \(\deg_h v=2p+1\) with constant leading coefficient.
The monic quadratic has least common denominator exactly \(h\)
by primitivity. On the normalization the affine pole divisor of
\(A\) over the generic line is just \(E\) with multiplicity one.
There is no extra vertical denominator in (20).

Factor the discriminant in the polynomial ring and choose the
sign of \(Z\) by (20). The discriminant is nonzero since the
quadratic is separable. If \(u_0=0\) then \(v_0\ne0\), so the
discriminant has order one along \(h=0\). Otherwise it restricts
to \(u_0^2\). This proves the alternatives and \(W_0\ne0\).
In both cases
\[
                     W_0\mid u_0,\qquad W_0\mid v_0              \tag{22}
\]
by unique factorization and comparison of the coefficient of \(h\)
in (20). In the ramified case \(W_0^2\mid v_0\).

**Special levels.**
On any contracted component, \(A\) is nonconstant by the Keller
identity. Hence all three coefficients in (20) vanish there.
Conversely on \(B=\beta\) the characteristic polynomial in \(h\)
still counts the values of \(H\) on the \(N\) affine sheets over a
general \(a\). Indeed outside the nonproper set these sheets vary
holomorphically and the identity continues from the dense open.
The root zero occurs for general \(a\) exactly at a common zero
of \(u_0,v_0\), and then with multiplicity one since \(F_h(a,\beta,0)\)
is monic quadratic in \(a\). This proves existence, uniqueness
and degree one. There is also a noncontracted component on every
level. Thus \(D\) has no vertical factor by the same square test as
in (18).

**Orders and the Jacobian.**
Implicit differentiation gives
\[
 \partial H=-WZ/F_h,\qquad
 V=ZT_h+D R_h+D_h R/2,\qquad
 T=-u/(2h),\quad R=W/(2h).
\]
Here \(A=T+ZR\), and differentiating with \(b\) fixed gives
\(V=dA/(dh/Z)\). This recovers (14) with the normalization in (18).
At the exceptional point \(V\) has pole order two, since \(dA\)
has that order and \(dh/Z\) is a unit. The displayed rational
formula includes the cancellation at the other sheet in the split case.

At a contracted component take \(t=B-\beta\), a uniformizer, and
\(r=\min(\operatorname{ord}_\beta u_0,\operatorname{ord}_\beta v_0)\)
with order \(+\infty\) for the zero polynomial. In (20) the
coefficient of \(H\) after removing \(u_0 A+v_0\) is a unit since
its residue is monic quadratic in the transcendental residue of \(A\).
Thus \(H\) has order \(r\), and \(F_h\) is a unit there too.
If \(m=\operatorname{ord}_\beta W_0\), then \(m\le r\) by (22).
For \(m=r\) the residue of \(H/t^r\) is a nonzero linear or constant
numerator over a monic quadratic in \(A\), hence nonconstant.
Consequently \(W_0/t^m\) cannot cancel against the term from
\(H W_h(b,0)/t^m\). It follows also for \(m<r\) that
\(W(B,H)\) has order exactly \(m\). This proves (21) using the
unit calculation off contractions. For \(u_0=0\) we have
\(r\ge2m\). Finally (18) excludes constant \(U\), as claimed.

## The interval below three times the larger degree

**Theorem PlaneDoublePencilBelowTripleBound.**
Suppose the total degree ratio in lowest terms is \(p/q\) with
\(p>q\ge2\). If \(N<3p\), the polynomial part \(H=H_B\) of
\(B^{1/q}\) is a double pencil. There is a component of a finite
\(B\)-level on which \(H\) is constant and \(A\) has degree at most
\(N-2p\). Consequently
\[
  \boxed{\min_{\beta,\,C\subset\{B=\beta\}}\deg(A|_C)\ge p
               \quad\Longrightarrow\quad N\ge3p.}                   \tag{23}
\]
Here \(C\) ranges over irreducible components. Irreducible fibres
suffice. More generally, if the minimum component
degree is \(d_*\), then \(N\ge2p+\min(p,d_*)\).

We give details of the separation needed here. Use the
[paired groups, separation lemma and contour](PLANE_COUPLED_SLICE_ROTATION.md#paired-pole-groups)
with \(B\) scaled to be monic. Call a group short on this slice
if \(s>1,\ s\mid p\). It contributes \(j\) ordinary poles of
order \(p\theta\) and one of order \(p\theta/s\), with
\(qk=js+1\), \(j\ge1\). Otherwise \(s\mid q\) and it contributes
only \(j=qk/s\) ordinary poles. Each costs at least \(jp\theta\).
By the strict bound (16) and the table,
\(\sum j\theta=2\). Indeed a sum of one costs at most \(p+p/2\).
A sum of two allows just the following lists.

1. One group with \(\theta=1,j=2\), necessarily short.
2. One group with \(\theta=2,j=1\), necessarily short, with odd
   \(s\ge3\) since \((s,k\theta)=1\).
3. Two groups with \(\theta=j=1\), at least one short. Any
   ordinary-only group has \(s=q,k=1\).

In every case all extra orders are strictly less than \(p\).
We prove that on general levels \(H\) has poles only at ordinary
poles and there with orders at most \(\theta\). At the charts
the leading part is the one in PlaneSeparatedPencil. The total
upper bound is two. The polynomial is nonconstant on the
geometrically integral generic level by its \(y\)-degree, and
degree one is impossible by positive genus. Thus all ordinary
orders are attained. In particular at the lifted ordinary roots
the leading coefficient is nonzero and \(A/H^p\) has a nonzero
level-independent limit.

### A cancellation on close circles

Use \(t=x^{1/d}\) on a polar disk and set
\(e=d(\mu_G-\delta)>0\) for the gap to the nearest other disk.
Take \(e=\infty\) when there is none. For the polynomial part of
\(B^{n/q}\) with \(1\le n<q\), subtraction of the general level
from \(B\) leaves the polynomial part unchanged. On the rescaled
circle of the contour proof the integrand power is
\[
                  t^{n\theta}\big(Q(w)^{n/q}+O(t^{-1})\big).
\]
Fix a branch there as in (11). If the Laurent terms
\(w^{-1},\ldots,w^{-(l-1)}\) of this leading power vanish, its
contribution to every other half disk is
\[
             O(t^{n\theta-le})+O(t^{n\theta-1-e}).                \tag{24}
\]
Indeed expand the Cauchy kernel in \(x^\delta w\) divided by
the distance from the centre to the evaluation point. Term
\(i\ge0\) including the differential costs \(O(t^{-(i+1)e})\)
and tests the coefficient of \(w^{-i-1}\). The geometric tail
is uniform. On a nonpolar circle the power is bounded as before.
Thus bounded cross contributions suffice for the usual own-circle
leading term and boundedness on all nonpolar disks.

For list 1, (9) holds by PlanePoleSeparation since
\(k=(2s+1)/q\le p+q\). For list 2, \(e\ge1\).
In fact if \(e<1\), the separating root has a new nonzero
coefficient outside the centre lattice and the argument of (10)
gives its stop \(\delta'\) with
\[
             d(1+\delta')\ge2(p+q-1)-(k-1)e>0.
\]
It would be a different polar group. Here and below this estimate
uses the slope \(qk\) up to the nearest separation and slope at
least \(q\) on the other root until its stop. In list 2,
\(Q=Cw(w^s-a)\), \(a\ne0\), by rotation. Thus \(Q^{1/q}\)
starts with a multiple of \(w^k\) and the first negative power
is \(w^{-(s-k)}\). If \(s-k\ge2\), (24) suffices. Otherwise
\(s=3,q=2,k=2\). If \(1\le e<2\), the same estimate still
forces the separating root to be polar. A conjugate centre can
only separate at a term with \(d\mu_G\) divisible by \(s\).
But \(d\delta\equiv 2q\equiv1\bmod 3\), so this is impossible.
This proves the assertion for list 2.

For list 3, consider a group \(G\) with \(e<1\). Write \(J\)
for the other group, \(s'=s_J\). As in (10), the new exponent
increases the centre denominator \(d/s\) by a factor
\(\nu\ge2\). In particular \(\nu e\) is a positive integer,
since \(d\delta\) is integral. Keeping the actual gap gives
\[
       \frac{\nu s'}s\le\frac{d_J}d
             \le\frac{p+q}{p+q-1-(k-1)e}<2.                    \tag{25}
\]
The strict inequality follows from \(2k<p+q\).
The ordinary-only group cannot be \(G\). For \(s=q,k=1\)
one has \(s'\ge\max(2,q-1)\) since \(q\mid s'+1\).
Then \(2s'/q>(p+q)/(p+q-1)\).

For short \(G\), \(Q=Cw(w^s-a)\) and \(l=s-k\ge1\).
We claim \(le\ge1\). Suppose otherwise, so \(\nu\ge l+1\).
For \(q\ge3\), \(l+1=(q-1)(s+1)/q\). The left side of (25)
is at least \(4(s+1)/(3s)\), while the middle upper bound is
at most \((p+q)/(p+q-2)\) since \(k-1\le l\).
For \(p+q\ge8\) this is impossible. At \(p+q=7,q=3\)
one has \(s=2\), again impossible.
For \(q=2\), \(s\) is odd and \(l=(s-1)/2\).
Since \(s\mid p\) and \(\nu(d/s)(1+\mu_G)\) is integral,
\(\nu(2+e)\) is a multiple of \(s\). It exceeds \(s\)
by \(\nu\ge(s+1)/2\), so
\(\nu\ge2s/(2+e)>s-1\), contrary to (25) and \(s'\ge2\).
This proves the claim. Equation (24) with \(n=1\) finishes
the contour argument without assuming separation for list 3.

### Specialization of the ordinary poles

For each finite level \(b\), all the ordinary lifts persist by
the simple roots of \(Q\) in (4), using \(1/t\) as parameter.
They remain distinct up to precisely the rotations (5), since
a change of centre changes a term above the stop. Each gives
\(p\theta\) sheets over large general \(A\), with \(H\) unbounded.
Together they account for \(2p\) sheets also on this special level.
The total is \(N\) by PlaneCriticalScale and the covering off
the nonproper set. Every component contributes its positive
\(A\)-degree, since \(J(A,B)\) never vanishes. A contracted
component exists by (18), misses all the ordinary poles and
therefore contributes at most \(N-2p\). This proves (23).

## The first excess sheet

**Theorem PlaneFirstExcessPencils.**
Let \(p>q\ge2\) as in (23), \(N=2p+1\), and use \(H_B\).
The only lists and the corresponding restrictions in (20) are
\[
\begin{array}{c|c|c|c}
\text{groups }(s,k,\theta)&\text{condition}&g=g_B&\deg_b W_0\\ \hline
 (p,k,1)&qk=2p+1&(q-1)/2&(k-1)/2\\
 (p,k,1),(2,1,1)&q=2,\ 2k=p+1&2c-1,\ 1\le c\le k-1&k-c .
\end{array}                                                       \tag{26}
\]
In the first row the squarefree model can be written
\[
                Z^2=\alpha h b+d_0(h),\qquad
                \alpha\ne0,\qquad \deg d_0=q+1                  \tag{27}
\]
after taking \(H(E)=0\). Thus \(L=\mathbb C(H,Z)\) there.
These are necessary conditions only.

Indeed the extra orders in the three lists above sum to one.
This forces a unique short group with \(s=p,\theta=1\).
If there is another group it has \(s'=q,k'=1\), so
\(q\mid p-1\) and \(q\mid p+1\). This gives \(q=2\) and odd \(p\).
In the lone group \(q,k\) are odd and at least three. In either
case (19) follows from the subtriple argument. At the short root
\(w=0\) the lift is \(w=O(t^{-1})\) and dependence on \(b\)
enters only at \(t^{-q}\) by the implicit equation. Since the largest
exponent of \(H\) is one, \(H(E)\) is a constant, so the translation
in (20) leaves all leading chart computations unchanged.

### Reading the lost factor at the short pole

We show
\[
                         q\deg W_0=p-g .                         \tag{28}
\]
Work in the short chart \(x=t^d\), where \(A,B\) start with
\(t^p P,t^q Q\). Each \(G_\beta\) occurring in (21) has leading
polynomial proportional to \(w\). Indeed it divides \(B-\beta\)
so its leading polynomial divides \(Q\). At \(b=\beta\) it
contains the short lift by the degree count on that level and
contains no ordinary lift. Each simple root belongs to exactly
one factor, as is seen by lifting it and evaluating the product.
Thus if \(M=\deg W_0\), \(U\) starts with \(C t^u w^M\) for
some integer \(u\) and \(C\ne0\).

On an ordinary lift in this chart \(U\) has order \(p+g\)
in \(1/t\) by (18), since \(dH/Z\) has order \(g-1\) and
\(dA\) has order \(-p-1\). Hence \(u=-p-g\).
On the short lift each factor loses exactly \(q\) in exponent
relative to its generic leading power. In fact its complementary
factor in \(B-\beta\) has nonzero leading coefficient at zero,
so divide \(b-\beta\) by that factor on the generic level.
Here \(1/t^p\) is a local parameter and \(U\) has order two in it,
because \(H\) is finite and \(A\) has a simple pole. Therefore
\(u-qM=-2p\), proving (28).

For two groups the common correction in (7) gives
\(R_B=2p+4c,\ g=2c-1,\ c\ge1\). Now \(M>0\) proves
the second row. For one group (7) gives
\(R_B=2p+1+q+2qc,\ g=(q-1)/2+qc\).
To force \(c=0\) we need another function.

### A higher polynomial part in the single group

Set \(r=(q-1)/2,\ n=r+1\), and let \(Y\) be the polynomial
part of \(B^{n/q}\). Write
\[
              Q=Cw(w^{2p}+a w^p+b_0),\qquad Cb_0\ne0 .
\]
Here \(a\ne0\). Indeed (4) gives
\((P/Q^{p/q})'=\text{const}\cdot Q^{-1-p/q}\), so \(P\)
is a constant times the polynomial part of \(Q^{p/q}\)
at infinity (the error has order \(O(w^{1-qk})\) after
multiplication back). If \(a=0\) the exponents would be
\(pk-2pi\), missing the constant since \(k\) is odd. This
contradicts \(P(0)\ne0\).

For the nearest separation we have \(e\ge r\).
If \(e<r\), the stop on the other root satisfies
\[
 d(1+\delta')\ge p+q-1-(k-1)e>0
\]
since \(2p=qk-1\). It must belong to a conjugate centre.
But then \(d\mu_G\) is a multiple of \(p\), so
\(e\ge p-q\ge r\). This is a contradiction.
Now \(nk=p+(k+1)/2\) and \(nk+1<2p\), so
\(Q^{n/q}\) has no coefficient of \(w^{-1}\).
Equation (24) with \(l=2\) is bounded since \(2r\ge n\)
and \(r=n-1\). Thus \(Y\) has at most order \(n\) at each
ordinary pole, no pole at the short point since \(n<p\), and
no others. Its leading polynomial is proportional to
\[
                       w^{nk}+(n/q)a w^{nk-p}.
\]
That of \(H\) is proportional to \(w^k\). Hence the limits of
\(Y/H^n\) at the two ordinary poles are distinct. They are the
values of a nonconstant affine function of \(1/w^p\) at the
two distinct nonzero roots in \(w^p\). This gives \(Y\notin K(H)\).

Write \(Y=T_1+ZR_1\) over \(K[H]\) by regularity on the finite
chart and the half-trace argument of (13). The difference from
its conjugate has order at most \(n\) in poles at the infinities.
Since \(Z\) has pole order \(g+1\) there, \(g+1\le n\).
This gives \(c=0\) and the first row of (26) by (28).

### The double surface

In fact \(T_1,R_1\in\mathbb C[b,h]\). The same characteristic
polynomial argument as for (20) makes \(Y\) integral over
\(\mathbb C[A,B]\). Off \(h=0\) use transitivity with (20),
then the half-trace argument over \(\mathbb C[b,h,1/h]\).
Intersect with \(K[h]\). Here \(R_1\) is independent of \(h\)
by \(g+1=n\), and even constant. The squared difference of the
two limits of \(Y/H^n\) equals \(4R_1^2\) times the leading
\(h\)-coefficient of \(D\), a nonzero constant product.

Give \(b,h\) weights \(q,1\). We claim \(\deg_{\rm wt}D\le2n\).
For a general fixed pair \(b_*,h_*\) scale the base to
\((T^q b_*,T h_*)\) and put \(t=T\tau\) in the polar chart.
The limiting equations are
\[
            \tau^q Q(w)=b_*,\qquad \tau C_1 w^k=h_*
\]
for a constant \(C_1\ne0\). Eliminating \(\tau\) gives a
quadratic in \(1/w^p\) with two simple nonzero roots for general
parameters. For each root choose a lift. The limiting Jacobian
is invertible by the elimination and simplicity, so both solutions
persist by the implicit function theorem. Their scaled \(Y/T^n\)
limits differ by the same affine test as above. Thus they give
the two distinct conjugate values of \(Y\), both \(O(T^n)\).
Their squared difference is \(4R_1^2D(T^q b_*,T h_*)\), proving
the claim since the scaled parameters were general.

As \(2n=q+1<2q\), \(D\) is at most linear in \(b\) and its
\(b\)-coefficient is at most linear in \(h\). Its restriction
to \(h=0\) is zero or a square by (20), hence constant.
If \(D\) were independent of \(b\), the leading \(Z\) values
divided by \(H^n\) would have constant squared value. But the
squared difference of the two scaled \(Y/H^n\) limits varies
with \(b_*/h_*^q\), being a nonzero multiple of the discriminant
of the quadratic in \(1/w^p\) with constant leading coefficient.
This proves (27).

### Two forms on the original plane

There are further consequences of (27). In the split case
\(d_0(0)\ne0\), \(u_0\) is a nonzero constant times \(W_0\).
The orders \(r,m\) at each contraction in (21) agree by (22).
Thus
\[
  H=U T_0,\qquad A=f(B)+\lambda T_0+T_0^2 L_0,\qquad
  f=-v_0/u_0\in\mathbb C[b],\quad \lambda\in\mathbb C^\times
                                                                    \tag{29}
\]
with \(T_0\) irreducible and \(L_0\) polynomial on the plane.
Indeed (22) gives polynomiality of \(f\). The fibre \(H=0\) on
the generic curve has just one point with finite \(A\). It is
affine. For general \(b\) its image \((f(b),b)\) avoids the
nonproper set since polynomial growth cannot equal the
nonintegral exponent \(p/q\) in PlaneCriticalScale.
The point is simple and rational over \(K\), so gives exactly
one horizontal factor of multiplicity one. The vertical factors
were exactly removed by \(U\). As \(\partial U/U\) is polynomial
(each factor divides some \(B-\beta\), so is preserved as an
ideal by \(\partial\)), we have
\(\partial T_0=Z-T_0\,\partial U/U\).
Modulo \(T_0\), \(Z^2=d_0(0)\) forces \(Z\) to be a nonzero
constant. Differentiating \(A-f(B)=T_0 L_1\) thus gives a
nonzero constant residue for \(L_1\), proving (29).

In the ramified case write \(d_0=h d_1\) and
\(\beta_*=-d_1(0)/\alpha\). Then
\[
  H=G U^2,\qquad Z=G U S,\qquad
  \alpha B+d_1(H)=G S^2,\qquad \partial H=H S                    \tag{30}
\]
for a constant multiple \(G\) of \(G_{\beta_*}\) and a polynomial
\(S\) on the plane. Indeed \(v_0=-W_0^2(\alpha b+d_1(0))/4\),
so \(H\) has exactly the vertical factors displayed, by the
order calculation in (21) and absence of an affine point over
\(h=0\) on the generic curve. Since \(G\) divides
\(\alpha B+d_1(H)\), the square equation makes \(Z/(GU)\)
polynomial. This proves (30). There must be a root of \(W_0\)
different from \(\beta_*\). Otherwise \(H\) is a constant times
an odd power of \(G\) of exponent at least three, impossible
for a function of degree two.

## Missing points on a contracted component

**Theorem PlaneContractedSheet.**
Assume (19) and the normalization (20). Write \(X=\mathbb A^2_{x,y}\),
let \(\pi:\mathcal W\to\mathbb A^2_{a,b}\) be the finite normalization in
\(L\), and view \(X\) as its open source plane. For each contraction
let \(C\) be the closure of its component in \(\mathcal W\). Write
\[
 t=b-\beta,\quad m=\operatorname{ord}_\beta W_0,\quad
 d=u_0/W_0,\quad
 Q_\beta(a)=F_h(a,\beta,0),\quad
 \lambda_\beta=-\tfrac12(u_h+d W_h)(\beta,0).
\]
Here \(d=0\) is allowed. Then \(C\) maps isomorphically to the line
\(b=\beta\). Its finite missing points, labelled by \(a\), are exactly
\[
 \begin{split}
 \{a:C(a)\notin X\}&=T_\beta\ \sqcup
    \{a:C(a)\text{ lies on an unramified omitted prime}\},\\
 T_\beta&=
 \begin{cases}
 \{\lambda_\beta\}&m>0,\\
 \{a:Q_\beta(a)=0\}&m=0 .
 \end{cases}
 \end{split}                                                     \tag{31}
\]
The set \(T_\beta\) is precisely where **this sheet** ramifies in the
surface map. For \(m>0\) it is also exactly the pole set of
\((H/t^r)|_C\) with \(r\) as in (21). The pole has order
one or two.

Thus one has to mark a lift of each intersection of the nonproper-value
curve with the line. The unlabelled intersection records where some
sheet is lost. One way to recover the marking from the
original equations is to invert \(A\) in the function field of
\(G_\beta=0\). Write the two source coordinates as reduced rational
functions \(x_\beta(a),y_\beta(a)\). Among those intersections keep
exactly the zeros of the least common denominator. Indeed the pair
extends into the affine curve at every other finite value by the
polynomial identities. Equivalently, on the finite normalization keep
the omitted points with \(H=0\) on the component dominating the line
with constant \(H=0\). A point with \(H=0\) on another component
alone does not suffice.

### A quadratic on the finite normalization

The open immersion follows from quasi-finiteness and normality by
Zariski's main theorem. Recall the
[boundary description](SIX_SHEET_BOUNDARY_BUDGET_AND_MONODROMY.md#the-weighted-boundary-identity)
from [Orevkov, Lemma 2.1](sources/orevkov-three-sheet-author-1987.pdf).
The omitted locus consists of disjoint
curves, each with at most one singular point of the ambient surface,
at the contracted end of a chain. Their images form the nonproper-value
curve. Each dominates the \(b\)-line by PlaneCriticalScale.
Every component of \(t=0\) therefore meets \(X\) and has multiplicity
one. The finite degree-one assertion for \(C\) follows from (20)
and normality of the target line. Even at an omitted point \(a\)
is a local parameter **on \(C\)**.

Consider the polynomial on the source
\[
              \mathcal M=W_0(B)V=W_0(B)/U.
\]
It is a constant times the product of \(((B-\gamma)/G_\gamma)^{m_\gamma}\)
over the roots of \(W_0\), by (21). More precisely on \(\mathcal W\)
it is regular with
\[
 \operatorname{div}\mathcal M
   =\sum_\gamma m_\gamma\bigl(\pi^*(b=\gamma)-C_\gamma\bigr)
                 +\sum_D(e_D-1)D,                               \tag{32}
\]
where \(D\) ranges over omitted primes of normal index \(e_D\).
Indeed the vertical orders follow on \(X\). On the generic \(B\)-curve
\(V=dA/(dh/Z)\) has order \(e_D-1\) at the point of \(D\), by
(18) and the unit differential on the finite chart. Here \(H\)
is integral by (20), \(Z\) by its square, and \(b\) is generically
a parameter on \(D\) by separability. This proves regularity by
normality. The map is étale off the ramified primes, also at closed
points by purity over the smooth target. Equivalently, in the
[cyclic quotient chart](KELLER_BOUNDARY_CUSP_PROFILES_AND_OREVKOV_INVARIANT.md#small-ramification-indices-at-a-contracted-endpoint)
the lifted determinant has precisely order \(e_D-1\) on the lifted
boundary. A unit determinant precludes a nontrivial quotient since
both invariant coordinates would have zero linear part. At a meeting
of \(C\) with another component of \(t=0\) the map cannot be étale.
Consequently the zeros of \(\mathcal M|_C\) are exactly the ramified points on
\(C\), and no unramified omitted prime passes through them.

To compute the restriction, write \(f_+=(f-f_0)/h\) for the four
coefficient polynomials of (20), so \(D_0=d^2\), now using \(D\)
for the discriminant factor again. Set
\[
 R=2A+u_+(B,H)-W_+(B,H)Z.
\]
Then
\[
 HR=W_0(Z-d),\qquad R(Z+d)=W_0 D_+,\qquad
 HR^2+2W_0dR=W_0^2D_+ .                                         \tag{33}
\]
For \(m>0\), \(Z|_C\) is constant and \(R|_C\) is nonconstant.
Thus \(Z|_C=-d(\beta)\) and \(R|_C=2(a-\lambda_\beta)\).
Differentiate \(2A=W_+Z-u_++W_0(Z-d)/h\) by \(Z\,d/dh\) over
\(\mathbb C(b)\), and multiply by \(2W_0\). This gives
\[
 4\mathcal M=2W_0\left(D(W_+)_h+\tfrac12 W_+D_h-Z(u_+)_h\right)
              +W_0^2 (D_+)_h-R^2 .
\]
In particular
\[
 \mathcal M|_C=
 \begin{cases}
 -(a-\lambda_\beta)^2 &m>0,\\
 -Q_\beta(a) &m=0,
 \end{cases}                                                     \tag{34}
\]
where the second line follows directly from (21).
For \(m=0\), \(d(\beta)=0\) and \(D_+(\beta,0)=0\) by the
constant and linear discriminant coefficients and the contraction.
In this case \(Q_\beta\) need not be assumed square.

For clarity, put \(j=\operatorname{ord}_\beta d\) and
\(l=\operatorname{ord}_\beta D_+(b,0)\), allowing infinity.
From the coefficient of \(h\) in the discriminant,
\[
 u_0a+v_0=W_0d\left(a+\tfrac12(u_h-dW_h)(b,0)\right)
                      -W_0^2 D_+(b,0)/4 .
\]
Hence \(r=\min(m+j,2m+l)\). For \(m>0\), divide the last
identity in (33) by \(t^r\) and restrict. The result is a nontrivial
linear combination of \(1/(a-\lambda_\beta)\) and
\(1/(a-\lambda_\beta)^2\), with the first term present exactly when
\(m+j=r\) and the second exactly when \(2m+l=r\).
In the latter case \(H=O(t^r)\) justifies replacing \(D_+(B,H)\)
by \(D_+(B,0)\) after multiplication by \(W_0^2\).
For \(m=0\) the numerator in the original residue from (20)
may have degree one. Use the full quadratic in (34) even if the
residue cancels a factor. For example, when \(d\equiv0\) the
numerator is constant and both roots, counted with their orders,
survive.

### Contact and source coordinates

**Theorem PlaneContractedPoleTest.**
At a missing point of (31) use the local cyclic cover of the finite
normalization, of order \(n\), taking \(n=1\) at a smooth point.
Let \(e\) be the normal index of the unique omitted prime there.
At a ramified point with \(m>0\) one has \(m\le n\). In particular
a smooth such point forces \(m=1\), index two and two transverse
components of the level. If \(a-a_0\) has order \(k\) on the other
component, the target branch has orders \(k,k+1\) in
\(a-a_0,b-\beta\).

No unramified puncture admits a simple pole of a polynomial source
coordinate. At a ramified puncture with \(m>0\), a simple pole of
such an \(x\) requires
\[
           (m+1)D'=n+1,\qquad e=n+D',\qquad D'\ge1 .             \tag{35}
\]
After a polynomial shear of the complementary coordinate, it then
requires
\[
                   y=c/x^2+o(x^{-2}),\qquad c\ne0.              \tag{36}
\]
On **every** puncture with a simple coordinate pole, including
\(m=0\), the coefficient of \(1/x\) after the shear is zero.
Thus the actual branches cannot furnish the nonzero shift of
[PlaneHyperbolaInversion](PLANE_CRITICAL_RESIDUE.md#boundedness-along-one-shifted-hyperbola).
The injectivity-on-a-line theorem used there applies to a whole
source line. The injection on \(C\cap X\) alone supplies no such line.

Use the end chart just cited, from Orevkov's chain and
[Popescu-Pampu, Propositions 6.2–6.3](sources/popescu-pampu-math-0506432v2.pdf).
On the smooth cover take
coordinates \(u,v\) with the lifted omitted prime \(u=0\).
The action is free off the origin and diagonal with both characters
faithful. The lifted Jacobian of \(a,t\) is \(u^{e-1}\) times a unit.
Write \(t=f g\), where \(f\) cuts out the full reduced lift of \(C\)
and \(g\) the remaining branches, since the quotient is étale off
the origin. Put \(I=(f,u)_0,\ D'=(f,g)_0\), with parentheses denoting
local intersection numbers. By (32) and (34), for \(m>0\)
\[
                     2n=(e-1)I+mD'.                             \tag{37}
\]
Indeed the cover has total degree \(n\) on the lifted curve away
from the origin. On each branch of \(f=0\) the determinant of
\(a,t\) restricts to \(g\) times the determinant of \(a,f\).

Here are details of the bound on the latter determinant. For a branch
with primitive parameter \(s\), let \(d_s\) be the order of
\(a-a_0\), where \(a_0\) is the missing value, and \(b_s\) its
multiplicity as a plane branch. Use a generic linear coordinate \(w\)
of order \(b_s\) and a complementary coordinate \(z\).
The order of \(J_{w,z}(a,f)\) there is
\(d_s-b_s+\operatorname{ord}_s f_z\) by implicit differentiation.
If \(b=\sum b_s\), then \(f_z\) has multiplicity at least \(b-1\).
Thus the order is at least \(d_s+b_s(b-2)\).
Summing and using \(\sum d_s=n\) gives
\[
                (e-1)I\ge D'+n-1 ,
\]
with equality only for a single smooth lift. Also \(D'>0\).
Otherwise \(t=f\), and the fibre germ downstairs is just the
reduced smooth line \(C\). In the local ring the maximal ideal is
then generated by \(t,a-a_0\), giving a smooth point and an étale map.
For reducedness here, a Cartier curve in a normal surface has no
embedded points and this fibre is generically reduced.
Together with (37) this gives \((m+1)D'\le n+1\).
For \(n=1\) we get \(D'=1,\ e=2,\ I=1\).
In coordinates \(f,g\) with \(t=fg\) we have
\(a-a_0=c g+d f^k+\cdots\), with \(cd\ne0\) and remaining terms
of weight greater than \(k\) for weights \(1,k\).
The critical curve \(f a_f-g a_g=0\) therefore has
\(g=(kd/c)f^k+\cdots\), yielding the stated orders. They are
coprime, so this is a primitive parametrization even when \(k>1\).

For a polynomial source coordinate \(x\), all finite lines \(x=c\)
are disjoint from the boundary even after closure in \(\mathcal W\).
Indeed the restriction of \((A,B)\) to the line is finite onto its
image since at least one polynomial on the line is nonconstant.
The line is then closed in \(\mathcal W\) by finiteness over the
target. Thus locally on the cover, a coordinate with a pole on
\(C\) is \(u^{-d}\) times a unit, \(d>0\), by factorization and
the single boundary branch. Invariance gives \(n\mid d\).
Summing orders along the lifted branches, a simple pole on \(C\) requires \(dI=n\), hence \(d=n,\ I=1\).
For \(e=1\) the quotient is smooth and this contradicts
[PlaneSimplePolarPrime](PLANE_CRITICAL_RESIDUE.md#a-limitation-at-finite-target-values).
Otherwise the lift of \(C\) is smooth transverse, so its branch
contributes exactly \(n-1\) to \(J(a,f)\). Thus \(e=n+D'\)
and (37) gives (35) for \(m>0\).

Absorb the unit equivariantly to make \(x=u^{-n}\), choosing the
local root of an invariant unit, and straighten \(C\) to \(v=0\)
by subtracting its equivariant graph. The area identity gives
\(y_v=u^{n+e-1}\) times a unit, as the only possible poles of
\(y\) are along \(u=0\). On \(v=0\) the expansion of \(y\) is in
powers of \(u^n=1/x\). Subtract its polynomial part in \(x\).
The residue of \(y\,dx\) vanishes by
[PlaneCriticalResidue](PLANE_CRITICAL_RESIDUE.md#the-weighted-equation),
or directly by integrating the closed form
\(A\,dB+J(A,B)y\,dx\) on the plane and restricting to \(B=\beta\).
This gives zero coefficient of \(1/x\) in all cases.
For \(m>0\), \(2n<n+e\le3n\) by (35).
The same bound holds at a simple root for \(m=0\), since then
\(e-1=n\) by (32) and \(I=1\).
If the coefficient of \(u^{2n}\) vanished too, \(y/u^{n+e}\)
would be regular with nonzero \(v\)-derivative. Its zero graph
need not pass through the origin when \(n+e=3n\). Instead use
the substitution \(x=u^{-n},\ y=u^{n+e}w\). The Laurent polynomials
\(A,B\) in this substitution have no negative powers of \(u\),
since their pullbacks are regular and the limiting \(w\) varies
over an open set. Taking \(w=0\) makes both polynomials bounded on
the line \(y=0\) at infinity, which contradicts the Jacobian.
This proves (36).

### Deciding the simple-pole question on a specified branch

There is a finite test on the two rational functions following (31).
Count a bounded coordinate as having pole order zero. While both
orders are positive and one divides the other, subtract a scalar
multiple of the appropriate power of the smaller coordinate from the
larger to cancel its leading term. This is a polynomial automorphism
and the sum of orders drops. At least one pole always remains.
A simple coordinate pole exists if and only if a positive order
at termination is one.

Here is why the test covers arbitrary polynomial coordinate changes.
Use [Chau, Division Lemma, §§2–3](sources/chau-jung-theorem-math-0408077.pdf).
For an automorphism, when the larger total degree exceeds one,
the highest forms are proportional powers by the Jacobian identity,
and degree division permits subtraction as above for **total degrees**.
Repeat on that side until it is smaller than the other side or the
pair is affine. Reversing the operations, any chosen nonlinear
coordinate is obtained starting with an affine pair and repeatedly
replacing the older entry by itself plus a polynomial of degree
at least two in the newer one. A linear cancellation of equal top
degrees, if needed, occurs first in the reduction and so can be
handled by a final linear combination. More explicitly, after the
initial equal-degree cancellation each block starts with strict
inequality, includes any cancellation at equality, and has degree
at least two.

At terminal pole orders \(r>s\), either \(s=0\) or \(s\nmid r\).
In an affine pair the two orders are \(r,r\) or \(r,s\) in some
order. A nonlinear step with newer order \(r\) strictly increases
the maximum. With newer order \(s\) there is no tie between \(r\)
and a positive multiple of \(s\), so the new entry has order at
least \(r\), strictly larger than \(s\). All further steps strictly
increase the maximum. A final affine change cannot give a smaller
positive order. This proves the test.

For a local check take the smooth finite germ
\[
 a=v,\quad b=u^2-v^2,\quad h=u+v,\quad C:\ u=-v.
\]
Here \(h(h-2a)=b\), and \(h/b\) on \(C\) has residue \(-1/(2a)\).
The critical curve \(u=0\) maps to \(b=-a^2\).
Both Laurent substitutions
\[
   (x,y)=(u^{-1},u^2+u^3v),\qquad (x,y)=(u^{-2},u^3+u^4v)
\]
give \(da\wedge db\) a nonzero constant ratio to \(dx\wedge dy\)
by differentiation. The first has a simple pole, the second has
terminal orders \(2,0\) on \(C\). Thus even the nodal crossing,
the residue and the area identity together do not force a simple
coordinate pole locally. These are local substitutions only. They
do not assert polynomial descent of the target functions or the
existence of a Keller counterexample.

## Counting the boundary in the single group

**Corollary PlaneSingleGroupBoundary.**
In (27) let \(s\) be the number of **distinct** roots of \(W_0\).
In the split case (29) there are exactly \(s\) omitted primes.
In the ramified case (30) the number of omitted primes
is the number of distinct roots different from \(\beta_*\).

At every root of multiplicity \(m>0\) other than the special
\(\beta_*\) of (30), the point (31) has
\[
                            n=m,\qquad e=m+1 .                   \tag{38}
\]
If \(\beta_*\) itself is a root of multiplicity \(m>0\), it has
\[
                          n=2m+1,\qquad e=2m+3 .                 \tag{39}
\]
In this last case at least **two other roots must be simple** and
two simple roots must meet the same index-two omitted prime.
Thus (30) with \(W_0(\beta_*)=0\) requires \(k\ge7\).
In either form, when there is only one omitted prime, every
contracted component with \(m>0\) is a once-punctured affine line.
At nine sheets these tests would force a unique prime of index
two and one puncture on the component at the root of \(W_0\).
The [punctured-line test](PLANE_PUNCTURED_LINE_COMPONENTS.md#the-single-omitted-prime)
rules out that single group.
In (30) with \(W_0(\beta_*)\ne0\) the extra contraction at
\(\beta_*\) uses the \(m=0\) rule of (31).

First, on \(h\ne0\) equation (27) expresses \(b\) in \(h,Z\)
and (20) expresses \(a\) there. Hence the open part of
\(\mathcal W\) is exactly \(\operatorname{Spec}\mathbb C[h,h^{-1},Z]\).
Indeed this ring contains \(\mathbb C[a,b]\) and is integrally
closed in \(L\), and its generators are in the localized normalization.
No omitted prime lies in \(H=0\). Over the generic \(b\) the only
possible finite point is the split horizontal section, which meets
\(X\) by (29). There is no vertical omitted prime. Thus the
components of \(H=0\) in \(\mathcal W\) are the contracted lines
and, only in (29), that horizontal section.

The divisor class group of \(\mathcal W\) is free on the omitted
primes, since restriction to \(X\) kills all classes and a relation
would restrict to a unit there, hence a constant. Applying the
same argument to \(h\ne0\), its factorial coordinate ring has
units precisely the constants times powers of \(h\). Thus the rank
is the number of components of \(H=0\) minus one. This proves both
counts without assuming smoothness.

### Local models at the forced point

At a root in (38) take a coordinate \(w\) on the double surface
at the pole section. In (29) use \(w=h\) on the sheet \(Z=-d\)
at \(h=0\). In (30) away from \(\beta_*\) use \(w=Z\), since
\(h=Z^2/(\alpha b+d_1(h))\) with unit denominator.
In both cases
\[
           a=L(t,w)+t^m K(t,w)/w,\qquad K(0,0)\ne0
\]
with holomorphic coefficients, by (33). Thus the finite model at the
point is \(w y=t^m\) with \(y=(a-L)/K\), the forced point being
\(w=y=t=0\). This is already normal, as is seen on the cyclic cover
\(w=u^m,\ y=v^m,\ t=uv\) with opposite weights. To justify use of
the model, the finite hypersurface (20) in \(a,b,h\) has normalization
\(\mathcal W\). Adjoining \(Z\) is finite birational and the displayed
chart is the closure of its open part \(w\ne0\), by the irreducible
equation \(wy=t^m\). The coordinate \(Z\) is fixed on \(C\)
by (33). Thus normalization gives precisely this germ.
The lifted determinant of \(a,t\) has multiplicity \(m\), since
\(a=L(uv,u^m)+v^m K(uv,u^m)\) and the coefficient of \(v^m\)
in the determinant is nonzero. Its only zero curve is the smooth
lift of the boundary, proving (38).

For (39) put \(n=2m+1,\ \tau=\alpha b+d_1(h)\).
Then \(Z^2=h\tau\). Replacing \(W_0(b)\) in \(W_0(b)Z/h\) by
\(W_0((\tau-d_1(0))/\alpha)\) changes it by a holomorphic multiple
of \(Z\). Consequently
\[
        a=L(b,h)+Z L_1(b,h)+K(\tau)y,\qquad
                  y=\tau^m Z/h,\quad K(0)\ne0.
\]
Use the cover
\[
             h=u^n,\qquad \tau=uv^2,\qquad
             Z=u^{m+1}v,\qquad y=v^n .
\]
Its quotient with weights \((-2,1)\) modulo \(n\) gives the
normalization. In fact the extension is finite by the two pure
powers, and the invariant field is generated by the displayed
monomials since adjoining \(u\) recovers \(v\) and has degree
at most \(n\). The same description holds for analytic germs by
grouping convergent series by exponents modulo \(n\).
The chart covers the closure from \(h\ne0\), since there one
can take any \(n\)-th root of \(h\) and solve for \(v\).
The action is free off zero. The order of this small cyclic
quotient is intrinsic, for its punctured ball has simply connected
cover the punctured ball upstairs. The lift of \(C\) is \(u=0\).

On \(u=0\) the determinant of \(a,b\) is a nonzero constant
times \(v^{n+1}\) by differentiation. Its multiplicity at the
origin exceeds \(m+1\). Indeed \(dL\wedge db\) has coefficient
of order at least \(n+1\) from \(dh\wedge d\tau\), the term
with \(Z\) gives order at least \(m+3\), and the \(y\)-term gives
order at least \(n+1\). Since it is a unit times the
\((e-1)\)-st power of the smooth lifted boundary equation,
\(e-1\) divides \(n+1\) and exceeds \((n+1)/2\). This proves (39).

Finally each omitted prime has at most one singular point of
\(\mathcal W\). Hence the distinct singular points in (38) and (39)
use distinct primes, all of index at least three. In (39) the
count is \(s-1\) for \(s\) forced points. A repetition must
therefore occur among the smooth points of (38), proving the claim
by \(M=(k-1)/2\). With one prime the absence of further punctures
for \(m>0\) follows directly from (31).

### The image branch in (38)

There is more information than the normal index. For some \(j\ge2\)
the branch of the nonproper-value curve in (38) has a primitive
parametrization of orders
\[
                        (j,mj-1)                                 \tag{40}
\]
in \(t,a-P(t)\) for a polynomial \(P\). Thus the intersection
multiplicity with the level line is \(j\). In particular every
multiple root in (38) forces a singular image branch.

Indeed change \(w\) to \(w/K(t,w)\) in the model for (38), so that
\(a=t^m/w+L(t,w)\) with a new holomorphic \(L\). The lifted boundary
is transverse to the lift of \(C\), since the determinant on \(u=0\)
has order \(m=e-1\). Hence \(w\) is a parameter on the boundary
downstairs. The image of the boundary on the double surface is
\(t=T(w)\) with \(T(0)=0\), and \(T\) is nonconstant since this
prime dominates the \(b\)-line. Away from \(w=0\) the critical
equation has order \(m\) precisely on this graph. Thus
\[
          t^m-w^2 L_w(t,w)=E(t,w)(t-T(w))^m,\quad E(t,0)=1
\]
with \(E\) a unit.
Indeed the left side has no additional factor \(w\), and no other
zero curve can pass through the origin. To check the last point,
a zero branch with \(w\ne0\) has \(t^m/w=wL_w\to0\), so lifts to
the very point considered on the finite model. Comparing the
coefficient of \(w\) gives \(T'(0)=0\).
Write \(T(w)=c w^j+\cdots\) with \(c\ne0,\ j\ge2\).
Integration at fixed \(t\), followed by \(t=T(w)\), gives
\[
 a-L(t,0)=c^m w^{mj-1}
 \left[1+\int_0^1\frac{1-(1-z^j)^m}{z^2}\,dz\right]+O(w^{mj}).
\]
In fact the initial part of \(w^2L_w\) for weights \(j,1\)
on \(t,w\) is \(t^m-(t-cw^j)^m\). Divide by \(w^2\) and integrate
its polynomial terms from zero to \(w\). Higher weights contribute
only to the error. The bracket is positive. Taking \(P\) to be
the Taylor polynomial through degree \(m-1\) of \(L(t,0)\) proves
(40), including primitivity by coprimality.

## What is left

**Open question PlaneFirstExcessExclusion.**
Can one exclude \(N=2p+1\) for every reduced ratio \(p/q\) with
\(p>q\ge2\)?

At seven sheets only the two-group row with \(p=3,c=1\)
survives these tests, with \(g=1\) and \(W_0\) linear.
For the single group with a single omitted prime,
[PlaneSinglePrimeGraphs](PLANE_PUNCTURED_LINE_COMPONENTS.md#the-single-omitted-prime)
and [PlanePuncturedReciprocalForms](PLANE_PUNCTURED_LINE_COMPONENTS.md#exact-remaining-polynomial-problems)
leave only \(k=3\) with \(j=(q-1)/2\ge8,\ 3\nmid j\), or
\(k=5\) with \(j\ge2\). In particular the single group at nine
sheets is excluded. The derivation of (26)–(40) uses none of
these further tests. For two groups one must still
allow singular centres of the double surface. The restrictions on
a simple source pole do not prove that one exists globally, and even
such a pole misses the nonzero shift. These checks do not assert
existence. The first excess would be excluded by ruling out (29) and (30)
in the single group and the vertical factors (21) in the two-group
row, or by obtaining contradictory lower genus bounds. Even in (27) the
birational coordinates \(H,Z\) need not be polynomial coordinates
of the plane. For larger excess the denominator can have higher
multiplicity or several factors, so the monic quadratic residue
of \(F_h\) at a contraction needs a replacement.
