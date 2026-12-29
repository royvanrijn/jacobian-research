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

The unconditional exclusion of the two configurations remains open.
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

### What is left

**Open question PlaneFirstExcessExclusion.**
Can one exclude \(N=2p+1\) for every reduced ratio \(p/q\) with
\(p>q\ge2\)?

At seven sheets only the two-group row with \(p=3,c=1\)
survives these tests, with \(g=1\) and \(W_0\) linear.
At nine sheets the single-group case \(p=4,q=k=3\) also
forces \(g=1\) and \(W_0\) linear. These checks do not assert
existence. The first excess would be excluded by ruling out (29) and (30)
in the single group and the vertical factors (21) in the two-group
row, or by obtaining contradictory lower genus bounds. Even in (27) the
birational coordinates \(H,Z\) need not be polynomial coordinates
of the plane. For larger excess the denominator can have higher
multiplicity or several factors, so the monic quadratic residue
of \(F_h\) at a contraction needs a replacement.
