# One private side of degree two or one

Let \(a,b\) be distinct nonnegative integer columns of any finite
length. Discard equal rows and orient so that every remaining
\(a_i>0\). Put \(d_i=b_i-a_i\) and
\[
 P=\sum_{b_i=0}a_i,\qquad S=\sum_{b_i>0}d_i^2/\max(a_i,b_i),
 \qquad Q_m(z)=\sum_{k=0}^m\binom mk\prod_i(ma_i+kd_i)!\,z^k.
\]
We call the rows with \(b_i>0\) shared. No condition on the
difference of total degrees is needed.

**Theorem.** For \(P=2\), the roots of \(Q_n,Q_{n+1}\) have disjoint
arguments for every \(n\ge1\). For \(P=1\) this holds for
\(n\le13\) and in the following ranges.

| Starting order \(n\) | Sufficient \(S\) |
| --- | --- |
| \(14\le n<100\) | \(S\ge6\) |
| \(100\le n<500\) | \(S\ge5\) |
| \(500\le n<5000\) | \(S\ge4\) |
| \(n\ge5000\) | \(S\ge3\) |

Independent positive rescalings are allowed. Thus the original
polynomials are coprime over any characteristic-zero field by
a rational Bézout identity. This proves the two-moment assertion
for arbitrary nonzero coefficients on these supports.

The coprimality reduction of [Edo and van den Essen, §3](https://arxiv.org/pdf/1304.3956)
has two special support cases in Proposition 3.5. [Rocks, §3.4](https://people.math.sc.edu/rocks/BradyRocksSFC2015.pdf)
treats the multivariate formulation and proves the constant
plus a square in Theorem 3.24. Here the shared rows can vary
in both directions with arbitrary multiplicities.

## The new interlacing ranges

Use the [normalization of the exponential split](MULTIVARIATE_PRIVATE_TWO_LOG_SPLIT.md#normalization-and-strategy),
\[
 H_m(z)=\sum c_{m,k}z^k,\qquad
 c_{m,k}=\binom mk e^{-\tau k(m-k)/(2m)}
 \prod_i\frac{(ma_i+kd_i)!}{(ma_i)!^{1-k/m}(mb_i)!^{k/m}} .
\]
Set \(\sigma=S+\tau\) and \(X=\tau+\sum_{\rm sh} d_i^2/a_i\),
with common \(\tau\ge0\). The ordinary case takes \(\tau=0\).

**Theorem (interlacing).** For \(N=n+1\) the normalized polynomials
have simple roots strictly interlacing in argument in \((0,2\pi)\),
beginning and ending with order \(N\), in the following ranges.

* \(P=2,\ 14\le n<100,\ 1/12\le\sigma\le5\).
* \(P=1,\ n\ge14,\ s\le\sigma\le15/2\), where \(s\) is the
  threshold in the table for that \(n\).

This includes countably many shared rows. The
[previous split](MULTIVARIATE_PRIVATE_TWO_LOG_SPLIT.md) covers
the rest of \(P=2,\ n\ge14,\ \sigma\le5\). For ordinary columns
apply also [weighted curvature ten](MULTIVARIATE_WEIGHTED_CURVATURE_TEN.md)
above the two upper caps, and the [short orders](MULTIVARIATE_ONE_PRIVATE_ENTROPY_THIRTEEN.md#matching-the-long-phase-hypotheses)
and [terminal fourteen](MULTIVARIATE_TERMINAL_FOURTEEN_ALL_PROFILES.md)
for \(n\le13\). This gives the first theorem.

We first take finite lists. Three estimates make the argument work.
On a sector about the positive ray we can use a larger inner radius.
On its complement the angle itself pays for the comparison of phases.
For the remaining short orders at degree two, two Taylor coefficients
of the shared log loss control the perturbation on root disks. At
degree one the last few coefficients have geometric size even for
large orders. A common linear multiplier cancels their leading part.

## Common coefficient estimates

For either \(m=n,N\), put \(h=1/m,\ U_m=c_{m,1}/m\),
\(T_m=h\log H_m\) formally and \(\mathcal E=z\partial_z\). As in
[the positive logarithm recurrence](MULTIVARIATE_PRIVATE_TWO_LOG_SPLIT.md#a-positive-logarithm-through-the-full-degree),
\[
 C=\mathcal E T_m=zU_m G_h(h\mathcal E+C)1\pmod{z^{m+1}}.        \tag{1}
\]
For \(P=2\) take the same \(G_h\) as there. For \(P=1\) remove
its private inverse factor, since the binomial numerator cancels
the entire private falling product. In both cases the shared part
is \(e^{\tau w}\) times

* \(1+\delta w,\ \delta=(d_i/a_i)/(1+lh/a_i)\), for \(d_i>0\)
  and \(1\le l\le d_i\),
* \((1-\delta w)^{-1},\ \delta=(|d_i|/a_i)/(1-lh/a_i)\),
  for \(d_i<0\) and \(0\le l<|d_i|\).

Indeed \((k+1)c_{m,k+1}=mU_m G_h(kh)c_{m,k}\). All the coefficients
of \(T_m\) through \(m\) are nonnegative. At any \(j\le m\), positivity
in \(h\mathcal E H_m=C H_m\) gives the useful shift
\[
 [z^j]T_m\le\frac{i+j}{mj}\frac{c_{m,i+j}}{c_{m,i}},
                  \qquad i\ge0,\quad i+j\le m .                 \tag{2}
\]

### Low degrees and changes of order

Let \(A\le n,\ x\le X\le y,\ h_0=1/A\). Bound all positive
\(d_i/a_i\) by \(b\) and all negative-gap magnitudes \(|d_i|/a_i\)
by \(q\le1\). For \(P=1\) use \(b=8,\ q=1\). In fact \(d_i/a_i>8\)
would imply \(d_i\ge9\) and \(d_i^2/(a_i+d_i)>8\).
Also \(X\le72\) since
\[
 V=\tau+\sum_{\rm sh}d_i^2/\min(a_i,b_i)\le\sigma(\sigma+2)
\]
by the [row estimate](MULTIVARIATE_WEIGHTED_CURVATURE_TEN.md#a-directed-estimate-using-the-actual-first-coefficient)
(or use \(d/\ell\le1+d^2/(\ell+d)\) for positive gap magnitude
\(d\) and smaller entry \(\ell\)).

For \(P=2\) use
\[
 U_*=\frac{(A!)^{2/A}}{A^2}\exp\left(
 -\frac{(1-h_0)(1-h_0/2)x}{2(1+(1+h_0)b/3)}\right).
\]
For \(P=1\), writing \(C_A=(1+\tfrac12\log A)/A\), take
\[
 U_*=\exp\left(C_A-1-\frac{1-h_0}2
 \left[s+(x-s)\frac{2-4h_0}{3+(1+h_0)\sqrt x}\right]\right).
\]
These bound \(U_m\) by the [first coefficient estimate](MULTIVARIATE_PRIVATE_TWO_LOG_SPLIT.md#low-log-coefficients-and-their-variation)
with the stated slope cap, and [directed loss (1)](MULTIVARIATE_WEIGHTED_CURVATURE_TEN.md#a-directed-estimate-using-the-actual-first-coefficient)
at \(k=1\), respectively. The same proofs for real \(n\le m\le N\)
give, with \(\lambda_n=3+\log(n+1)+11y/10\),
\[
 0\le -m^2(\log U_m)'\le
 \begin{cases}
  2+\log m+1/(2(1-1/m))+11y/10 & (P=2),\\
  1+\tfrac12\log m+11y/10 &(P=1).
 \end{cases}
\]

In (1) use \(U_*\) and the model
\[
 G^*_h(w)=(1-w/(1-h/2))^{1-P}
                   (1-qw/(1-qh))^{-y/q}.                       \tag{3}
\]
Denote its log coefficients by \(t_j\) at \(h=h_0\) and put
\(v_j=h_0\partial_h t_j\) at fixed \(U_*\). For the selected
degrees the replay checks \((j+1)h_0<1\). Then
\[
 0\le[z^j]T_m\le t_j,\qquad
 N|[z^j](T_N-T_n)|\le v_j+\lambda_A j t_j/A.                    \tag{4}
\]

Here it matters that (3) uses \(q\) even if \(b>q\).
In the positive series for (1) each term has the form
\(cU_m^j h^p\prod\delta_f^{e_f}\) with
\(\sum e_f=j-1+p\), as in [the degree count](MULTIVARIATE_PRIVATE_TWO_LOG_SPLIT.md#a-positive-logarithm-through-the-full-degree).
For the decreasing rows, including the private factor separately,
use coefficientwise majorization in \(h,w\), bounding \(l/a_i\)
by \(q\) in the shared denominators. For increasing rows freeze
each slope at its current value and majorize the linear factors by
exponentials with slopes \(d_i/a_i\). Summing the resulting log
bounds gives (3), including the Gaussian. This also majorizes the
\(h\)-derivative with increasing-row slopes frozen.

To see why this suffices, multiply the order derivative by \(m^2\).
The decreasing contributions to each term are bounded by the
frozen-slope derivative in \(h\) and the cost of \(U_m^j\).
In the opposite direction the increasing slopes cost at most
\(b(j-1+p)\) times the term, but the explicit \(h^p\) subtracts
\(mp\), and \(m\ge b\). Thus the positive derivative costs at
most \(bj\) times the term. Take the larger of the two bounds,
using \(\lambda_n\ge b\), and integrate with \(N\int_n^N m^{-2}dm=1/n\).
More explicitly, a monomial of power \(p'\) in the frozen
majorant contributes \(p'h^{p'-1}\) to the derivative in \(h\),
bounded by \(p'h_0^{p'-1}\). For the \(U\) term use the decrease
of \(\lambda_n/n\). This proves (4). The convergent positive
series justify the differentiation through each selected degree.

The checker evaluates (3) via
\(M_0=1,\ M_{l+1}=M_l U_*G_h^*(lh)/(h(l+1))\).
Use \(h\log M\) and its derivative as in
[the model evaluation](MULTIVARIATE_PRIVATE_TWO_LOG_SPLIT.md#low-log-coefficients-and-their-variation).
Any additional bound \(z_j\) from (2) valid at both orders allows
taking the minimum with \(z_j\) for the value and with \(Nz_j\)
for its adjacent bound, by nonnegativity.

## Two sectors for the finite orders

Write \(T_{m,K}=[T_m]_{\le K}\), with common \(K<n\), and set
\[
 H_m=e^{mT_{m,K}}+z^m L_m,\qquad
 J_m=T_{m,K}-m^{-1}\log L_m .
\]
Use the [Laurent norms and phase argument](MULTIVARIATE_PRIVATE_TWO_LOG_SPLIT.md#splitting-off-an-exponential)
on \(r\le |z|\le R,\ r<1<R\). A triple records the absolute sums
with weights \(\max(r^j,R^j)(1,|j|,j^2)\).
Let \(t(z)\) majorize the heads, \(t_0,t_1,t_2\) now denoting
the triple of its evaluations at \(R\), and \(a_0,a_1\) the
first two bounds for \(N(T_{N,K}-T_{n,K})\).

Take a triple \(e_0,e_1,e_2\) bounding **each** of \(L_m-1\)
and \(L_N-L_n\). At degree \(-l<0\), the coefficients of
\(L_m-1\) lie between zero and \(c_{m,m-l}\) for \(l<m-K\)
and vanish otherwise. This follows by positivity in (1) through
degree \(m\). Hence take the maximum of the two bounds at each
index, also for the difference. At nonnegative degrees sum
the two triples for \(z^{-m}e^{mt}\) restricted to those
degrees, by [the exponential tail subtraction](MULTIVARIATE_PRIVATE_TWO_LOG_SPLIT.md#replay-of-the-annular-tests)
(equivalently subtract the terms of index below \(m\) in the
exponential from its full shifted triple).

Check \(e_0<1\). With \(u=(1-e_0)^{-1}\) put
\[
 g_0=\log u,\quad g_1=ue_1,\quad g_2=ue_2+g_1^2,\quad
 F=t_1+g_1/n,\quad G=t_2+g_2/n,
\]
\[
 A_0=a_0+g_0/n+ue_0,\qquad
 A_1=a_1+g_1/n+u(e_1+g_1e_0).
\]
Here \(g\) bounds the log by its series. Integrating the log
derivative along the segment from \(L_n\) to \(L_N\) gives the
last summands in \(A_0,A_1\), since the inverse along the segment
has mass at most \(u\) and first norm at most \(ug_1\).
Thus \(A_0,A_1\) bound the first two norms of \(N(J_N-J_n)\).

In both sectors check \(F<1\) and write \(D=A_0/(1-F)\).
For \(0\le\theta\le\pi/3\) check
\[
 t(r)-r[z]t+g_0/n<-\log r,\quad t_0+g_0/n<\log R,\quad
                         F+A_1+GD<1 .                          \tag{5}
\]
For \(\pi/3\le\theta\le\pi\) check
\[
 t(r)+g_0/n<-\log r,\quad t_0-R[z]t/2+g_0/n<\log R,\quad
                     t_0+g_0/n+A_0+FD<\pi/3 .                  \tag{6}
\]
Indeed the linear term in the actual head has nonnegative real
part on the first sector and contributes at most \(R[z]t/2\)
at the outer radius on the second. These tests give the unique
solution \(u_m=\Re J_m(e^{u_m+i\theta})\) between the log radii
and \(|u_N-u_n|\le D/N\). At the common angle the two annuli
overlap at radius one. The log series agree there and the radial
derivative bound gives uniqueness throughout the union.

The increasing phases \(b_m=m(\theta-\Im J_m(e^{u_m+i\theta}))\)
give the roots at odd multiples of \(\pi\). In (5) use
\(|\sin(j\theta)|\le |j|\theta\) to bound
\(|b_N-b_n-\theta|\) by \((F+A_1+GD)\theta\). In (6) use
absolute values to bound it by \(t_0+g_0/n+A_0+FD\).
In both cases \(0<b_N-b_n<2\pi\) for \(0<\theta\le\pi\).
Conjugation completes the interlacing argument.

### Degree one through starting order 499

Take \(A=n,\ K=\lfloor .54n\rfloor\) and \(s=6\) or \(5\)
as in the table. Use (4) through \(K\), taking the maximum
at each degree over closed \(X\)-intervals from \(s\) to 72.
In quarter units, from \(l=4s\) increase by
\(\max(1,\lfloor l/12\rfloor)\), clipping the last interval at 288.
The raw bound on \(c_{m,j}\) in both orientations of the shared
product is
\[
 \frac{(m!)^{j/m}}{j!}\exp(-s j(m-j)/(2m))
\]
when \(j\) is indexed from the private side. Indeed the private
factor cancels the falling numerator and the shared chord bound
applies from the nearer endpoint. Use this at \(j=m-l\) for
the negative degrees and in (2) with \(i=0\) for the heads.
The two tests (5)–(6) pass on every order in this range.

### Degree two and the shifted ratio

Here \(X\le30\) and \(|d_i|/\max(a_i,b_i)\le5/6\) on shared
rows. Indeed a gap larger than five times the smaller exponent
would contribute more than five to \(S\). We take \(A=n\).
In a box with positive slope cap \(B\) put \(b=\min(B,y)\),
\(q=\min(5/6,y)\). For the final class with **all** absolute
slopes at most \(1/2\), decrease \(q\) also to at most \(1/2\).
Every individual absolute slope is at most \(X\).

For shared factors, the negative normalized log at index \(mw\)
is an integral of curvature against
\(G_w(u)=\min(w,u)(1-\max(w,u))\), by the
[Gamma chord identity](MULTIVARIATE_ORIENTED_ENDPOINT_PRODUCT_CRITERION.md#a-gamma-chord-bound-in-both-orientations).
Including the Gaussian, this curvature lies between
\(X(1-1/(2m))/(1+bu)\) and \(X/(1-u)\), by
\(1-t/2\le t/(e^t-1)\le1\) and \(a_i+d_i u\ge1\).
For a shift in (2) put \(a=i/m,\ w=j/m,\ v=a+w,\ c=a/(1-w)\).
The kernel \(G_v-G_a\) is a positive triangle on \([c,1]\)
with peak at \(v\), and a negative triangle on \([0,c]\)
with trough at \(a\). Their unsigned areas are
\(p=w(1-v)^2/(2(1-w))\) and \(d=wa^2/(2(1-w))\).
Jensen on the positive part and the upper bound on the negative
part give a shared ratio at most
\[
 \exp\left(-mx\left[\frac{p(1-1/(2m))}{1+b(1+v+c)/3}
                         -\frac d{1-c}\right]\right)            \tag{7}
\]
whenever the bracket is positive. For \(i=0\) this also bounds the
shared part of every interior coefficient. Multiply by the larger
of the two private ratios, computed from the exact normalized
binomial times one square or two private units. For the unshifted
coefficients two units dominate by [private convexity](MULTIVARIATE_ONE_PRIVATE_ENTROPY_THIRTEEN.md#the-private-factorial-estimates).

Use (4) and (2) through \(\lfloor .75n\rfloor\), trying shift zero
and the integer parts of \((m-j)/d'\) for \(d'=8,5,4,3\) when
admissible. The checker accepts a box if it finds a common
\(K\) from \(\lfloor n/3\rfloor\) to \(\lfloor .75n\rfloor\)
satisfying (5) and (6). The search order and trial radii affect
only which strict certificate is used.

### Coverage by slope classes

The routine `cutoffs` starts at \(X=30\) and descends in
closed rational intervals. For successive caps and floors use
\[
 (5,16),\quad (3,9),\quad(2,4),\quad(1,1),\quad(1/2,1/12).
\]
Each floor through the fourth is justified by
\(d_i^2/a_i=a_i(d_i/a_i)^2\) and integrality. More explicitly
\(d_i/a_i>3,2,1\) forces \(d_i\ge4,3,2\), respectively.
A slope of absolute value \(>1/2\) costs at least one, since a
unit gap would require \(a_i=1\) and a larger gap already costs
more than one. The first cap holds throughout. The last class is
the class with all absolute slopes \(\le1/2\).

At each step the checker tries widths
\(\max(3,\lfloor6X_{\rm hi}\rfloor)/(80d')\) for \(d'=1,2,4\),
clipped at the floor. If none pass, it records the current
upper endpoint for the uncovered part of that class. In either
case the next class starts where the previous one stopped.
The first two classes always reach their floors. For the others
the following disk computation covers everything below the
recorded endpoint, with equality already covered by the previous
closed intervals. If a class reaches its floor, there is no
remainder for that class.

## Root disks with two shared parameters

For a remaining bound \(X<M\), retain every shared row with
\(|d|/a>1/2\). Its cost \(d^2/a<M\) gives \(a<4M,\ |d|<2M\).
Enumerate multisets in fixed order with repetitions and sum of
costs below \(M\). For cap two keep the lists containing a
positive \(d>a\), for cap one the nonempty lists without such
a row, and for the final class only the empty list.
Let \(L\) be the unused budget and \(X_0\le L\) the remaining
directed curvature, including \(\tau\).

For the remaining product write the log divided by \(m\) at
\(k=mw\) as
\[
 f_m(w)=\sum_{l\ge2} f_{m,l}(w^l-w)=-w(1-w)\sum_{j\ge0} h_{m,j}w^j.
\]
Thus \(h_{m,j}=\sum_{l\ge j+2} f_{m,l}\). The
[polygamma bounds](MULTIVARIATE_ONE_PRIVATE_CANCELLED_GAMMA_BUDGET.md#cancellation-and-the-derivative-bounds)
give
\[
 |h_{m,j}|\le X_0 A_j,\qquad
 A_j=\sum_{k\ge j}\frac{2^{-k}}{(k+1)(k+2)},\qquad A_0=2-2\log2.
\]
Indeed a shared row contributes at most
\((d^2/a)(|d|/a)^{l-2}/(l(l-1))\) to \(|f_{m,l}|\).
Even-indexed \(h_{m,j}\) are nonnegative. For negative gaps
all terms are positive. For positive gaps the polygamma series
alternates starting positive at \(l=j+2\), with consecutive
absolute ratios at most \(1/2\) by the series of inverse powers
at \(1+ma\). All expansions converge absolutely at \(w=1\).

The two parameters \(u=h_{n,0}, v=h_{n,1}\) satisfy
\[
 0\le u\le5L/8,\quad |v|\le u/4,\qquad
 (1-1/(4n))X_0/2\le u-v=f_{n,2}\le X_0/2.                     \tag{8}
\]
Indeed every remaining ordinary row has \(a\ge2\).
Use the Gamma lower curvature at zero for \(f_{n,2}\), and
integrate curvature against \(1-w\) to obtain
\(u\ge(1-1/(2n))X_0/(2(1+1/6))\) by Jensen.
Together with \(u\le A_0 X_0\) these give (8) for \(n\ge14\).
Also for \(j=0,1\),
\[
 |h_{N,j}-h_{n,j}|\le X_0/(4nN).                               \tag{9}
\]
By the [order derivative of curvature](MULTIVARIATE_ABSOLUTE_CURVATURE_15.md#exact-derivative-at-a-positive-start)
its derivative is nonnegative and at most
\(X_0/(4m^2(1-w/2)^2)\). Integrate against \(1-w\), whose
weighted integral with \((1-w/2)^{-2}\) is \(4\log2-2<1\).
The derivative of \(f_{m,2}\) is also in \([0,X_0/(4m^2)]\).
Take the difference of these two nonnegative derivatives for \(j=1\).

### Newton difference calculation

Cover (8) in rectangles \([a,b]\times[c,d]\). Take
\(Z=\min(L,2(b-c)/(1-1/(4n)))\) so \(X_0\le Z\).
For both orders model the series of \(h\)'s by the midpoint
values for indices zero and one and \(ZA_j/2\) at \(j=2,4,6\),
zero otherwise. The polynomial \(P_m\) uses the exact private
and retained factors and this model for the other log terms.
Let \(g(w)\) be the model series minus the actual one.
Its absolute coefficients are bounded by those of
\[
 D(w)=b_0+b_1w+Z\left(\sum_{j=2}^6
 \frac{A_jw^j}{1+\mathbf1_{2\mid j}}+\frac{A_7 w^7}{1-w/2}\right),
\]
where \(b_0,b_1\) are the two half-widths increased by \(Z/(4nN)\).
This uses (9) and \(A_{j+1}\le A_j/2\).

On \(k=0,\ldots,m\) multiplication by \(w=k/m\) in the Newton
basis \(\binom kj\) has matrix \(T\) with diagonal \(j/m\)
and subdiagonal \(T_{j,j-1}=j/m\). Let \(B=|m(T-T^2)|\)
entrywise, \(D_*=D(T)\), \(Y=D_*B\). The coefficient error
multiplier is \(\exp(k(1-w)g(w))-1\). After extracting \(k(1-w)\)
its Newton coefficients in absolute value are bounded by
\[
 \sum_{l\ge0}\frac{Y^l}{(l+1)!}D_*e_0 .
\]
Indeed multiplication by \(g\) has absolute matrix bounded by
\(D_*\), multiplication by \(k(1-w)\) by \(B\), and \(e_0\)
represents the constant one. The power series converge since
\(T\) is diagonalizable with spectrum in \([0,1]\). This takes
the absolute value **after** forming \(T-T^2\).
Sum through \(l=6\) and bound the rest by
\((I-Y/9)^{-1}Y^7D_*e_0/8!\). The diagonal entries of the
nonnegative lower triangular \(Y\) are checked to be below nine.

Use these bounds as the \(W_j\) in the
[linear Rouché test](MULTIVARIATE_PRIVATE_TWO_LOG_SPLIT.md#the-disks)
for \(P_m\). Specifically, with \(A_l',B_l'\) the Taylor coefficients
at \(z(1+t)\) of \(P_m\) and \(\mathcal E(1-\mathcal E/m)P_m\),
the test at relative radius \(\rho\) is
\[
 \sum_{l\ne1}|A_l'|\rho^l+
 \sum_l |B_l'|\sum_{j\le l}\binom lj W_j(1+\rho)^j\rho^{l-j}
 < |A_1'|\rho .
\]
This follows from Newton interpolation and
[Rouché's theorem](https://dlmf.nist.gov/1.10.iv).
The centers are proposed root midpoints. Check alternation in
the upper half-plane and take \(\rho=\min(.57/m,\sin(.49\delta))\)
where \(\delta\) is the distance in angle to the nearer neighbor,
including the boundaries zero and \(\pi\). The disks therefore
give disjoint ordered angle intervals. The remaining roots follow
by conjugation and the single negative real root in odd degree.

The checker sweeps \(0\le u\le5L/8\) in intervals starting at
\(a\) of width \(7(1+\lfloor 2a+(M-L)/2\rfloor)/n^2\), clipping
the last one. Start each vertical interval at \([-b/4,b/4]\).
Discard only rectangles excluded by (8). When certification fails,
bisect the first interval if \(4(b-a)>d-c\), otherwise the second.
Both children include the dividing point and both must pass.
Depth 18 is a failure limit. Every retained list and both private
partitions pass. This completes the degree-two proof.

## Degree one at all larger orders

Use the following two rows of parameters, with
\(K=\lfloor\beta n\rfloor,\ R=1.135,\ r=.90\).

| \(s\) | \(A\) | \(J\) | \(L\) | \(w\) | \(\iota\) | \(\beta\) |
| --- | --- | --- | --- | --- | --- | --- |
| 4 | 500 | 60 | 25 | .58 | .022 | .55 |
| 3 | 5000 | 400 | 150 | .63 | .045 | .60 |

For \(n\ge A,\ s\le\sigma\le15/2\), use (4) through \(J\) on
closed \(X\)-intervals of width \(1/10\) from \(s\) to 72.
From now on \(h_0=1/A\).

### Higher coefficients with a shifted grid

For \(J<j\le K\) increase the explicit powers of \(h=1/m\)
in (1) to \(h'=w/j\ge1.05h\), fixing the slopes and \(U_m\).
Set \(i=\lceil\iota j\rceil,\ a=ih',\ z=w(\iota+1/J)\).
Thus \(a\le z,\ z+w<1\). With \(D_j\) the resulting coefficient
of \(C\), (2) for the new grid gives
\[
 D_j\le (i+j)h'\frac{M_{i+j}}{M_i}\le\frac{M_{i+j}}{M_i},
 \qquad
 \frac{M_{k+1}}{M_k}=\frac{U_m G_h(kh')}{(k+1)h'} .
\]
This is the same triangular recurrence since the inverse slopes
are below one. Write \(\psi(v)=\log G_h(v)\) on \([0,1]\).
The shared log contribution to \(\log U_m\) is minus the
average of \(\psi(k/m)\) for \(0\le k<m\), by normalization
at the two endpoints. We have
\[
 \psi'(v)\ge\sigma/(1+h_0),\qquad \psi(1)\le3\sigma,\qquad
 \psi'(v)\le9\sigma\quad(0\le v\le1/5).                        \tag{10}
\]
Indeed each positive-gap derivative after summation over \(l\)
lies between \(d^2/(b_i+dh)\) and \(d^2/a_i\). For a negative
gap of magnitude \(d\) it is at least \(d^2/a_i\), and at most
\((d^2/a_i)/(1-v-h)\) on the short segment.
For either orientation put \(t=d/\min(a_i,b_i)\le8\).
In this calculation \(d=|d_i|\). The contribution at one divided
by \(d^2/\max(a_i,b_i)\) is
at most
\[
 \frac{1+t}t\log(1+t)+\frac{(1+t)h}{1-th}<3.
\]
Use the first term for positive gaps. For negative gaps the
extra cost follows by bounding the numerator in each log ratio
by the larger entry and the denominator below by the smaller
entry times \(1-th\). Both upper terms increase up to \(t=8\).

The shifted left sum is at most the integral average on \([a,a+w]\).
The full left sum is at least the integral on \([0,1]\) minus
\(3\sigma h_0\). For the difference of these integrals (full minus
shifted average) integrate \(\psi'\) against the difference of
the two survival functions. As in (7) the negative part ends
at \(a/(1-w)\le z/(1-w)<1/5\). Its area is \(a^2/(2(1-w))\)
and the positive area is \((1-w-a)^2/(2(1-w))\).
Thus the shared log loss per step is at least \(sB\), where
\[
 B=\frac{(1-w-z)^2/(1+h_0)-9z^2}{2(1-w)}-3h_0>0.
\]
The remaining first factor costs \(C_A-1\) in logs. For
\(-\log((k+1)h')\) use the integral bound for the right
sum starting at \(a\ge w\iota\). Consequently
\[
 D_j\le e^{j\eta},\qquad
 \eta=C_A-\log w-(1+\iota)\log(1+\iota)+\iota\log\iota-sB.
\]
We may take \(t_j=e^{j\eta}/j\) and
\((10+\lambda_A j/A)t_j\) for the adjacent bound.
Indeed for a positive term of explicit power \(p\) compare the
upper order to the lower. The negative log change is at most
\[
 \frac{(1+\tfrac12\log N+11y/10)j+1.01(j-1+p)}{nN}
                       +p\log(1+1/n).
\]
This uses \(l/a_i<1\) for the inverse slopes. If the term
increases, its log change is at most \(8j/(nN)\) since the
explicit powers absorb \(8p/(nN)\). After multiplying the
relative change by \(N\), these give
\(\lambda_n j/n+1.02p\) in both cases, using
\(8e^{8/N}<\lambda_n\) in the increasing case.
Use \(1.02p\le10(1.05)^p\) and sum as in
[the tilted comparison](MULTIVARIATE_PRIVATE_TWO_LOG_SPLIT.md#why-the-adjacent-bound-survives).
The replay sums the geometric envelope \((Re^\eta)^j\) from
\(J+1\) for the first Euler norm, dividing by \(J\) for mass
and multiplying by \(j\) for the second. Use the same tail
mass at \(r\).

### Removing the common geometric term

Write \(b_{m,l}=c_{m,m-l}\) and
\(\lambda=\min(b_{n,1},b_{N,1})\). Use
\[
 L_m=(1-\lambda/z)^{-1}(1+E_m),\qquad
 q=\exp(1-s(1-h_0)/2)/r<1 .
\]
Then \(\lambda/r\le q\). The common log contributes the triple
\[
 d=(-\log(1-q),q/(1-q),q/(1-q)^2).
\]
Its contribution to the adjacent comparison of \(J_m\) is
only \(d/n\), even if its own mass is large.

First estimate the negative powers from the original polynomial.
On the light side the successive log ratios of \(b_{m,l}\)
increase through \(l=L\). Indeed the second difference of the
shared log is at least \(\sigma(1-1/(2m))/m\) by the curvature
integral, whereas the private falling product costs at most
\(1/(m-L)\) per step. The increase per step is at most \(V/m\).
The two first log ratios differ by at most \(100h_0^2\).
For this, the shared first-factor derivative costs
\(11V/(10m^2)\) in the reversed orientation. The private
factor is the reciprocal of \((m!)^{1/m}/m\), costing at most
\((1+\tfrac12\log m)/m^2\). Use \(V\le72\) and decrease
the bounds to the lower order \(A\). Thus for \(1\le l\le L\)
\[
 0\le b_{m,l}-\lambda b_{m,l-1}
 \le b_{m,l}(100h_0^2+V(l-1)h_0).                              \tag{11}
\]

For \(v=l/m\), the falling product and shared chord give
\[
 b_{m,l}^{1/l}\le
 \exp\left(1-\sigma/2+1/(2m)+(\sigma-1)v/2
                           -(v-1/m)^2/6\right).                 \tag{12}
\]
Indeed \(\log(1-u)\le-u-u^2/2\) applied to \(u=k/m\),
\(0\le k<l\), gives the private bound. For (11) drop the
last square and use \(v\le lh_0\). We can replace \(\sigma\)
by \(s\) and \(V\) by \(s(s+2)\) **in the product bound**.
For \(l\ge2\) the log derivative of
\(\sigma(\sigma+2)e^{-\sigma l(1-lh_0)/2}\) is negative
since \(1/s+1/(s+2)<1-Lh_0\). At \(l=1\) the \(V\) term vanishes.

For the remaining degrees use the actual negative Laurent
coefficients of \(L_m\), between zero and \(b_{m,l}\) and
vanishing for \(l\ge m-K\). The factor \(1-\lambda/z\)
costs a shift of one and a multiplier at most one after weighting.
For \(l\ge L\), use (12) with \(\sigma=s,\ 1/m\le h_0\)
and divide by \(r\). The resulting upper exponent increases in
\(v\). Take the geometric sum with \(v=1/4\) starting at \(L\),
and that with \(v=1-\beta+h_0\) starting at \(\lfloor A/4\rfloor\).
Indeed \(l<m-K\) implies \(l/m\le1-\beta+1/n\).
A triple \((u,v,w)\) contributes at most
\((2u,2v+u,2w+2v+u)\) including the shift. Starting at \(L\)
also covers the shifted term at \(L+1\).

It remains to subtract the exponential at indices \(j\ge m-L\),
including the shifted coefficient through degree \(-L\).
Write \(H,F,G\) for the majorant head triple at \(R\),
\(g=\log R-H\). Using the whole exponential with
\(|j-m|\le j+m\), the two terms from the multiplier cost at most
\[
 2(R/r)^L e^{-Ag}
   \big(1,A(1+F)+1,AG+(A(1+F)+1)^2\big).
\]
The factor \((R/r)^L\) covers the negative powers, and
\(\lambda/r<1\) covers the shift. Indeed the full exponential
has Euler sums \(e^{mH}(1,mF,mG+(mF)^2)\) at \(R\).
Divide by \(R^m\) and use \(j+m+1\) for the shifted absolute
index. The replay checks \(Ag>2\), so each bound decreases
with the order.

Add these three contributions to bound \(E_m\) by a triple
\((u,v,w)\). Check \(u<1\) and use
\(e=(u/(1-u),v/(1-u),w/(1-u)+(v/(1-u))^2)\)
for its log correction. For the unpartitioned annulus use
[the original phase test (3)](MULTIVARIATE_PRIVATE_TWO_LOG_SPLIT.md#splitting-off-an-exponential)
with individual log errors \((d+e)/A\) and adjacent errors
\(d/A+(2+1/A)e\) added to the head bounds. This gives
strict interlacing in both infinite order ranges.

## Coverage and replay

For countably many shared rows truncate the list and transfer
omitted shared curvature to \(\tau\). This preserves \(\sigma\).
At each fixed order the coefficients converge by the
[compactification](MULTIVARIATE_FIXED_TERMINAL_COMPACTIFICATION.md#exact-compactified-data).
Pass to a subsequence in one certified box. Each finite partial
Laurent norm passes to the limit because the log heads are
polynomials in finitely many coefficients and the geometric
multiplier is continuous. The same strict upper bounds apply to
the full norms by monotone convergence of their partial sums.
On disks the polynomial errors converge uniformly on the fixed
circles. Thus all strict certificates persist.

The computational parts of this proof use CPython 3.12.3 and
python-flint 0.9.0. Run from the repository root without optimization.

~~~sh
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_private_two_middle.py
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_private_one_log.py
~~~

The [degree-two checker](verify_multivariate_private_two_middle.py)
uses [the earlier disk and exponential routines](verify_multivariate_private_two.py).
The [degree-one checker](verify_multivariate_private_one_log.py)
uses the two-sector routine and
[the geometric and log triples](verify_multivariate_weighted_curvature_ten.py).
The internal replays passed at the stated precisions and with
128 extra bits. Degree two used 4,989 annular intervals, 1,413
retained lists counted by order, and 127,821 disk boxes. Degree
one used 18,124 finite intervals, 680 boxes for \(A=500\)
and 690 for \(A=5000\). These are bounds over entire parameter
ranges. They impose no cutoff on shared row counts or exponents.
