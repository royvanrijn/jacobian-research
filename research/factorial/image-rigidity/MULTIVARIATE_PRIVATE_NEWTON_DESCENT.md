# Repeated Newton division for a private unit and increasing rows

Let \(a,b\) be distinct columns of nonnegative integers of the same
finite length. After removing equal rows and orienting the columns,
suppose that the only private row is \((1,0)\), and that every
unequal shared row is increasing. On these shared rows write
\(d_i=b_i-a_i>0\). Put
\[
 R=\sum_{a_i\le d_i} d_i,\qquad
 S=\sum_i\min\{d_i,(a_i-2d_i)_+\}.
\]

**Theorem.** If \(R>S\), the ordinary factorial moment polynomials
\[
 Q_m(z)=\sum_{k=0}^m {m\choose k}\prod_i((m-k)a_i+kb_i)!\,z^k
\]
are coprime at every pair of consecutive positive orders, over
every characteristic-zero field. The product in \(Q_m\) includes
the private row. The same conclusion holds under the alternative
test (2) below.

For instance, take any \(s\) rows \((H_i,H_i+1)\) of arbitrary
positive heights together with \(s+1\) copies of \((1,2)\).
One can also take a single row \((1,3)\) with an arbitrary
\((H,H+1)\). This last example treats
\(x y^H(Au+B x^2 y)\) at all orders. Rows with
\(d_i<a_i\le2d_i\) may be added freely in the first test.

The [intermediate polynomial argument](MULTIVARIATE_PRIVATE_INTERMEDIATE_POLYNOMIAL.md)
compares both orders to one coefficient recurrence. A direct
expansion of the upper multiplier into products of factors from the
recurrence runs out of factors when
\(\sum (a_i-d_i)_+>\sum d_i\). Here we divide the multiplier by
the recurrence polynomial repeatedly. Each division uses the same
factors again, at the cost of shifting the moments of a positive
measure. The key issue is positivity of the successive remainders.

For context, [Edo and van den Essen, Proposition 3.5](https://arxiv.org/pdf/1304.3956#page=11)
treat two bivariate profiles without an unequal shared row.
[Lima, Theorem 8.4](https://arxiv.org/pdf/2208.03539#page=43)
gives interlacing for a sequence of multiple orthogonal polynomials
with positive parameters subject to (8.1). Here we work with
quotients of formal series. Real interlacing of the actual order
polynomials is unavailable, since an even order has no real zero.

## The factors and the alternative test

Use one index \(\alpha=(i,l)\) for each \(1\le l\le d_i\). Define
\[
 \rho_\alpha=a_i/d_i,\qquad
 c_\alpha=\frac{\min(a_i,d_i)+l}{d_i},\qquad
 q_\alpha=\max\{0,\lfloor(a_i-l)/d_i\rfloor\}.
                                                               \tag{1}
\]
Thus \(S\) counts the indices with \(q_\alpha\ge2\), and \(R\)
counts those with \(\rho_\alpha\le1\), all of which have
\(q_\alpha=0\).

Alternatively choose a set \(B\) of \(r\ge2\) indices with
\(q_\alpha=0\) and set \(\theta=\max_{\alpha\in B}\rho_\alpha\).
Require every denominator in the sum below to be positive and
\[
 (\theta+1/7)\sum_{q_\alpha\ge2}
     \frac{q_\alpha-1}{\rho_\alpha-\theta-(2-c_\alpha)/14}
                   \le r-1 .                                    \tag{2}
\]
It suffices to try all initial segments of the zero indices in order
of increasing \(\rho\), including ties. Enlarging \(B\) at the same
maximum only helps. For example \((5,9),(H,H+1)\) pass (2) for
all \(H\ge1\). Take the three zero indices of \((5,9)\), so
\(\theta=5/4\). For \(H\ge3\) the sum is
\((H-2)/(H-5/4)<1\), and otherwise it is empty.

## Formal series and the two orders

The [connected graph theorem](MULTIVARIATE_PRIVATE_ONE_CONNECTED_GRAPHS.md)
settles \(n\le13\) and all shared curvatures at least four.
Take \(m=n+1,\ n\ge14\). In the case \(R>S\) we may assume
\(R\le7\), since each row with \(a_i\le d_i\) contributes at
least \(d_i/2\) to the shared curvature. If \(S=0\) then
\(a_i\le2d_i\) throughout, already covered by the intermediate
polynomial theorem. Thus for the first test take
\(B=\{\alpha:\rho_\alpha\le1\}\) and \(2\le r=R\le7\).

Write \(u_\alpha=n\rho_\alpha+c_\alpha\) and
\[
 G(w)=\prod_\alpha (w+u_\alpha),\qquad
 D(w)=\prod_\alpha(w+u_\alpha)_{q_\alpha},\qquad
 p_0=1,\quad (k+1)p_{k+1}=G(k)p_k .
\]
Parentheses with a subscript denote rising factorials. The degree
\(d=\sum d_i\) of \(G\) is at least two. The variable \(z\) in
the normalized series includes the common factor
\(\prod_i d_i^{d_i}\) at both orders. Indeed with
\(A_i=na_i+\min(a_i,d_i)\), the intermediate factorial ratios
are \((A_i+d_i k)!/A_i!\). The upper order increases \(A_i\)
by \((a_i-d_i)_+\). Grouping the added factors by residue class
modulo \(d_i\) gives the upper multiplier \(D(k)/D(0)\).

For a polynomial \(C\) define the formal series
\[
 V_C(z)=\frac{\sum_{k\ge0}p_k C(k)z^k}{\sum_{k\ge0}p_k z^k}.
\]
Say a series has positive moment representations if every finite
prefix of its coefficients is the moment list, starting at order
zero, of some finite positive measure on finitely many nonnegative
points. We allow zero measures and the measure may depend on the
prefix. No convergence or moment determinacy is needed.

For a subproduct \(C\) of \(G\), \(V_C\) has this property.
Indeed at any size \(M\), use
[the subproduct formula (4)](MULTIVARIATE_PRIVATE_INTERMEDIATE_POLYNOMIAL.md#producing-the-measures)
with \(f_M(x)=\sum_{k=0}^M p_k x^{M-k}\). It gives
\[
 \sum_{j=0}^{M-1}p_j C(j)x^{M-1-j}
       =\int f_M[x,t]\,d\mu(t),\qquad
 f_M[x,t]=\frac{f_M(x)-f_M(t)}{x-t}.
\]
Comparing coefficients gives the moments of \(V_C\) through
index \(M-1\). Conversely, these moments give the displayed
polynomial identity for any \(C\).

It suffices to prove this property for \(V_D\). To see this,
put \(f=f_m\), and let \(U,L\) be the actual upper and lower
normalized moment polynomials evaluated at \(1/x\) and multiplied
by \(x^m\). Use \(C=D/D(0)\) at size \(m+1\). Its representing
measure \(\sigma\) has mass one. Since
\(f_{m+1}(x)=xf(x)+p_{m+1}\), this gives
\[
 U=f+\int t f[x,t]\,d\sigma(t).
\]
The unchanged [lower comparison (5)](MULTIVARIATE_PRIVATE_INTERMEDIATE_POLYNOMIAL.md#lower-order)
gives \(L=f-h-\int f[x,t]\,d\nu(t)\) with \(h>0,\ \nu\ge0\).
Both polynomials have nonnegative coefficients. At a nonreal common
zero \(x\), cancellation of the symmetric second divided differences
would give
\[
       h=\int\frac{U(t)}{x-t}\,d\nu(t)
               +\int\frac{tL(t)}{x-t}\,d\sigma(t).
\]
This is impossible by the sign of the imaginary parts, including
the case when both numerators vanish on their respective supports.
The even order is strictly positive on real coefficient ratios by
integration against the product of unit exponential densities.
The two projective endpoints are excluded by nonzero coefficients.
Rational Bézout identities then give the field assertion.

## Reusing the recurrence

Define \(\partial_a F(w)=(F(w)-F(a))/(w-a)\) and let
\(\partial_X\) be the product of these operators over a multiset
of nodes \(X\). They commute by symmetry of divided differences,
also at repeated nodes by polynomial continuation.
Define two linear operators
\[
 \mathcal E F(w)=G(w)\frac{F(w+1)-F(0)}{w+1},\qquad
 \mathcal L F(w)=w\,(\partial_{\{-u_\alpha\}}F)(w-1).
\]
Coefficient comparison and Newton division give
\[
 V_{\mathcal E F}=\frac{V_F-F(0)}{z},\qquad
              F=\operatorname{rem}_G F+\mathcal E\mathcal L F . \tag{3}
\]
In fact the Newton quotient is \(\partial_{\{-u_\alpha\}}F\)
by successive monic division, and \(\mathcal L F(0)=0\).
The first operation in (3) multiplies the representing measure
by \(t\), using one additional moment.

Set \(F_j=\mathcal L^j D\). Each application lowers the degree
by at least \(d-1\) unless the result is zero. Consequently
\[
            D=\sum_{j\ge0}\mathcal E^j\operatorname{rem}_G F_j
\]
is a finite identity. We show that each remainder is a nonnegative
combination of subproducts, allowing a free constant for \(j>0\)
since \(\mathcal E\) kills constants. This proves the required
property of \(V_D\) by addition of the representing measures.

Use Newton interpolation on the nodes \(-u_\alpha\), choosing
their order separately at each step. For a prefix of \(h+1\)
nodes the coefficient of the product of the first \(h\) linear
factors is the divided difference of order \(h\) on this prefix.
At \(j=0\) take the indices with \(q_\alpha>0\) first. As long
as the prefix consists of these, the coefficient vanishes, by
cancellation of the corresponding factors. For a longer prefix
the remaining factors have constants \(u_\alpha+l\) with
\(q_\alpha\ge2,\ l\ge1\), hence greater than \(2n+2\).
The remaining nodes are at least \(-2n-2\), since \(q_\alpha=0\)
implies \(\rho_\alpha<2\). The divided differences are nonnegative.
Here and below cancellation uses
\(\partial_a((w-a)P)=P\). Nonnegativity uses the telescoping
product rule for \(\partial_a\), which takes a product of linear
factors nonnegative at \(a\) to a nonnegative combination of
subproducts.

## The nodes after repeated division

For \(j\ge1\) we need only \(h\ge1\). With
\(w^{\underline j}=w(w-1)\cdots(w-j+1)\), we have modulo constants
\[
 F_j(w)\equiv
 \left(\prod_{\ell=1}^j\prod_\alpha\partial_{-u_\alpha+\ell}\right)
              \left(w^{\underline j}D(w-j)\right).            \tag{4}
\]
Indeed shifting the argument down by one moves each node up by
one. Moving a multiplication by \(w\) inside a nonempty string
of divided differences changes only the constant term, by
\(\partial_a(wP)=w\partial_a P+P(a)\). These two facts prove
(4) inductively, since each application of \(\mathcal L\) ignores
any previous constant.

Let \(c=\max_{\alpha\in B}u_\alpha\). Begin the Newton order
with one index of \(B\) attaining \(c\), then take all indices
with \(q_\alpha>j\), then the rest. To get a coefficient of
order \(h\ge1\) append the \(h+1\) nodes of this prefix at
shift zero to the nodes in (4), evaluating the resulting divided
difference. For each \(\alpha\) cancel the nodes with
\(\max(1,j-q_\alpha+1)\le\ell\le j\) against factors of
\(D(w-j)\). If \(q_\alpha>j\) and shift zero is present, cancel
that node too. Each remaining factor \(w+v\) has
\[
 v=u_\alpha+l,\qquad q_\alpha>j,\qquad 0\le l<q_\alpha-j .
\]
All remaining nodes are at least \(-v\) for every such factor.
Indeed \(q_\alpha>j\) gives \(v>n(j+1)+1\). For an index
with \(q_\alpha<j\), we have \(\rho_\alpha<j+1\), so positive
shifts meet the bound. A shift-zero node other than the first
can survive only after all \(q_\alpha>j\) indices have been
taken. In that case the remaining factors have \(l\ge1\) and
\(q_\alpha\ge j+2\), giving \(v>n(j+2)+2\), sufficient even for
a remaining node with \(q_\alpha=j\).

Keep the following nodes from \(B\).
* Take \(Y=(-c+j-1,\ldots,-c)\) in this order.
* Let \(X\) consist of \(-c+j\) and the \(j\) positive shifts
  from each other index of \(B\). Thus \(|X|=p+1\) with
  \(p=(r-1)j\), and \(X+c\) is nonnegative.

Put all remaining nodes in \(Z\), including extra shift-zero
nodes from \(B\). Apply the divided difference product rule on
the list \(Y,X,Z\) to \(w^{\underline j}\) times the remaining
product. In the rule
\[
 (AB)[t_0,\ldots,t_M]=\sum_{i=0}^M A[t_0,\ldots,t_i]B[t_i,\ldots,t_M]
\]
(which follows by induction from the first difference), only
\(i\le j\) occur. Thus all nodes in \(Z\) act on the second
factor. Applying \(\partial_Z\) to that factor leaves a nonnegative
combination of subproducts by the node bounds just proved.
It suffices to treat one such subproduct \(P\).

## The sum of the Newton terms

Normalize \(P(w)\) by its positive value at \(-c\). In the
variable \(x=w+c\) it becomes
\[
  \prod_i(1+\lambda_i x)=\sum_k e_k x^k,\qquad
  \lambda_i=1/(v_i-c),\qquad \lambda=\sum_i\lambda_i .
\]
Here \(v_i\) are the constants of its factors. In the first
test, \(c\le n+2\), so
\[
 \lambda\le\frac{S}{n}\le\frac{r-1}{n},\qquad
 \max_i\lambda_i\le\frac1{n(j+1)-1}.                           \tag{5}
\]
Indeed \(v_i-c\ge n q_\alpha-1\) and there are at most
\(q_\alpha-j\) factors for that index. In the alternative
test, \(c\le n\theta+2\), and
\[
 v_i-c\ge n\big(\rho_\alpha-\theta-(2-c_\alpha)/14\big),
 \qquad
 c\lambda\le r-1,\qquad \lambda\le r-1 .                       \tag{6}
\]
This follows from (2) and \(n\ge14\). These inequalities also
justify normalization for the alternative test. Empty products
need no bound on a maximum.

Write \(H_k(T)\) for the complete homogeneous polynomial of degree
\(k\) on the list \(T\), with \(H_0=1\). The divided difference of
\(x^a\) on \(b+1\) nodes is \(H_{a-b}\) there, zero if \(a<b\),
by expanding the divided differences of \(1/(1-zx)\) in \(z\).
For \(i=j-\ell<j\), the first factor in the product rule above is
\[
 \binom ji(-c+j-1-i)^{\underline{j-i}}
                =(-1)^\ell\binom j\ell c^{\underline\ell} .
\]
This uses successive unit differences of falling factorials,
divided by \(i!\). At \(i=j\) it is one by monicity. The
second factor has nodes \(X+c\) and \(0,\ldots,\ell-1\)
in the shifted variable. Consequently the required sum is
\[
 \sum_{a\ge0} H_a(X+c)
       \sum_{\ell=0}^j(-1)^\ell A_\ell(p+a),\qquad
 A_\ell(b)=\binom j\ell c^{\underline\ell}
       \sum_{k\ge0} H_k(0,\ldots,\ell-1)e_{b+\ell+k}.           \tag{7}
\]
The list for \(\ell=0\) is empty. We prove that the inner
sum is nonnegative for each \(b\ge(r-1)j\).

We have \((i+1)e_{i+1}\le\lambda e_i\) by expanding the
elementary symmetric polynomials. Introducing the additional
node \(\ell\) in (7) convolves the complete homogeneous
coefficients with \(1,\ell,\ell^2,\ldots\). Summing the resulting
geometric upper bound gives, for \(0\le\ell<j\),
\[
 |A_{\ell+1}|\le |A_\ell|\,
   \frac{(j-\ell)|c-\ell|}{\ell+1}
   \frac{\lambda}{b+\ell+1-\ell\lambda}.                     \tag{8}
\]
Indeed each \(e_{b+\ell+k}\) is replaced by
\(\sum_{s\ge0}\ell^s e_{b+\ell+k+1+s}\), at most that coefficient
times the last fraction. The denominator is positive under
either (5) or (6), being at least \((r-1)(j-\ell)\). We use
absolute values because \(c^{\underline\ell}\) can change sign.

In both tests \(c\ge2\). Indeed, take \(B\) enlarged at the same
maximum in (2). If \(\theta>1\) this is immediate. Otherwise,
as also in the first test, a selected row with \(a_i\le d_i\)
contributes all its indices, and \(d_i\le7\) by the curvature
reduction. Its largest constant is \(1+(n+1)a_i/d_i>2\).

Under (6) the factor in (8) is at most
\(|1-\ell/c|/(\ell+1)\), at most one for \(\ell=0\) and
at most \(1/2\) for \(\ell\ge2\). Under (5) it is at most
\[
                        \frac{|c-\ell|}{n(\ell+1)} ,
\]
at most \(1/3\) for \(\ell=2\) and \(1/4\) for all \(\ell\ge3\),
since \(2\le c\le n+2\) and \(n\ge14\). Thus in either case the
part of the sum beginning at \(A_2\), if present, is nonnegative.
Indeed \(A_2\ge0\), and the sum of absolute values after it is
at most \(A_2\) by the geometric series. This proves (7) for
(6) and whenever \(A_1\le A_0\).

### When the first two terms are close

Suppose now that (5) holds and \(A_1>A_0\). Then \(e_b>0\),
\(c>n\) by (8) at \(\ell=0\), and
\[
 1<\frac{A_1}{A_0}=jc\frac{e_{b+1}}{e_b}
      \le\frac87\frac{(r-1)j}{b+1}\le\frac87\frac b{b+1}.
\]
It follows that \(b\ge8\), and \(j\ge2\) since \(r\le7\).
Also \(A_1-A_0\le A_1/8\).

For \(e_i>0\) set \(R_i=(i+1)e_{i+1}/e_i\). When \(R_i>0\),
\[
                         R_{i+1}\ge R_i-\max_k\lambda_k .       \tag{9}
\]
To see this, draw an \(i\)-element subset with probabilities
proportional to the products of its \(\lambda_k\). The sum \(T\)
of the remaining weights has expectation \(R_i\). Expanding
ordered pairs gives
\(R_i R_{i+1}=\mathbb E(T^2-\sum_{\rm remaining}\lambda_k^2)\),
which proves (9) by the variance inequality.

From \(R_b>(b+1)/(jc)\), the \(k=0\) term of \(A_2\), and
\(A_1=jc e_{b+1}\), we obtain
\[
 \frac{A_2}{A_1}\ge
 \frac{j-1}{2j}\frac{c-1}{c}\frac{b+1}{b+2}
 \left(1-\frac{jc}{(b+1)(n(j+1)-1)}\right).
\]
The subtracted fraction is at most \(8/63\), by \(b\ge8\),
\(c\le n+2\) and \(n\ge14\). Since
\((c-1)/c\ge13/14\), the lower bound is more than \(1/8\)
for \(j=2\), when the sum ends at \(A_2\). For \(j\ge3\)
the terms after \(A_2\) have absolute sum at most
\((1/3)(1-1/4)^{-1} A_2=4A_2/9\). The part beginning
at \(A_2\), divided by \(A_1\), is therefore at least
\[
       \frac59\cdot\frac13\cdot\frac{13}{14}
               \cdot\frac9{10}\cdot\frac{55}{63}>\frac18 .
\]
This covers the possible deficit and completes the theorem.

## Limit of the coefficient argument

For shared rows \((1,2),(8,9)\) at \(n=14\) the recurrence
factors have constants \(16,114\) and \(D(w)=(w+114)_7\).
The coefficient of order one at step \(j=2\) in (4) is the
second divided difference at \(-16,-15,-14\) of
\(w(w-1)(w+115)_4\), namely \(-8653680\). The two nodes
of the linear coefficient can be taken in either order.
This failure concerns the sufficient Newton sign test. These
rows themselves are settled by the
[shared gap two theorem](MULTIVARIATE_PRIVATE_TWO_SHARED_UNITS.md).

## Supplementary checks

The proof above is analytic. For exact checks in Python 3.12 with
python-flint 0.9.0, run
[the script](verify_multivariate_private_newton_descent.py)
from this directory.

```sh
python3 verify_multivariate_private_newton_descent.py
```

It compares the normalized factorial coefficients, the gcd, Newton
division, the shifted-node identity (4) and the product rule used
in (7). It checks 1794 required Newton signs over 66 combinations
of profile, order and sufficient test, and the negative witness
outside both tests. These checks cover only their listed inputs.
