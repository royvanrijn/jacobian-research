# Splitting the shifts in the one-private-unit comparison

Let \(a,b\) be distinct nonnegative integer columns of any finite
length. Discard equal rows and orient the columns so that the only
private row is \((1,0)\). Use ordinary factorial moments normalized
to have constant coefficient one,
\[
 P_j(z)=\sum_{k=0}^j {j\choose k}\prod_i
       \frac{(ja_i+k(b_i-a_i))!}{(ja_i)!}\,z^k .
\]
The following conditions concern the unequal shared rows alone.

**Theorem.** At every positive integer \(n\), the two polynomials
\(P_n,P_{n+1}\) are coprime over every characteristic-zero field in
either of the following cases.

1. All shared rows increase. Put \(d_i=b_i-a_i\) and
   \[
        R=\sum_{a_i\le d_i} d_i,\qquad
        S=\sum_i\min\{d_i,(a_i-3d_i)_+\}.
   \]
   It suffices that \(R\ge2,\ S\le2(R-1)\). Alternatively use
   the weighted test (2) below.
2. There is one increasing row \((1,1+d)\), \(d\ge1\), and a
   nonempty list of decreasing rows. On the decreasing rows set
   \[
    e_i=a_i-b_i,\quad E=\sum e_i,\quad X=\sum e_i^2/a_i,\quad
                       h=\max_i e_i/a_i .
   \]
   It suffices that
   \[
       \sum b_i\le2E+3,\qquad
       \begin{cases}
           X+2h\ge1& (d=1),\\
           X+h\ge d& (d\ge2).
       \end{cases}                                               \tag{1}
   \]

For instance two copies of \((1,2)\) allow two further unit
increases of arbitrary independent heights. One copy of \((1,3)\)
allows **three** such increases by (2). In these examples one may
add any increasing rows with \(a_i\le3d_i\). The mixed case
includes \((1,2),(H,H-2)\) for \(3\le H\le8\), and
\((1,2),(J+1,J),(K+1,K)\) whenever \(J,K\ge1\),
\(J+K\le7\) and \(3/(\min(J,K)+1)+1/(\max(J,K)+1)\ge1\).
The result with \(d>1\) includes \((1,3),(4,1),(3,2)\).

The [Newton division theorem](MULTIVARIATE_PRIVATE_NEWTON_DESCENT.md)
uses one long change after the initial shift. We split that change
in two, using the [three-factor comparison](MULTIVARIATE_THREE_MOMENT_FACTORS.md).
For mixed directions we instead use two changes with positive
moment representations and a last change that may have a negative
constant in its functional. The extra zero of the padded polynomial
removes this constant. This gives the coefficient \(2\) on \(h\)
in (1).

For context, [Edo and van den Essen, Theorem 3.2](https://arxiv.org/pdf/1304.3956#page=10)
give the bivariate reduction to consecutive polynomials.
[Karp and Sitnik, Theorem 1](https://arxiv.org/pdf/math/0703084#page=4)
compare hypergeometric functions with simultaneous shifts
\(\delta>0\) under \(b_k>a_k>0\), on the real interval \(x>-1\).
Here the comparison concerns finite coefficient lists and a
putative nonreal common root.

## The weighted test

Use the indices \(\alpha=(i,l)\), \(1\le l\le d_i\), and put
\[
  \rho_\alpha=a_i/d_i,\qquad
  c_\alpha=(\min(a_i,d_i)+l)/d_i,\qquad
  t_\alpha=\max\{0,\lfloor(a_i-l)/d_i\rfloor\}.
\]
Take an initial segment of the \(t_\alpha=0\) indices in order
of increasing \(\rho_\alpha\), including ties. Let its size be
\(r\ge2\) and its largest ratio \(\theta\). With \(C=14\theta+2\),
require
\[
 C\sum_{t_\alpha\ge3}
 \frac{\lceil t_\alpha/2\rceil-1}{14\rho_\alpha+c_\alpha-C}
                           \le r-1.                            \tag{2}
\]
Indeed \(\theta<2\), and \(t_\alpha\ge3\) implies \(\rho_\alpha>3\),
so the denominators are positive. For \((1,3)\) take its two
indices, giving \(C=9\). An additional \((H,H+1)\) with \(H\ge4\)
costs \(9(\lfloor H/2\rfloor-1)/(14H-7)<9/28\), and smaller
heights cost zero. Including additional tied indices only helps.

## The common comparison

We recall the precise facts used from the three-factor argument.
Write \(m=n+1,\ U=x^mP_m(1/x),\ V=x^nP_n(1/x),\ L=xV\).
A probability series has coefficients \(\int t^j\,d\mu(t)\)
for a probability measure of finite support on \([0,\infty)\).
A moment series allows arbitrary nonnegative finite mass.
All representations need only the indicated finite prefix.

For shape parameters \(A_i\) on the shared rows let
\[
 p_k=\frac1{k!}\prod_i\frac{(A_i+(b_i-a_i)k)!}{A_i!},
 \qquad P=\sum_{k=0}^n p_k z^k,\qquad
 G(k)=(k+1)p_{k+1}/p_k\quad(0\le k<n).
\]
The initial and final shapes \(na_i,ma_i\) give \(P_n,P_m\)
through degree \(n\), since the private factorial cancels the
falling factorial of the binomial coefficient. Define
\[
             V_H=\frac{\sum p_k H(k)z^k}{P}
\]
through the degree needed. In particular \(V_G=P'/P\bmod z^n\).
For a subproduct of the linear increasing factors and reciprocal
decreasing factors of \(G\), positive scalars allowed, \(V_H\)
is a moment series through degree \(n-1\) by the
[subproduct formula (4)](MULTIVARIATE_PRIVATE_INTERMEDIATE_POLYNOMIAL.md#producing-the-measures).
All reciprocal poles exceed \(n-1\) because \(A_i\ge na_i\)
and \(b_i>0\). For all-increasing lists the same argument works
through every degree by extending the recurrence.

If \(P_m/P_n\) is a product of three probability series through
degree \(n\), [test (5)](MULTIVARIATE_THREE_MOMENT_FACTORS.md#three-successive-factors)
suffices. We will also use the following variant. Suppose an
intermediate \(P\) gives
\[
     P_n/P=M_1 M_2,\qquad P_m/P=1-zV_K \pmod {z^{n+1}}          \tag{3}
\]
where the \(M_i\) are probability series. For any common nonreal
root \(\xi\) of \(L,U\) let \(Q_F(t)=F(t)/|t-\xi|^2\) on the
real axis, a polynomial for \(F=U,L,V\). Then
\[
             \beta(Q_L)+\alpha(Q_U)=0,\qquad
  \beta_j=[z^j]V_K,\quad \alpha_j=[z^{j+1}]M_1 M_2 .            \tag{4}
\]
Here a list acts by its values on the monomials \(t^j\).
Indeed the cancellation in
[formula (6)](MULTIVARIATE_THREE_MOMENT_FACTORS.md#three-successive-factors)
uses only the two series identities, with \(A=L,B=U\) and
intermediate reversal \(P\) through degree \(n\). The second
term is nonnegative by that same argument. The first is the
action on \(Q_V\) of
\[
                   (V_K-K(0))/z\pmod {z^{n-1}},                \tag{5}
\]
because \(Q_L=tQ_V\). Thus a constant can be added to \(K\)
without changing this term. We will prove strict positivity in
(5) for the mixed case.

In both comparisons real common roots are impossible by integrating
the even power of the binomial against the product of unit
exponential densities. Both projective endpoints are excluded
by the factorial coefficients. Coprimality over the complex numbers
gives rational Bézout identities and hence the field assertion.

## Two successive Newton divisions

By the [connected graph theorem](MULTIVARIATE_PRIVATE_ONE_CONNECTED_GRAPHS.md)
we may take \(n\ge14\) and shared curvature less than four. Hence
\(R\le7\), since a row with \(a_i\le d_i\) contributes at least
\(d_i/2\) to curvature.

First add \(\min(a_i,d_i)\) to each initial shape. This gives
one probability factor by the subproduct formula. Now rescale
the common argument to absorb \(\prod_i d_i^{d_i}\). The
recurrence polynomial is \(\prod_\alpha(w+u_\alpha)\) with
\(u_\alpha=n\rho_\alpha+c_\alpha\). Grouping the remaining
factors by residue class modulo \(d_i\) gives the multiplier
\[
  \prod_\alpha \frac{(u_\alpha+k)_{t_\alpha}}
                         {(u_\alpha)_{t_\alpha}},
\]
where parentheses denote rising factorials. Treat the individual
linear factors independently. A change by \(q\) at \(u\)
multiplies the coefficient at \(k\) by \((u+k)_q/(u)_q\)
and replaces \(u\) by \(u+q\) in the recurrence, by cancellation
at consecutive \(k\). Thus the two further steps have parameters
\[
\begin{array}{c|cc}
     & v_\alpha\text{ before this step} & q_\alpha\\ \hline
  2 & u_\alpha & \lfloor t_\alpha/2\rfloor\\
  3 & u_\alpha+\lfloor t_\alpha/2\rfloor & \lceil t_\alpha/2\rceil .
\end{array}                                                    \tag{6}
\]
We prove that each ratio is a probability series. For this part
alone the intermediate \(p_k\) are defined by the changing
recurrences, without needing factorial shapes at the halfway point.

### Checking the nodes

For either step take \(G(w)=\prod(w+v_\alpha)\),
\(D(w)=\prod(w+v_\alpha)_{q_\alpha}\). The ratio is \(V_D/D(0)\).
Use the [Newton operators (3)](MULTIVARIATE_PRIVATE_NEWTON_DESCENT.md#reusing-the-recurrence)
for this \(G\). They write \(D\) as a finite sum of shifted
remainders, since the degree of \(G\) is at least two. Each
application of the shift \(\mathcal E\) multiplies the measure
by its variable. Thus we need nonnegative Newton coefficients
of the remainders, ignoring constants after the first division.
We spell out the checks that let us use that proof for (6).

In the count test take \(B=\{\alpha:\rho_\alpha\le1\}\) and
\(r=R\). In (2) take \(B\) to be the selected segment.
Every index in \(B\) has zero change in both steps. Put
\(c=\max_{\alpha\in B} v_\alpha\), the same in both steps.
We have \(c\ge2\). For \(\theta>1\) this follows from \(n\ge14\).
Otherwise a selected row contributes all its indices, with
\(d_i\le7\) and largest \(u_\alpha=1+(n+1)a_i/d_i\).
This also proves the count case.

At stage \(j=0\) in Newton division take the positive changes
first. At \(j\ge1\) put an index attaining \(c\) first, then all
indices with \(q_\alpha>j\), then the rest. The following table
follows from \(t_\alpha<\rho_\alpha<t_\alpha+2\) and
\(0<c_\alpha\le2\). For the lower bounds use \(c_\alpha>1\)
when \(t_\alpha>0\).
\[
\begin{array}{c|cc}
   &q_\alpha\ge j+1 &q_\alpha\le j-1\\ \hline
 2 &v_\alpha> n(2j+2)+1 & v_\alpha<n(2j+1)+2\\
 3 &v_\alpha> n(2j+1)+1+j & v_\alpha<2nj+2+j-1
\end{array}                                                    \tag{7}
\]
The right column is used only for \(j\ge1\).

In the [shifted-node formula (4)](MULTIVARIATE_PRIVATE_NEWTON_DESCENT.md#the-nodes-after-repeated-division)
cancel factors as there. The uncancelled linear factors have
constants \(v_\alpha+l\) with \(q_\alpha>j,\ 0\le l<q_\alpha-j\).
The remaining positive shifts of nodes come from \(q_\alpha<j\),
so (7) puts every such node to the right of every remaining
linear zero. The first unshifted node at \(j\ge1\) is \(-c\)
and satisfies the same bound. Any further surviving unshifted
node requires that all \(q_\alpha>j\) indices have already been
taken. Now each remaining factor has \(q_\alpha\ge j+2,\ l\ge1\).
Use (7) with \(j+1\) for the unshifted node with \(q_\alpha\le j\).
This last argument also treats \(j=0\), since prefixes with only
positive changes give zero coefficients. It follows that the
initial remainder has the required signs and all the subproducts
in the shifted product rule are nonnegative at the remaining nodes.

### Checking the sums

At \(j\ge1\) let \(\lambda\) be the sum of \(1/(v_\alpha+l-c)\)
over any subproduct left by the product rule. For each index
there are at most \((q_\alpha-j)_+\) terms. The sign estimates
[(5) through (9) of the Newton proof](MULTIVARIATE_PRIVATE_NEWTON_DESCENT.md#the-sum-of-the-newton-terms)
now apply as follows.

* In the count case \(c\le n+2\). For \(q_\alpha\ge j+1\),
  (7) gives \(v_\alpha-c\ge 2n(q_\alpha-1)\) by setting
  \(j=q_\alpha-1\) in that table. Hence each index costs at most
  \(1/(2n)\), and a single summand is at most \(1/(2nj)\).
  Only \(t_\alpha\ge3\) contribute, exactly \(S\) possible
  indices. Therefore \(\lambda\le(r-1)/n\) and the largest
  summand is at most \(1/(n(j+1)-1)\).
* In (2) we have \(c\le n\theta+2\). Dropping the extra shift
  in the third step only increases the upper bound. Each
  \((n\theta+2)/(n(\rho_\alpha-\theta)+c_\alpha-2)\) decreases
  with \(n\) for \(t_\alpha\ge3\), since
  \(\theta c_\alpha-2\rho_\alpha<0\). Thus (2) implies
  \(c\lambda\le r-1\) and \(\lambda\le r-1\).

These are precisely the two sets of hypotheses for the alternating
sum in that proof, including \(2\le r\le7,\ 2\le c\le n+2\)
in the count case. In particular its estimate when the first two
terms nearly cancel is available. The remainders have the asserted
signs. This gives all three factors and proves the increasing case.

## One increasing row against several decreasing rows

Take \(n\ge2\), since a linear polynomial has only a real root.
Choose \(p\) attaining \(h\) and put \(\eta_i=1\) for \(i=p\)
and zero otherwise. In the first two steps increase the decreasing
shapes by a total of \(b_i-\eta_i\) each. Leave the increasing
shape fixed.

### The two probability factors

Give each step capacity \(E+1\). First allocate
\(\min(b_i-\eta_i,2e_i)\) units to row \(i\) by filling the first
step up to \(e_i\) then the second up to \(e_i\). Allocate the
excess to spare capacity in either step. This works since
\(\sum(b_i-\eta_i)\le2E+2\).

In one step let \(s_i\) be the allocation and \(A_i\) the shapes
before it. The ratio of new to old coefficients is
\[
        T(k)=\prod_v(1-k/v),\qquad v=(A_i+l)/e_i,\quad
                                      1\le l\le s_i .
\]
Then the new series divided by the old is \(1-zV_H\) through
degree \(n\), where
\[
       H(k-1)=G(k-1)(1-T(k))/k .
\]
As in [the decreasing comparison (7)](MULTIVARIATE_THREE_MOMENT_FACTORS.md#decreasing-rows),
telescope \(1-T\) with all \(l\le e_i\) first. Each strict
prefix has at most \(E\) factors. Those with \(l\le e_i\)
cancel reciprocal factors of \(G(k-1)\) up to scale.
At step \(j=1,2\), a row receiving more than \(e_i\) has
\(a_i/e_i\ge3\) and \(A_i/e_i\ge3n+j-1\).
A row receiving fewer than \(e_i\) has \(b_i-\eta_i<2e_i\),
hence \(a_i/e_i\le3\) and \(A_i/e_i\le3n+j-1\).
Thus the extra \(v\)'s exceed \(3n+j\) and match injectively
to unused reciprocal factors with parameter \(v'\le3n+j\).
Expand \(1-k/v=(v'/v)(1-k/v')+1-v'/v\).
The unchanged increasing factors remain in every product.
Consequently \(V_H\) is a moment series, and
[reciprocation (4)](MULTIVARIATE_SQUARE_ROOT_MOMENTS.md#eliminating-the-intermediate-polynomial)
makes the old series divided by the new a probability series.
This proves the first identity in (3) for the resulting \(P\).

### The last change

There remain one increasing shift and \(e_i+\eta_i\) shifts
on each decreasing row. Put
\[
 C(w)=\prod_{l=1}^d(1+dw/(n+l)),\quad
 v_{il}=(ma_i-e_i-\eta_i+l)/e_i,\qquad
 B(k)=\prod_{i,\ 1\le l\le e_i}(1-k/v_{il}).
\]
Then \(G(w)=g C(w)/B(w+1)\) for some \(g>0\). The coefficient
multiplier is
\[
   T(k)=B(k)(1+\lambda k)(1-\rho k),\qquad
             \lambda=d/m,\quad \rho=h/m .
\]
Indeed the extra factor is the one at \(l=e_p+1\).
The second identity in (3) follows by the recurrence with
\(K(k-1)=G(k-1)(1-T(k))/k\). Hence
\[
 K(w)/g=C(w)\{J(w+1)+\rho-\lambda+\lambda\rho(w+1)\},
 \quad J(k)=\frac{1/B(k)-1}{k}.                                \tag{8}
\]
As in [the opposite pair expansion](MULTIVARIATE_THREE_MOMENT_FACTORS.md#a-pair-of-opposite-changes),
\(J(w+1)-J(1)\) is \(w\) times a positive sum of reciprocal
subproducts. To see it, telescope \(J(k)\) into the successive
reciprocal prefixes divided by their last parameter. Subtract
the value at one in each product using
\[
 (1-(1+w)/v)^{-1}-(1-1/v)^{-1}
                  =\frac{w}{v-1}(1-(1+w)/v)^{-1}.
\]
Thus this part of (8) contributes terms \(wH(w)\) with \(H\)
a subproduct of \(G\). Each gives a nonnegative action in (5).
In fact the series there is \(V_H'+V_H V_G\) by differentiating
the numerator. Derivatives and products of two moment series
act nonnegatively on \(Q_V\) by
[the derivative test (1) and (2)](MULTIVARIATE_THREE_MOMENT_FACTORS.md#a-derivative-with-a-fixed-sign).

Write \(a_0=J(1)+\rho-\lambda+\lambda\rho\).
Since \(v_{il}\le ma_i/e_i\), expansion of \(1/B(1)\) gives
\(J(1)>\sum 1/v_{il}\ge X/m\).
If \(d\ge2\), (1) gives \(a_0>0\). The remaining part
\(a_0 C+\lambda\rho w C\) works by the subproduct formula and
the preceding derivative argument. Its action is strictly positive
because \(V_C V_G\) has positive mass and \(V(0)>0\).

For \(d=1\) the first constant can be negative. Here
\(C(w)=1+w/m\) and the remaining part becomes
\[
       a_0+\frac{a_0+\rho}{m}w+\frac{\rho}{m^2}w^2 .           \tag{9}
\]
The constant disappears in (5), and \(a_0+\rho>0\) by (1).
The linear term gives \(V_G\), strictly positive on \(Q_V\).
For the quadratic term, writing \(M=V_G\), twice applying
\(z\,d/dz\) to \(P\) gives
\[
             V_{w^2}/z=M+z(M'+M^2)\pmod {z^{n-1}} .
\]
The last two terms act by \(M'+M^2\) on \(tQ_V\).
Both \(tQ_V\) and \((t^2Q_V)'\) are nonnegative on the
nonnegative axis by the derivative test. This proves positivity
in (5) and contradicts (4).

## Scope and exact checks

For \((1,2),(H,H-2)\) the last sign in (9) is governed by
\(m(a_0+\rho)\to8/H-1\) as \(n\to\infty\), directly from (8).
At \(H=9\) the allocation still fits, but the linear coefficient
becomes negative. This limits the termwise argument. It does
not imply a common root. The tests also leave unrestricted
mixed lists and the fully shared case open in general.

The proof is analytic. The [supplementary checker](verify_multivariate_split_factorial_shifts.py)
uses rational arithmetic to compare factorial coefficients, the
two successive divisions, the mixed identities and polynomial
gcds on the inputs listed in the script. From the repository root
with CPython 3.12 and python-flint 0.9.0 run

~~~sh
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_split_factorial_shifts.py
~~~

The run checks 1242 Newton signs in 30 increasing cases, 80 mixed
cases, and the negative linear coefficient at \(H=9,\ n=41\)
along with coprimality there. The checker imports the elementary
division and product rule routines from the
[Newton checker](verify_multivariate_private_newton_descent.py).
