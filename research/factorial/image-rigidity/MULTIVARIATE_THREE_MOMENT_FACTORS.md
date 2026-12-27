# Three moment factors and differentiation at a conjugate pair

Consider distinct nonnegative integer exponent columns \(a,b\) of
any finite length and their normalized ordinary moment polynomials
\[
 P_j(z)=\sum_{k=0}^j {j\choose k}\prod_i
          \frac{(ja_i+k(b_i-a_i))!}{(ja_i)!}\,z^k .
\]
Remove equal rows and orient the columns so the only private row
is \((1,0)\). On the unequal shared rows set
\(d_i=|b_i-a_i|\) and \(D=\sum_i d_i\).

**Theorem.** The polynomials \(P_n,P_{n+1}\) are coprime at every
positive order \(n\), over every characteristic-zero field, under
any one of the following conditions on the shared rows.

| Direction | Condition |
| --- | --- |
| All increasing | \(\sum_i a_i\le 3D\) |
| All decreasing | \(\sum_i b_i\le 2D+3\) |
| Mixed | Exactly \((1,d+1),(e+1,1)\) with \(1\le d\le e\) |

In addition, for the mixed list \((1,2),(1,2),(H,H-2)\) with
any integer \(H\ge3\), coprimality holds at orders 24 and 25.
Only this last assertion uses computation.

For example, the first two tests allow arbitrary lists of
\((3d,4d)\), respectively \((3d,2d)\), with varying positive \(d\).
The inequalities allow compensation between rows. The
[intermediate polynomial comparison](MULTIVARIATE_PRIVATE_INTERMEDIATE_POLYNOMIAL.md)
uses two comparisons to a common polynomial. Its direct increasing
test requires \(\sum(a_i-d_i)_+\le D\).
[Repeated Newton division](MULTIVARIATE_PRIVATE_NEWTON_DESCENT.md)
also covers some increasing lists outside our bound. The
[extra reciprocal factor](MULTIVARIATE_PRIVATE_DECREASING_SHIFT.md)
gives the decreasing bound \(D+2\).

Here we allow one of the two functionals to differentiate a test
polynomial. This permits three successive changes of the factorial
arguments and gives another test when some rows change in opposite
directions. At \(H=50\) the last assertion treats the obstruction to
[every admissible translated two-measure comparison](MULTIVARIATE_SHIFTED_SQUARE_ROOT.md#two-orders-on-one-support).

For context, [Edo and van den Essen, Theorem 3.2](https://arxiv.org/pdf/1304.3956#page=10)
reduces the bivariate two-term question to coprimality.
[Karp and Sitnik, Theorem 1](https://arxiv.org/pdf/math/0703084#page=4)
gives real monotonicity of a hypergeometric ratio under simultaneous
positive parameter shifts and \(b_k>a_k>0\) in their notation.
We need sign information at nonreal polynomial roots. All the
series operations below use finite prefixes.

## A derivative with a fixed sign

Let \(F\) have real nonnegative coefficients and be nonzero.
Suppose \(F(\xi)=0\) at a nonreal \(\xi\), and put
\[
     Q_F(t)=\frac{F(t)}{(t-\xi)(t-\bar\xi)} .
\]
For \(t>0\) this polynomial satisfies
\[
          Q_F(t)>0,\qquad (tQ_F(t))'>0 .                         \tag{1}
\]
The second inequality holds at zero too if \(F(0)>0\).
Indeed the logarithmic derivative of \(tQ_F(t)\) multiplied by
\(t\) is
\[
           \frac{tF'(t)}{F(t)}
                   -\frac{t^2-|\xi|^2}{|t-\xi|^2}.
\]
It is positive for \(t\le|\xi|\) since \(F\) has positive degree.
For \(t>|\xi|\) set \(z=\xi/t\) and give the integer \(K\)
probabilities \([x^k]F(x)\,t^k/F(t)\) at \(k\). Then
\(\mathbb E z^K=0\). Cauchy–Schwarz on the pairs \((K,l)\)
with \(0\le l<K\), weighted by the probability of \(K\), gives
\[
 \frac1{|1-z|^2}
 =\left|\mathbb E\sum_{l<K}z^l\right|^2
 \le \mathbb E K\ \mathbb E\sum_{l<K}|z|^{2l}
 <\frac{\mathbb E K}{1-|z|^2}.
\]
This is exactly the required strict inequality. Continuity and
\(Q_F(0)=F(0)/|\xi|^2\) give the endpoint assertion.

A moment series will mean \(M(z)=\int(1-tz)^{-1}d\sigma(t)\)
with a nonnegative measure of finite support on \([0,\infty)\).
A probability series has mass one. Call a list \(c_0,\ldots,c_k\)
admissible here if **after division by \(j+1\)** the entries
\(c_j/(j+1)\) are the coefficients of a moment series through
index \(k\). The corresponding linear functional \(\mathcal L\)
on degrees at most \(k\) satisfies
\[
     \mathcal L(t^j)=c_j,\qquad
     \mathcal L(Q)=\int (tQ(t))'\,d\sigma(t).                     \tag{2}
\]
Thus it is positive on the quotients in (1) when \(F(0)>0\)
and \(c_0>0\). A functional in (2) can be indefinite on squares.
For instance \(c_j=j+1\) gives \(c_0c_2-c_1^2=-1\).

We use three elementary ways to obtain admissible lists.

* A moment series works, since dividing by \(j+1\) amounts to
  replacing \(t\) by \(ut\) and averaging \(0\le u\le1\).
* A derivative \(M'\) works, since the representing masses are
  multiplied by \(t\).
* A product \(M_1 M_2\) works. For atoms \(a,b\) the coefficient
  divided by \(j+1\) is
  \(\int_0^1(ua+(1-u)b)^j\,du\), by the binomial theorem.

In both averages one can keep finite support through index \(k\).
Indeed the vector of the first \(k+1\) moments lies in the convex
hull of the compact curve \((1,t,\ldots,t^k)\) over the bounded
interval of integration. To see closedness, any combination of
more than \(k+2\) points can have a weight eliminated along an
affine dependence while keeping the weights nonnegative. The
resulting bounded-size combinations form a compact set. Riemann
sums now give the assertion. Nonnegative sums of admissible lists
are again admissible.

## Two tests on the ratio

Put \(m=n+1,\ U(x)=x^m P_m(1/x),\ V(x)=x^n P_n(1/x)\),
\(L(x)=x V(x)\). Write \(F^*(z)=z^{\deg F}F(1/z)\). For
a linear functional \(\mathcal L\) in the variable \(t\) define
\[
     q_{\mathcal L}(F)(x)=\mathcal L\left(
                    \frac{F(x)-F(t)}{x-t}\right).
\]
At a nonreal root \(\xi\) of \(F\),
\[
     q_{\mathcal L}(F)(\xi)=\mathcal L((t-\bar\xi)Q_F(t)),
     \qquad
     \Im q_{\mathcal L}(F)(\xi)=(\Im \xi)\mathcal L(Q_F) .       \tag{3}
\]
All functionals used here take real values on real polynomials.

### The divided coefficients

Suppose \(n\ge2\) and write \(P_m/P_n=\sum_{i\ge0} r_i z^i\).
If for some sign \(\varepsilon\) the list
\[
       c_j=\varepsilon r_{j+2},\qquad 0\le j\le n-2               \tag{4}
\]
is admissible with \(c_0>0\), there is no nonreal common root.
Indeed extend \(\mathcal L\) from (2) to degree \(n-1\) by
\(\mathcal L(t^{n-1})=\varepsilon r_{n+1}\). Coefficient comparison
of nonnegative powers of \(x\) gives
\[
             U=(x+r_1)V+\varepsilon q_{\mathcal L}(V).
\]
In fact the polynomial part of \(x^{-j-1}V(x)\) is the
coefficient of \(t^j\) in the divided difference of \(V\).
At a common nonreal root (1)–(3) contradict this identity.
The final assigned value affects only the real constant and
requires no positivity.

### Three successive factors

Let \((A,B)\) be either ordering of \(U,L\). It suffices that
\[
       A^*/B^*\equiv M_1 M_2 M_3\pmod {z^{n+1}}                  \tag{5}
\]
with probability series \(M_i\). If the product is constant
through index \(n\), then \(U-L\) is the nonzero constant \(U(0)\).
Otherwise arrange that \(M_1\) has positive first moment.
Take a monic degree \(m\) polynomial \(f\) with
\(f^*\equiv B^*M_3\bmod z^{n+1}\), choosing the constant of \(f\)
freely. Define functionals \(\alpha,\beta\) through degree \(n-1\)
by their lists
\[
   \alpha_j=[z^{j+1}](M_1 M_2-1),\qquad
   \beta_j=[z^{j+1}](1-1/M_3).
\]
Extend each arbitrarily to degree \(n\). As in (4), for real
constants \(a,b\) we have
\[
      A=f+q_\alpha(f)+a,\qquad B=f-q_\beta(f)+b .
\]
The [symmetric divided difference cancellation](MULTIVARIATE_PRIVATE_INTERMEDIATE_POLYNOMIAL.md#two-positive-measures)
still holds for linear functionals. Explicitly
\[
     q_\beta(A)+q_\alpha(B)=q_\beta(f)+q_\alpha(f)=A-B-a+b ,
\]
since the two iterated differences commute. Taking imaginary parts
at a common nonreal zero gives by (3)
\[
                     \beta(Q_A)+\alpha(Q_B)=0 .                \tag{6}
\]
Here \(\beta\) has a nonnegative representing measure by the
[reciprocal identity (4)](MULTIVARIATE_SQUARE_ROOT_MOMENTS.md#eliminating-the-intermediate-polynomial).
Thus its term is nonnegative. For atoms \(u,v\) of the first
two measures, the list for \(\alpha\) acts on \(Q\) by
\[
       \frac{u^2 Q(u)-v^2 Q(v)}{u-v}
\]
with the derivative at coincidence, as follows by summing the
geometric progression for a monomial. By (1), \(t^2 Q_B(t)\)
vanishes at zero and has strictly positive derivative for \(t>0\).
Hence the displayed value is nonnegative, strictly positive if
\(u>0\). Averaging contradicts (6).

In either test the even order excludes real common roots, since
its unnormalized moment integrates an even power of a nonzero
real polynomial against the positive exponential density. The
constant and leading coefficients exclude the projective endpoints.
Coprimality over the complex numbers gives a rational Bézout
identity and hence the field assertion.

## Changing the arguments in three steps

Write \(\Delta_i=b_i-a_i\) on the shared rows. The private
factorial cancels the falling factorial in the binomial
coefficient. Consequently \(P_n,P_m\) through index \(n\)
are the two endpoint series
\[
 P_{\mathbf A}(z)=\sum_{k=0}^n p_k z^k,\qquad
 p_k=\frac{1}{k!}\prod_i\frac{(A_i+\Delta_i k)!}{A_i!},
 \qquad A_i=na_i,\ ma_i\ \text{respectively}.
\]
Between the endpoints all arguments stay nonnegative.
The recurrence \((k+1)p_{k+1}=G(k)p_k\) has product
\[
 G(w)=\prod_{\Delta_i>0}\prod_{l=1}^{d_i}(A_i+l+d_iw)
       \prod_{\Delta_i<0}\prod_{l=0}^{d_i-1}(A_i-l-d_iw)^{-1}.
\]
All linear increasing factors are positive at zero and the
reciprocal poles exceed \(n-1\) since \(A_i-nd_i\ge nb_i>0\)
on decreasing rows. For a subproduct \(C\) of \(G\), including
constant multiples by positive scalars, put
\[
    V_C=\frac{\sum_{k=0}^{n-1}p_k C(k)z^k}{P_{\mathbf A}(z)}
                       \pmod {z^n}.
\]
The [subproduct representation (4)](MULTIVARIATE_PRIVATE_INTERMEDIATE_POLYNOMIAL.md#producing-the-measures)
makes this a moment series through index \(n-1\), by reversing
the divided differences. For increasing rows alone the same
holds through index \(n\) if we include \(k=n\) in the numerator,
using the recurrence at size \(n+1\) with the same \(\mathbf A\).
Both conclusions extend to nonnegative combinations of subproducts.

### Allocation

Assume \(D>0\), since for no shared rows \(P_m-P_n=z^m/m!\).
Let the capacity of each of three steps be \(D\) in the increasing
case and \(D+1\) in the decreasing case. The hypotheses are
exactly that \(\sum a_i\) is at most three times the capacity.

Give row \(i\) a total of \(\min(a_i,3d_i)\) units by filling
the three steps in order, at most \(d_i\) units in each. Place the
remaining \((a_i-3d_i)_+\) units wherever there is spare capacity
in the three steps. This is possible by the total bound. A row
receiving more than \(d_i\) units in a step has \(a_i>3d_i\).
A row receiving fewer than \(d_i\) has \(a_i<3d_i\).
Call the former rows long and the latter short for this step.

### Increasing rows

Start at \(na_i\) and add the allocated amounts at each step.
In step \(j\), let \(A_i\) be the argument before the addition
and \(s_i\) the step amount. The ratio of the new coefficient
to \(p_k\) equals \(C(k)/C(0)\) where
\[
                  C(w)=\prod_i\prod_{l=1}^{s_i}
                                  ((A_i+l)/d_i+w).
\]
Match all entries with \(l\le d_i\) to their factors in \(G\).
On long rows \(A_i/d_i\ge3n+j-1\), since each preceding step
used at least \(d_i\) units there. On short rows
\(A_i/d_i\le3n+j-1\). Thus every unmatched entry has constant
greater than \(3n+j\) while every spare factor has constant at
most \(3n+j\) after making it monic. Match the remaining entries
injectively to spare factors, using \(\sum s_i\le D\). Expand
\(w+v=(w+u)+(v-u)\) for each pair with \(v\ge u\).
This represents \(C\) as a nonnegative combination of subproducts.
The new series divided by the old one therefore gives a probability
series through index \(n\). Multiplying over the three steps proves
(5) for \(U,L\).

### Decreasing rows

Start at \(ma_i\) and subtract the allocated amounts. In step
\(j\) take \(A_i\) to be the argument **after** subtraction.
The old coefficient divided by the new \(p_k\) is
\[
       T(k)=\prod_c(1-k/c),\qquad c=(A_i+l)/d_i,\quad
                                    1\le l\le s_i .
\]
Put all entries with \(l\le d_i\) first. As in the
[decreasing comparison (5)](MULTIVARIATE_PRIVATE_DECREASING_SHIFT.md#placing-the-intermediate-polynomial),
\[
 K(k-1)=G(k-1)\frac{1-T(k)}k
       =\sum_c \frac{G(k-1)}c\prod_{c'\ {\rm before}\ c}(1-k/c').
                                                                    \tag{7}
\]
The extra capacity of one comes from the strict prefix, of length
at most \(D\). Each prefix entry with \(l\le d_i\) cancels
the corresponding denominator in \(G(k-1)\) up to a scalar.

On a long row the total subtracted by the end of this step
is at most \(jd_i+a_i-3d_i\). Hence \(A_i/d_i\ge3m-j\).
On a short row the total subtracted is \(\min(jd_i,a_i)\),
so \(A_i/d_i\le3m-j\), by monotonicity of
\(m x-\min(j,x)\) in \(x\). In a prefix reaching the extra entries,
each extra \(c'\) is greater than \(3m-j+1\). Every spare
reciprocal denominator is proportional to \(1-k/c''\) with
\(c''\le3m-j+1\). Match injectively as above and use
\(1-k/c'=(c''/c')(1-k/c'')+1-c''/c'\). This gives \(K\)
as a nonnegative combination of subproducts of \(G\).

By the recurrence, the old series divided by the new one is
\(1-z V_K\) through index \(n\). The reciprocal identity now makes
the new series divided by the old one a probability series through
the same index. This time multiplication gives (5) for \(L,U\).

## A pair of opposite changes

Take \((1,d+1),(e+1,1)\) with \(e\ge d\ge1\) and \(n\ge2\).
Use \(P_n\) as the base. Its recurrence can be written
\[
 C(w)=\prod_{l=1}^d(n+l+dw),\quad v_l=\frac{n(e+1)+l}{e},\quad
 B(k)=\prod_{l=1}^e(1-k/v_l),\qquad
 G(w)=g C(w)/B(w+1)
\]
where \(g=\prod_{l=1}^e(n(e+1)+l)^{-1}\). The upper coefficient
divided by the lower one is
\[
 T(k)=B(k)(1+\lambda k)(1-\rho k),\qquad
 \lambda=d/(n+1),\qquad \rho=1/v_{e+1}.
\]
In particular \(T(1)<1\), since
\(\prod_{l=1}^{e+1}(1-1/v_l)^{-1}>1+\sum_l1/v_l
\ge1+e/(n+1)\), with the sum through \(e+1\).

Define \(K(k-1)=G(k-1)(1-T(k))/k\). Then
\[
 \frac{K(w)}{g C(w)}
     =J(w+1)+\rho-\lambda+\lambda\rho(w+1),\qquad
 J(k)=\frac{1/B(k)-1}{k}
      =\sum_{l=1}^e \frac1{v_l}\prod_{i=1}^l(1-k/v_i)^{-1}.
\]
The right side at \(w=0\) is positive by \(T(1)<1\).
Each difference of a reciprocal product at \(k=w+1\) and at
\(k=1\) is \(w\) times a positive combination of reciprocal
subproducts. Indeed telescope the product and use
\[
 (1-(1+w)/v)^{-1}-(1-1/v)^{-1}
            =\frac{w}{v-1}(1-(1+w)/v)^{-1}.
\]
Consequently \(K(w)=a C(w)+w\sum_j b_j H_j(w)\) with
\(a>0,\ b_j>0\) and subproducts \(H_j\) of \(G\) up to scale.
The sum contains \(C\) from \(\lambda\rho w\).

Now \(P_m/P_n\equiv1-zV_K\bmod z^{n+1}\) and
\(P_n'/P_n\equiv V_G\bmod z^n\). Differentiating the numerator
series of \(V_{H_j}\) gives
\[
 \frac{V_K-K(0)}z\equiv
 a\frac{V_C-C(0)}z+\sum_j b_j\big(V_{H_j}'+V_{H_j}V_G\big)
                                                \pmod {z^{n-1}} . \tag{8}
\]
The first term uses a moment measure multiplied by \(t\). The
others are admissible by (2), and the constant is strictly positive
from \(H_j(0)G(0)>0\). Thus (4) works with negative sign.
At \(n=1\) the linear polynomial has only a real root.

## Uniform height at orders 24 and 25

Set \(n=24,\ m=25,\ H=3+x\). For the two copies of \((1,2)\)
and the row \((H,H-2)\) the coefficients at order \(j=n,m\) are
\[
 [z^k]P_j=\frac{N_{j,k}}{B_{j,k}},\qquad
 N_{j,k}=\frac{((j+k)!/j!)^2}{k!},\qquad
 B_{j,k}=\prod_{l=1}^k F_{j,l},\qquad
 F_{j,l}=(jH-2l+2)(jH-2l+1).
\]
Here \(N_{j,k}\) is integral and all denominators used below are
positive on \(x\ge0\). Compute \(r_k=[z^k](P_m/P_n)\) through
\(k=n\) over the rational function field in \(x\). Clear
denominators with
\[
        D_k=B_{m,k}\prod_{l=1}^k F_{n,l}^{\lfloor k/l\rfloor}.
\]
Indeed \(B_{n,j}D_{k-j}\) divides \(D_k\) for \(1\le j\le k\)
since \(\lfloor k/l\rfloor\ge{\bf1}_{j\ge l}+
\lfloor(k-j)/l\rfloor\). Thus ordinary series division gives
integer polynomials \(D_k r_k\) using only exact divisions.
In (4) take \(\varepsilon=-1\) and form the scaled moments
\[
       y_i=-\operatorname{lcm}(1,\ldots,23)\,
                             r_{i+2}/(i+1),\qquad 0\le i\le22 .
\]
The two matrices \((y_{i+j})\) and \((y_{i+j+1})\), indexed from
zero, have sizes 12 and 11. For offset \(b=0,1\) and size \(d\),
multiply row \(i\) by \(D_{i+b+d+1}\) to clear its denominators,
using divisibility of successive \(D_k\). This preserves the signs
of all leading principal minors.

The [exact checker](verify_multivariate_three_moment_factors.py)
computes those minors in the integer polynomial ring. At each step
it replaces each trailing entry by the two-by-two determinant
bordering the pivot, divided by the preceding pivot (initially one).
The pivots are the leading minors of the row-scaled matrix. Indeed,
if the current entries are minors bordering the already processed
block, they are its determinant times entries of its Schur
complement. The two-by-two determinant divided by the processed
block determinant is therefore the corresponding minor with two
rows and columns added. This proves the assertion inductively.
All divisions are checked for zero remainder.

Every pivot has positive constant term and no negative coefficient.
The last pivot degrees are 1558 and 1368 respectively. Thus the
two original symmetric matrices are positive definite for every
\(x\ge0\). By [the finite moment construction](MULTIVARIATE_SQUARE_ROOT_MOMENTS.md#a-finite-sufficient-test)
the list (4) is admissible and its initial value is positive.
This proves the assertion simultaneously at all integer \(H\ge3\).

For a limitation, replace the shared list by \((1,2),(50,49)\)
at the same orders. Now \(y_0>0\) but \(y_0y_2-y_1^2<0\), so
neither sign in (4) works, even though these orders are coprime.
This limits the divided coefficient test alone.

Run the checker from the repository root with CPython 3.12 and
python-flint 0.9.0.

~~~sh
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_three_moment_factors.py
~~~

It checks 16801 coefficient signs, compares the symbolic expressions
with the original factorial moments at \(H=3,50\), and checks the
last example. The three all-order assertions use the analytic
arguments above.
