# Cancellation between paths with different mark counts

**Theorem.** Take distinct nonnegative integer exponent columns in
any finite dimension with sole private row \((1,0)\), up to reversal.
Ignore equal rows. On the shared rows \((a,b)\) write \(d=|b-a|\)
and \(Y=\sum d^2/b\). At positive orders \(n,m=n+1\) the ordinary
factorial moments have no common projective zero in characteristic
zero if
\[
               n\ge10^{51},\qquad Y\le1+\frac1{5n^{1/3}}.         \tag{1}
\]
The remaining case after the
[critical queue theorem](MULTIVARIATE_CRITICAL_QUEUE.md) and
[root radius theorem](MULTIVARIATE_SUPERCRITICAL_ROOT_RADIUS.md)
is \(Y>1,\ \sum(b-a)=1\). Assume these conditions below.

The queue from the [cubic bound](MULTIVARIATE_SUBCRITICAL_EXPLORATION.md)
can now start with more than one expected draw per block.
The earlier absolute estimate discarded the cancellation between
the term with no marks and terms with at least two marks on paths
of the same length. We retain some of that cancellation. The
amount available can be bounded using only the first two
coefficients of the path expansion. An explicit formula for the
second one leads to a branching process at mean exactly one.

## The signed comparison

Use the notation of the cubic bound, in particular its one-step
extension of \(P_n\), and fix \(1\le k\le m\). Let \(I\) be the
length of the exploration, \(J\) its mark count, \(S=\mathbb E J\)
and \(P_{ir}=\Pr(I=i,J=r)\). All denominators through the extra
index are positive. As before \(d/b\le1/2\) except possibly for
\((a,b)=(2,1)\), which also has positive denominators.
The sufficient inequality (2) of the cubic bound still applies.
Indeed by the root radius theorem the coefficients of \(P_n\)
scaled by any root modulus are unimodal. This is all that is
needed in the single-root estimate (6)–(8) of
[logarithmic moment paths](MULTIVARIATE_LOG_MOMENT_PATHS.md).
If all later scaled values are at most the value at the chosen
index, the triangle bound on the tail applies. Otherwise the
prefix is nondecreasing, even if the first step to the right is
flat. Up to the last later value at least as large as the initial
one, the values stay at or above that level. From that last
index onward the list is nonincreasing. These are precisely the
shape properties used. No log concavity of the one-step
extension is needed.

Put \(w_r=n(1-(m/n)^{1-r})\) for \(r\ge2\) and define
\[
       B_*=\Pr(J>0)+\sum_i\min\left(P_{i0},
                               \sum_{r\ge2} w_r P_{ir}\right).
\]
We will prove
\[
                              S<2B_* .                            \tag{2}
\]
In fact write \(K_i(u)=\sum_{r\ge0}c_{ir}u^{1-r}\) as in the
cubic bound. By its path law (4), after multiplying the difference
\(K_i(m)-K_i(n)\) by \(n p_{k-i}/(k p_k)\), one obtains
\(P_{i0}-\sum_{r\ge2} w_r P_{ir}\). Thus the left side in its
criterion (2), times \(n/(k p_k)\), is
\[
             1-\sum_i\left|P_{i0}-\sum_{r\ge2}w_rP_{ir}\right|
                           \ \ge\ 2B_*-S
\]
by \(0\le w_r\le r-1\). This explains why we combine paths
before estimating the absolute values.

## Parameters and branching probabilities

Use the parameters of the critical queue proof:
\[
 \eta=n^{-1/3},\quad x=(k-1)/n,\quad
 g(z)=\prod (a+(b-a)z)^{b-a},\quad
 \beta(z)=zg'(z)/g(z),\quad\delta=1-\beta(x).
\]
The slot comparison (3) there still holds. In particular at block
\(r\), starting with \(r=0\), the draw count \(N\) is bounded
stochastically by the offspring law with generating function
\(g(uz)/g(u)\) at \(u=x-r/n+1/n\). Here \(\beta(1)=Y\).
On \([0,1]\), \(Y/2\le\beta'\le2Y,\ |\beta''|\le4Y\) and
\(g'/g\le2Y\), by the proof of (2) there. Indeed for an increasing row
\(b\ge 2d\) by integrality and \(d^2/b\le1+0.2\eta\), using
\(b\ge2\) when \(d=1\). The exceptional
decreasing row has \(d/a=1/2\) and satisfies these same bounds.

If \(\delta\ge15\eta\), the mean draw count is at most
\(1-14.9\eta\). Use (6)–(9) of the cubic proof with
\(\varepsilon=14.9\eta\), replacing the lower bound on \(C_j\)
by \(Y/(2n)\), since the exceptional denominator is at most
\(2n\). The upper bound \(2Y/n\) is unchanged. The factor three
in the estimate for \(M_2\) becomes four, giving
\(M_2\le676S/\varepsilon^2\) and \(M_1\le26S/\varepsilon\).
Hence \(\mathbb E[J(J-1)]\le3016Y S/(14.9)^3<S\).
This gives (2) even without the extra summands.

Otherwise put
\[
 \sigma^2=x\beta'(x),\quad q=(\sigma^2)^{1/3},\quad
 h=q\eta^2,\quad D=q^2\eta,\quad t_i=hi,\qquad v=\delta/D .
\]
Then \(x\ge1-40\eta,\ 0.49\le\sigma^2\le2.01,\ 0.78<q<1.27\)
and \(-0.33\le v\le32\). There is a unique \(y\in[x-50\eta,x+50\eta]\)
with \(\beta(y)=1\), and \(y<1\). Let \(\tau_u\) be the total
progeny for the independent offspring law at \(u\) starting from
one individual, infinite on nonextinction, and write \(p_r=\Pr(I>r)\).
From here on \(p_r\) denotes survival.

The following details justify using the branching estimates (4)–(5)
of the critical proof here. Throughout \([x-50\eta,x+50\eta]\)
the mean differs from one by at most \(200\eta\) and the variance
from \(\sigma^2\) by at most \(600\eta\). The only change in the
Fourier estimate is that the geometric slot means may reach
\(1+10^{-12}\), so the squared modulus denominator there is at
most 9.1. The bound \(\exp(-0.01\theta^2)\) still follows from
\(2(0.49-600\eta)/(9.1\pi^2)>0.01\).
All binomial moment bounds there use only the mean. Consequently,
with \(Q_i=\Pr(\tau_y=i)\),
\[
 Q_i\le 5 i^{-3/2},\qquad
 Q_i\ge\frac{0.396}{\sigma i^{3/2}}\quad(i\ge10^{18}),\qquad
                         \sum_i Q_i=1.                           \tag{3}
\]
The last equality follows from the extinction argument there at
mean one. For \(v\ge0\), all four bounds (5) there hold with the
same constants, since \(\beta(x)\le1\) and \(y\ge x\).

For \(v=-u<0\), put \(s_0=2.01u\eta/q+10^5/n\). We have
\[
 p_r\le10/\sqrt r+s_0\quad(r\ge1),\qquad
 p_r\le0.81/(\sigma\sqrt r)+s_0\quad(r\ge10^{18}).                \tag{4}
\]
Indeed the finite progeny contribution is unchanged. At \(x+1/n\)
the survival probability \(s\) forever is at most
\(10^3(uD+3/n)\) by the earlier fixed point estimate using
\(\Pr(N_{\rm off}\ge2)>10^{-3}\) for the independent offspring
count \(N_{\rm off}\). Taylor expansion at one of its generating
function, with remainder bounded by the third binomial moment,
now gives, if \(s>0\),
\[
        uD+3/n\ge s\left(\mathbb E\binom{N_{\rm off}}2
                                  -s\mathbb E\binom{N_{\rm off}}3\right)
                    \ge0.499\,\sigma^2 s .
\]
This proves (4).

## Upper bound for the mean

We record how the area estimate of the critical proof changes.
Write \(a_r\) for the expected queue size before block \(r\),
\(R_r\) for its expected marks, both zero on stopped paths before
taking expectations, and \(D_r=1-\mathbb E N\) conditional on
reaching the block. The identities (10) there now give
\[
 a_r-a_{r+1}=D_r p_r+R_r,\qquad
 \sum D_r p_r=1-S,\qquad D_r\ge r/(4n)-0.201\eta .
\]
The last inequality uses \(\delta\ge-0.2\eta\).
For \(r<2\eta n\) the sum of \(p_r\) is at most \(32/\eta\)
by (4) or its \(v\ge0\) version, since \(s_0\le\eta\).
The negative contribution to \(\sum D_r p_r\) thus has absolute
value at most seven. For \(r\ge2\eta n\) one has \(D_r\ge r/(8n)\).
It follows that
\[
 S\le8,\quad a_r\le8,\quad \sum |D_r|p_r\le15,\quad
 \sum r p_r\le128n,\qquad \sum p_r\le24\sqrt n .
\]
For the last bound split at \(12\sqrt n\).

The proof of (11) in the critical note gives
\(2\sum D_r a_r\le\sigma^2\sum p_r+10^5\).
Indeed the variance error is bounded by \(30(r+1)/n\) and
\(D_r^2\le2\delta^2+18((r+1)/n)^2\) as there, using the new
sums just obtained. Consequently
\(\sum r a_r\le 200 n^{3/2}+0.804\eta n\sum a_r\).
Since \(n C_{k-1-r}\le1+100\eta+2r/n\) by the slot formulas
and \(\mathbb E N\le1+0.201\eta\), (7) of the cubic bound gives
\[
                 nS\le(1+110\eta)\sum a_r+500\sqrt n.             \tag{5}
\]
For the slot estimate on increases use
\(b/(a+d z)\le1+1-z\) for \(0\le z\le1\). On decreases
use \(b/(a-dz-t/n)\le1+2/n\). The coefficient of \(p_r\) in
the bound on \(nR_r\) is at most four.

Use \(A,B,U_r,U(t),f(t)\) of the area argument (13)–(16) there,
allowing \(B\le2\). For \(v<0\) choose
\(A=0.3,\ B=1-v+0.3v^2\). Then \(f(t)=F_0(t+v)\) as for
\(0\le v\le0.4\), where
\(F_0(w)=(1-w)(0.3(1+w^2)-0.7w)\).
Here are explicit error allowances for the same telescoping:
* In (13) use \(10^5 h/D\) in place of \(10^4 h/D\).
  The estimates (14) hold unchanged for \(t_r\le100\), since
  \(D t_r=\sigma^2 r/n\) and the bound on \(\beta''\) on this
  interval of arguments is at most six. For \(v<0\) there is
  still \(U_r<-40,\ D_r>99D\) at the last index below 100,
  and the omitted tail coefficient stays negative.
* In replacing \(AD+U_rD_r\) by \(Df(t_r)\), use
  \(\sum_{t_r\le100}D t_r p_r\le30\). Indeed (14) and the bound
  on \(\sum|D_r|p_r\) suffice for \(v\ge0\). For \(v<0\) also
  use \(uD\le0.2\eta\) for \(r<2\eta n\), and
  \(D_r\ge r/(4n)-0.201\eta\) afterwards.
  More explicitly, on the whole sum
  \(\sum_{r\le100/h}p_r\le32/\eta+64n/(2\eta n)=64/\eta\)
  by the tail estimate above. Thus (14) gives the claimed 30.
  With \(|U|\le2\cdot10^4\) the error is below \(10^{-6}\).
* The term \(\sum U_r R_r\) is at most \(102 S\). Absorb it
  using (5), with \(500h\sqrt n<2.1\cdot10^{-6}\).
  This gives \(nh S\le B+D\sum f(t_r)_+p_r+10^{-5}\)
  when the positive part sum including \(D\) is at most ten.

For \(v\ge0\) the rest of the original comparison now applies.
In (7)–(9) of that proof only values of \(\beta\) at or below
\(x\) enter the no-mark bound, so \(\beta(x)\le1\) suffices.
The bound \(\beta'\le2Y\) still gives \(g'/g\le3\) here by the
slot formulas. The estimates (15)–(16) and the 159-cell
certificate imply \(nh S<2nh\Pr(J>0)\).

Suppose henceforth \(v=-u<0\), \(0<u\le0.33\). From (4),
with the same integral comparison as (16) there,
\[
 nh S\le 1+u+0.3u^2+
   2\int_0^2(0.81+2.01u z)F_0(z^2-u)_+\,dz+0.0001.              \tag{6}
\]
In fact the additional survival term uses \(D\eta/q=h\)
and the right sum in \(t=z^2\) with spacing \(h\).
The positive part is bounded by one, vanishes past \(t=4\)
and has Lipschitz constant 40 there, so the extra sum error
is at most \(2.01u\cdot 160h\). This also verifies the size
condition for the area bound.

## Counting the first correction to a tree

For each \(i\) put \(T_i=c_{i0},\ C_i=c_{i1}\). We will need
\[
           \frac{C_i}{nT_i}\ge0.60\,t_i^{3/2}
                     \quad(10^{22}\le i\le k).                    \tag{7}
\]
Here \(x>y\). The symbol \(C_i\) in (7)–(8) is a path
coefficient, distinct from the earlier block sum of slot weights. With independent offspring at \(y\) the variance
is within \(600\eta\) of \(\sigma^2\).

Let \(\epsilon=\operatorname{sign}(b-a)\) on each row.
The following two identities are formal:
\[
 \begin{split}
 T_i&=\frac1i[z^{i-1}]g(z)^i,\\
 C_i&=\frac12[z^{i-1}]g(z)^i
          \left(\frac{\beta'(z)}{1-\beta(z)}
                      +\sum_{a,b}\frac{\epsilon d}{a+\epsilon d z}\right).
 \end{split}                                                       \tag{8}
\]
To derive them, use inverse order \(l\) as a formal parameter.
Write \(g_l(z)=\prod_{\rm slots}(a+\epsilon d z+\epsilon l t)^\epsilon\)
with slot indices \(t\) as in the radius proof. Then
\[
   g_l=g(1+lR+O(l^2)),\qquad
   R=\frac12\left(\frac{g'}g+\sum_{a,b}\frac{\epsilon d}{a+\epsilon d z}\right)
\]
by summing the slot indices. With \(\mathcal D=s\,d/ds\) let
\(P\) be the constant-normalized formal solution of
\(l\mathcal D P=s g_l(l\mathcal D)P\). This is precisely the
factorial recurrence at order \(1/l\), without truncation,
since \(\sum(b-a)=1\). Each coefficient is defined over the
Laurent series field. The path expansion gives
\[
 K=l\mathcal D\log P=T(s)+l C(s)+O(l^2),
\]
with coefficients \(T_i,C_i\). Conjugating by multiplication
by \(P\) yields \(K=s g_l(K+l\mathcal D)1\).
In a power of \(K+l\mathcal D\), one derivative falling on
a later factor gives the binomial coefficient of order two.
Thus
\[
 T=sg(T),\qquad
 (1-\beta(T))C=T R(T)+\frac{Tg''(T)}{2g(T)}\mathcal D T.
\]
The expansion is valid coefficientwise, by first treating a
power and then expanding the inverse factors at zero. Each
undifferentiated \(T\) raises degree. Since
\(\mathcal D T=T/(1-\beta(T))\), this gives
\[
 C=\tfrac12\mathcal D T\left(\frac{\beta'(T)}{1-\beta(T)}
                     +\sum_{a,b}\frac{\epsilon d}{a+\epsilon d T}\right).
\]
Formal coefficient substitution \(s=z/g(z)\) in
\([s^i]\mathcal D T\,F(T)\) gives \([z^{i-1}]g(z)^i F(z)\)
by cancellation of the differential in the residue. This proves
both lines of (8).

The poles of \(\beta\) are the distinct real numbers
\(p=-a/(\epsilon d)\), all simple. On every interval between
successive poles \(\beta'>0\), with limits \(-\infty,+\infty\)
at the left and right ends. Since \(\beta(\infty)=\sum(b-a)=1\),
these intervals give all roots of \(1-\beta\), one in each.
In particular \(y\) lies between the negative and positive poles.
Both signs occur since a sole direction with net gap one cannot
have \(Y>1\).

Write the multiplier in parentheses in (8) as a sum of simple
fractions. The term from \(y\) is \(1/(y-z)\). Each other zero
\(b_0\) gives \(1/(b_0-z)\), and a pole \(p\) of multiplicity
\(j\) in the row list gives \(-(1+j)/(p-z)\).
The sum of absolute coefficients divided by absolute pole
locations, omitting the term at \(y\), is at most
\(3\sum d/a\le6Y<7\). Indeed match every other zero to the
adjacent pole closer to zero. All these locations are either
at most \(-1\) or at least 2.

Let \(b_j=[z^j](g(yz)/g(y))^i\). This probability sequence is
unimodal. Each Bernoulli or geometric factor is log concave with
interval support, and convolution preserves that property by
multiplying their lower triangular Toeplitz matrices, whose
two-row minors are nonnegative by the ratio test. After scaling
coefficients of degree \(i-1\) by \(y^{i-1}/g(y)^i\), the term
from \(y\) gives \(y^{-1}\sum_{j<i} b_j\). The combined error
from the others has absolute value at most \(14\max b_j\).
For a positive location sum a geometric series of ratio at most
\(1/2\). For a negative location the series alternates with
amplitude \(b_{i-1-l}(y/|p|)^l\), a unimodal sequence by log
concavity. Split at its maximum.

For \(i\ge10^{22}\), \(\max b_j\le0.404/(\sigma\sqrt i)\) and
\(\sum_{j<i}b_j>0.49\). For the second estimate, the Fourier
argument for (3), retaining the phase at \(j=i-l\), gives
\[
 \left|\sigma\sqrt i\, b_{i-l}
       -(2\pi)^{-1/2}e^{-l^2/(2i\sigma^2)}\right|<0.001.
\]
Indeed on \(|z|\le50\) in its scaled integral the logarithmic
error is bounded by \(10\cdot50^3/\sqrt i+600\eta\cdot50^2\),
and the unit phase changes no absolute error. Both omitted tails
are bounded by \(2e^{-25}\) each before Fourier normalization.
Sum for \(1\le l\le4\sigma\sqrt i\) and compare to the Gaussian
integral from zero to four, which exceeds \(0.499\) by the
elementary tail bound. The decreasing right sum loses at most
\(2/(\sigma\sqrt i)\) and the errors at most \(0.004\).
Dividing the second line of (8) by the first now gives
\[
 \frac{C_i}{nT_i}
     \ge \frac{i}{2n}\left(\frac{0.49\,\sigma\sqrt i}{0.404}-14\right)
     \ge0.60\, t_i^{3/2},
\]
using \(\sigma i^{3/2}/n=t_i^{3/2}\).

## Two and three marks

Normalize the unmarked paths of length \(i\) to a probability
distribution. On such a path the generating function for inserting
marks, relative to the unmarked weight, is a product of
\(1+\alpha z\) for increasing stays and \(1/(1-\alpha z)\)
for decreasing denominators, with
\(\alpha=(dH+t)/(na)\) at the corresponding height \(H\).
This follows by the path expansion of the cubic proof. In particular
\(0\le\alpha\le i/n\) because \(d\le a\) in this range. If \(M\)
is their sum, averaging gives \(\mathbb E M=C_i/(nT_i)\) and
the mean coefficient of \(z^r\) is \(P_{ir}/P_{i0}\).

For \(r=2,3\) the coefficient is at least
\((M-(r-1)i/n)_+^r/r!\). Indeed retain only distinct factors,
summing in order and removing at most \(i/n\) per previous
selection. Apply Jensen's inequality to this convex lower bound.
Since \(w_2\ge0.999,\ w_3\ge1.999\), (7) gives
\[
 \min\left(P_{i0},\sum_{r\ge2}w_rP_{ir}\right)
          \ge P_{i0} G(t_i),\quad
 G(t)=\min(1,Z^2/2+Z^3/3),\quad Z=0.59 t^{3/2}                    \tag{9}
\]
for \(i\ge10^{22}\). Here \(2i/n\le 2t_i^{3/2}/(\sigma\sqrt i)\).
In particular \(G(t)=1\) for \(t\ge4\).

## Lower bound from the centered branching law

For \(t_i\le4\) use the exact no-mark formula (6) of the critical
proof and tilt from \(x\) to \(y<x\). With
\[
                  E_u(t)=0.499u^2t-0.501ut^2+0.166t^3
\]
we claim
\[
              P_{i0}\le (y/x) Q_i \exp(6i/n-E_u(t_i)).            \tag{10}
\]
In fact the tilt factor is
\((y/x)\exp(-i\int_x^y(1-\beta(z))\,dz/z)\), and the integral
is at least \(0.499\delta^2/\sigma^2\) by the variance bound
on \([y,x]\). For the correction \(W_i\) use (7) of the
critical proof. For \(0\le s\le i/n\le6\eta\),
\[
 \int_{x-s}^x(1-\beta(z))\,dz/z
       \ge-1.001uD s+0.999\,\sigma^2 s^2/2.
\]
This follows from \(1/z\le1.001\) and
\(\beta'(z)\ge0.999\sigma^2\) there. Sum at \(s=l/n\) for
\(0\le l\le i-2\). Use \(\sum l\le i^2/2\) and
\(\sum l^2\ge i^3/3-2i^2\), absorbing the resulting quadratic
error in \(3i/n\). This proves (10). The quadratic discriminant
after dividing \(E_u(t)\) by \(t\) is nonpositive.

For a mesh \(z_l=10^{-4}(1.01)^l\), use all intervals
\([z_l,z_{l+1}]\) with \(z_{l+1}\le2\). On a parameter cell
\([a,b]\subset[0,0.33]\) put
\[
 \begin{split}
 e_l&=(0.499a^2z_l^2-0.501b z_{l+1}^4+0.166z_l^6)_+,\\
 L(a,b)&=0.999a+
 0.79\left(\tfrac12+\sum_l
   (1-e^{-e_l}(1-G(z_l^2)))(1/z_l-1/z_{l+1})\right).
 \end{split}
\]
Then
\[
                         nh B_*\ge L(a,b)-10^{-5}.                \tag{11}
\]
Indeed set the gain to zero below \(i=10^{22}\) and beyond \(k\)
set the residual probability to zero. By (9), bound \(B_*\)
from below by one minus the total no-mark probabilities after
multiplication by one minus the gain. By (10), dropping \(6i/n\)
costs at most \(7h\sum_{i\le4/h}5/\sqrt i\le140\sqrt h\)
after scaling by \(nh\). Subtract from \(\sum Q_i=1\).
The constant contribution is \(nh(1-y/x)\ge0.999u\) by
\(\beta(x)-\beta(y)=uD\) and the derivative bound on \([y,x]\).
All remaining terms are nonnegative since \(E_u\ge0\).
On \(z_l^2\le hi<z_{l+1}^2\) the gain applies and the last
factor in parentheses in the sum bounds the reciprocal-length
integral. More explicitly, by (3),
\[
 nh(y/x)\sum_{z_l^2\le hi<z_{l+1}^2}Q_i
                   \ge0.79(1/z_l-1/z_{l+1})
\]
by the integral comparison in (9) of the critical proof, since
\(y/x>0.999\) and \(z_l^2/h>10^{24}\).
The same comparison for \(hi\ge4\) gives the extra \(0.79/2\).

## Finite comparison

Use 165 equal cells of length \(1/500\) on \([0,0.33]\).
For each take the right side of (6) without the final error,
evaluating the constant terms at \(b\). Bound the integral by
upper rectangles on 2000 equal intervals on \([0,2]\), using
the full cell for the polynomial and the upper endpoints in
the positive linear factor. The [real-ball checker](verify_multivariate_supercritical_mark_cancellation.py)
at 96-bit precision verifies that twice \(L(a,b)\) exceeds this
upper bound by more than \(0.02\) in every cell. This leaves
more than the combined errors in (6) and (11), proving (2)
and the theorem. The earlier certificate for \(v\ge0\) remains
part of the proof.

~~~sh
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_critical_queue.py
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_supercritical_mark_cancellation.py
~~~

Both checks use CPython 3.12 and python-flint 0.9.0. As a
supplement the second checker compares (8) with the path recursion
using exact rational series for 400 choices of profile and length.
The proof of (8) is uniform and independent of those samples. The order
threshold leaves the finite-order mixed homogeneous problem
and the rest of the supercritical range open.
