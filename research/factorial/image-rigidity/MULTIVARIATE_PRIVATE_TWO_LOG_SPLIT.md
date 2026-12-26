# Private degree two by splitting the logarithm

Let \(a,b\) be distinct nonnegative integer exponent columns in any
finite dimension. Discard equal rows and orient so that \(a_i>0\)
in all remaining rows. Assume the rows with \(b_i=0\) have total
degree two, so they are either \((2,0)\) or two copies of \((1,0)\).
Call the remaining rows shared. Write \(d_i=b_i-a_i\) and
\[
 S=\sum_{\rm shared}d_i^2/\max(a_i,b_i),\qquad
 Q_m(z)=\sum_{k=0}^m\binom mk\prod_i(ma_i+kd_i)!\,z^k.
\]

**Theorem.** The roots of \(Q_n,Q_{n+1}\) have disjoint arguments
for every \(n\ge100\). This also holds for every \(n\ge1\) if
\(S\le1/12\). Independent positive rescalings are allowed.
The polynomials are therefore coprime over every characteristic-zero
field, by a rational Bézout identity.

The [weighted curvature theorem](MULTIVARIATE_WEIGHTED_CURVATURE_TEN.md)
covers \(S\ge5\), and the [small terminals](MULTIVARIATE_ONE_PRIVATE_ENTROPY_THIRTEEN.md#matching-the-long-phase-hypotheses)
and [terminal fourteen](MULTIVARIATE_TERMINAL_FOURTEEN_ALL_PROFILES.md)
cover \(n\le13\). Hence for this private degree it suffices to
settle the 86 starting orders \(14\le n\le99\) and \(1/12<S<5\).
This range still contains infinitely many profiles.

In the notation of [Edo and van den Essen, Theorem 3.2 and Proposition 3.5](https://arxiv.org/pdf/1304.3956),
the two-variable reduction is a coprimality test with two special
support templates. [Rocks, §3.4 and Theorem 3.24](https://people.math.sc.edu/rocks/BradyRocksSFC2015.pdf)
gives the arbitrary-dimensional reduction and proves the
constant-plus-square case. We allow shared rows of either orientation
without any degree or dimension bound.

## Normalization and strategy

Allow a common Gaussian strength \(\tau\ge0\), put \(s=S+\tau\),
and use
\[
 H_m(z)=\sum_{k=0}^m c_{m,k}z^k,\qquad
 c_{m,k}=\binom mk e^{-\tau k(m-k)/(2m)}
 \prod_i\frac{(ma_i+kd_i)!}{(ma_i)!^{1-k/m}(mb_i)!^{k/m}} .
\]
This gives endpoint coefficients one. For \(\tau=0\) it uses only
a positive scalar and positive rescaling of \(Q_m\).

**Theorem (interlacing).** For \(N=n+1\), the two normalized polynomials have
simple roots, strictly interlacing in argument in \((0,2\pi)\),
starting and ending with order \(N\), in the following ranges.

* \(n\ge100,\ s\le5\).
* \(14\le n<100,\ s\le1/12\).

Both statements allow countably many shared rows with finite \(S\)
as in [the compactified arrays (9)](MULTIVARIATE_FIXED_TERMINAL_COMPACTIFICATION.md#exact-compactified-data).
We start with finite lists.

The [midpoint obstruction](MULTIVARIATE_MIDPOINT_RADIUS_OBSTRUCTION.md)
excludes the absolute half-log test at every radius throughout
\(S\le1/12\). Instead of truncating the polynomial near its middle,
we exponentiate a truncation of its logarithm. The discrepancy at
the far endpoint has both positive and negative Laurent degrees.
Its control uses positivity of the original formal logarithm through
degree \(m\). A second device bounds its higher coefficients by
averaging a ratio of factorials on a short interval of indices.
For small orders we work directly on root disks using the entire
Gaussian family and bounds for perturbations in forward differences.

## A positive logarithm through the full degree

Set \(h=1/m,\ U_m=c_{m,1}/m,\ \mathcal E=z\partial_z\). Define
\[
 G_h(w)=(1-w/(1-\gamma h))^{-1}G_{\rm sh}(w),\quad
 \gamma=\begin{cases}0&\text{two private units},\\
                     1/2&\text{one private two}.\end{cases}
\]
The shared part includes \(e^{\tau w}\) and the following factors
for each shared row, writing \(a=a_i,d=d_i\).
\[
 \prod_{l=1}^d(1+\tfrac{d/a}{1+lh/a}w)\quad(d>0),\qquad
 \prod_{l=0}^{|d|-1}(1-\tfrac{|d|/a}{1-lh/a}w)^{-1}\quad(d<0).
\]
Direct factorial ratios give
\[
 (k+1)c_{m,k+1}=mU_m G_h(kh)c_{m,k}\quad(0\le k<m).
\]
Here one private falling factor cancels the binomial numerator.
The remaining denominator is \(m-k\) or \(m-1/2-k\), up to a
constant already included in \(mU_m\).

Write \(T_m=m^{-1}\log H_m\) formally and \(C=\mathcal E T_m\).
Conjugating the recurrence by \(H_m\) gives
\[
                C=zU_m G_h(h\mathcal E+C)1\pmod {z^{m+1}}.        \tag{1}
\]
In fact \(\mathcal E H_m=mU_m zG_h(h\mathcal E)H_m\) through
degree \(m\). Conjugation of \(h\mathcal E\) adds multiplication by
\(C\). In the operator on the right we need only degrees through
\(m-1\). On that finite space the diagonal is \(0,h,\ldots,(m-1)h\),
strictly inside the Taylor radius of \(G_h\) at zero. Thus its
power series converges, also for the individual inverse factors.
The leading \(z\) makes the recurrence triangular. All coefficients
of \(C\) and \(T_m\) through degree \(m\) are nonnegative.

Regard the positive slopes of the linear or reciprocal factors,
including the private slope, as separate parameters \(\delta_f\)
and include \(\tau\) among them. In degree \(j\), every term of
(1) has the form
\[
        \text{positive constant}\ \cdot U_m^j h^p
                        \prod_f\delta_f^{e_f},\quad
        \sum_f e_f=j-1+p,\quad p\ge0 .                           \tag{2}
\]
Indeed each application of \(h\mathcal E\) costs one \(h\), each
insertion of \(C\) starts another subtree, and there are \(j-1\)
such insertions for \(j\) leading factors \(zU_m\). Equivalently
one obtains the count by induction on the total degree.

## Splitting off an exponential

Fix a common \(K<n\) for the adjacent orders. Put
\[
 T_{m,K}=[T_m]_{\le K},\qquad
 H_m=e^{mT_{m,K}}+z^m L_m,\qquad
 J_m=T_{m,K}-m^{-1}\log L_m .
\]
The last logarithm will be defined by an absolutely convergent
Laurent expansion on \(r\le |z|\le R\), \(0<r<1<R\).
For a Laurent series take the three absolute sums with weights
\(\max(r^j,R^j)(1,|j|,j^2)\). Products obey the Euler product
bounds, by the triangle inequality. If a series has bounds
\((a,b,c)\), \(a<1\), the log of one plus that series has bounds
\[
 \mathcal L(a,b,c)=
 \big(a/(1-a), b/(1-a), c/(1-a)+(b/(1-a))^2\big).
\]

Here is the advantage of (1). In degrees through \(m\),
\(e^{mT_{m,K}}\preceq H_m\), with equality through \(K\).
Therefore the negative degrees \(-l\) of \(L_m-1\) are bounded by
\(c_{m,m-l}\) for \(1\le l\le m-K-1\) and vanish thereafter.
For the nonnegative degrees use exactly the coefficients of
\(z^{-m}e^{mT_{m,K}}\) in absolute value, including degree zero
since \(c_{m,m}=1\).

Let \(t(z)\) majorize both heads \(T_{m,K}\) coefficientwise,
and let \(a_0,a_1\) bound the first two norms of
\(N(T_{N,K}-T_{n,K})\). Write
\((t_0,t_1,t_2)=(t,\mathcal E t,\mathcal E^2t)(R)\).
If \(\mathcal L\) applied to a common triple for \(L_m-1\) gives
\(e_0,e_1,e_2\), set
\[
 F=t_1+e_1/n,\quad G=t_2+e_2/n,\qquad
 A=a_0+(2+1/n)e_0,\quad B=a_1+(2+1/n)e_1 .
\]
These bound the first two Euler norms of each \(J_m\) and the mass
and first Euler norm of \(N(J_N-J_n)\), respectively. We check
\[
 t(r)+e_0/n<-\log r,\quad t_0+e_0/n<\log R,\quad F<1,\quad
                       B+GA/(1-F)<1-F .                         \tag{3}
\]

For each angle solve \(u_m=\Re J_m(e^{u_m+i\theta})\).
The first three tests give existence between \(\log r,\log R\)
and uniqueness. The phase \(b_m=m(\theta-\Im J_m(e^{u_m+i\theta}))\)
increases strictly, since its derivative is
\(m|1-\mathcal E J_m|^2/\Re(1-\mathcal E J_m)\).
The series have real coefficients, so \(b_m\) runs from zero to
\(2\pi m\). The odd multiples of \(\pi\) give \(m\) distinct roots
by the exponential split, exhausting the degree.

At a fixed \(0<\theta\le\pi\),
\(|u_N-u_n|\le A/(N(1-F))\) and \(b_n/n\) lies between
\((1-F)\theta\) and \((1+F)\theta\). Use
\(|\sin(j\theta)|\le |j|\theta\) on the adjacent difference and
on the log-radius derivative during the change of radius. Then
\[
  |b_N-b_n-b_n/n|\le \theta(B+GA/(1-F)).
\]
Hence \(0<b_N-b_n<2\pi\) by (3). At each lower root the upper
phase lies strictly between successive odd multiples. Conjugation
gives the remaining angles and proves interlacing.

## Low log coefficients and their variation

Take \(n\ge100,\ s\le5\). Put
\[
 X=\tau+\sum_{\rm shared}d_i^2/a_i,\qquad
          S_0(x)=x/(1+\min(x,\sqrt x)).
\]
Each relative gap \(|d_i|/a_i\) is at most \(\min(X,\sqrt X)\).
It is also at most five, since a larger positive gap ratio would
give \(d_i\ge6\) and \(d_i^2/(a_i+d_i)>5\). Thus
\(S_0(X)\le s,\ X\le6s\le30\). Use a box \(x\le X\le y\) and
a lower starting order \(a\le n\). Write
\[
 \begin{split}
 h_0&=1/a,\quad q=\min(1,y),\quad v=\max(1,\sqrt y),\\
 U_*&=\frac{(a!)^{2/a}}{a^2}
 \exp\left(-\frac{(1-h_0)(1-h_0/2)x}{2(1+(1+h_0)\sqrt x/3)}\right),\\
 \lambda_n&=3+\log(n+1)+11y/10 .
 \end{split}
\]
For \(n\le m\le N\) use Gamma interpolation of the first factor.
We have
\[
             U_m\le U_*,\qquad 0\le -m^2(\log U_m)'\le\lambda_n. \tag{4}
\]
For clarity, the [private factorial comparison](MULTIVARIATE_ONE_PRIVATE_ENTROPY_THIRTEEN.md#the-private-factorial-estimates)
bounds the private part by \((m!)^{2/m}/m^2\), decreasing with
order by the [positive-start derivative](MULTIVARIATE_ABSOLUTE_CURVATURE_15.md#exact-derivative-at-a-positive-start).
The [directed first coefficient calculation](MULTIVARIATE_WEIGHTED_CURVATURE_TEN.md#a-directed-estimate-using-the-actual-first-coefficient)
bounds the shared loss below by summing
\((1-1/m)d_i^2 f(a_i+(1+1/m)d_i/3)/2\),
\(f(w)=1/w-1/(2mw^2)\). Decrease \(f\) by using
\(a_i(1+(1+1/m)\sqrt X/3)\) as argument, use \(a_i\ge1\),
and decrease \(X\) to \(x\) by monotonicity of \(X/(1+c\sqrt X)\).
The derivative bounds in the same calculation are
\(2+\log m+1/(2(1-1/m))\) for the private loss and
\(11X/10\) for the shared loss after multiplication by \(m^2\).
The Gaussian has loss \(\tau(1-1/m)/2\), compatible with both bounds.

For degrees through a chosen \(J\le K\) use the model
\[
 G^*_h(w)=(1-w/(1-h/2))^{-1}
                  (1-qw/(1-vh))^{-y/q}.                        \tag{5}
\]
It majorizes \(G_h\) coefficientwise in both \(w\) and \(h\) after
taking absolute coefficients. Indeed an increasing-row slope
\(\delta_f=(d_i/a_i)/(1+lh/a_i)\) has absolute series bounded by
\((d_i/a_i)/(1-vh)\). Majorize each linear factor by its exponential.
A decreasing row contributes inverse factors with numerator slopes
\(|d_i|/a_i\le q\), each with denominator at least \(1-vh\)
in the same power series sense. In the logs of those inverse factors
use \((|d_i|/a_i)^l\le q^{l-1}|d_i|/a_i\). All the numerator slopes
summed with multiplicities and \(\tau\) give \(X\). This proves (5)
by exponentiation, with the private factor treated separately.

Use (1) with \(U_*,G_h^*\) and denote the normalized log by \(t^*\).
At \(h=h_0\) the coefficients \(t_j=t^*_j,\ d_j^*=h_0\partial_h t_j^*\)
are evaluated at fixed \(U_*\). For the selected degrees we check
\(h_0(qJ+v)<1,\ h_0(J+1)<1\), ensuring convergence in a
neighborhood of the evaluation point. The majorization gives
\[
 [z^j]T_{m,K}\le t_j,\qquad
 N|[z^j](T_{N,K}-T_{n,K})|
             \le d_j^*+\frac{\lambda_a}{a}j t_j.                 \tag{6}
\]
For the second inequality, apply (4) and the differentiated majorant
to \(h\) at fixed \(U\), then to the factor \(U^j\).
Use \(N\int_n^N m^{-2}dm=1/n\) and the decrease of
\(\lambda_n/n\). All bounds use nonnegative model coefficients.

For explicit evaluation let \(M_0=1\) and
\(M_{k+1}=M_k U_* G_h^*(kh)/(h(k+1))\).
Then \(t^*=h\log M\) through \(J\).
The checker forms the series \(D\) with coefficients
\(D_k=M_k\sum_{l<k} h\partial_h\log(G_h^*(lh))\) including the
dependence of the argument on \(h\). Thus
\(d_j^*=h[z^j](D/M-(\mathcal E-1)\log M)\).

## A ratio bound for the higher log coefficients

When \(J<K\) take \(K=\lfloor .68n\rfloor\). For \(J<j\le K\)
we will bound the positive series (2) even with \(h\) replaced by
\[
                   h'=1.05/m
\]
in its explicit powers only, retaining the actual \(U_m,\delta_f\)
at both orders \(m=n,N\). This small increase controls the adjacent
variation. In the next calculation \(m\) is either of these integers.

Let \(D_j\) be the resulting coefficient of \(C\).
The tilted recurrence is well defined through the degrees used
below, since all its inverse factors have slopes at most
\(1/(1-h)\), and the arguments will be below .87.
Form positive moments \(M_0=1,\ M_{l+1}/M_l=
 U_m G_h(lh')/((l+1)h')\).
By (1), \(D_j=[z^j]h'\mathcal E\log M\). Positivity in the identity
\(h'\mathcal E M=(\sum_i D_i z^i)M\) gives
\[
 D_j\le (t+j)h'\frac{M_{t+j}}{M_t}
                      \le\frac{M_{t+j}}{M_t}
                  \quad\text{if }(t+j)h'<.87.                   \tag{7}
\]
The integer \(t\ge0\) is free. We choose it so that the shared factors
in the ratio, including their first coefficient normalization,
contribute at most one.

### Comparing the shared factors

Write \(w=jh'\le .714\) and \(\phi(v)=\log(1+5v)\).
Choose a center \(c<.49\) with
\[
 \frac1w\int_{c-w/2}^{c+w/2}\phi(v)\,dv
              \le\int_{-.01}^{.99}\phi(v)\,dv,\qquad
                 c-.0105-w/2>0.                                \tag{8}
\]
Take \(t=\lfloor(c-w/2)/h'\rfloor\). Then
\([th',(t+j)h']\) has center in \([c-.0105,c]\), and is strictly
inside \([-.01,.99]\), with right endpoint below .87.
Its average of \(\phi\) is bounded by the right side of (8).

This average comparison also holds for every increasing convex
function of \(\phi\). Indeed, parameterize both intervals by the
same uniform variable on \([0,1]\). After applying \(\phi\), the
inner value starts higher and ends lower, with a single crossing.
Subtract the tangent line of the convex function at the crossing.
The remainder for the inner interval is pointwise smaller on
each side. The line itself has the required average comparison
by its nonnegative slope. This argument applies to
\(\log(1+\delta v)\) for \(0<\delta\le5\), since as a function
of \(\phi\) it is \(\log(1-\delta/5+(\delta/5)e^\phi)\).
It also applies to the increasing convex functions of \(v\)
given by \(-\log(1-\delta v)\) for the inverse shared factors,
and to \(\tau v\), since \(v=(e^\phi-1)/5\). For these inverse
factors \(\delta\le1\) because \(a_i>|d_i|\) and the denominator
shift uses \(l<|d_i|\).

Consequently the average of \(\log G_{\rm sh}(lh')\) for
\(t\le l<t+j\) is at most that of \(\log G_{\rm sh}(l/m)\)
for \(0\le l<m\). For the first use left sums on the inner
interval. For the second use right sums on \([-1/m,1-1/m]\),
which is at least as far right as \([-.01,.99]\).
But the shared part of \(\log U_m\) is precisely the negative
of this latter discrete average by the unit endpoint at \(m\).
This gives the desired cancellation in (7).

### Averaging the private factor

The remaining first coefficient costs at most
\(U_0=(a!)^{2/a}/a^2\) by (4). In the \(l\)-th ratio the private
denominator satisfies
\(1-lh'/(1-\gamma h)\ge1-(l+1/2)h'\).
For \(-\log v\) use a right sum and for \(-\log(1-v)\) use a
midpoint sum bounded by the integral by convexity. Thus
\[
 \frac{\log D_j}{j}\le
 \log U_0+\frac1w\int_{th'}^{(t+j)h'}-\log(v(1-v))\,dv .
\]
This integrand is convex and symmetric about \(1/2\).
Its interval average increases with width at fixed center, and
increases as the center moves left below \(1/2\).
With \(F(v)=-v\log v+(1-v)\log(1-v)\) an antiderivative is
\(2v+F(v)\).

Here are the exact bounds used in the replay. On each interval
\([l,b]=[(i-1)/200,i/200]\), \(1\le i\le149\), choose \(c\)
in thousandths satisfying (8), using the left endpoint \(l\)
for the first test (concavity of \(\phi\)) and \(b\) for the second.
Use the value at the center when \(l=0\). Set
\[
 d_i=\frac{F(c-.0105-b/2)-F(c-.0105+b/2)}b,\qquad
 \rho_j=\log U_0+2-\min_{i\le\lceil210j/a\rceil}d_i .
\]
In this formula \(d_i\) are table entries, separate from the
original row gaps. Thus \(D_j\le e^{j\rho_j}\) whenever the
index is in the table. For uniform estimates with \(a=300\),
cap the index at \(\lceil210\cdot204/300\rceil\) since
\(w\le1.05\cdot .68\). Use
\[
         t_j=e^{j\rho_j}/j,\qquad d_j^*=(8+6j/a)t_j.             \tag{9}
\]

### Why the adjacent bound survives

For a fixed term (2) compare its values at \(n,N\).
The inverse slopes decrease with order and their log changes have
absolute value at most \(1.02/(nN)\) by their denominators.
Increasing-row slopes increase, with log changes at most \(5/(nN)\).
The Gaussian slope is fixed. For the ratio \(r_*\) of the upper
term to the lower, (4) and (2) give
\[
 -\log r_*\le\frac{\lambda_n j+1.02(j-1+p)}{nN}
                    +p\log(1+1/n),\qquad
 \log r_*\le\frac{5j}{nN}.
\]
In the last inequality the \(p\) factors of \(h\) absorb
\(5p/(nN)\) since \(\log(1+1/n)\ge1/N\).
Ignore identically zero terms.
If \(r_*\le1\), use \(1-r_*\le-\log r_*\).
Otherwise use \(e^x-1\le xe^x\) and \(j\le .68n\).
In either case
\[
 N|r_*-1|\le (\lambda_n+6)j/n+1.03p
               \le (\lambda_n+6)j/n+8(1.05)^p .
\]
The last comparison follows by maximizing \(x/(1.05)^x\).
Sum the positive terms, using the inflated bound for the \(p\)
part and positivity to bound the uninflated terms as well.
After division by \(j\) this gives exactly (6) with (9).

## Replay of the annular tests

In both ranges below divide \([0,30]\) at \(2,5,10\), with widths
\(1/20,1/10,1/4,1\) respectively on the four pieces. For the bounds
\(a_0,a_1\) sum the right side of (6) with weights \(R^j,jR^j\).
Use \(S_0(x)\le s\).

For \(100\le n<300\) take \(a=n\).
When \(x<2/5\) choose \(K=J=\lfloor .73n\rfloor\) and
\((R,r)=(1.245,.866)\). Otherwise take \(K=\lfloor .68n\rfloor\),
\[
 R=1+\frac{249}{1000+530x},\qquad
 r=1-\frac{138}{1000+340x},
\]
and \(J=32,22,18,16\) according as \(x\) lies below one,
from one to below two, from two to below four or from four onwards.
These are choices of bounds for the whole box. Use (5) through \(J\)
and (9) thereafter up to \(K\).

At negative degrees \(-l\) bound the contribution at \(r\) by
\[
 \binom ml (l!)^2 (m!)^{-2l/m} r^{-l}
                         e^{-S_0(x)l(m-l)/(2m)},                 \tag{10}
\]
by the private comparison and the
[shared chord bound](MULTIVARIATE_WEIGHTED_CURVATURE_TEN.md#a-directed-estimate-using-the-actual-first-coefficient).
Sum for \(1\le l\le m-K-1\). For the nonnegative degrees of
\(L_m-1\), use \(e^{mt}\) with \(t=\sum_{j=1}^K t_jz^j\).
Its triple after shifting and keeping indices at least \(m\) is
\[
 R^{-m}\left[e^{mt_0}
 \big(1,mt_1-m,mt_2+(mt_1-m)^2\big)
 -\sum_{j<m}[z^j]e^{mt}R^j(1,j-m,(j-m)^2)\right].
\]
Here \(t_0,t_1,t_2\) in the first term denote the three evaluations
in (3). The subtraction is performed entirely on the majorant.
Every retained coefficient of the model exponential dominates
the corresponding actual exponential coefficient. Add the
negative-degree triple and take componentwise maxima
over both orders before applying \(\mathcal L\).

For **all \(n\ge300\)** take \(a=300,\ J=32,\ K=\lfloor .68n\rfloor\),
\((R,r)=(1.245,.866)\). Use (9) for \(33\le j<204\), and from 204
sum the geometric envelope \((Re^{\rho_{204}})^j\) for the first
Euler norm. For mass divide that envelope by 204, for the second
Euler norm multiply by \(j\). This gives a common tail triple
\((p_0,p_1,p_2)\). Use \(p_0\) also at \(r\). The extra terms
from \(d_j^*\) in (6) are bounded by \(8p_i+6p_{i+1}/a\),
\(i=0,1\).

For nonnegative Laurent degrees bound \(j-m\) by \(j\) for
\(j\ge m\) and retain the whole exponential series. With
\(g=\log R-t_0\) this gives
\[
    e^{-mg}(1,mt_1,mt_2+(mt_1)^2).
\]
The replay verifies \(ag>2\), so use \(m=a\) in this bound.
At negative degrees drop the shared factor and use
\(l!(e^2/(mr))^l e^{-l(l-1)/(2m)}\) by the falling numerator
and \(m!\ge(m/e)^m\). For \(1\le l<98\) this decreases in \(m\ge a\).
For \(l\ge98\), \(l/m\le .32+1/a<z=.324\), so the \(l\)-th root is
at most
\[
 \frac zr\exp\left(1+\frac{1+\tfrac12\log98}{98}-z/2+1/(2a)\right)
\]
by the [upper Stirling bound](MULTIVARIATE_ONE_PRIVATE_ENTROPY_THIRTEEN.md#the-private-factorial-estimates)
and monotonicity of \(v e^{-v/2}\) here. Use the resulting geometric
triple. This completes the tests for the first range.

## A Gaussian comparison for the short orders

Now take \(14\le n<100,\ s\le1/12\). Set
\[
 x=1/11,\quad V=\tau+\sum_{\rm shared}d_i^2/\min(a_i,b_i)\le x .
\]
Indeed \(|d_i|/\max(a_i,b_i)\le S\le1/12\). This also bounds
the largest \(|d_i|/a_i\) by \(x\).
Let \(A_m(k)\) be the shared product including the Gaussian and
\(f_m(w)=\log A_m(mw)/m\) with Gamma interpolation. Define
\[
 \sigma=2\int_0^1(1-u)
      \left(\tau+\sum_{\rm shared}\frac{d_i^2}{a_i+d_i u}\right)\,du .
\]
This is a common parameter for the two orders, in \([0,x]\).

### A bound in forward differences

Write \(f_m(w)=\sum_{l\ge2} f_l(w^l-w)\), using the zero endpoints.
The [polygamma estimate](MULTIVARIATE_ONE_PRIVATE_CANCELLED_GAMMA_BUDGET.md#cancellation-and-the-derivative-bounds)
gives \(|f_l|\le x^{l-1}/(l(l-1))\) for \(l\ge3\), since each
row contributes at most
\((d_i^2/a_i)(|d_i|/a_i)^{l-2}/(l(l-1))\).
The Gamma arguments have no singularities for \(|w|<1/x\).
By the [Gamma chord integral](MULTIVARIATE_ORIENTED_ENDPOINT_PRODUCT_CRITERION.md#a-gamma-chord-bound-in-both-orientations),
\[
 \left|-f_m'(0)-\sigma/2\right|\le
  \frac1{4m}\sum_{\rm shared}d_i^2/\min(a_i,b_i)^2
 \le x^2/(4m).
\]
Indeed integrate the curvature difference against \(1-u\) and
use \(1- t/2\le t/(e^t-1)\le1\). For the last step use the
nonzero integer gaps.

For a box \(|\sigma-c|\le b\) let \(P_m\) be the polynomial with
the actual private factors and only the Gaussian of strength \(c\).
The ratio of the actual coefficient to this model coefficient is
\[
 1+m w(1-w)D(w)
       =\exp\{m(f_m(w)+cw(1-w)/2)\},\qquad w=k/m .
\]
After dividing the exponent by \(m w(1-w)\), the absolute Taylor
coefficients are bounded by those of
\[
             g(w)=b/2+x^2/(4m)+\frac{x^2 w}{6(1-x)(1-xw)} .
\]
The constant uses the derivative at zero, and each higher
coefficient of index \(i\ge1\) costs at most
\(\sum_{l\ge i+2}|f_l|\).
Consequently the absolute Taylor coefficients of \(D\) are
majorized by
\[
 V_*(w)=g(w)\frac{e^{Y(w)}-1}{Y(w)},\qquad Y(w)=m w(1+w)g(w),
\]
with the continuous value at zero. In particular
\[
  |\Delta_k^j D(k/m)|_{k=0}\le W_j:=
                       \Delta_k^j V_*(k/m)|_{k=0}\quad(0\le j\le m).
\]
Indeed the forward differences at zero of every nonnegative
integer power of \(k\) are nonnegative, by integration of
derivatives or by the Stirling numbers. Absolute convergence
through \(w=1\) permits termwise differences.

### The disks

Let \(Q=\mathcal E(1-\mathcal E/m)P_m\), and write
\(A_j,B_j\) for the Taylor coefficients of \(P_m(z(1+u))\)
and \(Q(z(1+u))\) in \(u\) at zero, for a proposed center \(z\).
The factor \(m w(1-w)\) above is exactly the multiplier of \(Q\).
Newton expansion of \(D(k/m)\) expresses the error at \(Z=z(1+u)\)
as a sum of the forward differences times \(Z^j Q^{(j)}(Z)/j!\).
Hence on \(|u|=\rho\) its modulus is at most
\[
       \sum_l |B_l|\sum_{j\le l}\binom lj W_j
                       (1+\rho)^j\rho^{l-j}.
\]
The checker adds \(\sum_{j\ne1}|A_j|\rho^j\) and compares strictly
with \(|A_1|\rho\). By [Rouché's theorem](https://dlmf.nist.gov/1.10.iv)
there is exactly one actual root in this disk, counted with
multiplicity. Proposed centers come from numerical root midpoints
of \(P_m\). Their accuracy is fully tested by this inequality.

Use both private partitions. Divide \([0,1/11]\) into
\(\lceil N^2/176\rceil\) equal closed intervals with disjoint
interiors, using midpoint \(c\) and half-width \(b\).
For the open upper half-plane take \(\lfloor m/2\rfloor\)
centers from each order, checking that their arguments alternate
starting with \(N\) between zero and \(\pi\).
With \(\delta\) the smaller angle gap to the neighbors including
the two boundaries, set \(\rho=\min(.45/m,\sin(.49\delta))\).
The angular width on either side is at most \(.49\delta\), so
all the disks remain in the open upper half-plane with disjoint
argument intervals. Conjugation supplies the other nonreal roots.
The odd degree has one remaining simple negative real root by real
coefficients and positivity on the nonnegative axis. This gives
strict interlacing in the claimed order.

## Limits and replay

For countably many rows truncate the shared list and put the
omitted shared curvature into \(\tau\). At each fixed \(n\)
the coefficients converge by the
[fixed-terminal compactification](MULTIVARIATE_FIXED_TERMINAL_COMPACTIFICATION.md#exact-compactified-data).
Pass to a subsequence in one of the finitely many certified boxes.
For short orders the same strict disk bounds hold in the limit
since the boundary errors converge uniformly there. In the annular
argument the head is a finite polynomial in the coefficients, so
the exponential and its first two derivatives converge on compact
sets. Each finite partial norm of the Laurent error passes to the
limit with the same bounds, hence so does the full norm. The strict
margins in (3) persist.

The internal interval replay uses
[verify_multivariate_private_two.py](verify_multivariate_private_two.py)
and the triple routines from
[verify_multivariate_weighted_curvature_ten.py](verify_multivariate_weighted_curvature_ten.py).
From the repository root run

~~~sh
.venv/bin/python research/factorial/image-rigidity/verify_multivariate_private_two.py
~~~

With CPython 3.12.3 and python-flint 0.9.0 it passes 3,932 short
intervals, 22,000 middle intervals and the uniform comparison from
300 onwards. The finite interval tests are part of the proof.
They cover continuous parameters, with no bound on row counts.
