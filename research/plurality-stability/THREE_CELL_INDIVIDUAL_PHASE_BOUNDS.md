# Individual aligned phase bounds and a directed projection exclusion

Let \(p_i(t)\) be the circular widths of an actual balanced three-cell
Gaussian noise-stability maximizer in its active plane, with
\(t=|x|^2/2\) and \(d\nu(t)=e^{-t}dt\).
Write \(z_i=p_i-1/3\), \(\delta_i=\int p_i(1-p_i)\,d\nu\), and
\[
 R_i=\langle z_i,K_0 z_i\rangle_\nu,\qquad
 d(r)=S_r(T)-2S_r(H)-1/9 ,
\]
where \(K_0\) is the radial Mehler operator and \(H\) is a Gaussian
halfspace of measure \(1/3\).
Every label has stability at least \(1/9+d(r)\).
See the [radial flux and individual stability comparison](THREE_CELL_RADIAL_FLUX_IMPURITY.md).

## A common width and angular-spectrum bound

By circular rearrangement, the function assigning the centered arc
of width \(p_i(t)\) at each radius gives an upper bound on the label's
stability. Its angular coefficient of order \(m\ne0\) equals
\(\sin(m\pi p_i(t))/(m\pi)\). The Gaussian OU operator preserves the
angular order \(|m|\), and its Hermite degrees on that sector are
\(|m|,|m|+2,\ldots\). Thus the nonradial part of the one-label
aligned stability is at most \(\int\chi_r(p_i)\,d\nu\) with
\[
 \chi_r(v)=\frac{2}{\pi^2}\sum_{m\ge1}
           \frac{r^m}{m^2}\sin^2(m\pi v).
\]
The bound uses the same width in every angular harmonic.

Put \(a_r=4\chi_r(1/2)\). Then
\[
 \chi_r(v)\le a_r v(1-v)
 \quad\text{for }0\le v\le1,\qquad
 a_r=\frac{8}{\pi^2}\sum_{\substack{m\ge1\\m\ {\rm odd}}}\frac{r^m}{m^2}<r .
\]
To prove the first inequality, let \(g(v)=\chi_r(v)-a_r v(1-v)\).
The series gives
\[
 g''(v)=2\left(
       \frac{1-r^2}{1-2r\cos(2\pi v)+r^2}-1+a_r\right),
\]
which decreases strictly on \((0,1/2)\).
Hence \(g'\) is strictly concave there. Since
\(g(0)=g(1/2)=g'(1/2)=0\) and \(g'(0)=-a_r\), the derivative is
negative before its first zero and positive after it until the
midpoint. Indeed it is positive somewhere by its zero integral,
and its positive superlevel interval reaches the midpoint by
strict concavity. Thus \(g\le0\) on the first half, and symmetry
gives the other half. For \(a_r<r\), the odd coefficient weights
sum to one by angular Parseval at \(v=1/2\), and \(r^m<r\)
for \(m>1\).

Consequently for \(q_r=\max(r^2,a_r)<r\) every actual maximizer
must satisfy the convex quadratic width test
\[
 d(r)\le R_i+q_r\delta_i
       =\frac{2q_r}{9}-\langle z_i,(q_rI-K_0)z_i\rangle_\nu .
\]
One may keep the full nonnegative correction
\(\int [q_r p_i(1-p_i)-\chi_r(p_i)]d\nu\) on the left.
At \(r=.95\) a 200-term geometric tail gives
\(a_r<.903055111\), so the simpler \(q=9031/10000\)
is valid and exceeds \(r^2\).

## A directed two-dimensional outer projection exclusion at .95

Use the single probe \(\varphi\) of the \(r=.95\) point receipt in
[AP7](THREE_CELL_SHARP_ALIGNED_PAIR.md) with its stored sign.
Set \(\beta_i=\int\varphi z_i\,d\nu\) and sort the labels so
\(\beta_1\ge\beta_2\ge\beta_3=-\beta_1-\beta_2\).
A necessary condition for an actual maximizer is
\[
 \beta_1+(j/8)\beta_2<C_j,\qquad j=0,\ldots,8,
\]
where
\[
(C_0,\ldots,C_8)=
(.20795,.19653,.18510,.17368,.16226,.15102,.14004,.12949,.12014).
\]
The maximum of \(\beta_1^2+\beta_2^2+(\beta_1+\beta_2)^2\) on the
closed polygon with these bounds is \(13036213/200000000\).
In particular every actual maximizer has \(|\beta|<.25531\).
The polygon result excludes a complete outer projected region.
It leaves the interior and does not establish optimality at .95.

Here is the support bound. Let
\(B=qI-K_0\), \(H_0=r^2I-K_0\), \(c=q-r^2>0\), and
\(E_0=2q/9-.16563\). The precise lower bound \(d(.95)>.16563\)
is verified by the individual stability checker.
For any balanced reference functions \(u_i\),
\[
 \langle z_i,Bz_i\rangle\ge
    c\|z_i\|_2^2+2\langle H_0u_i,z_i\rangle
                      -\langle u_i,H_0u_i\rangle .
\]
This follows from \(H_0\succeq0\) on mean-zero radial functions.
For a direction \(s=(1,\theta,0)-\frac13(1+\theta)\mathbf1\),
choose nonnegative multipliers \(\lambda_i\) and balance prices
\(\xi_i\). Adding the slacks of the three necessary tests gives
\[
 s\cdot\beta\le
 \sum_i\lambda_i(E_0+\langle u_i,H_0u_i\rangle)+
 \int \max_{\substack{z_i\ge-1/3\\\sum_i z_i=0}}
          \sum_i \big(\ell_i(t)z_i-c\lambda_i z_i^2\big)\,d\nu(t),
 \quad \ell_i=s_i\varphi-\xi_i-2\lambda_i H_0u_i .
\]
The pointwise domain is the shared triangle. A common scalar
Lagrange price in its sum constraint bounds the maximum by
three scalar quadratic maxima on \([-1/3,2/3]\).
The numerical bisection only chooses the common price. Its
rounded value need not be optimal for the certified inequality.

The fixed reference functions are balanced step functions with
dyadic inputs corrected by their exact ordinary means. For the
directed pressure evaluation, put \(k=r^2/(1-r^2)\).
The conditional radial law at \(t\) is the mixture of
\(\operatorname{Gamma}(n+1,1-r^2)\) with
\(n\sim\operatorname{Poisson}(kt)\). If \(c_{n,i}\) is the
mean of \(u_i\) under this gamma law, then
\(K_0u_i(t)=e^{-kt}\sum_n c_{n,i}(kt)^n/n!\).
The positive identity
\(\langle u_i,K_0u_i\rangle=(1-r^2)\sum_n r^{2n}c_{n,i}^2\)
allows the constant \(\langle u_i,H_0u_i\rangle\) to be bounded
above by dropping the positive tail in the subtracted term.

In \(y=\sqrt t\), on each interval of constancy of the reference,
the checker enclosures of \(\ell_i''\) use the shifted probe
polynomial and the first two differences of \(c_{n,i}\).
For the latter,
\[
 \frac{d^2}{dy^2}K_0u_i(y^2)
  =2k\,\mathbb E(\Delta c_{n,i})+
             4k^2y^2\,\mathbb E(\Delta^2 c_{n,i}),
\]
with expectation under \(\operatorname{Poisson}(ky^2)\).
The Poisson tail through \(n=340\) is bounded by a geometric
ratio for \(0\le y\le5\). The support is convex in \(\ell\)
and is \(4/3\)-Lipschitz in the maximum coordinate norm.
Therefore the linear interpolation of its two endpoint
enclosures, plus \(\frac16\) times the squared mesh width times
the largest pressure second derivative bound, is a pointwise
upper bound. Gaussian moments integrate the linear interpolation
exactly. Beyond \(y=5\), Cauchy–Schwarz bounds the probe's \(L^1\)
tail by \(e^{-25/2}\|\varphi\|_2\), and
\(|H_0u_i|\le(r^2+1)\|u_i\|_\infty\) handles the remaining
pressure. The final polygon radius is checked by rational vertex
enumeration.

## A robust width exclusion from exact phase coherence

Let \(p^*\) be the supplied balanced width with four initial
pure panels and the subsequent intermediate widths. It is the
dyadically rounded third width of the moderate-projection stress
profile in the [matched .95 numerical test](THREE_CELL_RADIAL_FLUX_IMPURITY.md#matched-numerical-test-at-rate-95).
At every \(r\in[.88,.99]\), no label of an actual maximizer
can satisfy
\[
  \int|p_i-p^*|\,d\nu\le \frac1{400}.
\]
The other two labels can have arbitrary feasible widths.
At \(r=.95\) the directed margin for the prototype itself
exceeds .00618.

Indeed choose the same center for the two sets of arcs built
from \(p_i\) and \(p^*\), with indicators \(f,g\).
They have equal mass so \(0\le T_r(f+g)\le2\) implies
\[
 S_r(f)-S_r(g)
   =\langle f-g,T_r(f+g)\rangle
   \le \|f-g\|_1
   = \int|p_i-p^*|\,d\nu .
\]
It remains to lower-bound \(d(r)-[S_r(g)-1/9]\).
The checker evaluates the positive polar feature head of the
fixed arc \(g\) with exact gamma panel masses and sine
coefficients of the rational widths. Log-convexity of the gamma
factor ratios and angular Parseval bound its positive tail by
\((1+r)r^{N+1}\). The fixed arc stability is convex in \(r\)
by the nonnegative ordinary Hermite expansion, so the endpoint
enclosures give linear chord upper bounds.

The label threshold \(d(r)\) is convex for \(r\ge1/2\).
Put \(u=1-r^2\), \(v=1-r^2/4\), \(a=\arccos(-r)\),
\(b=\arccos(r/2)\) and \(q_*=|\Phi^{-1}(1/3)|\).
From the explicit simplex and halfspace derivatives,
\[
\begin{aligned}
 S_r''(T)&=\frac3{2\pi^2}
       \left(\frac1u+\frac{ra}{u^{3/2}}-\frac1{4v}
             +\frac{rb}{8v^{3/2}}\right),\\
 2S_r''(H)&=\frac{e^{-q_*^2/(1+r)}}{\pi}
       \left(\frac r{u^{3/2}}+\frac{q_*^2}{(1+r)^2\sqrt u}\right).
\end{aligned}
\]
The \(ra\)-term in the first line dominates the first term in the
second line since \(a\ge 2\pi/3\). The terms \(1/u-1/(4v)\) give
at least \(9/(8\pi^2u)\) after multiplication by the prefactor.
This exceeds the remaining possible negative term since
\(q_*^2<1/5\). Thus \(d''(r)>0\).
Use the two endpoint lower supporting lines of \(d(r)\) on each
slab with directed one-sided slopes. An arbitrary rational
split near their intersection suffices to check a gap between
these lines and the upper arc chord. Six adjoining slabs give
strict margins exceeding .00755, .00597, .00449, .00374, .00319
and .00253 in increasing order.

This exclusion retains the exact radial covariance of every
angular phase of the prototype. It covers a neighborhood in
the space of all measurable single-label widths, without
assuming that candidate widths are step functions.
