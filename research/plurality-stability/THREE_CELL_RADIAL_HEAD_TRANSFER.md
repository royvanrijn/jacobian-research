# Optimizing joint angular tests and transferring radial moments

The entire family of [IP5](THREE_CELL_INTERLACED_PROBES.md) tests
has a blind spot. One can change only the third angular harmonic
of a genuine profile, preserve all label sums and every radial
moment, and get a positive [SH2](THREE_CELL_SPECTRAL_HEADS.md)
row 16 in a formal spectrum. We solve the row optimization in
this restricted family. A separate upper bound excludes every
actual profile in a neighborhood of the same radial data, uniformly
on \([.9025,.92]\). Using 64 different radial measurements
removes the residual energy condition. The unrestricted comparison there remains open.

Use \(p(t)\) for any balanced planar three-label width profile,
\(z=p-\mathbf1/3,\ B=|z|^2,\ d\nu=e^{-t}dt,\ h=\min(1,\sqrt t)\)
and \(E=\int hB\,d\nu\). Use \(F,T,X_r=F(r)-T(r)\) for aligned
centered stability, tripod centered stability and their difference.
The independently aligned arcs have the same widths at every
rate. Their gain bounds ordinary gain by
[circular rearrangement](THREE_CELL_D900_STOPPING.md).
The normalized radial functions \(V_{mj}\), angular vector
coefficients \(A_{mj}\) and angular degree energies \(Y_n\) are
as in IP3. All radial moments \(v_j=\int L_j z\,d\nu\) use the
same labeling.

## The exact content of the IP5 family

**RHT1.** Fix a finite head, a measurable cost \(0\le B\le 2/3\)
and nonnegative degree weights \(\lambda_n\). Let \(e=\mathbf1/\sqrt3\)
and \(a_{mj}^*=e\cdot A_{mj}^*\) for the tripod. The supremum over
all joint IP5 test arrays \(b\), using the exact cost integral, is
\[
 \min_{|f_m(t)|\le m\pi B(t)/\sqrt6}
 \sum_{m,j}\lambda_{m+2j}
 \left(a_{mj}^*+\int V_{mj} f_m\,d\nu\right)^2 .                   \tag{1}
\]
Use only \(m\ge1,\ m+2j\) in the head. All these inequalities for
all \(\lambda\) hold if and only if a **single** choice of \(f_m\)
makes each degree sum of squares at most \(Y_n\).

Indeed the allowed scalar moment arrays \(a\) inside parentheses
form a compact convex set. For instance the functions lie in a
closed bounded convex subset of a finite product of \(L^2(\nu)\)
spaces, weakly compact, and the moment map is weakly continuous.
For fixed \(b\) the IP5 right side equals the minimum over this set
of \(\sum\lambda(2b a-b^2)\), by minimizing the linear functional
pointwise in each \(f_m\). At a nearest point to zero in the
weighted seminorm, take \(b=a\) of that point. The first variation
toward any other point is nonnegative, giving (1) even for zero
weights. The attainable vectors of degree squares plus the
nonnegative orthant form a closed convex upper set by compactness
and convexity of each square. A separating functional for a point
outside it must have nonnegative coefficients. This gives the
simultaneous assertion.

For genuine widths the label means \(e\cdot A_{mj}\) are feasible
in (1). The constant term is the tripod, the linear term in the
sine sum cancels by \(\sum z_i=0\), and the remainder is at most
\(m\pi B/\sqrt6\) in the normalized sine vector projected on \(e\).
Thus the inequalities still hold if other components are changed
arbitrarily while these means are preserved. Replacing the cost by
the IP5 upper charges only weakens the tests.

## A formal optimum using one harmonic

**RHT2.** Take \(a=.9025,\ d=.92\) and the genuine profile
\[
 p_0(t)=\mathbf1/3+.17(e^{-4t}-1/5)(1,-1,0).
\]
It is balanced by integration and takes values inside the simplex.
Its gain at \(d\) is below \(-.00114\). In the following restricted
formal problem, the maximum SH2 row-16 objective \(J\), before
the allowance, lies in \((.00293,.00294)\).

Keep every block of this profile except \(m=3\) in degrees
\(n=11,13,\ldots,319\). Redistribute their total squared norm
\(M\) arbitrarily among these degrees along \((1,-1,0)/\sqrt2\).
Impose \(F_{320}(a)\le T(a)-.00008\) on the truncated curve.
This extra debit is part of the example, with no assertion that
it holds universally. At harmonic three the original vectors
already lie on this line since the sine vector is
\((-\sin(3\pi z_1),\sin(3\pi z_1),0)\).
Hence the redistribution preserves the full matrix
\(\sum_j A_{mj}A_{mj}^{\mathsf T}\) at every angular frequency,
all blocks through degree ten, the entire radial field as input
to the tests, and all angular label means. In particular every
IP5 test passes by RHT1. The IP3 signed polynomial tests still
pass because the first two angular harmonics are unchanged and
their own contributions remain available at each degree.

To solve the optimization write \(F_-\) for the head with the
movable weights deleted, and let
\[
 x=\frac{T(a)-.00008-F_-(a)}{M},\qquad
 \theta=\frac{x-a^{13}}{a^{11}-a^{13}} .
\]
The [directed calculation](check_three_cell_third_harmonic.py)
gives \(.00419<M<.00420\) and \(.199<\theta<.200\).
Allocate fractions \(\theta,1-\theta\) at degrees 11 and 13.
Indeed the objective price of a unit at \(n\) is
\(P_n=\sum_{j=n}^{320} b_{16,j}\). The slope from \(a^{n+2}\)
to \(a^n\) equals
\[
 \frac{b_{16,n}+b_{16,n+1}}{a^n(1-a^2)}.
\]
It is positive and increasing in \(n\) since
\(b_{16,j}/a^{j-1}=\sum_{k\le16}\binom{j-1}k((d-a)/a)^k\)
increases with \(j\). The polygon in \(a^n\) is therefore concave
and increasing, proving optimality by interpolation.

The resulting head has gain in \((.000215,.000216)\) at \(d\)
and below \(-.000061\) at .90365. Apply the absolute error estimate
in SH2 to this head extended by zeros for the comparison with \(J\).
Its cumulative differences are bounded by \(2/3\), as required.
The replay also checks the 29 truncated rotation tests, SH1,
the [DP3](THREE_CELL_DISK_POLYNOMIAL.md) scalar, radial and
signed gain tests, DP4, the MS1 first-moment debit and the IP1–IP2
bounds even at the positive head gain. The two projection costs
in DP3 and IP hold automatically since the radial data come from
the genuine widths and the first weight is unchanged. This is
a limitation of these tests alone. There is no partition claim
for the redistributed coefficients.

### Directed integration

For a width \(1/3+.17s(e^{-4t}-1/5)\), expand the sine at its
constant part in powers of \(e^{-4t}\) through \(K-1\).
For \(m\le N\) and \(|s|<1.16\) the pointwise error is at most
\((N\pi\cdot.17\cdot1.16)^K/K!\). Projection on a unit radial
basis function costs at most this much by Cauchy–Schwarz. For
each monomial of \(V_{mj}\), integrate \(t^u e^{-4kt}\) by
\(\Gamma(1+u)/(1+4k)^{1+u}\) against \(\nu\). The unperturbed
third label in RHT2 can use the exact mean
\(\Gamma(1+m/2)(m/2)_j/j!\) before radial normalization,
by IP4. Use \((N,K)=(320,640)\), and \((140,320)\) for the
grid below. The uncomputed positive tail in the true curve is
at most \(2r^{N+1}/3\). Tripod values use
[D0](THREE_CELL_DEFICIT_AND_PERIMETER.md#exact-correlation-derivative-for-the-three-cell-simplex).

## A transfer inequality for arbitrary widths

**RHT3.** Let \(p_*\) be a balanced reference profile with positive
widths, \(f_i^*\) its three aligned indicators, and \(P_r\) the
Gaussian noise operator. Put \(y=\sqrt t,\ q=r/\sqrt{1-r^2}\).
Evaluate the smoothed indicators at the positive endpoints of
their arcs in the corresponding label frames,
\[
 g_i(y)=(P_r f_i^*)(\sqrt2\,y\,(\cos\theta_i,\sin\theta_i)),
 \qquad \theta_i=\pi p_{*i}(y^2).
\]
Assume the \(g_i\) are twice continuously differentiable on the
closed half-line with \(|g'_i(0)|\le L,\ |g''_i|\le H\).
Let \(\Delta=p-p_*\),
\(\delta^2=\int h|\Delta|^2d\nu\), and
\(\rho^2=\sum_{j=1}^{160}|\int L_j\Delta\,d\nu|^2\).
With \(\alpha=.8,\ K=(\pi/\alpha)^{1/4}\), set
\[
 b_y^2=\frac1{2\alpha}-
 \frac1{\pi\alpha}\sum_{j=0}^{160}
 \frac{\binom{2j}{j}}{4^j(2j-1)^2},\qquad
 \eta=\sqrt3 K\left(Lb_y+\frac{H}{2\alpha\sqrt{321\cdot322}}\right).
\]
Then every balanced measurable width law satisfies
\[
 X_r(p)-X_r(p_*)\le
 2\sqrt3K\rho+2\eta\delta+\rho^2+2r^{322}
       +2\sqrt\pi q\left(5\delta^2+\tfrac{52}5 e^{-25}\right).     \tag{2}
\]
The reference is the only profile requiring regularity.

To prove this, expand the quadratic stability around the reference
indicators. On each circle \(P_r f_i^*\) is even and decreasing in
absolute angle, since it is a positive mixture of symmetric decreasing
kernels convolved with centered arcs. This also follows by differentiating
the integral between the two shifted arc endpoints. The change in its
integral over the arc is at most \(g_i(y)\Delta_i(t)\) for either sign
of the change. Thus the linear part is bounded by \(2\int g\cdot\Delta\).

For the quadratic part the radial contribution is at most
\(\rho^2+2r^{322}\) by balance, radial orthogonality and
\(|\Delta|^2\le2\). At every nonzero angular frequency the vector of
complex arc coefficient differences has norm at most \(|\Delta|\)
by the sine formula. The radial kernel for that frequency is
nonnegative by the positive power series for the corresponding
modified Bessel function. Bound each cross product by half the sum
of the squares. The sum of row integrals over those frequencies
is at most \(K_{q^2t}(1)-1\le 2\sqrt\pi q\sqrt t\) by
[DV1](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md), since the circular
average is one. Split at \(t=25\), using \(\sqrt t\le5h\) below
and \(\sqrt t\le t/5\) above, to obtain the last term of (2).

It remains to price the linear part without losing a square root
at the origin. Use the probability density
\(\sqrt{\alpha/\pi}\exp(-\alpha y^2)\) on the real line. For even
functions the squared \(L^2(d\nu/h)\) norm in \(t=y^2\) is at most
\(K^2\) times the squared norm for this probability, since
\(\max(1,\sqrt t)e^{-(1-\alpha)t}\le1\).
Project the even extension \(g_i(|y|)\) on degrees through 320 in
this Gaussian space. The result \(P_i(t)\) is a polynomial of
degree at most 160 in \(t\). Its \(L^2(\nu)\) norm is at most \(K\)
since \(0\le g_i\le1\).

Subtract \(g'_i(0)|y|\) before estimating the projection error.
The residual has weak second derivative bounded by \(H\), with no
atom at the origin. Twice integrating by parts against normalized
Hermites shows that the coefficient of degree \(k-2\) of its second
derivative is \(2\alpha\sqrt{k(k-1)}\) times its coefficient of
degree \(k\). The first omitted even degree is 322. For \(|y|\)
the squared error is exactly \(b_y^2\). Indeed in the variable
\(\alpha y^2\) the orthogonal basis \(L_j^{(-1/2)}\) has squared
norm \(\binom{2j}j/4^j\), and its pairing with \(|y|\) is the
coefficient of \(x^j\) in \((1-x)^{1/2}/\sqrt{\pi\alpha}\) by
the Laguerre generating function. Consequently
\(\|g-P\|_{L^2(d\nu/h)}\le\eta\).
Pair the polynomial with the measured moments, using balance for
the constant term, and the residual with \(\Delta\). This proves (2).

## A uniform exclusion from the radial Gram and width energy

**RHT4.** For \(1\le j\le160\) put \(w_j=\sqrt2(.17/5)(.8)^j\).
Let \(G_{ij}=v_i\cdot v_j\), and let \(C\) be the Gram of
\(L_0,\ldots,L_{160}\) in \(d\nu/h\), without centering. Write
\(W\) for the bottom \(160\times160\) block of \(C^{-1}\).
On the whole band \([.9025,.92]\),
\[
 \begin{split}
 \operatorname{tr}G+|w|^2-2\sqrt{w^\top G w}&\le(.00003)^2,\\
 E-\operatorname{tr}(WG)&\le(.0015)^2
 \end{split}
 \quad\Longrightarrow\quad X_r<-.00015 .                           \tag{3}
\]
In particular these tests reject the entire RHT2 redistribution
family at its retained radial data. The hypotheses permit arbitrary
angular complexity and no pointwise proximity to a reference is
required.

Use
\[
 p_*(t)=\mathbf1/3+\sqrt2\cdot.17(e^{-4t}-1/5)u,\qquad
 u\perp\mathbf1,\quad |u|=1.
\]
These are positive balanced profiles. Their radial moments are
\(w_j u\) by integration. Minimizing \(\rho^2\) over \(u\) gives
exactly the first left side in (3). In \(L^2(h\,d\nu)\) project onto
the span of \(L_j/h\) through \(j=160\). By balance and the Gram
formula the second left side in (3) is the squared projection
residual of \(z\). Also \(C\succeq I\), so the projected part of
\(\Delta\) has norm at most \(\rho\). The
[directed replay](check_three_cell_radial_head_transfer.py) bounds
the reference residual by .00105. It integrates \(1/h-1\) on the
unit interval by half-integer moments and uses
\(\int_0^\infty h e^{-kt}dt=\sqrt\pi\operatorname{erf}(\sqrt k)/(2k^{3/2})\).
It follows that \(\delta^2\le\rho^2+(.0015+.00105)^2\).

Here are the derivative and grid bounds used in the replay. Gaussian differentiation of a smoothed indicator gives
gradient norm at most \(q/\sqrt{2\pi}\) and directional second
derivative at most \(2\varphi(1)q^2\) in absolute value for unit
directions, with \(\varphi\) the standard normal density. Indeed
the positive parts of \(Z\) and \(Z^2-1\) integrate to
\(1/\sqrt{2\pi}\) and \(2\varphi(1)\). Hence one may use
\(L=1.33\). Put \(A=\pi\cdot.17\sqrt{4/3}\). The endpoint path
has squared speed \(2(1+(y\theta')^2)\) and acceleration of norm
\(\sqrt2\sqrt{(y(\theta')^2)^2+(2\theta'+y\theta'')^2}\).
Bound the three expressions \( |y\theta'|,\ y(\theta')^2,\,
|2\theta'+y\theta''|\) by the suprema of
\(8Ay^2e^{-4y^2},64A^2y^3e^{-8y^2}, A(24y+64y^3)e^{-4y^2}\),
maximizing each monomial separately. The resulting second derivative
bound is below 14. With these bounds \(b_y<.0043,\ \eta<.08\)
and the right side of (2) is below .00082 using the unrounded
expressions.

Finally parametrize \(u_i=\sqrt{2/3}\cos(\omega+2\pi i/3)\)
for \(i=0,1,2\). Permutations reduce to \(0\le\omega\le\pi/3\).
For \(\omega=j\pi/144,\ 0\le j\le48\), and \(r=.9025+.0025k,\,
0\le k\le7\), the reference gain is below \(-.00105\) including
the tail. Its second rate derivative is at least \(-12\) by
nonnegativity of the aligned weights and differentiating D0.
Its second angle derivative is at least \(-1\). In fact
differentiating along the moving widths gives a nonnegative
quadratic form on first variations plus
\[
 2\int\sum_i \big(g_i\,\partial_\omega^2 p_{*i}
      +(\partial_{p_i}g_i)(\partial_\omega p_{*i})^2\big)d\nu .
\]
Here the partial derivative moves the evaluation point only.
The quadratic form comes from differentiating the smoothed
indicator and is nonnegative by positivity of the Gaussian
noise operator. Equivalently take differences of indicators
divided by the angle increment and pass to the limit in the
kernel pairing. Bounded width derivatives and the angular maximum
of the Mehler kernel, integrable against both radial measures by
DV1, justify this limit. The gradient bound gives
\(|\partial_{p_i}g_i|\le\sqrt\pi q\sqrt t\). Both width derivative
vectors have norm at most \(P=\sqrt2\cdot.17\cdot.8\), giving
a lower bound \(-2\sqrt3 P-\pi qP^2>-1\).
Two chord interpolations therefore cost at most
\(((\pi/144)^2+12(.0025)^2)/8\), leaving the reference gain
below \(-.00098\). Now apply (2) to get (3).

## Removing the energy condition with different radial probes

**RHT5.** Let \(l=3.4\) and \(T_j^{\rm Ch}\) be the Chebyshev
polynomial of the first kind. For \(j=0,\ldots,63\) measure
\[
 m_j(p)=\int_0^{l^2} T_j^{\rm Ch}(2\sqrt t/l-1) z(t)\,d\nu(t).
\]
For the family \(p_*(u)\) of RHT4, define
\(D=\min_u(\sum_j |m_j(p)-m_j(p_*(u))|^2)^{1/2}\).
These reference vectors are \(a_j u\), with \(a_j\) given by
the same integral applied to \(\sqrt2\cdot.17(e^{-4t}-1/5)\).
Thus for the Gram \(M_{ij}=m_i(p)\cdot m_j(p)\) we have
\(D^2=\operatorname{tr}M+|a|^2-2\sqrt{a^\top M a}\).
On \([.9025,.92]\) we have
\[
    X_r(p)<-.00098+\sqrt6\,D+.00005 .
                                                                    \tag{4}
\]
In particular \(D\le .00030\) implies \(X_r(p)<-.00019\)
with no condition on \(E\) or any remaining moments. These are
additional probes of the circular means. They are not determined
by the degree-320 radial Laguerre head. For example, on
\([0,l^2+1]\) subtract the orthogonal projection of
\(\mathbf1_{[0,l^2]}\) onto polynomials through degree 160 in
\(L^2(\nu)\), then extend the residual by zero. It is bounded,
has zero Laguerre head including the constant and pairs positively
with the cutoff. Adding a small multiple along a fixed label
difference to constant widths changes \(m_0\) while preserving
balance, positivity and the entire Laguerre head.

The key is a second use of monotonicity. Write \(f_i\) for the
aligned indicators of \(p\) and let \(x_i(y)\) be the endpoint path
of the minimizing reference in RHT3. Self-adjointness gives the
exact difference of stabilities as
\(\sum_i\langle f_i-f_i^*,P_r(f_i+f_i^*)\rangle\).
**Both** smoothed functions decrease in absolute angle even when
the new widths are arbitrary. As in RHT3, take their values at
the reference endpoint to obtain
\[
 X_r(p)-X_r(p_*)\le
 \int\sum_i \Delta_i(t) G_i(\sqrt t)\,d\nu,\qquad
 G_i(y)=[P_r(f_i+f_i^*-1)](x_i(y)).
\]
Subtracting one is allowed since the widths sum to one. This
avoids any quadratic error in the unresolved width variation.
It suffices to approximate three functions uniformly over all
choices of the indicators.

For real \(y\), \(|G_i(y)|\le1\). These functions extend to entire
functions since the path is entire and the Gaussian convolution
of a bounded function extends by integrating the complex Gaussian
density, dominated on compact sets by an integrable Gaussian.
Taking absolute values in that integral gives
\[
 |G_i(y)|\le \exp(q^2|\operatorname{Im}x_i(y)|^2/2).
\]
On \(y=l(2+\zeta+\zeta^{-1})/4,\ |\zeta|=R=1.26\), let
\(b=l(R-R^{-1})/4\) and \(v=8Ab\exp(4b^2)\), with \(A\) from
RHT4. For \(s=\operatorname{Re}y\),
\[
 |\operatorname{Im}\theta_i|\le v |s|e^{-4s^2}
 \le I=v/\sqrt{8e},\qquad
 |y|\,|\operatorname{Im}\theta_i|
 \le J=v\sqrt{(4e)^{-2}+b^2/(8e)} .
\]
Indeed \(|\operatorname{Im} y|\le b\), and the sine of the phase
of \(e^{-4y^2}\) has magnitude at most \(8|s|b\). Maximize the
two terms in \((s^4+b^2s^2)e^{-8s^2}\) separately. Rotating by
the real part of the angle gives
\[
 |\operatorname{Im} x_i|^2/2
 =(\operatorname{Im}y)^2+|y|^2\sinh^2(\operatorname{Im}\theta_i)
 \le b^2+(J\sinh(I)/I)^2 .
\]
Write \(H=\exp(q^2[b^2+(J\sinh(I)/I)^2])\).

Expand \(G_i(y(\zeta))\) in a Laurent series. Its coefficients
satisfy \(c_{-j}=c_j\). By Parseval on the circle of radius \(R\),
\(\sum_{j\ge0}|c_j|^2 R^{2j}\le H^2\).
On the unit circle the coefficients of the Chebyshev series are
\(c_0,2c_1,2c_2,\ldots\), with squared norm at most two by
Parseval there. Cauchy–Schwarz bounds the uniform truncation error
on \([0,l]\) by \(2H R^{-64}/\sqrt{1-R^{-2}}<.000013\).
Consequently the integral of the polynomials against \(\Delta\)
costs at most \(\sqrt6 D\). Since \(\sum_i|\Delta_i|\le2\),
the total error including \(y>l\) is at most
\(2(.000013+e^{-l^2})<.00005\).
The uniform reference estimate from RHT4 proves (4).

## Replay and remaining question

Run in this directory with assertions enabled and python-flint.

~~~sh
python3 check_three_cell_third_harmonic.py
python3 check_three_cell_radial_head_transfer.py --workers 5
~~~

The obstruction shows why optimizing only the common label direction
in IP5 cannot settle SH2. RHT4 needs a small projection
residual, whereas RHT5 needs different measurements. Both require
a nearby certified reference. Extending the endpoint comparison
to cover arbitrary admissible radial data remains open.
