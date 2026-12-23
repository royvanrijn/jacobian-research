# Four-label Gaussian disagreement below 0.86

Let \(f:\mathbb R^d\to\Delta_4\) be measurable in any finite dimension.
Write \(S_\rho(f)=\sum_i\mathbb E[f_i(X)f_i(Y)]\) for standard
jointly Gaussian inputs with cross-covariance \(\rho I\). Write
\(p_i=\mathbb E f_i\) and \(\mathbb E[Xf_i(X)]=b_i v_i\), with
\(b_i\ge0\) and \(v_i\) unit vectors. The four first moments sum to
zero. Choose a three-dimensional subspace containing them, padding
the input with independent coordinates if necessary. When \(b_i=0\)
choose any \(v_i\) in this subspace.

**Theorem (global four-label bound).** With unrestricted masses,
\[
                 S_{-1/3}(f)\ge0.140305 .                  \tag{SC1}
\]
In particular the [MAX-4-CUT threshold](MAX_K_CUT_THRESHOLD.md)
satisfies \(B_4\le0.859695<0.86\). The bound uses a second correlation
to sum the odd degrees, and a spherical cap comparison for a common
part of four different polynomial scores. Only the test functions
are reduced to three coordinates. The assignment can depend on all
coordinates.

**Theorem (exclusion near a plane).** If there is a unit vector \(n\)
in the chosen three-space satisfying \(\max_i |n\cdot v_i|\le0.1\),
then
\[
                 S_{-1/3}(f)>0.14270 .                     \tag{SC2}
\]
Thus any assignment tying or beating the regular tetrahedron has
first moments spanning three dimensions and all four are nonzero.
Indeed its collision is at most \(0.142513\) by
[García-Soriano–Miyauchi, Theorem 4.8 and Table 3](https://arxiv.org/pdf/2609.35453).
If the span has dimension at most two, complete the zero directions
in a common plane. If one moment vanishes, the other three sum to
zero, so this same case applies. The width in (SC2) concerns the
normalized directions, independently of the lengths.

## Controlling the odd degrees

Write \(W_j=\sum_i\|P_j f_i\|_2^2\) for the total Hermite weight in
degree \(j\). In particular \(W_0=1/4+\sum_i(p_i-1/4)^2\) and
\(W_1=\sum_i b_i^2\). Put \(t=0.9\) and
\[
 O_t=\tfrac12(S_t-S_{-t}),\qquad
 Z(p)=\tfrac12(J_t(p,p)-J_{-t}(p,p)),
\]
where \(J_s\) is the bivariate Gaussian lower-tail probability at
the indicated normal quantiles. By
[Mossel–Neeman, Theorem 1.2](https://arxiv.org/pdf/1210.4126v3)
at both signs, \(O_t\le\sum_i Z(p_i)\). Indeed \(J_s(a,b)\ge ab\)
for \(s>0\), with the inequality reversed for \(s<0\), by conditioning
on one variable. Thus the functional inequalities apply to the actual
products of fractional labels.

We use
\[
 4Z(1/4)<0.385962,\qquad
 Z(p)\le Z(1/4)+Z'(1/4)(p-1/4)+0.75(p-1/4)^2 .
\]
For \(x=\Phi^{-1}(p)\), differentiation gives
\(Z'(p)=\Phi(x/\sqrt{19})-\Phi(\sqrt{19}x)\).
On \([0.05,0.95]\), \(|x|\le1.7\) and
\(Z''(p)\le e^{9x^2/19}/\sqrt{19}<1\).
On \(0\le p\le0.05\), the displayed quadratic majorant exceeds
\(p/2\ge Z(p)\), using \(Z(1/4)>0.096\) and
\(0<Z'(1/4)<0.45\). Indeed the lower quadratic obtained with
these endpoints minus \(p/2\) is decreasing there and positive at
\(0.05\). On the right use \(Z(1-p)=Z(p)\) and the larger value
of the quadratic at \(p\ge0.95\) than at \(1-p\).

For the scalar integral put \(z=-\Phi^{-1}(1/4)\). Differentiating
the Gaussian CDF in the correlation gives the density at the two
thresholds, by integrating its mixed spatial derivative. Thus
\[
 4Z(1/4)=\pi^{-1}\int_{-\arcsin t}^{\arcsin t}
                 \exp[-z^2/(1+\sin x)]\,dx .
\]
The checker encloses \(z\) in \([0.6744895,0.674490]\) and uses
24000 equal midpoint panels. For \(y=1+\sin x\ge0.1\),
\((y')^2\le2y,\ |y''|\le1,\ z^2<0.46\). The absolute second
derivative of the integrand is at most
\(2(0.46)^2/y^3+5(0.46)/y^2<700\). This gives a midpoint error
at most \(700(2\arcsin t)^3/(24\pi\cdot24000^2)\).

For odd \(j\ge3\), \(3^{-j}\le t^j/(27t^3)\).
Retain degrees two and four on the positive side and use
\(O_t-tW_1\) for the higher odd part. Set
\[
 C_0=1/4-0.385962/(27t^3),\quad
 a=1/3-1/(27t^2),\quad \beta=0.96 .
\]
Since \(1-0.75/(27t^3)\ge\beta\), we have
\[
 S_{-1/3}\ge C_0+\beta\sum_i(p_i-1/4)^2
                  -a\sum_i b_i^2+W_2/9+W_4/81 .            \tag{SC3}
\]
This bypasses the proposed three-degree condition in
[(FP5)](FOUR_CUT_PARITY.md). Its validity remains a separate question.

## Polynomial tests and prices

Write the projection of \(X\) to the chosen three-space as \(r\omega\)
with \(r\) of law \(\chi_3\) and independent uniform \(\omega\in S^2\).
Set \(u_i=v_i\cdot\omega,\ y_i=ru_i,\ Q_i=y_i^2-r^2/3\).
Put \(\lambda=0.03062,\ \mu=0.000486\). Choose individual
parameters \(g_i,\psi_i\) as specified below. Use degree-two and
degree-four test polynomials
\[
 D_i=\lambda Q_i+g_i(y_i^2-1),\qquad
 E_i=\mu(7-r^2)Q_i.
\]
Here \(Q_i\) is a homogeneous harmonic quadratic. Its product
with \(7-r^2\) is pure degree four, by the Gaussian generator
\(\Delta-x\cdot\nabla\) in three variables. Direct Gaussian
moments give \(\|Q_i\|_2^2=4/3\),
\(\langle Q_i,y_i^2-1\rangle=4/3\), and
\(\|(7-r^2)Q_i\|_2^2=14\|Q_i\|_2^2\) since weighting by \(r^4\)
changes the squared-radius law to \(\chi^2_7\).
Completing squares against the two projections yields
\[
 W_2/9+W_4/81\ge \sum_i(\langle f_i,D_i+E_i\rangle-K(g_i)),
 \qquad K(g)=3\lambda^2+6\lambda g+9g^2/2+378\mu^2 .          \tag{SC4}
\]
The penalties are \(9\|D_i\|^2/4\) and \(81\|E_i\|^2/4\).
One can also add \(9\|\sum_i D_i\|^2/16\) on the right, by
subtracting the common mean of the four degree-two tests. This
does not change their pairing because the labels sum to one.

Let \(L(r)=\lambda+\mu(7-r^2)\), and define the scalar scores
\[
 F_i(r,u)=2ab_i r u-L(r)r^2(u^2-1/3)-g_i(r^2u^2-1)-\psi_i .
\]
Because \(\mathbb E[y_i f_i]=b_i\), and
\(\beta(p_i-1/4)^2-\psi_i p_i\ge-\psi_i/4-\psi_i^2/(4\beta)\),
(SC3)–(SC4) give
\[
 S_{-1/3}\ge C_0+\sum_i\left(ab_i^2-\psi_i/4-
                    \psi_i^2/(4\beta)-K(g_i)\right)
             -\mathbb E\max_i F_i(r,u_i).                  \tag{SC5}
\]
The optional common-mean gain still applies. The maximum bounds
any convex combination pointwise, without conditioning the original
assignment to be a function of its first-moment coordinates.

## A common increasing score on each sphere

At a fixed radius choose one nondecreasing function \(H\) on
\([-1,1]\). If \(M\) is the maximum of the four regular tetrahedral
unit scores on the uniform sphere, then
\[
 \mathbb E_\omega \max_i F_i(r,u_i)
 \le \mathbb E H(M)+\sum_i\frac12\int_{-1}^1
                             (F_i(r,u)-H(u))_+\,du .        \tag{SC6}
\]
Indeed, subtract \(H(u_i)\) from each score and bound the positive
excesses by their sum. Each single \(u_i\) is uniform on \([-1,1]\).
For the common part apply the equal-cap comparison
[Jin–Li–Tan–Wang, Theorem 1.1](https://arxiv.org/pdf/2612.06442)
with \(D=3,\ N=4\), which gives stochastic domination of
\(\max_i u_i\) by \(M\) for arbitrary unit directions. Only the
common function needs to be monotone. In particular no comparison
of caps of unequal radii is required.

Here are the exact inputs used at the radial nodes. Write
\(c=1/3,\ d_0=0.58,\ b_*=0.29716,\ x=2ab_*r,\ y=L(r)r^2\) and
\[
 s=\min\{0.17|ar-0.48-0.12(r^2/4-1)|+0.001,\ x-2d_0y\}.
\]
Take \(H\) to be the polynomial
\(xu-y(u^2-1/3)-s(u-1/2)\) with its argument clamped to
\([c,d_0]\). At \(r=0\) it is zero. At each other node \(y,s>0\)
and the derivative before clamping is at least \(x-2d_0y-s\ge0\)
on this interval. The slope subtracted here lets the four separate
positive-part integrals handle differences of centroid lengths.

The regular tetrahedron has inradius \(1/3\), so \(M\ge c\).
Above \(1/\sqrt3<d_0\) the four caps are disjoint, since distinct
directions have inner product \(-1/3\). Thus \(M\) has density
2 there. Its first two moments are
\[
 m_1=\frac{2\sqrt3\,\arccos(-1/3)}{\pi^{3/2}\sqrt{8/\pi}},
 \qquad m_2=\frac{1+4/(\sqrt3\pi)}3.
\]
To see this, \(rM\) has law \(\sqrt{4/3}(\max Z_i-\bar Z)\)
for four independent standard normals. The sample mean is
independent of the contrasts. Integration by parts with density
\(4\phi\Phi^3\) gives \(\mathbb E\max Z_i=12\int\phi^2\Phi^2\)
and \(\mathbb E(\max Z_i)^2=1+12\int\phi^3\Phi=1+\sqrt3/\pi\).
For the first integral use \(\int\phi^2=1/(2\sqrt\pi)\) and
\(\mathbb E\Phi(N(0,1/2))^2=1/4+\arcsin(1/3)/(2\pi)\),
the quadrant probability for correlation \(1/3\) by planar angle.
Divide by the corresponding moments of \(r\).
Consequently
\[
 \mathbb E H(M)=xm_1-y(m_2-1/3)-s(m_1-1/2)
  -(1-d_0)^2\left(x-s-2y(2d_0+1)/3\right).
\]
The last term removes the excess above \(d_0\). The remaining
integrals in (SC6) are positive parts of quadratics on the three
angular intervals. They are integrated by clipping the real roots
and using the cubic primitives. A negative discriminant uses the
whole interval or the empty set according to the leading sign.

## From the finite test to all radii and lengths

The [checker](check_four_cut_caps.py) contains two integer arrays
for \(\psi(b),g(b)\) in units \(10^{-5}\) at lengths
\(0,0.02,\ldots,0.40\). Interpolate each linearly between consecutive
knots. These are witness values, with no numerical optimization
assumption. Every \(b_i\le1/\sqrt{2\pi}<0.4\) by filling the upper
half-line in direction \(v_i\). Also \(|g|\le0.04,\ |\psi|\le0.1\).

* Use radial nodes \(r_j=j/128,\ 0\le j\le1024\). On \([0,8]\)
  the second radial derivative of every \(F_i\) has modulus at most
  \[
   2|g_i|+\tfrac23|2(\lambda+7\mu)-12\mu r^2|<0.3 .
  \]
  Linear interpolation from the bounding nodes therefore gives
  an upper estimate with additive error \(0.3/(8\cdot128^2)\).
  The maximum of interpolated scores is bounded by the interpolation
  of their maxima. Apply (SC6) at the nodes only. This avoids
  differentiating a changing winning cell or a positive part.
* Write \(w_j\) for the \(\chi_3\) integral of the piecewise linear
  hat at node \(j\) on \([0,8]\). The checker uses the primitives
  \(\operatorname{erf}(r/\sqrt2)-hr\) and \(-h(r^2+2)\)
  of the density and radius times the density respectively, with
  \(h=\sqrt{2/\pi}\exp(-r^2/2)\). Beyond 8 the absolute score is
  at most \(r^4\) by its coefficients. Integration by parts and
  the normal tail estimate bound the omitted integral by
  \[
   \sqrt{2/\pi}\,e^{-32}
     (8^5+5\cdot8^3+15\cdot8+15/8)<10^{-9}.
  \]
* Let \(J=\sum_j w_j\mathbb E H_j(M)\). Let \(V(b)\) denote
  the sum with the same weights of one angular excess integral in
  (SC6), using length \(b\) and its two witness values. Define
  \[
   G(b)=C_0-J+4\big(ab^2-\psi(b)/4-\psi(b)^2/(4\beta)
                      -K(g(b))-V(b)\big).
  \]
  Before radial errors the bound is \(\sum_i G(b_i)/4\).
  On any subinterval between successive nodes of the length grid
  \(b=j/200\), the function \(G(b)-4ab^2\) is concave. The
  parameters are affine there, \(K\) is convex and positive parts
  of affine functions are convex. Interpolating a lower bound for
  \(G\) therefore costs at most \(a/200^2\). There is no need to
  enumerate four-tuples of lengths.

The minimum of the 81 length-node bounds exceeds \(0.1403154\).
After all three errors the lower bound exceeds \(0.1403059\).
This proves (SC1).

## Exclusion of nearly planar directions

Suppose \(|n\cdot v_i|\le0.1\) for all four labels. Write
\(U=\max_i u_i\). Then \(U\le\sqrt{1-(n\cdot\omega)^2}+0.1\).
For \(c\le z\le d_0\),
\[
 \Pr(U\le z)\ge 1-\sqrt{1-(z-0.1)^2}\ge (z-0.1)^2/2.
\]
The difference of the CDFs of \(U,M\) is everywhere nonnegative
by the cap theorem. Its integral on \([c,d_0]\) is at least
\[
 \frac{(d_0-0.1)^3-(c-0.1)^3}{6}
     -\big(d_0-m_1+(1-d_0)^2\big)>0.0047 ,
\]
where the subtracted term is \(\mathbb E(d_0-M)_+\).
Integrating against \(H_j'\) therefore improves the common-score
bound by at least \(0.0047\sum_j w_j(x_j-2d_0 y_j-s_j)\).
The checked sum of slopes exceeds \(0.14\).

For the second gain, the quadratic form matrix of \(\sum_i D_i\)
is \(A=\sum_i(\lambda+g_i)v_i v_i^T-(4\lambda/3)I_3\), with
the constant term subtracting its trace. Since \(\lambda+g_i<0.033\)
from the witness table,
\[
 n^T A n\le4\cdot0.033\cdot0.1^2-4\lambda/3<0 .
\]
The optional gain in (SC4) is \(9\|A\|_F^2/8>0.00175\).
Both gains hold uniformly in the four lengths. Adding them to
(SC1) gives (SC2). This argues about the span of the centroids,
without asserting that minimizers themselves depend on only three
Gaussian coordinates.

## Evidence and remaining gap

Run `.venv/bin/python research/plurality-stability/check_four_cut_caps.py`
from the repository root with Python 3.12 and python-flint 0.9.0.
The replay uses 144-bit Arb balls, checks analytic control integrals
and requires the displayed lower bounds by strict interval tests.
The inputs are in the checker. A deliberately smaller odd integral
upper bound of \(0.3859\) fails the integral test. Changing the
price at \(b=0.30\) to \(0.09\) fails the global bound. This is
internal computational evidence for the scalar inequalities. The
cap comparison and Borell inequality are imported, and the proof
reducing all dimensions and assignments to those inequalities is
written. Independent review is outstanding.

The open comparison lies among assignments with three-dimensional
centroid span and directions outside every band in (SC2). The
[local comparison](TETRAHEDRAL_NEGATIVE_PAIRED_LOCAL.md) also
excludes strict improvements near the regular partition. Neither
restriction implies global tetrahedral optimality.
