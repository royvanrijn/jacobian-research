# Circle traces of Gaussian scores with structured exterior labels

Fix \(0<\rho<1\). Suppose an ordinary planar three-label
partition is determined by finitely many annuli centered at the Gaussian origin
\[
  0=a_0<a_1<\dots<a_{\ell-1}<a_\ell=\infty
\]
and one measurable angular labeling on each annulus. Suppose
it satisfies the adjusted Gaussian winner inequalities with
constant label prices. Then it is either purely radial or
conical, up to null sets. In particular a balanced
global maximizer in this class is the centered regular simplex,
by the existing zero-centroid exclusion and planar conical
classification. Individual angular cells in each layer may
be disconnected or have infinitely many components.

More generally, let \(g:\mathbb R^2\to\{-1,0,1\}\) be any
measurable contrast, and suppose \(g(s,\theta)=q(\theta)\)
for almost every \((s,\theta)\) in some annulus
\(L<s<U\), where \(U\) may be infinite and \(q\) is nonconstant.
Suppose \(g\) is radial for \(s>U\), with no assumptions inside
\(s\le L\). Then \(T_\rho g\) is nonconstant on every
circle about the origin of positive radius. This applies to
every pair contrast of a compact perturbation of a nonconstant
ordinary three-label cone. Such a stationary perturbation
cannot have a centered circular pair interface of positive
angular measure.

## Radial ordering of the angular coefficients

Put \(d=1-\rho^2\), and fix a circle of radius \(a>0\). Its
\(m\)-th angular Fourier coefficient of the smoothed contrast is
\[
 \widehat{T_\rho g}(a,m)
 =e^{-\rho^2 a^2/(2d)}
   \int_0^\infty \frac{s}{d}e^{-s^2/(2d)}
         I_m(\rho a s/d)\,\widehat g(s,m)\,ds,
 \qquad m\ge1 .
\tag{CT1}
\]
Indeed the Gaussian conditional distribution with center
\(\rho a(\cos\alpha,\sin\alpha)\) has polar density proportional
to \(s\exp[-s^2/(2d)+(\rho as/d)\cos(\theta-\alpha)]\).
Take the Fourier coefficient in \(\alpha\). Integrability
allows Fubini, and the Fourier coefficient of
\(e^{z\cos\theta}\) is the modified Bessel function \(I_m(z)\).
For \(0\le t\le u\) and \(\kappa>0\), its nonnegative power
series gives
\[
                   I_m(\kappa t)\le(t/u)^m I_m(\kappa u).
\tag{CT2}
\]
[Modified Bessel series, DLMF 10.25.2](https://dlmf.nist.gov/10.25.E2)

If the observed contrast were constant along that circle, each
coefficient in (CT1) would vanish. The contribution of \(s>U\)
is zero by radiality. Choose any fixed \(L<u<v<U\), set
\(w(s)=s e^{-s^2/(2d)}/d\) and \(\kappa=\rho a/d\). Then
\[
 \begin{split}
 \left|\int_0^L w(s)I_m(\kappa s)\widehat g(s,m)\,ds\right|
 &\le I_m(\kappa u)(L/u)^m\int_0^L w(s)\,ds,\\
 \int_L^U w(s)I_m(\kappa s)\,ds
 &\ge I_m(\kappa u)\int_u^v w(s)\,ds.
 \end{split}
\]
Use \(|\widehat g|\le1\) for the first line and monotonicity of
\(I_m\) for the second. Hence
\[
                |\widehat q(m)|\le C(L/u)^m .
\tag{CT3}
\]
If \(L=0\) the interior integral vanishes and the same argument
gives zero for all nonconstant coefficients. The lower
bound uses only a positive finite radial interval and applies
also when \(U=\infty\). The same formula applies to a circle
with observation center \(p\) by using source polar coordinates
about \(\rho p\).

Since \(q\) is real, (CT3) holds for the absolute values of its
negative coefficients as well. Absolute summability implies a
continuous representative by the uniformly convergent Fourier
series and uniqueness of Fourier coefficients in \(L^2\).
A continuous function on the circle equal to values in the
finite set \(\{-1,0,1\}\) almost everywhere takes such values
everywhere, by density, and is then constant by connectedness.
This contradicts the hypothesis on \(q\).

## From adjacent-layer changes to a constant score on a circle

If two adjacent layer templates differ on a positive set of
angles, some labels \(i\ne j\) are the respective inner and
outer labels on a positive-measure set of angles. By Fubini,
for almost every such angle each layer's ordinary winner score
inequalities hold at almost every radius sufficiently close to
the intervening boundary circle. Approach the circle radially
through those radii from either side. Continuity forces the
adjusted \(i,j\) scores to agree on the circle at that angle.
The restricted contrast as a function of angle is real analytic,
so equality on a positive-measure set makes it constant. The labels in each layer may be any measurable angular template.

If any layer template were nonconstant, the pair contrast
\(g=1_{A_i}-1_{A_j}\) in that layer would be nonconstant,
because it distinguishes all three labels. Take the outermost
such layer. All subsequent layers are angularly constant, so
\(g\) is radial there. This contradicts (CT1)–(CT3).
Consequently a radial-layer change implies a purely radial
partition. If no adjacent templates differ then the partition
is conical.

For a positive-mass radial partition in the plane all first
moments vanish. A balanced planar maximizer has first moments
spanning its active plane. The known planar
classification of conical maximizers gives the remaining
simplex, with no restriction on the number of angular pieces.
[Full rank of first moments](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#one-active-dimension-is-impossible)
[Planar conical classification](THREE_CELL_GLOBAL_OBSTRUCTIONS.md#cones-centered-at-an-arbitrary-point).

The compact perturbation statement follows from the same
contrast criterion with \(U=\infty\). For three labels the
nonconstant exterior cone has a nonconstant contrast for each
pair. If a pair's adjusted scores are equal on a positive
angular measure subset of any centered circle, analyticity
again makes the smoothed contrast constant on the circle,
contrary to (CT1)–(CT3).

The proof uses the radial contributions to a single Gaussian
score. The compact-core exclusion allows arbitrary labels at
bounded radii.


## Asymptotic cone with fast angular convergence

The circle obstruction continues to hold if the exterior is
only asymptotic to a nonconstant discrete angular contrast
\(q\), provided
\[
  \|g(s,\cdot)-q\|_{L^1(d\theta/2\pi)}=o(s^{-2})
  \quad (s\to\infty)
\tag{CT4}
\]
in the essential sense over radii. More precisely, if the
pair score is constant on one positive centered circle and \(q\)
is an ordinary angular contrast with finitely many jumps
\(\Delta_\ell\), then
\[
 \operatorname*{ess\,limsup}_{s\to\infty}
       s^2\|g(s,\cdot)-q\|_{L^1(d\theta/2\pi)}
 \ \ge\ \frac{1-\rho^2}{2\pi}\sqrt{\sum_\ell |\Delta_\ell|^2}.
\tag{CT5}
\]
No piecewise-radial template is required here.

For the proof normalize \(w(s)I_m(\kappa s)\,ds\) from
(CT1) to a probability measure \(\nu_m\).
The positive Bessel series shows that under \(\nu_m\),
\(V=s^2/(2d)\) is a positive mixture of unit-scale gamma laws
of shapes \(m/2+k+1\), \(k\ge0\). Indeed \(w(s)ds=e^{-V}dV\)
and the \(k\)-th summand contributes a positive constant times
\(V^{m/2+k}e^{-V}dV\). Normalization is finite since the
Gaussian radial factor dominates the Bessel growth.
For \(m\ge1\) every component satisfies
\[
  \mathbb E[s^{-2}]\le\frac{1}{dm},
  \qquad
  \Pr[s\le R]\le \exp(R^2/(2d))\,2^{-m/2-1}.
\tag{CT6}
\]
The first follows from the gamma negative first moment.
The second follows by applying Markov's inequality to \(e^{-V}\),
whose expectation is \(2^{-m/2-k-1}\).
Both inequalities survive mixing.

If the pair contrast is constant on the observed circle,
\(\int \widehat g(s,m)\,d\nu_m(s)=0\), whence
\[
 |\widehat q(m)|
 \le\int \|g(s,\cdot)-q\|_{L^1(d\theta/2\pi)}\,d\nu_m(s).
\]
Using (CT6) on a bounded initial interval and on its
complement gives
\[
 \limsup_{m\to\infty}m|\widehat q(m)|
 \le d^{-1}
   \operatorname*{ess\,limsup}_{s\to\infty}
        s^2\|g(s,\cdot)-q\|_1 .
\tag{CT7}
\]
For a finite-jump template,
\(2\pi i m\widehat q(m)=\sum_\ell\Delta_\ell e^{-im\theta_\ell}\).
The Cesàro average of the squared modulus of this sum tends to
\(\sum_\ell|\Delta_\ell|^2\), as distinct angles modulo \(2\pi\)
have zero cross Cesàro averages. This proves (CT5).

Under (CT4), equation (CT7) makes
\(m|\widehat q(m)|\to0\) even for a measurable discrete
\(q\) with infinitely many jumps. Parseval then gives
\(\|q(\cdot+h)-q\|_2^2=o(|h|)\). For detail, the finite
Fourier head contributes \(O(h^2)\). Write the squared
tail coefficient bound as \(\epsilon^2/m^2\) beyond a
sufficient fixed index and split the sum of
\(m^{-2}\min(4,m^2h^2)\) at \(1/|h|\). This costs at most
a constant times \(\epsilon^2|h|\), and \(\epsilon\) is
arbitrary. The discrete range gives
\(\|q(\cdot+h)-q\|_1\le\|q(\cdot+h)-q\|_2^2\).
Testing the difference quotients against smooth functions now
shows the distributional derivative vanishes, so \(q\) is
constant. Thus (CT4) already prevents an observed circular tie.
The quantitative rate in (CT4) is needed here. Exterior
translations can have angular error of order \(s^{-1}\), which
the affine analysis below handles separately.

## Affine ends exclude every circle of constant score

Let \(f\) be a bounded real function on the plane. Fix a positive
correlation \(r<1\). Suppose in polar coordinates about \(y_0\),
for almost every sufficiently large radius \(s\), the slice of
\(f\) is piecewise constant with finitely many signed jumps
\(c_j\ne0\) at angles \(\theta_j(s)\). Suppose these angles are
\(C^1\) for large \(s\) and admit the limits
\[
 \theta_j(s)\longrightarrow\omega_j,\qquad
 s(\theta_j(s)-\omega_j)\longrightarrow d_j,\qquad
 s^2\theta_j'(s)\longrightarrow-d_j.                           \tag{CT8}
\]
Angles are lifted continuously near their limits.
Assume the pairs \((\omega_j,d_j)\) are pairwise distinct, with
\(\omega_j\) taken modulo \(2\pi\). Then \(T_rf\) is nonconstant
on every circle centered at \(y_0/r\).

To prove the assertion, fix a radius \(R>0\) of an observation
circle and put \(\sigma^2=1-r^2\), \(\kappa=rR/\sigma^2\).
Divide \(s e^{-s^2/(2\sigma^2)}I_n(\kappa s)\,ds\) by its
total mass and let \(S_n\) have that law. For \(n\ge1\),
constancy of the score would give
\(\mathbb E[\widehat f_n(S_n)]=0\), by (CT1) in the source coordinates about \(y_0\).
The Bessel series gives
\[
 I_n(\kappa s)=\frac{(\kappa s/2)^n}{n!}F_n(s),\qquad
 F_n(s)=\sum_{\ell=0}^\infty
      \frac{(\kappa^2 s^2/4)^\ell n!}{\ell!(n+\ell)!}
      \le \exp\!\left(\frac{\kappa^2s^2}{4(n+1)}\right).
\]
Before the tilt \(F_n\), \(S^2/\sigma^2\) has the chi-square law
with \(n+2\) degrees of freedom. Under that law
\(S^2/n\to\sigma^2\) in probability, so the series gives
\(F_n(S)\to e^{\kappa^2\sigma^2/4}\) in probability. Its exponential
upper bound has a uniformly bounded second moment for all large \(n\),
by the chi-square moment generating function. Thus this convergence
holds in \(L^1\), and the tilted law differs from the original law
by \(o(1)\) in total variation. The central limit theorem applied to
the sum of \(n+2\) independent squares yields
\[
 S_n-\sigma\sqrt n\ \Longrightarrow\ N(0,\sigma^2/2).
\]
Every bounded interval of \(s\) has exponentially small probability:
the upper bound on \(F_n\) is bounded there, its normalizer is at
least one, and the unweighted chi-square lower tail satisfies
\(\Pr(S^2/\sigma^2\le u)\le e^u3^{-(n+2)/2}\).

Integration by parts in \(\theta\) at the jumps, and the last
bound for bounded radii, give
\[
 2\pi i n\,\mathbb E\,\widehat f_n(S_n)
   =\sum_j c_j\mathbb E e^{-in\theta_j(S_n)}+o(1).              \tag{CT9}
\]
The angles on the right can be extended arbitrarily to bounded
radii. From (CT8), \(n(\theta_j(S_n)-\theta_j(\sigma\sqrt n))\)
converges in law to \(-d_j Z/\sigma^2\), where
\(Z\sim N(0,\sigma^2/2)\). Indeed on each bounded window about
\(\sigma\sqrt n\), the derivative \(n\theta_j'\) converges uniformly
to \(-d_j/\sigma^2\), and the window radius can be sent to infinity
after using tightness. Equation (CT9) becomes
\[
 2\pi i n\,\mathbb E\,\widehat f_n(S_n)
   =\sum_j A_j e^{-in\omega_j-i\psi_j(n)}+o(1),
 \quad
 A_j=c_j e^{-d_j^2/(4\sigma^2)},\quad
 \psi_j(x)=x[\theta_j(\sigma\sqrt x)-\omega_j].                  \tag{CT10}
\]
Every \(A_j\) is nonzero and
\(\psi_j'(x)=(d_j/(2\sigma)+o(1))/\sqrt{x}\).

Here the distinct limiting phases are orthogonal under
Cesàro averaging over \(n\). If \(\omega_j\ne\omega_k\) modulo
\(2\pi\), the geometric partial sums of their difference frequency
are bounded. Summation by parts applies since the successive
increments of \(e^{-i(\psi_j-\psi_k)}\) have total variation
\(O(\sqrt N)\) up to \(N\). If \(\omega_j=\omega_k\), their offsets
are distinct. Replacing the sum of \(e^{-i(\psi_j-\psi_k)(n)}\)
by the integral in \(x\) has error \(O(\sqrt N)\) by the derivative
bound. Put \(v=\sqrt x\) and \(\zeta(v)=(\psi_j-\psi_k)(v^2)\).
Then \(\zeta'(v)\to(d_j-d_k)/\sigma\ne0\). After passing to a tail,
the integral is \(\int 2v e^{-i\zeta(v)}\,dv\).
Substitute \(w=\zeta(v)\). Replacing \(1/\zeta'(v)\) by its
constant limit changes the integral by \(o(N)\): beyond any
fixed sufficiently large \(v\) the reciprocal error is uniformly
small, and the length of the \(w\)-range is \(O(\sqrt N)\).
The remaining integral of \(v(w)e^{-iw}\) is \(O(\sqrt N)\)
by monotonicity of \(v(w)\) and integration by parts.
The argument holds with reversed orientation when the derivative
limit is negative. These two cases prove the asserted Cesàro
orthogonality. Therefore the Cesàro mean of the squared modulus of
the sum in (CT10) tends to \(\sum_j|A_j|^2>0\), a contradiction.

This proves the circle restriction for any bounded exterior
profile satisfying (CT8). For example, each interface may be a
graph with normal height tending to a finite offset and with
longitudinal derivative \(o(1/s)\). Taking the polar center to be
\(y_0\) shifts that offset by the projection of \(y_0\)
in the normal direction. The angular limits in (CT8) follow
by setting \(s^2=t^2+g(t)^2\) and differentiating
\(\theta-\omega=\arctan(g(t)/t)\).
In particular, exact affine rays and rays with exponentially
decaying position and slope errors qualify. For a finite network
of distinct isolated wedge ends as in (WG1), the position estimate
there and its bounded second derivative also imply the exponential
slope error, by the difference quotient and Taylor's formula.
Use just the ends across which the chosen score contrast jumps.
Thus no open circular arc can be an adjusted pair tie under these
exterior hypotheses, even when the observation circle is off center.

[The Gaussian rates of isolated wedge ends](THREE_CELL_WEDGE_END_ASYMPTOTICS.md)

## A zero count for angular score coefficients

Let \(f\) be a bounded real planar function viewed in polar
coordinates about a point \(y_0\). Fix \(0<\rho<1\). For any
integer \(m\ge1\) and angle \(\xi\), put
\[
  g(s)=\operatorname{Re}(e^{i\xi}\widehat f(s,m)).
\]
Suppose \(g\) is nonzero on a set of positive radial measure
and has at most \(k\) sign changes on \((0,\infty)\) in the
following sense. There are \(k\) endpoints
\(0<t_1<\cdots<t_k<\infty\) across which one can assign
alternating signs so that \(g\) has the prescribed weak sign
almost everywhere on each successive interval.
Then there are at most \(k\) distinct positive radii of
circles centered at \(y_0/\rho\) on which \(T_\rho f\) is
constant. The same zero count applies to the real part of its
\(m\)-th angular coefficient after multiplying by \(e^{i\xi}\).
The other harmonics may be arbitrary.

Indeed with \(d=1-\rho^2\), the nonzero factor outside the
angular coefficient integral does not affect its sign or
zeros, and the relevant transform is
\[
 H(a)=\int_0^\infty \frac{s}{d}e^{-s^2/(2d)}
                        I_m(\rho as/d)\,g(s)\,ds .             \tag{CT11}
\]
The kernel \(K(a,s)=I_m(\rho as/d)\) is strictly totally
positive on positive radii: for \(n\ge1\) and
\(0<a_1<\cdots<a_n\), \(0<s_1<\cdots<s_n\), the determinant
of their kernel matrix is strictly positive.
To check this, factor the positive powers \(a_i^m,s_j^m\)
in the Bessel series and write what remains as
\(\sum_{\ell\ge0}b_\ell a_i^{2\ell}s_j^{2\ell}\) with
\(b_\ell>0\). Apply Cauchy–Binet to any truncation with at least
\(n\) terms. Each summand is positive by the generalized
Vandermonde determinant on ordered positive nodes and ordered
distinct nonnegative exponents. For an elementary sign proof
of that determinant, a nonzero combination of \(n\) powers
has at most \(n-1\) distinct positive zeros by factoring the
smallest power, differentiating, and using induction and
Rolle's theorem. The determinant therefore has constant sign
throughout the connected region of ordered nodes. Let the
nodes coalesce at a positive point. The first nonzero Taylor
coefficient is the product of the ordinary Vandermonde on
the displacements and the Wronskian of the powers, both
positive. The latter is a positive common factor times the
ordinary Vandermonde on their exponents, since the falling
factorials in successive derivatives are monic polynomials
of the exponents. Thus the sign is positive. Passing to the
limit in the kernel truncations retains the positive summand
from exponents \(0,\dots,n-1\).

If \(a_1<\cdots<a_{k+1}\) were distinct positive zeros of \(H\),
take the determinant with these rows and with columns
\(t_1,\dots,t_k,s\) in that order. As a function \(Q(s)\), its
sign alternates at the \(t_j\) by strict total positivity
after ordering the columns, and it has strict sign between
the endpoints. Hence \(Q(s)g(s)\) has constant sign almost
everywhere and is nonzero on a set of positive radial measure.
Its weighted integral cannot vanish. But the determinant
expansion in the last column makes that weighted integral a
linear combination of the assumed \(H(a_i)=0\). This
contradiction proves the zero count. The Gaussian weight
makes all fixed-row integrals finite.

In particular, a centered circular pair tie of a stationary
winner requires that every real projection of every
nontrivial angular harmonic of that pair's contrast take
both signs over the radial variable. It is enough to find
one harmonic whose radial profile stays in a closed
half-plane through the complex origin and enters its
interior on a set of positive radial measure to forbid all
such circles. The fixed-sign condition remains open for arbitrary maximizing
partitions.
