# A joint radial and angular quadratic restriction at a right contact

Let \(f_i=1_{A_i}\) be the labels of an ordinary balanced planar
three-cell partition. Use \(t=|x|^2/2\) and set
\[
 q_i=\int t f_i\,d\gamma_2,\qquad
 d_i=\int(2-|x|^2)f_i\,d\gamma_2=2(1/3-q_i),\qquad
 U=\sum_i(q_i-1/3)^2=|d|^2/4.
\]
Let \(W=\sum_i|z_i|^2\) be the harmonic quadratic weight, where
\(z_i=\int t(\cos(2\theta),\sin(2\theta))f_i\,d\gamma_2\).
The full degree-two weight is \(W_2=W+U\).
A joint comparison valid for every such partition is
\[
 \boxed{
 |z_i|\le \frac{\sin(\pi q_i)}{\pi},
 \qquad
 W\le\frac{2+2\prod_{i=1}^3\cos(\pi q_i)}{\pi^2}.
 }                                                           \tag{RAC1}
\]
Indeed the doubled-angle pushforward of \(t\,d\gamma_2\) has
uniform angular marginal. Conditional on the doubled angle,
the three conditional label probabilities \(h_i\) sum to one,
have integrals \(q_i\), and their vector first harmonics are
exactly \(z_i\). For any direction the largest projection at
mass \(q_i\) comes from choosing the arc of that mass around the
direction. This gives the first comparison. For angles in
\([0,\pi]\) summing to \(\pi\), the identity
\(\sum_i\sin^2(\pi q_i)=2+2\prod_i\cos(\pi q_i)\) gives the second.

When \(W>2/\pi^2\), (RAC1) forces every \(q_i<1/2\) because
at most one \(q_i>1/2\) is possible. Moreover \(0\le U<1/6\).
The latter bound follows from \(\sum_i q_i^2<\tfrac12\sum_i q_i\).
In this range define
\[
 x(U)=\frac13-\sqrt{\frac{2U}3},\qquad
 y(U)=\frac13+\sqrt{\frac U6},\qquad
 \Phi(U)=\frac{2+2\cos(\pi x(U))\cos^2(\pi y(U))}{\pi^2}.
\]
Then the following bound is valid and \(\Phi\) is decreasing:
\[
                       W\le\Phi(U).                           \tag{RAC2}
\]
To prove it, maximize \(\prod_i\cos(\pi q_i)\) at fixed
sum and squared sum on \(0\le q_i\le1/2\). The triple
\((x(U),y(U),y(U))\) is feasible and has positive product.
Thus a maximizer has \(q_i<1/2\). At \(0<U<1/6\) every
feasible triple has positive smallest coordinate, since
\(q_i=0\) would give \(q_j=q_k=1/2\).
Sort the coordinates as \(x\le y\le z\). If they are
distinct, express \(y,z\) locally as functions of \(x\)
using the sum and squared sum. For \(g(w)=\log\cos(\pi w)\)
the derivative of their combined score in \(x\) is
\[
 \frac{d}{dx}[g(x)+g(y)+g(z)]
  =(y-x)\left[
    \frac{g'(z)-g'(y)}{z-y}
     -\frac{g'(y)-g'(x)}{y-x}\right]<0.
\]
This sign uses the strict concavity of \(g'\) on \((0,1/2)\).
The repeated-small endpoint \(x=y<z\) can be perturbed into
distinct coordinates by decreasing \(x\) at fixed sum and
squared sum, still with \(z<1/2\) and \(x>0\). The same
strict sign then excludes this endpoint as a maximizer.
Thus the maximum has \(y=z\), which gives the formula.
The case \(U=0\) is immediate. Differentiating the logarithm
of the product at the repeated-large triple as \(x\) varies
gives \(g'(x)-g'(y)>0\) for \(x<y\), because \(g\) is
strictly concave. Since \(x(U)\) decreases, so does \(\Phi(U)\).

## Conditional score curvature

(RAC1) does not require the original Gaussian quotas, only the
weighted quotas \(q_i\). Apply its individual inequalities to
\(Z\mapsto f_i(rx+hZ)\) at each fixed \(x\), where
\(h^2=1-r^2\) and \(Z\sim\gamma_2\). Write \(u_i=T_rf_i\) and
\[
 q_i(x)=u_i(x)+\frac{h^2}{2r^2}\Delta u_i(x).
\]
Differentiating the conditional Gaussian density in its mean
gives \(q_i(x)=\mathbb E[|Z|^2 f_i(rx+hZ)/2]\). It gives the
harmonic quadratic moments as \(h^2/(2r^2)\) times
\((u_{i,11}-u_{i,22},\,2u_{i,12})\). Thus every score field
satisfies the pointwise convex constraint
\[
 \frac{h^2}{2r^2}
     \sqrt{(u_{i,11}-u_{i,22})^2+4u_{i,12}^2}
 \le \frac{\sin(\pi q_i(x))}{\pi},\qquad 0\le q_i(x)\le 1 .
\]
An upper supporting line to the concave sine on \([0,1]\)
gives an ordinary second-order cone on the shared score and
Hessian probes. The individual inequality is sharp at fixed
\(q_i(x)\), since a doubled-angle arc realizes its equality
case for the conditional Gaussian.

## A joint normal and tangential score constraint

Let \(u_i=T_r f_i\) for any ordinary planar partition, and fix
an observation point \(x\) and an orthonormal pair of directions
\(n,\tau\). Put \(h=\sqrt{1-r^2}\), \(I(p)=\phi(\Phi^{-1}(p))\)
and \(I_0=\phi(0)\), with \(I(0)=I(1)=0\).
For \(Z=Nn+T\tau\) standard Gaussian, write
\(p_i(T)=\mathbb E_N f_i(rx+hZ)\).
This is a tangent-coordinate label probability and
\(\mathbb E_T p_i(T)=u_i(x)\).
For any two labels \(i,j\), the normal score derivative and the
tangential oscillations satisfy
\[
 \left|\frac{h}{r}\partial_n(u_i-u_j)(x)\right|
 +\frac{\operatorname{Var}(p_i(T))+\operatorname{Var}(p_j(T))}
             {2I_0}
 \le I(u_i(x))+I(u_j(x)).
                                                               \tag{RAC4}
\]
This follows from the one-dimensional Gaussian upper tail
comparison. At fixed \(T\), the maximal absolute first moment of
a function of \(N\) in \([0,1]\) of mass \(p\) is \(I(p)\),
attained on a half-line. Thus the absolute signed first moment
of the pair difference is at most \(\mathbb E[I(p_i)+I(p_j)]\).
On \((0,1)\), \(I''(p)=-1/I(p)\le-1/I_0\).
The concavity of \(I(p)+p^2/(2I_0)\), extended continuously to
the endpoints, bounds the last expectation by the right side
of (RAC4) minus its variance term. Normal differentiation of the
Gaussian density gives the first moment on the left.

The variance in (RAC4) is an exact quadratic quantity in the
tangential score derivatives:
\[
    \operatorname{Var}(p_i(T))
     =\sum_{m\ge1}\frac{(h/r)^{2m}}{m!}
                           |\partial_\tau^m u_i(x)|^2 .
\]
Indeed the \(m\)-th conditional Hermite coefficient is the
corresponding derivative times \((h/r)^m/\sqrt{m!}\).
Parseval yields the sum. Any finite initial sum is a
necessary constraint. Its left side is convex in the score
jet and the right side is concave in the two scores.
Directed upper tangents to \(I\) allow ordinary quadratic
cone tests on shared differentiated Mehler probes.

For example, at a regular \(i,j\) interface choose its normal and
tangent as \(n,\tau\), and put \(a=|\nabla(u_i-u_j)|\).
The \(m=2\) term and the level curve formula give
\[
  |\mathrm{curv}|
     \le \frac{r^2}{h^2 a}
         \sqrt{8I_0\,[I(u_i)+I(u_j)-ha/r]} .
\]
This ties curvature to the deficit in the maximal normal
gradient at the two actual score values. It can be intersected
with the fixed second-derivative bound used in the
[turning budget](THREE_CELL_DILATION_TURNING_BUDGET.md).
The two inequalities are useful in different gradient ranges.

A local second-order jet can pass conditional Hermite
matrix Parseval and fail (RAC4). For example take
\(u=(.45,.45,.10)\), scaled normal derivatives
\((h/r)\partial_n u=(.36,-.36,0)\), and scaled tangential
second derivatives \((h/r)^2\partial_{\tau\tau} u=(.32,-.32,0)\),
with all other retained positive-degree coefficients zero.
The only contribution to conditional covariance is along
the unit contrast \((1,-1,0)/\sqrt2\), with weight
\(2(.36)^2+(.32)^2=.3616<.45\). That direction has exact
available covariance \(.45\) in \(\operatorname{diag}(u)-uu^{\mathsf T}\).
The left side of (RAC4) through degree two is
\(.72+.1024/(2I_0)>2I_0\), since \(I_0<.4\).
The right side is at most \(2I_0\). Thus the extra restriction
uses the sorting constraint within the conditional slices.

## A finite score-value version

Choose \(z>0\) and distinct nonzero real offsets \(t_a\). Put
\(x_a=x+(h/r)t_a\tau\), and let
\(b_{i,a}=u_i(x_a)-u_i(x)\) and
\(\mathsf G_{ab}=\exp(t_at_b)-1\). This is the Gram matrix of
the centered scalar Gaussian likelihood ratios
\(e^{t_a T-t_a^2/2}-1\).
It is positive definite because the distinct exponentials
and the constant are linearly independent. The usual Gram
projection bound gives
\(\operatorname{Var}(p_i(T))\ge b_i^{\mathsf T}\mathsf G^{-1}b_i\).
The equalities defining \(b_i\) follow by shifting the tangent
coordinate in the conditional expectation.

Set \(x_\pm=x\pm(h/r)zn\) and
\[
 J_z(p)=\Phi(\Phi^{-1}(p)+z)-\Phi(\Phi^{-1}(p)-z).
\]
Using \(J_z(0)=J_z(1)=0\), a purely finite score test is
\[
 \begin{split}
 \big|(u_i-u_j)(x_+)-(u_i-u_j)(x_-)\big|
 &+\frac{z e^{-z^2/2}}{I_0}
         \left(b_i^{\mathsf T}\mathsf G^{-1}b_i
                    +b_j^{\mathsf T}\mathsf G^{-1}b_j\right)\\
 &\le J_z(u_i(x))+J_z(u_j(x)).
 \end{split}                                                   \tag{RAC5}
\]
For each fixed tangent coordinate, an upper half-line maximizes
the label's positive normal shift and minimizes its negative
normal shift simultaneously. Its difference in probabilities is
\(J_z(p_i(T))\). A lower half-line gives the opposite extreme.
This gives a bound for the pair difference by the sum of the
two expected \(J_z\) values. With \(a=\Phi^{-1}(p)\), direct
differentiation gives
\[
 -J_z''(p)=\frac{2z}{I_0} e^{(a^2-z^2)/2}\cosh(za)
                      \ge \frac{2z}{I_0}e^{-z^2/2}.
\]
Strong concavity and the finite Gram variance bound prove (RAC5).
Thus the same score observations used in the
[winner-localizing Gram](THREE_CELL_WINNER_GRAM_PALETTE_STATIONARITY.md)
may constrain the simultaneous normal contrast and tangential
variation, even when the candidate's derivative enclosures
are loose. Each upper tangent to \(J_z\) also gives an
explicit convex necessary constraint at fixed observation points.

## Directed consequence with arbitrary radial flux and slope

Let \(C_r=S_r(T)-1/3\), \(m_r=rS_r'(T)\), and let
\(\sigma=r(S_r'(T)-S_r'(A))\). At a simplex tie with right-contact
slope, \(\sigma\ge0\), and positivity of all degrees \(n\ge3\)
gives the joint necessary condition
\[
                  2rW_1+r^2(W+U)\ge3C_r-m_r+\sigma.
\]
Combining (RAC2) with the
[antipodal harmonic head test (AHT1)](THREE_CELL_ANTIPODAL_TANGENT_CAP.md)
provides shared restrictions on \(W,W_1,U,\sigma\).
For example, throughout \([.90,.91]\) one has
\[
                    \boxed{W<217/1000}                         \tag{RAC3}
\]
for every right contact, with no restriction on the radial
mass flux. The same holds for any balanced partition with
the simplex stability value and the right-contact derivative
inequality, regardless of whether it is an actual maximizer.

For the replay set \(w_0=217/1000\) and \(u_0=4/125\).
The checker first shows \(\Phi(u_0)<w_0\).
Thus if \(W\ge w_0\), then \(U<u_0\), and by (AHT1)
\[
 W_1\le \frac{18[\,3/(2\pi)-\sqrt{w_0}\,]}
                 {2\pi\sqrt{w_0}-\sqrt{18-8\pi^2 w_0}} .
\]
This uses monotonicity of the numerator and denominator
separately, and \(W\le9/(4\pi^2)\).
With those bounds the checker upper-bounds
\(2rW_1+r^2(W+U)\) by a quantity at least \(7/1000\) below
\(3C_r-m_r\) on 1024 directed slabs covering the whole band.
This contradicts even the weakened right-contact condition
with \(\sigma=0\). The resulting exclusion concerns a region
of realizable Hermite heads. It leaves interior heads,
nontrivial dilation energies and unrestricted stability open.

[Directed replay](check_three_cell_radial_angular_quadratic_contact.py)
