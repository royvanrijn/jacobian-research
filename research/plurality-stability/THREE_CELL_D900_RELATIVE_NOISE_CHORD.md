# A tail-free relative chord for the D900 width comparison

Keep the same physical D900 probe at every correlation, with moment
vector \(\beta\) and \(b=|\beta|\). For any fixed nonconstant balanced
width profile let \(B(r)\) be its independently aligned-arc stability,
and \(T(r)\) the simplex value. On \([.888,.890]\) use the decreasing
noise coordinate \(u=\sqrt{1-r^2}/r\). Suppose the two endpoint
comparisons give \(T(a)-B(a)\ge M_a b^2\) and
\(T(c)-B(c)\ge M_c b^2\) with \(a=.888,\ c=.890\) and
\(M_a,M_c\ge0\), on the same class of fixed width profiles.
The sufficient continuous comparison is
\[
  \big(\sqrt{u(a)M_a}+\sqrt{u(c)M_c}\big)^2
                  > .002702 .                                \tag{UC1}
\]
The resulting stability inequality is strict on the open slab.
A positive relative reserve at an endpoint also proves strictness
there. There is no lower restriction on the nonzero moment \(b\).

The noise coordinate makes the halfplane part of the scaled score
regret concave. The remaining spectator term has a rapidly decaying
radial bound. For the quadratic error term only the first twelve
Hermite degrees can increase the curvature of the scaled deficit.

## Scale the angular score before differentiating

Write \(e_i=f_i-g_i\) for the difference between the arc indicators
of the profile and those of the simplex, keeping each arc centered
in its corresponding simplex direction. With \(r=(1+u^2)^{-1/2}\),
the scaled deficit is
\[
 G(u)=u[T(r)-B(r)]
    = -2u\sum_i\langle e_i,T_r g_i\rangle
                           -\sum_{n\ge1}u r^n W_n(e).
                                                               \tag{UC2}
\]
The centered arc width change is \(z_i(t)=p_i(t)-1/3\), where
\(t=R^2/2\) and \(d\nu(t)=e^{-t}dt\). For the simplex arc centered
at zero, let \(K(u,R,\theta)\) be its score at radius \(R\) and
angular distance \(\theta\in[0,\pi]\) from the center. This is the
probability of the sector for a Gaussian with mean
\(R(\cos\theta,\sin\theta)\) and covariance \(u^2 I_2\).
Put \(\theta_0=\pi/3\). The first term in (UC2) equals
\[
 \frac2\pi\sum_i\int\int_{\theta_0}^{\pi p_i(t)}
            u[K(u,R,\theta_0)-K(u,R,\theta)]\,d\theta\,d\nu(t).
                                                               \tag{UC3}
\]
The common score at \(\theta_0\) cancels since the three widths sum
to one at each radius.

The halfspace bounded by the ray at \(\theta_0\) has score
\(\Phi(-R\sin(\theta-\theta_0)/u)\). Its term in (UC3)
is concave in \(u\). Indeed, for \(s\ge0\) the perspective
\(u(\Phi(s/u)-1/2)\) has second derivative
\(-s^3 u^{-4}\phi(s/u)\). On either side of the boundary
the orientation of the integral in (UC3) gives the
nonnegative measure multiplying this perspective.

To bound the spectator remainder, let \(A=R/u\) and put
\(c_\pm=\cos(\theta\mp\theta_0)\), \(x_\pm^2=A^2(1-c_\pm^2)\).
The derivative \(-\partial_\theta(uK)\) equals
\[
  R\big[c_+\phi(x_+)\Phi(Ac_+)-c_-\phi(x_-)\Phi(Ac_-)\big].
\]
This follows by integrating the Gaussian density on each rotating
boundary ray. The central exponential terms from the two ray
integrals cancel. Subtract the halfspace derivative
\(Rc_+\phi(x_+)\). The remaining expression is
\[
      -R\big[c_+\phi(x_+)\Phi(-Ac_+)+c_-\phi(x_-)\Phi(Ac_-)\big].
\]
For \(x,y\) proportional to \(1/u\), one has
\[
 u^2\frac{d^2}{du^2}\big[\phi(x)\Phi(y)\big]
     =\phi(x)\big[(x^4-3x^2)\Phi(y)
                       +(2-2x^2-y^2)y\phi(y)\big].             \tag{UC4}
\]
The checker uses this signed expression on a joint angular and
radial grid over \(0\le A\le8,\ 0\le\theta\le\pi\).
It bounds the resulting second angular derivative of the scaled
score difference from above after multiplication by \(\pi/D(t)\),
where \(D\) is the sharp lower row at \(.888\).
The factor \(\pi\) is the integral of the angular Taylor triangle
in (UC3) divided by \(z_i(t)^2\).
On the origin piece \(D(t)=d_0\sqrt t\), so the ratio
\(R/(u^2 D(t))=\sqrt2/(u^2d_0)\) stays bounded.

For \(A\ge8\), whenever \(y=-Ac_+\) or \(y=Ac_-\) is strictly
positive, the corresponding \(x^2\) is at least \(3A^2/4\).
For \(y\le0\), use \(\Phi(y)\le e^{-y^2/2}/2\) instead.
Thus (UC4) has absolute value at most
\[
 \phi(0)(A^4+3A^2)e^{-3A^2/8}
           +\phi(0)^2 A(2+2A^2)e^{-A^2/2}.
\]
After multiplication by \(R=uA\) each positive exponential
monomial decreases for \(A\ge8\).
The sum of the two absolute cosines is at most \(\sqrt3\).
Together with the smallest positive step away from the origin,
this gives the exterior ratio bound in the checker.
The result is a spectator curvature upper bound of
\(5.84\int D|z|^2\,d\nu\) on the whole half-line.
[Boundary-ray score formula](THREE_CELL_D875_RELATIVE_INNER_JOIN.md#angular-derivative-of-the-simplex-score)

## The negative part of the Hermite curvature

For a degree \(n\), the second derivative of its scaled weight is
\[
 (u r^n)''= n u\, (1+u^2)^{-n/2-2}\big[(n-1)u^2-3\big].
\]
It is nonnegative for \(n\ge13\) on the stated slab.
To upper-bound the curvature of (UC2), retain the nonnegative
upper weights \(\lambda_n\ge[-(u r^n)'']_+\) on degrees \(1\) through
\(12\). For angular frequency \(m\ge0\), degree \(n=m+2j\)
has normalized radial test
\[
 P_{m,j}(t)= \sqrt{\frac{j!}{(j+m)!}}\,t^{m/2}L_j^{(m)}(t).
\]
The angular factor for \(m\ge1\) is \(\sqrt2\cos(m\theta)\)
in the label's own centered frame. The sine coefficient vanishes
by symmetry. The \(m=0\) angular coefficient of the difference
is \(z_i(t)\). For \(m\ge1\) it is
\(\sqrt2[\sin(m\pi p_i(t))-\sin(m\pi/3)]/(m\pi)\).
These follow by integrating the two arc indicators directly.

In each frequency the Gram of \(\sqrt{\lambda_{m+2j}}P_{m,j}\)
in \(D^{-1}d\nu\) bounds the squared score projection by
its largest eigenvalue times the \(D\,d\nu\) norm of the
angular coefficient. All entries use the gamma integrals of
\(t^k\) on the exact step row. Validate an upper cap by positive
pivots in the matrix of the cap minus the Gram.
For the nonzero angular frequencies add the contributions at the *same*
width using
\[
 \frac{\sin(m\pi(1/3+z))-\sin(m\pi/3)}{m\pi z}
     =\operatorname{sinc}(m\pi z/2)\,
          \cos(m\pi/3+m\pi z/2)
\]
and its continuous value at zero. The checker verifies the sum
of the squared weighted quotients on the entire scalar width
interval. The result is a nonradial spectral curvature charge of
at most \(18.914\int D|z|^2\,d\nu\).

The radial component of \(e\) is exactly the same \(z\) that
enters the radial energy \(Q_r(z)\) of the width comparison.
For radial degrees \(n=2,4,\ldots,12\), the negative-curvature
weight divided by \(r^n\) is
\([nu(3-(n-1)u^2)/(1+u^2)^2]_+\). It is below \(3.291\)
throughout the slab. The radial curvature charge is therefore
at most \(3.291\, Q_r(z)\).

## The relative chord

Suppose \(B(r)\ge T(r)\) at some rate in the slab. The fixed
lower row \(D\), exact D900 probe, and annular radial Gram give
\(\int D|z|^2d\nu\le [.64/(1-.898539)]b^2\).
The same radial comparison bounds \(Q_r(z)\) by
\(.898539\int D|z|^2d\nu+.64b^2\), which is at most
\([.64/(1-.898539)]b^2\) for the adverse profile.
The width profile and row are held fixed in each curvature comparison. This also excludes an adverse nonconstant profile
with \(b=0\).
[Radial row and angular variance comparison](THREE_CELL_RADIAL_ANGULAR_PRICES.md)

The logarithmic and squared-rate chords admit only a small
absolute reserve near the simplex. In the present coordinate,
the spectator and spectral charges give an upper bound on
\(G''\) proportional to \(b^2\), with no separate additive
tail cost. Its product with half the squared noise-coordinate
length is less than \(.002702 b^2\).
Interpolate \(G\) below its chord by subtracting this
bound times \(\lambda(1-\lambda)\) at relative position
\(\lambda\). Dividing the interpolated endpoint reserves by
\(\lambda(1-\lambda)\) gives the squared sum in (UC1) by
minimization. This proves the continuous comparison under
the stated endpoint margins.

    .venv/bin/python -B research/plurality-stability/check_three_cell_d900_relative_noise_chord.py

[Directed curvature and chord constants](check_three_cell_d900_relative_noise_chord.py)
