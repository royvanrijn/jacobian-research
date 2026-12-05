# Physical radial-slope energy at a right contact

Let \(9/10\le r<1\), \(h=\sqrt{1-r^2}\), and let \(A\)
be a balanced planar maximizer with
\(S_r(A)=S_r(T)\) and \(S'_r(A)\le S'_r(T)\).
Suppose each pair interface contains one distinct
unbounded arm with common apex \(p\), described by
\[
 X_e(t)=p+t\zeta_e(t),\qquad \zeta_e(t)=R_{\theta_e(t)}u_e,
 \qquad t>0 .
\]
The three \(u_e\) are the directions of a regular tripod.
Assume the angular functions are \(C^1\) and
\[
         |\theta_e(t)|+|t\theta'_e(t)|\le\eta\le1/100,
         \qquad |p|\le1.
\]
Additional interfaces are permitted for the following
bound. Put \(\gamma_e(t)=t\theta'_e(t)\). Then
\[
 \boxed{
    \sum_e\int_0^\infty \phi(t)\gamma_e(t)^2\,dt
           \le C\bigl(|p|^2+|p|\eta+h\eta^2\bigr).}        \tag{SL1}
\]
The constant is uniform as \(r\uparrow1\). The radial
parameter is physical distance to the apex, not
arclength. The Gaussian weight is the full reference
density \(\phi(t)\).

This statement uses the positive interface interaction
\(\mathcal L_r(A)\le\mathcal L_r(T)\) from
[(LO5)](THREE_CELL_LOCALIZED_INTERFACE_ORDER_TEST.md#the-label-plane-surface-interaction).
The exterior poses may vary from arm to arm and with radius,
subject to the displayed radial graph assumptions.

## The exact self-arm reserve

Let \(K_r(t,s)\) be the bivariate standard Gaussian density
with correlation \(r\), and set \(c_h=(2\pi h)^{-1}\).
The reference same-ray Gaussian surface kernel is
\(c_h K_r(t,s)\). The actual self-arm kernel with the
two surface arclength factors is
\[
 c_h K_r(t,s) J_e(t)J_e(s)e^{-L_e(t,s)-Q_e(t,s)},\qquad
 J_e(t)=\sqrt{1+\gamma_e(t)^2},
\]
where
\[
 \begin{split}
 L_e(t,s)&=\frac{rts}{h^2}
                   (1-\cos(\theta_e(t)-\theta_e(s))),\\
 Q_e(t,s)&=\frac{|p|^2+p\cdot(t\zeta_e(t)+s\zeta_e(s))}{1+r}.
 \end{split}
\]
This follows from the joint surface density whose exponent
uses \((1-r)(|X|^2+|Y|^2)+r|X-Y|^2\), divided by \(2h^2\).
Use \(e^{-L-Q}\ge1-L-Q\), valid for either sign of \(Q\).
The positive Jacobian reserve
\(J_e(t)J_e(s)-1\) is at least
\((49/100)(\gamma_e(t)^2+\gamma_e(s)^2)\).
Meanwhile \(J_e(t)J_e(s)\le1+\eta^2\).
For \(s>t>0\), Cauchy–Schwarz gives exactly
\[
 ts\,|\theta_e(s)-\theta_e(t)|^2
       \le (s-t)\int_t^s \gamma_e(v)^2\,dv ,
\]
using \(\int_t^s v^{-2}\,dv=(s-t)/(ts)\).

The Gaussian crossing integral is especially useful.
For \(v>0\),
\[
 \begin{split}
 \int_{0<t<v<s}(s-t)K_r(t,s)\,dt\,ds
 &=(1-r)\left[\int_0^\infty K_r(v,s)\,ds
                         -\int_v^\infty K_r(0,s)\,ds\right]\\
 &\le (1-r)\phi(v)\Phi(rv/h).
 \end{split}
\]
For its identity integrate
\((s-t)K_r=(1-r)(\partial_t-\partial_s)K_r\)
over this rectangle. Consequently the integrated angular
penalty over both orders is at most
\[
 (1+\eta^2)\frac{r}{1+r}
       \int_0^\infty \phi(v)\Phi(rv/h)\gamma_e(v)^2\,dv .
\]
The integrated positive reserve is at least \(98/100\)
times the same integral. Their difference is at least
\(2/5\) times that integral.

Sum the translation terms before estimating them.
Since \(\sum_e u_e=0\) and
\(|\zeta_e-u_e|\le\eta\), the sum of the \(Q_e\)'s is at
most \(C(|p|^2+|p|\eta(t+s))\).
Restoring their factors \(J_e(t)J_e(s)\) adds at most
\(C\eta^2(|p|^2+|p|(t+s))\), since this is an estimate on
the absolute difference after summation.
The Gaussian \(K_r\) has bounded integrated moments
of \(1+t+s\). Thus the summed self-arm gain over
the centered reference is bounded below by
\[
 c\,c_h\sum_e\int_0^\infty
        \phi(t)\gamma_e(t)^2\,dt
                  -C c_h(|p|^2+|p|\eta),
\]
using \(\Phi(rt/h)\ge1/2\).
The common diagonal label-plane coefficient is absorbed
into the fixed constants.

## Different arms and the microscopic scale

For two distinct reference rays the surface kernel is
\(c_h K_\times(t,s)\), where
\(K_\times=K_r\exp(-3rts/(2h^2))\).
For the actual arms, drop the two arclength Jacobians
before bounding their positive kernels. Jensen's
inequality for the six ordered different pairs is
applicable to the exponent difference
\[
  \frac{rts}{h^2}\bigl(\zeta_e(t)\cdot\zeta_f(s)+1/2\bigr)
  -\frac{|p|^2+p\cdot(t\zeta_e(t)+s\zeta_f(s))}{1+r}.
\]
The average dot product is bounded below by
\[
 \frac{(\sum_e\zeta_e(t))\cdot(\sum_e\zeta_e(s))
                  -\sum_e\zeta_e(t)\cdot\zeta_e(s)}6
                          \ge -\frac12-\frac32\eta^2.
\]
This estimate permits distinct phases on all three
arms and independently at each radius.
The averaged translation term again costs only
\(C(|p|^2+|p|\eta(t+s))\).
After Jensen use \(e^z\ge1+z\).
The cross loss is at most \(C(\eta^2+|p|^2+h|p|\eta)\)
in unnormalized surface energy, because
\[
 c_hK_\times(t,s)
      =\frac{1}{(2\pi)^2 h^2}
          \exp\left(-\frac{t^2+s^2+rts}{2h^2}\right)
\]
has uniformly bounded moments of \(1+ts/h^2\) and
moment \(O(h)\) of \(t+s\) on the quadrant.
All discarded interactions of additional interfaces
are nonnegative in the label-plane surface interaction.
Combining with the self-arm bound and using
\(\mathcal L_r(A)\le\mathcal L_r(T)\) proves (SL1).

## Align the constant phases by balance

Suppose, in addition, the three given arms constitute
the partition into consecutive arcs about \(p\).
Set \(\alpha_e=\theta_e(1)\). A finite-energy
interpolation argument gives
\[
 \int_0^\infty (1+t^2)\phi(t)
                  |\theta_e(t)-\alpha_e|^2\,dt
             \le C\int_0^\infty\phi(t)\gamma_e(t)^2\,dt .
\]
For \(0<t<1\), the Hardy estimate for
\(\int_t^1 \gamma_e(s)/s\,ds\) follows by integrating
its squared primitive by parts, with bound four
on the squared operator norm. On \(t\ge1\),
Cauchy–Schwarz uses
\(\int_1^t s^{-2}\,ds\le1\); integrate in \(t\) and
use \(\overline\Phi(s)\le C\phi(s)\).
The extra \(t^2\) weight follows from
\((t\phi(t))'=(1-t^2)\phi(t)\) and
Cauchy–Schwarz against \(\gamma_e\).

The Gaussian label distance to the three rays
\(\theta_e\equiv\alpha_e\) with apex \(p\) is at most
the square root of the total slope energy, up to a
fixed constant. Use the angular differences at each
radius and Cauchy–Schwarz with
\(t e^{-t^2/2+|p|t}\); the extra factor \(e^{|p|t}\)
has bounded squared moment under \(\phi\) for \(|p|\le1\).
Moving those rays' apex to zero changes each mass by
at most \(C|p|\), by total variation between the two
translated Gaussian laws. At zero the masses are the
angular widths. Balance therefore makes the three
angles \(\alpha_e\) differ from one common rotation
by \(O(|p|+\sqrt{E})\), where \(E\) is the left side
of (SL1). After that rotation, the full phase energy
\[
 \sum_e\int_0^\infty \phi(t)
       \big((1+t^2)|\theta_e(t)|^2+|t\theta'_e(t)|^2\big)\,dt
\]
is at most \(C(E+|p|^2)\).

## Exact cross-arm Hardy bound with ordinary balance

If the three given arms constitute the full consecutive-arc
partition about \(p\), then the proof above sharpens (SL1) to
\[
           \sum_e\int_0^\infty \phi(t)\gamma_e(t)^2\,dt
                              \le C |p|^2                    \tag{SL2}
\]
for a sufficiently small fixed \(\eta\). This estimate is
uniform for \(9/10\le r<1\). There is no separate microscopic
phase remainder.

Let \(d\nu(t)=t e^{-t^2/2}\,dt\), a probability measure. For
an angular function \(\theta(t)\), put \(m_\theta=\int\theta\,d\nu\)
and \(E_\theta=\int \phi(t)|t\theta'(t)|^2\,dt\).
The ordered cross-pair exponent average gives the angular
loss bound
\[
 \frac{c_h}{2}\int_0^\infty W_h(t)\left|\sum_e\zeta_e(t)\right|^2dt,
 \qquad W_h(t)=\frac{rt}{h^2}\int_0^\infty sK_\times(t,s)\,ds.
\]
Indeed the total ordered dot products plus three are at
least \(-(|\sum_e\zeta_e(t)|^2+|\sum_e\zeta_e(s)|^2)/2\);
each ordered pair contributes with half the weight.
In particular
\(W_h(t)\le W_*(t)=rt(2\pi h)^{-1}e^{-t^2/(2h^2)}\).

There is an exact bound for the angular fluctuation:
\[
      \int W_h(t)(\theta(t)-m_\theta)^2\,dt
                         \le \frac{r(2-r)}2 E_\theta.        \tag{SL3}
\]
By Jensen, replace the square by
\(\int|\theta(t)-\theta(s)|^2\,d\nu(s)\).
Cauchy–Schwarz bounds the latter square pointwise by
\(E_\theta\int_{\min(t,s)}^{\max(t,s)}du/[u^2\phi(u)]\).
Interchanging the nonnegative integrals and using \(W_*\)
gives the coefficient
\[
 \int_0^\infty
 \frac{F_*(u)\overline F_\nu(u)+\overline F_*(u)F_\nu(u)}
      {u^2\phi(u)}\,du
 =\frac{rh}{2\pi\phi(0)}
   \int_0^\infty\frac{1-2e^{-u^2/(2h^2)}
                               +e^{-r^2u^2/(2h^2)}}{u^2}\,du .
\]
Here \(F_*,\overline F_*\) are the two cumulatives of \(W_*\)
with total mass \(rh/(2\pi)\), and \(F_\nu,\overline F_\nu\)
are those of \(\nu\). Integrating by parts, or using
\(\int_0^\infty(1-e^{-a u^2})du/u^2=\sqrt{\pi a}\),
gives exactly \(r(2-r)/2\).

Since translating \(A\) by \(-p\) changes the Gaussian masses
by at most \(C|p|\), the \(\nu\)-means of the three angular
deviations differ by at most \(C|p|\).
Indeed differences of consecutive angular deviations are
the deviations of the circular label widths, in radians.
For any radius, expansion after subtracting the common
phase gives
\[
  \left|\sum_e\zeta_e(t)\right|^2
       \le (3/2+O(\eta))
                       \sum_e|\theta_e(t)-\overline\theta(t)|^2
\]
by the regular three-direction frame.
Split these angles into their fluctuations about the
\(\nu\)-means and the differences among those means.
Use \( (x+y)^2\le(1+\varepsilon)x^2+(1+\varepsilon^{-1})y^2\)
with a small fixed \(\varepsilon>0\) and apply (SL3).
The cross loss is bounded by
\[
 c_h\frac{(3/2+O(\eta))(1+\varepsilon)\,r(2-r)}4 E
                              +C_\varepsilon c_h h |p|^2,
 \qquad E=\sum_e E_{\theta_e}.
\]
The coefficient of \(c_h E\) is near \(3/8\) at worst,
strictly below the self reserve \(0.47\) obtained before
replacing the self coefficient by \(2/5\).

Finally the phase alignment bound in full Gaussian weight
controls the averaged translation terms by
\(C c_h(|p|^2+|p|\sqrt E)\), since
\(\int\phi(t)t^2|\sum_e\zeta_e(t)|^2dt\le C(E+|p|^2)\).
For the self terms, the additional arclength Jacobians
cost at most this same amount, using
\(\int t\phi(t)\gamma_e^2\le\eta\sqrt{E_{\theta_e}}\)
and the conditional first moment of the other endpoint.
For the cross terms use \(K_\times\le K_r\) for the
translation penalty. The remaining self margin and
\(\mathcal L_r(A)\le\mathcal L_r(T)\) give
\(E\le C(|p|^2+|p|\sqrt E)\), hence (SL2).

## Nonlinear closure for a coarse global radial graph

For \(r\) sufficiently close to one, there is no nonsimplex
right-contact maximizer whose entire interface consists of the
three consecutive radial graphs in (SL2), with sufficiently
small coarse angular size and slope \(\eta\) and small common
apex \(p\). The assumptions are a full radial chart with fixed sufficiently small
coarse tolerances, regardless of the exterior poses on that chart.
Existence of such a chart for arbitrary right-contact maximizers
remains open.

By (SL2) and the phase-alignment argument after (SL1),
rotate the reference tripod so that the actual deviations
\(d_e(t)\) on physical radii about \(p\) obey
\[
 |d_e(t)|+|td_e'(t)|\le C\eta,\qquad
 \sum_e\int_0^\infty \phi(t)
  \bigl((1+t^2)|d_e(t)|^2+|td'_e(t)|^2\bigr)\,dt
                       \le C |p|^2.                       \tag{SL4}
\]
Indeed the phase constants are aligned using exact balance
and the Gaussian total variation cost \(O(|p|)\) of translating
the apex. In what follows write
\[
          G(t)=\sum_e\bigl(|d_e(t)|^2+|td'_e(t)|^2\bigr).
\]

### Radius-preserving interpolation and uniform stress error

Choose fixed smooth periodic angular interpolation functions
so that \(\alpha(t,\theta_e^T)=d_e(t)\) at each reference ray.
They give
\[
      |\alpha|+|\alpha_\theta|+|t\alpha_t|
                        \le C\sqrt{G(t)} .
\]
Use the maps
\(\Theta_\lambda(x)=R_{\lambda\alpha(x)}x\),
\(\Phi_\lambda(x)=\lambda p+\Theta_\lambda(x)\) for
\(0\le\lambda\le1\). They are uniformly bi-Lipschitz
for small \(\eta\), and \(\Phi_1(T)=A\).
Their area Jacobian is \(1+\lambda\alpha_\theta\).
It is affine in the parameter because the angular
interpolation preserves radius before translation.

Use either fixed Gaussian-preserving adjoint field \(V\)
from
[(AJ1)–(AJ3)](THREE_CELL_ADJOINT_JUNCTION_PROBE.md).
Let \(F_r(\lambda)\) denote the derivative of
\(h^{-1}(1-S_r)\) at \(\Phi_\lambda(T)\) in this field,
where \(h=\sqrt{1-r^2}\). In midpoint and normalized
chord coordinates \(m,u\), put \(x_\pm=m\pm hu/2\) and
\(z_\beta=m+\beta h u\).
The stress integral pulled back to \(T\) has integrand the
disagreement indicator of \(T\) times
\[
 H_{r,V}(m_\lambda,u_\lambda)
   \pi_r(m_\lambda,u_\lambda)
   \prod_\pm (1+\lambda\alpha_\theta(x_\pm)).
\]
Here \((m_\lambda,u_\lambda)\) are computed from the
transformed endpoints, and \(\pi_r\) is the
product Gaussian of (DJ5). We claim
\[
       |F_r''(\lambda)|\le C\bigl(|p|^2+
                                      \eta^{2/3}|p|^{4/3}\bigr).
                                                               \tag{SL5}
\]

Here are the pointwise parameter derivative bounds
for this claim. We have
\(\partial_\lambda\Theta_\lambda=\alpha J\Theta_\lambda\)
and \(\partial_\lambda^2\Theta_\lambda=-\alpha^2\Theta_\lambda\).
Their spatial derivatives have size at most
\(C\sqrt{G(|x|)}\) and \(C G(|x|)\), respectively.
The squared first midpoint derivative and the second
midpoint derivative cost at most
\[
          C\left[|p|^2+\sum_\pm(1+|x_\pm|^2)G(|x_\pm|)\right].
\]
The chord derivatives satisfy
\[
 |u_\lambda'|^2 \le C|u|^2\int_{-1/2}^{1/2}G(|z_\beta|)\,d\beta,
 \qquad
 |u_\lambda''|\le C|u|\int_{-1/2}^{1/2}G(|z_\beta|)\,d\beta.
\]
These follow by integrating the spatial derivatives over
the segment, with Cauchy–Schwarz for the first.
Every determinant factor has first parameter derivative
\(\alpha_\theta(x_\pm)\) and vanishing second derivative.
The stress test and its first two derivatives in \(m,u\)
have polynomial growth, uniformly in high \(r\), by the
adjoint field's bounds and the integral-of-\(DV\) form of
the normalized chord quotient.

For sufficiently small \(\eta\) and high \(r\), one has
\(|m_\lambda-m|\le |p|+C\eta(|m|+h|u|)\) and
\(|u_\lambda-u|\le C\eta|u|\).
The two midpoint and chord Gaussian factors therefore
give an upper bound \(C e^{-.47|m|^2-.44|u|^2}\) before
absorbing polynomial factors. This follows by the
quadratic Young inequality, since the midpoint
variance is at most one and the chord variance tends
to one. Using the derivative bounds above, a twice
differentiated integrand, except for the disagreement
indicator, is bounded by
\[
  C e^{-.46|m|^2-.3|u|^2}
  \left[ |p|^2+\sum_\pm(1+|x_\pm|^2)G(|x_\pm|)
               +\int_{-1/2}^{1/2}G(|z_\beta|)\,d\beta\right].
\]
The exponent reserves pay the differentiated polynomial
factors in \(m,u\); all constants are uniform in \(\lambda\).
In the terms evaluated at \(z_\beta\), including the
endpoints, change from \(m\) to \(z_\beta\). The weight
then remains at most
\(C e^{-.4|z_\beta|^2-c|u|^2}\)
for small \(h\) using Young's inequality again.

If the endpoints disagree in \(T\), their chord crosses
a supporting line of one of the three rays. Every point
\(z_\beta\) is then within \(h|u|\) of that line.
Integrating the \(u\)-tail bounds the contribution
from a given line by a fixed Gaussian strip about that
line with transverse length scale \(h\).
In polar coordinates the angular strip satisfies
\[
      (t/h)\int_0^{2\pi} e^{-c(t/h)^2\sin^2\theta}\,d\theta
                                                   \le C
              \quad(t\ge0).
\]
Thus division by \(h\) leaves the radial remainder
\[
                 C|p|^2
             +C\int_0^\infty e^{-.4t^2}(1+t^2)G(t)\,dt .
\]
By Hölder with exponents \(3/2,3\) and \(G\le C\eta^2\),
the integral is at most
\[
       C\left(\int_0^\infty\phi(t)G(t)\,dt\right)^{2/3}
                \eta^{2/3}.
\]
Indeed the remaining cubic weight is a fixed polynomial
times \(e^{-(3\cdot .4-1)t^2}\), which is integrable.
Equation (SL4) now proves (SL5).

### The signed linear term forces \(p=0\)

At parameter zero the normal velocity on ray \(e\) is
\(f_e(t)=p\cdot n_e+t d_e(t)\). The derivative \(F_r'(0)\)
is the mixed shape Hessian tested by (AJ3).
This formula also holds when the angular interpolation
is not \(C^1\) at the origin. First cut off \(\alpha\)
near zero and on increasing exterior disks, with the
same uniform angular and logarithmic radial derivative
bounds, and smooth it on the intervening annulus in log
radius. At each fixed \(r\) the pulled-back derivative and
the ray-side expression of (AJ3) pass to the limit by
their Gaussian bounds. No perimeter derivative is
assigned to the vertex itself.

The constant multiplier in (AJ3), divided by \(h\), is
bounded uniformly because \((1-r)/h^2=1/(1+r)\).
Its contribution is \(O(|p|^2)\).
To see this, along the interpolation the mass density
relative to the centered Gaussian is
\[
 (1+\lambda\alpha_\theta)
   \exp(-\lambda p\cdot\Theta_\lambda x-\lambda^2|p|^2/2).
\]
If \(p=0\) this is affine. The integrated second
parameter derivative at any \(p\) is \(O(|p|^2)\):
products of first translation derivatives and the
second pure translation term cost \(C|p|^2\).
Every other term has a factor \(|p|\) times one
angular deviation or angular derivative, with fixed
Gaussian-integrable weights bounded by a polynomial
times \(e^{C|p||x|}\) relative to the centered Gaussian.
Cauchy–Schwarz with (SL4) costs another \(C|p|\).
Exact balance at both endpoints now makes the
first-order mass errors \(O(|p|^2)\).
The centered ray triple \(\xi_e\) is a combination of
these mass rows.

The microscopic part of (AJ3) has nonzero positive
limiting mass after dividing by \(h\).
Replacing \(f_e(t)\) by \(p\cdot n_e\) in this bump
costs at most
\[
    C h^{-1}\int_0^\infty e^{-ct^2/h^2}
                                  t |d_e(t)|\phi(t)\,dt
       \le C\sqrt h
             \left(\int_0^\infty\phi(t)d_e(t)^2\,dt\right)^{1/2}
       \le C\sqrt h\,|p|.
\]
For the two fields \(\xi_e=n_e\cdot e_j\) the
equilateral frame tests both coordinates of \(p\).

The signed stress vanishes at \(\lambda=0\) by reflection
and at \(\lambda=1\) by Gaussian-preserving stationarity.
Integrate its derivative and use (SL5) and the linear
bounds just proved. This gives
\[
         |p|\le C\bigl(|p|^2+\eta^{2/3}|p|^{4/3}
                                        +\sqrt h\,|p|\bigr).
\]
For sufficiently small \(|p|,\eta,h\) this forces \(p=0\).
Then (SL2) gives zero radial slope energy. The phases
are constant on each ray, and balance makes the
consecutive centered sectors regular. Hence \(A\)
is the simplex up to rotation, relabeling, and null sets.
