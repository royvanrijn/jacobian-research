# Angular separation along the whole subcritical path

Use the laws, root coordinate \(v\), and time \(t\) of the
[linked solution theorem](MULTIVARIATE_PRIVATE_ONE_LINKED_SOLUTIONS.md).
In particular \(\Gamma\le1,\ \eta=1-t\Gamma\). Arbitrarily many
Bernoulli and geometric factors can move simultaneously, including
at final mean one. Let \(\theta(v)\in[0,\pi]\) be distance in
argument to the positive ray and let \(\delta\) denote smaller
angular distance between two arguments.

**Theorem.** There are absolute \(c>0,\ n_0\) such that at every
\(n\ge n_0\), for the same law and time at \(n,N=n+1\), any roots
\(v_n,v_N\) satisfy
\[
 \theta(v_m)\ge c\sqrt{(\eta+n^{-1/3})/n}\quad(m=n,N),
 \qquad
 \delta(v_n,v_N)\ge\frac{c}{n}\big(\theta(v_n)+\theta(v_N)\big).
                                                                    \tag{1}
\]
In particular the uniform lower bound at criticality is a
positive constant times \(n^{-5/3}\). Both constants are
unevaluated. This gives quantitative separation throughout the
continuous interpolation, including for the ordinary factorial
polynomials with private row \((1,0)\) and \(\sum D^2/b\le1\)
at time one. It gives no numerical starting order for SFC(2).

For comparison the
[absolute eventual theorem](MULTIVARIATE_EFFECTIVE_ABSOLUTE_EVENTUAL_ANGLES.md)
covers the ordinary endpoints even above mean one. The
[exponential section analysis of Kriecherbauer, Kuijlaars, McLaughlin and Miller, Theorem 4.1](https://arxiv.org/pdf/0709.1213)
concerns sections at one order. Here we transport the difference
of phases at neighboring orders, starting with the elementary
exact section remainder. Relative errors are essential when two
nearby roots have the same section index.

## The phase coordinate

Write \(h=1/m,\ u=v e^{-10h^2}\), \(z=u g(z)\) with the
zero-mesh law at the current time. Use \(x=-\log u\), with
\(0<\Im x<2\pi\), and \(s=1-z\). Put
\[
 A=-\int_1^z(1-w)(1/w-g'(w)/g(w))\,dw,\qquad A_x=s .
\]
This is the negative of the
[limiting phase](MULTIVARIATE_PRIVATE_ONE_MIXED_VELOCITY.md#a-phase-comparison-without-a-curvature-restriction).
Use the log lift determined by \(x\), with \(A=0\) at \(x=0\).
For \(x\) near \(2\pi i\) we may subtract \(2\pi i\) from
both \(x,A\). In the open disk the inverse exists by Rouché,
\(|z|<1\), and \(z\) has nonnegative series coefficients by
iteration. On the positive ray \(z\uparrow1\) as \(u\uparrow1\):
\(w/g(w)\) is strictly increasing up to one, since
\(wg'(w)/g(w)<1\) for \(0<w<1\). These facts give the phase
also by integrating its derivative,
\[
 A=x+\sum_{j\ge1} [u^j]z(u)\,(u^j-1)/j .
\]
In particular \(\Re A\) increases strictly with \(\Re x>0\)
and is strictly negative at \(\Re x=0,\ 0<\Im x<2\pi\), by
the first coefficient. At positive real \(x\) it is positive.

All these limiting arguments are uniform under subsequences of
laws and times. Indeed the products are bounded on \(|w|\le1.1\)
by their positive series, and \(g(0)\ge .2\). Extract a locally
uniform limit there. The inverse series converge coefficientwise
and the phase series uniformly on the closed unit disk by the
\(1/j\) tail bound. The limit has the same properties, since
\(g(w)-w>0\) at \(0\le w<1\), by convexity and the derivative
bound at one, with equality at an interior point forcing
\(g(w)=w\) identically. Thus the inverse coefficients still sum
to one, giving continuity of the inverse even for varying laws
at \(u=1\) by nonnegativity. In particular at equal imaginary
height and zero real phase there is only one possible limiting
\(x\). The root annulus in the linked solution proof bounds
\(\Re x\) from above.

Root paths exist on the full time interval by simplicity, the
annulus and the implicit function theorem. At fixed \(u\),
differentiation of the phase and integration by parts give
\(A_t=s V(u,t)\) since \(f(1)=0\) for \(f=\partial_t\log g\).
Hence on a path
\[
                    \dot A=-s E_m.                              \tag{2}
\]
At time zero \(A=x+u-1\). In a fixed small neighborhood of
\(x=0\) one has uniformly, with \(b=(1-\sum\sigma_i(tC_i)^2)/2\)
between \(1/4\) and one,
\[
 \begin{split}
 x&=\eta s+b s^2+O(s^3),\\
 A&=\eta s^2/2+2b s^3/3+O(s^4),\\
 \lambda&\asymp\eta+|s|,\quad
 |x|\asymp |s|\lambda,\quad |A|\asymp |s|^2\lambda .
 \end{split}                                                     \tag{3}
\]
Expand \(x=\log g(1-s)-\log(1-s)\) and integrate \(s\,dx\).
The terms after factoring out \(s\) and \(s^2\) cannot cancel
since \(\Re s>0\). Use conjugation for the other end.

## Transport of a single root

At time zero \(v\) is a zero of the section \(E_m(mv)\).
The [exact remainder and localization](MULTIVARIATE_PRIVATE_ONE_ROOT_FLOW.md#the-remainder-and-its-radial-derivative)
give
\[
 1=(v e^{1-v})^m v C_m T_m(v),\quad C_m=m^m e^{-m}/m!,
 \quad T_m(v)=\int_0^m(1-y/m)^m e^{vy}\,dy ,
\]
where \(C_m\asymp\sqrt h,\ 1-|v|\asymp|1-v|\gtrsim\sqrt h\)
and \(T_m(v)\asymp 1/|1-v|\) in modulus. When
\(|1-v|/\sqrt h\to\infty\), \((1-v)T_m(v)=1+o(1)\).
In particular at time zero \(\Re A=o(1)\), the change of
variable from \(v\) to \(u\) costing \(O(h^2)\).

Take arbitrary sequences of laws, orders and stopping times.
For starting points away from the positive endpoint in the limit,
the initial phase stays away from \(0,2\pi i\). Indeed on the
zero-real-part curve \(d\Im x/d\Im A=\Re(1/s)>0\) in the
interior, and the endpoints have phases \(0,2\pi i\).
Here the curve exists for every height by radial monotonicity
and \(\Re A\to+\infty\) at large \(\Re x\). By (2) and (1)
of the linked estimate, \(A\) changes by \(O(h)\) while away
from the endpoints, so those paths stay away throughout.
This follows by stopping at the first approach to a sufficiently
small fixed endpoint neighborhood, where the phase would be
too close to the corresponding endpoint value. Their limiting
heights are bounded away from both ends of the strip.

Consider now paths starting near zero, after conjugation if
needed. They stay near zero uniformly, since \(|\dot A|\lesssim
h/\lambda\lesssim h^{2/3}\) and (3) prevents exit. In fact
\[
                       A(t)=A(0)+O(h).                           \tag{4}
\]
For \(B=|A(0)|\gg h\), here and below meaning \(B/h\to\infty\),
stop while \(|A|\) lies between \(B/2\) and \(2B\). Then (3)
gives \(\lambda\asymp \eta+B^{1/3}\), and
\[
 |\dot A|\lesssim h\, W_B(t),\qquad
 W_B(t)=\frac{\sqrt B}{(\eta+B^{1/3})^{5/2}},\qquad
                 \int_0^1 W_B(t)dt\lesssim1.                    \tag{5}
\]
For \(\Gamma\ge1/2\) integrate in \(\eta\), and otherwise
use \(\eta\ge1/2\). Hence there can be no exit. If
\(|A(0)|=O(h)\) but the maximum divided by \(h\) were
unbounded, start at a maximum and integrate backwards to
half its magnitude to get the same contradiction.

In the range \(B\gg h\) at the endpoint, the section identity
gives \(A(0)=iB+o(B)\): by (3) at time zero the real part is
\(O(h(1+\log(B/h)))\), and \(\Im(x+u-1)>0\) on this side.
Consequently \(A=iB+o(B)\) uniformly along the path. Equations
(3) now give
\[
 |s|\asymp\Re s,\qquad
 \theta(v)=\Im x\asymp |x|\asymp\sqrt{B(\eta+B^{1/3})}.           \tag{6}
\]
Indeed \(z\) is in the lower half-plane by injectivity and
conjugation of the inverse, and \(s\) is in the first quadrant.
Every limiting angle of \(s\) lies in \([\pi/6,\pi/4]\) by
the arguments of the two main terms of \(A\) in (3).
The corresponding angle of \(x\) lies between that of \(s\)
and twice that angle.

## Bounded phases at the endpoint

Suppose \(A=O(h)\) near zero. Then \(|x|\lesssim
a_m=\sqrt{h(\eta+h^{1/3})}\) by (3). We prove the first
bound of (1) here and exclude pairs with
\(\delta=o(a_n/n)\) when both phases are bounded on this scale.

Use the same time and law at the two orders. Set \(H=1/n\).
If \(\eta/H^{1/3}\) stays bounded choose \(a=(b H^2)^{1/3}\)
and pass to a limit \(T=\lim\eta H/a^2\). Otherwise pass to
\(\eta/H^{1/3}\to\infty\), and use \(a=\sqrt{H\eta}\).
Either way \(a\asymp a_n\). On a common field \(Y\) put
\[
 J_m(Y)=a\sum_{k=0}^m e^{akY}
          \prod_{i=0}^{k-1}\frac{1-ih}{g_h(1-ih)}.
\]
Zeros correspond to \(v=e^{-aY}\). Uniformly on compact sets,
with field derivatives, the limits of \(J_n,J_N\) and of
\(n(J_N-J_n)\) are respectively
\[
 \begin{array}{c|c|c}
 &J& K\\ \hline
 \text{cubic}&\int_0^\infty e^{Yy-Ty^2/2-y^3/3}\,dy
      &T J''/2+2J'''/3\\
 \text{quadratic}&\int_0^\infty e^{Yy-y^2/2}\,dy& J''/2 .
 \end{array}                                                     \tag{7}
\]
To see the linked limit directly, write
\(R_h(q)=\log((1-q)/g_h(1-q))\).
For \(q\le1/2\),
\[
 R_h(q)=-\eta q-bq^2+O(q^3+hq),\quad
 \partial_q R_h(q)=-\eta-2bq+O(q^2+h),\quad
 \partial_h R_h(q)=O(q).
\]
Thus at \(y=ak\) bounded the log-product difference times \(n\)
is
\(\eta H k^2/2+2b H^2 k^3/3+o(1)\), by differentiation
and \(n(H-1/N)=1/N\). The error terms are uniform since
\(Hk=O(H^{1/3})\) and \(H^2 k^2+H^3 k^4=o(1)\).
The same differentiation bounds it by a fixed polynomial in
\(1+y\) up to \(k\le n/2\). For domination use
\(R_h(q)\le-(\eta-O(h))q-cq^2\) on the full real segment
below one, by the derivative estimate in the far-index proof
with \(p=1-\eta+O(h)\). This gives an integrable majorant
\(C e^{C y-c' y^2}\) in both cases after scaling, even with
the polynomial weight and any fixed field derivatives.
For \(k>n/2\) the whole tail stays negligible after multiplying
by \(n\). Riemann sums prove (7).

The cubic has simple zeros at distinct imaginary heights by
[the Riccati sign](MULTIVARIATE_HALF_LINE_CUBIC_RICCATI_POSITIVITY.md).
For the quadratic \(J'=YJ+1\) by integration by parts, and all
zeros have \(\Re Y>0\) by pairing half periods of the sine
against a decreasing density when \(\Re Y\le0\).
Two zeros on a positive height line would imply
\(\int_{Y_1}^{Y_2}e^{-w^2/2}dw=0\) from the derivative of
\(e^{-Y^2/2}J\). After removing the initial phase the sine
integral over the finite horizontal segment has strict sign,
by the same pairing with decreasing amplitude. Neither model
has real zeros. Hence every bounded root field has height
bounded away from zero along the sequence.

If two angles differ by \(o(a/n)\), their limiting fields agree
after extraction by the distinct-height property. Subtract the
two zero equations at \(Y_n,Y_N\), using (7) and the nonzero
derivative between coalescing points. At their limit \(Y\),
\[
 n(Y_N-Y_n)\ \longrightarrow\ -K(Y)/J'(Y)
 =\begin{cases}
 -(2Y-TY_T)/3 &\text{cubic},\\
 -Y/2 &\text{quadratic}.
 \end{cases}
\]
Indeed \(J'''=J+YJ'-T J''\) in the cubic case and
\(Y_T=J''/(2J')\). These limits have nonzero imaginary part,
using [the cubic angular speed theorem](MULTIVARIATE_HALF_LINE_CUBIC_ANGULAR_SPEED.md).
This contradicts the small angle difference.

## Comparing the phases outside bounded fields

Suppose the second bound of (1) fails along a sequence, with the
ratio tending to zero. The first bound already follows from the
three single-root regimes. In the interior both roots must stay
in the interior, and at the final time \(\Delta A=o(1)\) by
uniqueness on the limiting zero-real-part curve at fixed height.
Thus \(\Delta A=o(1)\) throughout by (4) and its interior version.
Use \(B=1\) for this case.

Near the positive endpoint the two roots must lie on the same
side, so use the convention near \(x=0\). By (6) and (7)
they either both have bounded phases in units of \(H\), already
handled, or both have \(B_m=|A_m(0)|\gg H\) and \(B_n\asymp B_N\).
Write \(B=B_n\) in this latter case. We claim \(B_N/B\to1\).

Indeed at the final time put \(L_0=\eta+B^{1/3}\),
\(S=\sqrt{B/L_0},\ X=\sqrt{B L_0}\). After extraction, the
limiting coordinates \(w=s/S,\ \xi=x/X,\ P=A/B\) obey
\[
 \xi=\alpha w+\beta w^2,\qquad
 P=\alpha w^2/2+2\beta w^3/3,
 \quad \alpha=\lim\eta/L_0,\quad\beta=\lim b S/L_0.
\]
Here \(\alpha,\beta\ge0\) are not both zero, \(\Re w>0\)
by (6), and both limiting \(\xi\)'s have the same positive
imaginary part. Along the horizontal segment joining them the
solution with positive real part is unique. For \(\beta>0\)
use the principal square root of \(\alpha^2+4\beta\xi\),
whose real part exceeds \(\alpha\) since \(\Re\xi\ge0\)
and \(\Im\xi>0\). Thus \(\Re P\) increases strictly with
\(\Re\xi\), by \(dP/d\xi=w\). Both real phases are zero, so
the limiting \(\xi,w,P\) agree. This proves the claim and
\(\Delta A=o(B)\) throughout.

In both cases the coordinates remain close in the corresponding
units uniformly in time. In the interior this follows from
injectivity on the limiting curve since \(\Im A\) increases
there. Near the endpoint, apply the same scaling at any
sequence of times. Now the limiting \(P\)'s agree. The map
\(\xi\mapsto P\) is injective between the two limiting
points, by integrating its derivative with strictly positive
real part along the joining segment in the upper right quadrant.
It follows in both regimes that, uniformly along the paths,
\[
 \Delta A=(s_n+o(|s_n|))\Delta x,\quad
 |\Delta s|\lesssim|\Delta x|/l,\qquad l=\min\lambda_m.           \tag{8}
\]
For the first identity integrate \(s\,dx\) on the segment.
Near the endpoint the intermediate \(s/S\) tends to the same
nonzero limit by the first scaled equation and (3), and in
the interior use continuity. The second follows by subtracting
the two inverse equations as in (3) of the linked proof.

Using (2) and the paired error estimate now gives
\[
 |\Delta\dot A|\lesssim H W_B(t)
             \left(H+\frac{|\Delta A|}{B}\right),                \tag{9}
\]
with \(W_1\) replaceable by one. Indeed
\(|s_n|/l^2\lesssim W_B\), and both
\(|\Delta u|/l^2\) and \(|\Delta s|/|s_n|\) are
\(O(|\Delta A|/B)\) by \(B\asymp |s_n|^2 l\) near zero.
Since \(H/B\to0\), integrating and taking the supremum gives
\[
 \Delta A(t)=\Delta A(0)+O(H^2)+o(|\Delta A(0)|).                \tag{10}
\]

### The section index

Take differences in the order \(N\) minus \(n\). At time zero
the exact section remainder implies for an integer \(j\)
\[
 N\Delta A(0)=2\pi i j-A_n(0)
                  +O\big(H+|\Delta A(0)|/B\big).                \tag{11}
\]
Here the correction \(u/v\) contributes \(O(H)\) even after
multiplication by the order. The constants \(C_m\) have log
ratio \(O(H)\). To check the \(T\)-term, write
\(d=|1-v_n|\asymp\sqrt B\). Along the joining segment
\(1-|v|\gtrsim d,\ |1-v|\asymp d\), since (8) gives
\(|\Delta v|=o(d)\). There \(T_m\sim1/(1-v)\) by the
section remainder estimate, and \(|T_m'|\lesssim1/d^2\)
by integration. Changing the argument therefore costs
\(O(|\Delta v|/d)\) in a local logarithm. Changing the order
at fixed argument costs \(O(H^2/d^2)\) in the logarithm.
Indeed the derivative in real order \(m\) of \((1-y/m)^m\)
on \(y\le m/2\) is \(O(H^2 y^2 e^{-y})\) and the remaining
tails at the two integer orders are exponentially small since
\(nd\gg\sqrt n\) in the endpoint regime. These bounds give
(11), with any branch change absorbed in \(j\).

In the interior the limiting starting phase is imaginary
strictly between \(0\) and \(2\pi i\) in height. At the endpoint
it is \(iB+o(B)\) in the sense above. Thus for every integer
\(j\) the main term on the right of (11) has modulus
\(\gtrsim B\) and is imaginary up to a relative \(o(1)\).
Absorb the error since \(H=o(B)\). In particular
\(|\Delta A(0)|\gtrsim HB\), and (10) shows that the final
phase difference is also asymptotically imaginary with this
lower bound. By (8) and \(\Re s_n\gtrsim |s_n|\),
\[
 |\Im\Delta x|\gtrsim HB/|s_n|.
\]
This is \(\gtrsim H\) in the interior and
\(\gtrsim H\sqrt{B(\eta+B^{1/3})}\) near zero, contradicting
the assumed failure in either case. This proves (1).

The [residual SFC(2) problem](MULTIVARIATE_ALL_DEGREE_REDUCTION.md#the-residual-implication)
still needs all-order control. The proof uses absorption as
\(H/l^3\to0\) and compact zero comparisons in the complementary
range. It supplies neither a finite transition index nor a
comparison for all supercritical laws.
