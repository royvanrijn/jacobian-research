# Quadratic finite-arm loss from three inner ports

Let \(I\) be a compact subinterval of \((0,1)\). Let \(A\) be a
planar three-cell partition with locally finite interface length
and a Gauss–Green trace on \(\partial B_a\). Suppose there is one
embedded arc of each pair type, beginning at \(p_i\in\partial B_a\)
and lying outside \(B_a\) thereafter, of length at least \(L\ge2\).
Suppose the trace on the inner circle has exactly three jumps,
these points, and the jumps run through all three labels in
cyclic order. The topology within \(B_a\) is arbitrary.

There are constants \(C_I,c_I>0\) and \(a_I>0\) such that, for
\(r\in I\) and \(a\le a_I\), the unoriented surface functional
in (OA2) satisfies
\[
  \mathcal J_r(A)\ \ge\ S'_r(T)-C_I\big(a^2+e^{-c_I L^2}\big).
  \tag{FP1}
\]
For an actual nonsimplex maximizer, the positive translation
residual in (OA6) can pay this quadratic displacement term.
The conclusion uses the inner cyclic trace and long outer
arcs; it leaves the existence of these score features on
arbitrary contacts open.
[Surface interaction and translation margin](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md#an-unoriented-surface-bound-from-stability)
· [Finite tagged-arm entry](THREE_CELL_FINITE_TAGGED_ARM_ENTRY.md)

## Centered geometry and pose fit

Use arclength \(s\in[0,L]\) on each selected arc and write
\(x_i(s)=p_i+u_i(s)\), with \(u_i(0)=0\). Let \(J_d(s,t)\) and
\(J_o(s,t)\) be the same and cross reference kernels on a
centered regular tripod, including the arclength normalization
from (OA3). Set
\[
 w_L(s)=\int_0^L(2J_d(s,t)+J_o(s,t))\,dt,\qquad
 D(s)=\sum_i(s^2-|u_i(s)|^2),\qquad S(s)=\sum_i u_i(s),
\]
\[
 \mathcal G=\int_0^L w_L(s)D(s)\,ds+\int_1^2|S(s)|^2\,ds .
\]
For the unshifted \(u_i\), the same-arm and cross-arm exponent
bounds of (OA9)–(OA10), before applying the exponential, show
that the sum of exponent gains against the reference weights
\(2J_d\) and \(J_o/2\) is at least \(c_I\mathcal G\).
The radial term has coefficient \(1/(1+r)\); for the term in
\(S\) restrict the two positive squares to
\(1\le s\le t\le2\). The weight \(w_L\) is uniformly positive
on \([1,2]\) and its Gaussian moments are bounded independently
of \(L\).

There is one regular triple of unit vectors \(\omega_i\),
assigned to the three tags, such that
\[
 \sum_i\int_0^L w_L(s)|u_i(s)-s\omega_i|\,ds
                 \le C_I\sqrt{\mathcal G}.                     \tag{FP2}
\]
Indeed choose \(s_0\in[1,2]\) with
\(D(s_0)+|S(s_0)|^2\le C_I\mathcal G\), and set
\(v_i=u_i(s_0)/s_0\). The arclength estimate used in (OA4)
gives, individually,
\[
 |u_i(s)-sv_i|^2
 \le
 \begin{cases}
  (s/s_0-1)(s^2-|u_i(s)|^2),&s\ge s_0,\\
  s_0^2-|u_i(s_0)|^2,&s\le s_0 .
 \end{cases}
\]
Weighted Cauchy–Schwarz bounds the corresponding first moments
by \(C_I\sqrt{\mathcal G}\). If \(\mathcal G\) is small,
normalize the \(v_i\) to unit vectors. Their sum has size
\(O_I(\sqrt{\mathcal G})\), so their pairwise dot products
differ from \(-1/2\) by that order. Fix the first unit vector
and choose its two rotations through \(120^\circ\) in the order
that matches the other vectors. The derivative of the cosine
is bounded away from zero near these angles. Thus
\(\sum_i|v_i-\omega_i|\le C_I\sqrt{\mathcal G}\).
For larger \(\mathcal G\) this estimate follows by enlarging
the constant, since \(|v_i|\le1\). This proves (FP2).

## First-order start loss

The first-order shift in the kernel exponent for a pair of selected
arcs is
\[
 -\frac{p_i\cdot u_i(s)+p_j\cdot u_j(t)
                 -r[p_i\cdot u_j(t)+p_j\cdot u_i(s)]}{1-r^2}.
\]
Replacing \(u_i(s)\) with \(s\omega_i\) in this linear term costs
at most \(C_I a\sqrt{\mathcal G}\) after summing and integrating,
by (FP2). The quadratic shift terms cost \(C_Ia^2\).
At the reference rays, the linear term for each \(p_i\) can be
integrated exactly. Its same-arm contribution is
\[
 4p_i\cdot\omega_i\iint_{[0,L]^2}\partial_s J_d(s,t)\,ds\,dt.
\]
For the cross arms the two other directions sum to \(-\omega_i\).
The ordered cross terms with their two factors of \(1/2\) thus
give
\[
 2p_i\cdot\omega_i\iint_{[0,L]^2}\partial_s J_o(s,t)\,ds\,dt .
\]
Consequently the linear start loss summed over all tags is
\(-2w_L(0)\sum_i p_i\cdot\omega_i\), up to a uniform Gaussian
tail. In this calculation \(J_d(0,t)=J_o(0,t)\); the terms at
\(s=L\) are exponentially small.

Apply \(e^z\ge1+z\) to the *total* exponent shift from the
centered reference. Combining the unshifted gain with the
linear replacement error and completing the square gives the
selected exterior–exterior contribution
\[
 \mathcal J_r^{\rm sel,sel}(A)\ge S'_r(T)
       -2w_L(0)\sum_i p_i\cdot\omega_i
       -C_I\big(a^2+e^{-c_I L^2}\big).
 \tag{FP3}
\]
The remaining linear loss is exactly the radial port
calibration, even if the arcs do not have a common starting point.

## Core flux pays the port loss

Let \(P\) be the total core interface length in \(B_a\), summed
over tags. For a core point \(x\) and a selected exterior point
\(p_i+u_i(s)\) the arclength kernel is at least
\[
 J_d(0,s)\exp[-C_I(a s+a^2)] .
\]
This follows from \(|x|,|p_i|\le a\) and \(|u_i(s)|\le s\)
in (OA3). For any fixed core tag the sum of its weights against
the three exterior tags is \(2+1/2+1/2=3\). Both orders occur
in the surface energy. Hence the core–exterior contribution
is at least \((2w_L(0)-C_Ia)P\), since the first moment of
\(J_d(0,s)\) is uniformly bounded.

Let \(J\) now denote the positive quarter-turn in the physical
plane. For a jump from label \(i_-\) to \(i_+\) in the
counterclockwise trace, choose label sites \(b_i\) satisfying
\(b_{i_+}-b_{i_-}=J\omega_i\) at the corresponding selected
port. These differences exist because the jumps form a
directed label cycle and the reference vectors sum to zero.
Every label-site difference has norm at most one. Gauss–Green for
the piecewise constant field \(b_{\ell(x)}\) gives
\[
 P\ge\mathcal F_\partial,\qquad
 \mathcal F_\partial=\int_{\partial B_a}b_{\ell(x)}\cdot n\,ds .
\]
On a positively oriented circle \(n\,ds=-J\,dx\). Integration
by parts along the piecewise constant trace gives
\(\mathcal F_\partial=\sum_i p_i\cdot\omega_i\) when the trace
has just the three selected jumps. For small enough \(a\) the
coefficient \(2w_L(0)-C_Ia\) is positive. Thus the sum of the
core–exterior lower bound and the linear loss in (FP3) is at
least \(-C_Ia\max(0,\mathcal F_\partial)\ge-C_Ia^2\).
Core–core and all ignored interface interactions are
nonnegative, which proves (FP1).

If the selected ports still have a cyclic orientation but the
actual trace has additional jumps, the same proof charges only
the positive difference
\[
 \left(\sum_i p_i\cdot\omega_i-\mathcal F_\partial\right)_+ .
\]
In particular, suppose the actual trace differs from the cyclic
three-port trace on an arclength set of length \(q_\partial\).
Since all label-site differences have norm at most one, the positive
difference is at most \(q_\partial\). The lower bound (FP1)
then loses at most \(C_I q_\partial\). Thus the unpaid first-order
quantity is a signed trace flux discrepancy, not the total
number or length of core interfaces.

## Nonzero winding and arbitrary inner trace

The exact three-port hypothesis can be dropped using signed
crossings on the annulus. Let \(B_R\setminus\overline B_a\) have no genuine
triple junction, let both cuts be transverse, and suppose the outer
score winding is nonzero. Assume \(R-a\ge L\ge2\).
Use the finite regular tagged components of the annulus, continued
through dormant ties as in the annular parity argument. Orient every
component of one tag with a consistent pair normal \(J\dot\gamma\).
At a transverse circle crossing the sign of the label transition
is the sign of \(\dot\gamma\) dotted with the outward radial vector.
Outer-to-outer components have opposite signs at their two outer
ports. On an inner-to-outer component the signs at its two ports
agree. The signed count on each tag at the outer circle is the
winding, so select one inner-to-outer component per tag with its
sign equal to the sign of the winding. The three selected inner
ports therefore have cyclic transition orientation.

Construct the calibration \(b_i\) using only these three selected
ports, as in the core flux argument. At each unselected inner port,
its flux contribution to \(\mathcal F_\partial\) is a signed
projection of that port onto the reference calibration direction
of its tag. On an inner-to-inner component the two signs are
opposite, so the absolute value of their combined flux is at
most the Euclidean separation \(d_0\le2a\) of the two ports.
The first \(d_0\) units of arclength of that component lie in
\(B_{3a}\) and have length sufficient to pay this flux debit.
For an unselected inner-to-outer component the flux debit at
its single inner port is at most \(a\). Its first \(a\) units
of arclength are available and lie in \(B_{2a}\).
The paid prefixes are disjoint up to endpoints and lie on
components other than the three selected arcs. Components with
no inner endpoint contribute no trace flux.

Add these prefixes to the core interface and denote the total
length by \(P_*\). The flux argument on the disk and the prefix
length lower bounds give \(P_*\ge\sum_i p_i\cdot\omega_i\).
Every point of this enlarged contribution lies in \(B_{3a}\).
Its interaction with the three selected long arcs thus has
the same lower bound \((2w_L(0)-C_Ia)P_*\), with a changed
constant. This proves (FP1) on the annular parity class without
any restriction on the inner trace. If the original guard
circles are not transverse, use nearby transverse cuts and
the strict inequalities in the exclusion criterion.

## Constants on \([.90,.91]\)

On this band the preceding argument gives, for \(a\le.04\) and
\(L\ge2\),
\[
 \mathcal J_r(A)\ \ge\ S'_r(T)-410\,a^2-5e^{-L^2/4}.
 \tag{FP4}
\]
This numerical bound includes all prefix interactions. Here are
the estimates used to make the quadratic constant effective.

Write \(d=1-r^2\), \(n_r=(4\pi^2d)^{-1}\), and
\(J_0(t)=n_r e^{-t^2/(2d)}\). Then \(n_r\in(.133,.148)\),
\(\int_0^\infty J_0<.077\), and \(\int_0^\infty tJ_0<.0254\).
Completing the square in the second coordinate of \(J_d,J_o\)
gives \(w_L\le5\int_0^\infty J_0<.385\). For the kernel
\(J_c=n_r e^{-(s^2+t^2-2cst)/(2d)}\), integration of
\(\partial_sJ_c\) and symmetry give
\[
  \iint_{\mathbb R_+^2} sJ_c\,ds\,dt
          = \frac{d}{1-c}\int_0^\infty J_0(t)\,dt .
\]
Use \(c=r,-r/2\) and their weights \(2,1\) for \(w_L\)
to get \(\int_0^L s w_L(s)\,ds<.305\).
One may use calibration vectors in the closed unit disk, rather
than requiring them to form a regular unit tripod. The reference
scalar kernels remain those of the regular tripod. The linear
calculation in (FP3) only uses the vanishing sum of the three
calibration vectors. For a common \(s_0\in[b,B]\), take
\[
 v_i=u_i(s_0)/s_0,\qquad
 \bar v=\tfrac13\sum_i v_i,\qquad
 \omega_i=(v_i-\bar v)/(1+|\bar v|).
\]
They sum to zero, have norm at most one, and
\(\sum_i|v_i-\omega_i|\le2|S(s_0)|/s_0\).
These facts also suffice for the core flux comparison.

Let \(G_*\) denote the lower bound on the unshifted exponent gain
used before the linear replacement. The radial part and (OA10)
give
\[
 G_*\ge .52\int_0^L w_L D
          +\int_{.15}^{1}\kappa(s)|S(s)|^2\,\frac{ds}{s},
 \qquad
 \kappa(s)=\frac{r}{8d}\int_0^L J_o(s,t)t\,dt .
\]
This follows by symmetry of the two vector square terms in
(OA10) after giving each ordered cross interaction weight \(1/2\).

For the linear replacement, retain the cancellation between
the two endpoints of a same-tag pair. Put
\(A(s)=\int_0^L J_d(s,t)\,dt\), \(B_o(s)=\int_0^L J_o(s,t)\,dt\).
The coefficient of \(u_i(s)-s\omega_i\) in the linear
replacement is, up to sign,
\[
 \frac2d\left[2A(s)(1-r)p_i+
            \frac{B_o(s)}2\sum_{j\ne i}(p_i-rp_j)\right].
\]
Its norm is at most \(2a W(s)\), where
\(W=2A/(1+r)+B_o/(1-r)\).
Since \(A\ge B_o\), we have \(W\le c_0 w_L\) for
\(c_0=1/(1+.90)+2(.91)/(3(1-.91^2))<4.06\).
Use the exact first moment of \(J_c\) above to obtain
\[
  \int_0^L s W(s)\,ds\le W_1^*=
        \big[2+(1+.91)/(1+.90/2)\big]\, .077.
\]
Also \(A\le 2\int_0^\infty J_0\) by completing the square and
\(B_o\le\int_0^\infty J_0\) pointwise. Thus
\(\sup W\le W_+^*=[4/(1+.90)+1/(1-.91)]\, .077\).

Average the seed over \(s_0\in[b,B]\), where \(b=.15\),
\(B=1\), with density \(\mu\) described below. For \(s\ge s_0\),
use the arclength bound \(\sqrt{(s/b) D_i(s)}\) and
\(\int_0^L s W^2/w_L\le c_0 W_1^*\). For \(s\le s_0\),
the sharper arclength bound is \(\sqrt{D_i(s_0)}/2\);
the variance factor \((s/s_0)(1-s/s_0)\) is at most \(1/4\).
The correction to the zero-sum calibration has weighted
norm at most \(2W_1^*|S(s_0)|/s_0\). Cauchy–Schwarz in the
seed variable therefore supplies one calibration with
\[
 \sum_i\int_0^L W(s)|u_i(s)-s\omega_i|\,ds
 \le \sqrt{\frac{D_*^2}{.52}+S_*^2}\sqrt{G_*},
\]
\[
 D_*=\sqrt{3c_0 W_1^*/b}
          +\frac{\sqrt3 W_+^*}{2}
               \left(\int_b^B\frac{s^2\mu(s)^2}{w_L(s)}ds\right)^{1/2},
 \qquad
 S_*=2W_1^*
               \left(\int_b^B\frac{\mu(s)^2}{s\kappa(s)}ds\right)^{1/2}.
\]
Divide \([b,B]\) into twenty equal intervals \([l_j,u_j]\).
On each interval use the following lower bounds, with
\(d_-=1-.91^2,\ d_+=1-.90^2,\ n_-=.133\) and \(L\ge2\):
\[
 \begin{split}
  w_j&= 2 n_- e^{-u_j^2/(2d_-)}
        \int_0^2 e^{-t^2/(2d_-)}\,dt,\\
  \kappa_j&=\frac{.90\, n_-}{8d_+} e^{-u_j^2/(2d_-)}
        \int_0^2 t e^{-(t^2+.91u_jt)/(2d_-)}\,dt .
 \end{split}
\]
For \(w_j\) retain only \(2J_d\) and discard its positive cross
exponent. For \(\kappa_j\) use the worst negative cross exponent.
The checker further lowers each integral by integrating on
\([0,\infty)\) and subtracting the unshifted Gaussian tail
upper bound. Use these directed formulas for \(w_j,\kappa_j\)
when defining \(\mu_j\) proportional to \(l_j\kappa_j\),
normalized by \(\sum_j (u_j-l_j)\mu_j=1\).
The two seed integrals are at most
\(\sum_j \mu_j^2 u_j^2(u_j-l_j)/w_j\) and
\(\sum_j\mu_j^2\log(u_j/l_j)/\kappa_j\).
This gives \(D_*^2/.52+S_*^2<350\) with directed arithmetic,
so the debit in completing the square is at most \(350a^2\).
The quadratic translations cost at most
\(47a^2\), by the common bound \(J_d,J_o\le n_r e^{-(s^2+t^2)/4}\).
For a core or prefix point \(|x|\le3a\) the exponent deficit
against \(J_0(s)\) is at most \(45a^2+22as\).
Consequently the growing length is multiplied by at least
\[
 6\int_0^L J_0-6(45(.077)a^2+22(.0254)a).
\]
The first term exceeds \(.19\) for \(L\ge2\), the debit is less
than \(.168\) for \(a\le.04\), and the calibrated projection of
the three selected ports is at most \(3a\). Thus the prefix and
core debit after cancellation is at most \(13a^2\). The omitted
reference tail and the three start derivative endpoints at
\(s=L\) cost together less than \(5e^{-L^2/4}\), using
\(\int_L^\infty e^{-s^2/4}ds\le e^{-L^2/4}\) for \(L\ge2\).
Adding these bounds proves (FP4).

Together with (OA6), the right-contact slope deficit
\(\tau=S'_r(T)-S'_r(A)\ge0\) gives the necessary condition
\[
  410a^2+5e^{-L^2/4}
       \ \ge\ M_r,\qquad
  M_r=\tau+\frac{1-r}{r}\mathcal E_r(A).
\]
In particular, any explicit lower reserve \(0<\eta\le M_r\)
suffices to exclude a contact if the score test supplies
\(a<\min\{.04,\sqrt{\eta/820}\}\) and
\(R-a\ge L>\max\{2,2\sqrt{(\log(10/\eta))_+}\}\).
The score conditions needed to enter this class of annuli and
the reserve on unrestricted contacts remain separate requirements.

    .venv/bin/python -B research/plurality-stability/check_three_cell_finite_port_flux_cancellation.py

[Directed constants](check_three_cell_finite_port_flux_cancellation.py)

## A reserve from normal changes on finite tagged patches

The translation reserve in (OA6) can be bounded using only
measured normals on finite arcs. Let \(d\mu_e=a_e\,d\nu_e\) on
tag \(e\), where \(a_e\) is the score gradient magnitude, and
let \(M_e=\int d\mu_e\). Orient the actual normals \(N_e\)
and the three unit reference normals \(n_e\) in the cyclic
label order of (OA2). The projection in (OA6) is the exact
least-squares fit
\[
  \mathcal E_r(A)=\min_{B\in\mathbb R^{2\times2}}
                  \sum_e\int|n_e-BN_e|^2\,d\mu_e .
\]
On each tag of positive mass let \(\bar N_e\) denote its
\(\mu_e\)-mean normal and put
\[
 V_N=\sum_e\int |N_e-\bar N_e|^2\,d\mu_e .
\]
For actual balanced maximizers on the band,
\[
       \mathcal E_r(A)\ \ge\
       \min\left\{\frac{27}{64000},\,\frac9{64}V_N\right\}.
                                                        \tag{FP5}
\]
To see this, each label has Gaussian perimeter at least
\(p_*=\phi(\Phi^{-1}(1/3))>.35\).
Indeed \(\phi(.5)>.35\) implies \(\Phi(-.5)<1/3\).
At least two of the three edge perimeters are at least
\(p_*/2\), since two smaller perimeters could not meet the
third label's bound at their common vertex. For these two
edges the reciprocal-gradient bound \(\sum_e\int a_e^{-1}
d\nu_e<1/r\) and Cauchy–Schwarz give \(M_e\ge r(p_*/2)^2>.027\).
[Reciprocal-gradient bound (IB1)](THREE_CELL_DILATION_CONICAL_ENTRY.md)

Let \(B\) realize the least-squares fit. If
\(\mathcal E_r(A)\le .027/64\), then Jensen gives
\(\left|n_e-B\bar N_e\right|\le 1/8\) on those two edges.
The matrix formed by the two reference normal columns has
smallest singular value \(1/\sqrt2\). The error matrix has
operator norm at most \(\sqrt2/8\). The matrix formed by the
two mean-normal columns has operator norm at most \(\sqrt2\).
Testing transposes against unit vectors gives
\(\sigma_{\min}(B)\ge(1/\sqrt2-\sqrt2/8)/\sqrt2=3/8\).
Subtracting the conditional mean in every least-squares term
then bounds \(\mathcal E_r(A)\) below by \(9V_N/64\).
The complementary case gives the other term in (FP5).

In particular, two disjoint patches \(U,V\) on one tag with
positive masses \(\mu_U,\mu_V\) and corresponding mean normals
\(\bar N_U,\bar N_V\) give the lower estimate
\[
          V_N\ge\frac{\mu_U\mu_V}{\mu_U+\mu_V}
                          |\bar N_U-\bar N_V|^2 .
\]
This is the between-patch variance within \(U\cup V\).
The minimizing constant on the full tag cannot have smaller
total squared error than the minimizing constant on the union.
Thus finite patches can supply a directed positive lower bound
for the reserve entering (FP4) if their score-gradient masses
and mean normal difference are enclosed. When the measured
normal differences vanish this bound leaves the reserve open.
