# A uniform three-arm inequality and the full junction interval

Take \(e=\sqrt{2(1-r)}\), \(h=\sqrt{1-r^2}\). The regular
three-cell simplex \(T\) uniquely maximizes balanced Gaussian
noise stability in every dimension at least two for
\[
                        1-10^{-170}/2\le r<1.                 \tag{UA3}
\]
Equality allows orthogonal changes of coordinates, label permutations
and changes on null sets. This uses the entire \(e\le10^{-85}\)
range of [one regular junction, RJ1](THREE_CELL_ONE_REGULAR_JUNCTION.md).

The geometric part of the proof works on the whole band \(.9\le r<1\).
There are two changes to the [whole-arm argument WR2–WR9](THREE_CELL_WORST_RATIO_EXCLUSION.md).
We center the exact ray marginal against the linear function of
arclength. The remaining variation of the marginal then costs only
a mixed term between the vertex displacement and bending. We pay
for that term by integrating a one-sided quadratic remainder over
the entire same-arm kernel. These two steps avoid any limit in
correlation. A separate translation test supplies small prices
for the continuation of the three arms.

## A geometric bound with no small noise condition

Consider a balanced labeled planar partition whose interface is a
locally finite system of regular piecewise smooth curves. It has
three simple proper arms issuing from one point \(p\), one of
each pair tag, disjoint apart from \(p\). Their three faces define
a partition \(B\) with the actual traces along the open arms.
Allow any additional disjoint simple binary loops or proper
two-ended binary curves. Use the interface up to arclength-null
sets, with consistent sides on each curve. In particular arms
may backtrack. Write \(P=|p|\) and let \(A\) denote the full
partition. Use the [OA2 functional](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md)
\(\mathcal J_r(A)\), integrating the planar joint Gaussian density
\(K_r(x,y)\) against ordered pairs of arclengths with coefficient
2 on equal tags and \(1/2\) otherwise. Assume it finite.

Use arclength \(s\) from \(p\) and positions \(p+u_i(s)\).
Write \(\phi,\Phi\) for the scalar normal density and distribution
function and \(\phi_2\) for the planar density. Put
\[
 D_i=s^2-|u_i(s)|^2,\quad G_i=\int_0^\infty\phi D_i,\quad
 G=\sum_iG_i,\qquad S(s)=\sum_i u_i(s).
\]
For \(s,t\ge0\), let \(J_{ij}\) be the joint density at the
corresponding positions of centered reference rays, \(J_d\)
on the diagonal and \(J_o\) otherwise. Write \(c_{ij}\) for the
above coefficients, \(\zeta_{ij}=\log(K_r(p+u_i(s),p+u_j(t))/J_{ij})\),
and set
\[
 H=h\sum_{ij} c_{ij}\iint J_{ij}
                  (\exp(\zeta_{ij})-1-\zeta_{ij})\,ds\,dt.
\]
Let \(E\) be \(h\) times the terms of \(\mathcal J_r(A)\) involving
at least one point off the three arms. Define
\[
 U=P^2+G+H+E,\qquad
 \Delta=h(\mathcal J_r(A)-\mathcal J_r(T)).
\]
**For every \(.9\le r<1\)** we have
\[
 \boxed{\quad P\le2\cdot10^{-13}\quad\Longrightarrow\quad
                      \Delta\ge .004 U .\quad}                \tag{UA1}
\]
No initial alignment, area proximity, bound on \(U\), or stationary
score assumption is required. If \(U=0\), equality in the
arclength bound gives straight centered rays. There are no other
edges and balance gives the regular tripod. For a maximizer,
OA2 gives \(h(S'_r(A)-S'_r(T))\ge\Delta\), with derivatives
taken at fixed partitions.

### Exact marginal and its two moments

Let \(w(s)=\int_0^\infty(2J_d+J_o)(s,t)\,dt\). Keeping the
remainder in the exponent comparison (OA10–OA11) gives
\[
 \Delta\ge H+E+\frac{1}{1+r}\int_0^\infty hw(s)
                 \left[\sum_iD_i(s)-3P^2-2p\cdot S(s)\right]ds. \tag{1}
\]
This follows by summing the unshifted exponent gains separately
for the diagonal and cross terms and dropping the positive
squares in OA10. Each translation adds exactly
\(-[P^2+p\cdot(u_i(s)+u_j(t))]/(1+r)\) to the log density.
Completing the square in the second ray variable gives
\[
 hw(s)=\phi(s)f(s)/\pi,\qquad f(s)=1-q(rs/h),\qquad
 q(x)=\Phi(-x)-\tfrac12\exp(-3x^2/8)\Phi(-x/2).
\]
The representation
\[
 q(x)=\phi(x)\int_0^\infty \exp(-xt)
              (\exp(-t^2/2)-\exp(-2t^2))\,dt
\]
gives \(0\le q(x)\le\exp(-x^2/2)/4\) for \(x\ge0\). Also
\[
 \int_0^\infty q=\phi(0)-\frac{\sqrt{2\pi}}{6\sqrt3}<.158,
 \qquad \int_0^\infty xq(x)\,dx=1/12.
\]
For the first identity substitute \(y=\sqrt3 x/2\) in the second
term. The integral of \(\phi(y)\Phi(-y/\sqrt3)\) on the positive
half-line is the Gaussian angle fraction \(1/6\). For the second,
the first term contributes \(1/4\). Integrating the second by
parts against the exponential gives \((2/3)(1/2-1/4)=1/6\).

Use the two different means
\[
 m=2\int_0^\infty\phi f,\qquad
 z=\phi(0)^{-1}\int_0^\infty s\phi f.
\]
Since \(h/r<.485\), we have \(1-m\le2\phi(0)(.485)(.158)<.062\)
and \(1-z\le .485^2/12<.02\). In particular (1) gives
\[
 \Delta\ge .119G+H+E-.252P^2-.34P\int_0^\infty\phi|S|.               \tag{2}
\]
The goal is an estimate on \(\int\phi S\) accurate enough to
keep the negative displacement term in (1).

## Recovering the frame and the displacement from balance

Suppose \(P\le2\cdot10^{-13}\) and \(\Delta<.004U\), so \(U>0\).
Using \(|S(s)|\le3s\) in (2) gives
\(.115U\le .371P^2+1.02\phi(0)P\), hence \(U\le4P\le10^{-12}\).
We will first show
\[
 \int_0^\infty\phi |S|\le 50\sqrt U
                 \qquad(0<U\le10^{-12}).                    \tag{3}
\]
Reinsertion into (2) yields \(\sqrt U\le152P\), hence
\(U\le10^{-20}\). The second use of the same estimates gives
\[
 \left|\int_0^\infty\phi S+\tfrac34p\right|\le .005\sqrt U
                 \qquad(0<U\le10^{-20}).                    \tag{4}
\]
Here and below the implications for a specified \(U\) use the
network hypotheses and balance. The small displacement used in
the estimates below already follows from \(P\le\sqrt U\).

For the two applications use \(R^2=\alpha\log(1/U)\),
\(t_0=U^\beta,\ t_1=bR,\ q_0=1-\alpha/2\), with
\[
\begin{array}{c|ccc|c}
 U\text{ at most}&\alpha&\beta&b&R\text{ greater than}\\\hline
 10^{-12}&1.35&1/3&.90&6.1\\
 10^{-20}&1.6&.4&.94&8.5
\end{array}
\]
All endpoint estimates below use that \(R U^\gamma\) increases
with \(U\) when \(\gamma>1/(2\log(1/U))\). The [scalar checks](check_three_cell_uniform_arm_comparison.py)
include both rows.

### Extra components and returns

In the translated frame the discrepancy from the three-face
partition satisfies
\[
 d(A-p,B-p)\le120R\exp(.075R^2)E+\exp(-R^2/2)
          \le c_B\sqrt U,\quad c_B=.021,\ .00003              \tag{5}
\]
in the respective rows. Here \(d\) is Gaussian label distance.
For detail, use the loop filling and angular counting of WR4 with
threshold \(h/2\). For \(|x-p|\le R+.11,\ |y-x|\le h/2\),
\[
 K_r(x,y)\ge\phi_2(x)\exp(-.054R^2)/(7h^2)
\]
because \(|y-rx|/h\le .5+.23(R+.11+P)\). Long edges, including
two-ended ones, supply the next \(h/2\) of each edge at every
point in the disk, with coefficient two. Thus their ordinary
Gaussian length there is at most \(7\exp(.054R^2)E\).
A shorter loop of length \(l\) has fill area at most \(l^2/(4\pi)\)
and diameter at most \(h/4<.11\). If its fill touches the disk,
the translated density there is at most \(\exp(.021R^2)\)
times the minimum original density on this loop. Use the kernel
bound on all ordered pairs on the loop. Its translated filled
mass is at most \(2\exp(.075R^2)\) times its contribution to \(E\).
Keep only outermost short fills. They contain no part of a proper
arm. On almost every centered circle the remaining difference
vanishes on an interval at an arm crossing, and can jump only
at long extra edges. Bound its angular width by \(2\pi\) times
their crossing count and integrate by radial coarea. The ratio
of translated to original density inside the disk is at most
\(\exp(PR+P^2/2)<2\). Adding the exterior tail gives (5).

No point with parameter \(s\ge R\) visits radius at most \(bR\)
from \(p\). Indeed, take .04 of the arm starting at such a visit
and, for every point there, the next \(.2h\) on the same arm.
Both positions have physical norm at most \((b+.022)R\), since
\(h<.436\). The chord is no longer than the parameter difference.
Thus \(\zeta_{ii}\ge[1-(b+.022)^2]R^2/(1+r)>2\), so the
exponential remainder is at least half the exponential. On these
pairs the actual density is at least
\[
 \frac{\exp[-(b+.022)^2R^2/1.9-.02]}{4\pi^2h^2}.
\]
It follows that \(H\ge .00018\exp[-(b+.022)^2R^2/1.9]>U\)
in both rows, a contradiction.

### Signed angular widths

Set \(t_i(s)=|u_i(s)|,\ \delta_i=s-t_i\). The nonnegative
delay is nondecreasing. As in WR5–WR6,
\[
 \phi(s)\delta_i(s)\le G_i,\quad \delta_i(.5)\le3G_i,\quad
 \delta_i(R)\le3U^{q_0}.
\]
Indeed integrate \(D_i(t)\ge t\delta_i(s)\) for \(t\ge s\).
With \(v_i=u_i(.5)/t_i(.5)\) and \(B_i(s)=|u_i(s)-s v_i|\),
\[
 B_i(s)\le
 \begin{cases}
 \sqrt{6sG_i},&s\le.5,\\
 \sqrt{(2s-1)D_i(s)}+6sG_i,&s\ge.5 .
 \end{cases}                                                \tag{6}
\]
Use the integral of \(|u_i'-v_i|^2\) up to .5 for the first
bound and OA4 for the second. In particular
\(\int\phi B_i\le4\sqrt{G_i}\) and
\(\int\phi(s)(s-v_i\cdot u_i(s))\,ds\le10G_i\)
by the longitudinal estimate in WR6.

All crossings at \(t_0\le t_i(s)\le t_1\) have \(s\le R\) and
signed angle \(\eta_i\) from \(v_i\) of modulus below .1.
In fact \(B_i(s)/s\le\sqrt{6U/t_0}\) below .5, and above
.5 use \(D_i(s)\le6sU^{q_0}\) to bound it by
\(\sqrt{12}U^{q_0/2}+6U\). Twice each bound is below .1.
The three directions are separated by more than .25 radians.
Otherwise two angular strips of half-width .1 can be covered
by one interval of length .45 and the third by one of length
.2. The complement in the annulus consists of at most two
connected regions, each carrying a single label of \(B\).
One label then has mass at most
\(.65/(2\pi)+t_0^2/2+\exp(-t_1^2/2)\), contradicting
balance since its mass is at least \(1/3-P-c_B\sqrt U\)
by (5) and Gaussian translation.

Order these directions cyclically and label face \(i\) between
\(v_i,v_{i+1}\). The labels on the gaps have this order because
each arm has net crossing number one, its two sides are fixed,
and the three tags differ. Let \(T_v\) be the sectors at these
directions, with successive angle widths \(\alpha_i\), and set
\(M_i=\int_0^\infty\phi(s)Jv_i\cdot u_i(s)\,ds\), with \(J\)
positive quarter turn. Then
\[
 \left|\sqrt{2\pi}\left(\gamma_2((B-p)_i)-\alpha_i/(2\pi)\right)
                   -(M_{i+1}-M_i)\right|\le c_M\sqrt U ,
       \quad c_M=1.5,\ .0004 .                              \tag{7}
\]
Use [signed coarea SA1](THREE_CELL_UNIFORM_ARCLENGTH_APEX_CANCELLATION.md).
The shift at boundary \(i\) is
\(\int\phi(t_i)t_i t_i'\eta_i\,ds\) on the retained range.
A backward crossing enters with its negative sign.

Here is the error accounting for one arm. The ratio of densities
is \(\exp(D_i/2)\), with \(D_i\le6R U^{q_0}\), so subtracting
one costs at most \(D_i\) pointwise. Since \(t_i|\eta_i|\le R\),
the integrated error is at most \(R G_i\). Next charge
\[
 t_i|\eta_i-\sin\eta_i|
       \le t_i(1-\cos\eta_i)\le s-v_i\cdot u_i(s)
\]
to the longitudinal integral, at cost \(10G_i\). This avoids
multiplying the largest angle error by the entire first-order
term. Restoring \(t_i'=1\) costs at most
\(\int_0^R s\phi(s)\delta_i'(s)\,ds\le 2R G_i\)
by parts, using the endpoint bound and \(s\delta_i\le D_i\).
Now \(t_i\sin\eta_i=Jv_i\cdot u_i\). An omitted inner parameter
has \(s\le 2t_0\) by the delay bounds, and an omitted outer
one has \(s\ge t_1\). The missing linear terms per arm cost
at most \(2t_0^2+\exp(-t_1^2/2)\). The omitted normalized mass
difference costs at most
\(\sqrt{2\pi}(t_0^2/2+\exp(-t_1^2/2))\). Adding for two arms
proves (7). The same crossing count with absolute angular shifts
bounds \(d(B-p,T_v)\) by
\[
 \frac{1}{\sqrt{2\pi}}\sum_i\int_{\rm retained}
       \phi(t_i)t_i |t_i'||\eta_i|\,ds+t_0^2/2+\exp(-t_1^2/2).
\]
Here the mismatch width in a strip is at most the sum of
distances of the crossings from its reference point. Use
\(t_i|\eta_i|\le2B_i(s)\) and \(\phi(t_i)\le2\phi(s)\).
In particular this distance is at most \(21\sqrt U\).

### The vector estimate

Take regular rays \(\tau_i\) in that order with \(\tau_1=v_1\),
and write \(b_i\) for the signed rotation from \(\tau_i\) to \(v_i\).
Equation (7), (5), \(|M_i|\le4\sqrt U\) and the translation cost
at most \(P\) give
\[
 |\alpha_i-2\pi/3|\le40\sqrt U,\qquad |b_i|\le40\sqrt U .
\]
Each of rays two and three is adjacent to the first. Thus
\(\int\phi |S|\le12\sqrt U+80\phi(0)\sqrt U\), proving (3).

Use the second row for (4). The mismatch of \(A-p\) with the
regular sectors is at most \(50\sqrt U\), adding (5) and the
two changes of ray direction. By Cauchy–Schwarz its centroid
error per cell in any unit direction is at most \(\sqrt{50\sqrt U}\).
Expanding the Gaussian density on \(A-p\) to recover the actual
balanced masses gives
\[
 \left|\gamma_2((A-p)_i)-1/3
     -\tfrac{\sqrt3}{2\sqrt{2\pi}}(\tau_i+\tau_{i+1})\cdot p\right|
 \le P^2+P\sqrt{50\sqrt U}<.00008\sqrt U.
\]
The quadratic remainder uses the integrated absolute second
derivative of the Gaussian density in a unit direction, at most
two. Define \(L_i\) as \(M_i\) with \(\tau_i\) in place of \(v_i\).
Expanding the rotation gives
\[
 |L_i-M_i-\phi(0)b_i|\le2000 U,\qquad
 \int\phi(s)(s-\tau_i\cdot u_i(s))\,ds\le1000 U
\]
by (6), the \(10G_i\) bound, and \(|b_i|\le40\sqrt U\).
Since \(\alpha_i-2\pi/3=b_{i+1}-b_i\), (7) now gives
\[
 |L_{i+1}-L_i-\tfrac{\sqrt3}{2}(\tau_i+\tau_{i+1})\cdot p|
                 \le .001\sqrt U.
\]
Thus the numbers \(L_i+J\tau_i\cdot p/2\) differ by at most
\(.001\sqrt U\). Use \(\sum_i\tau_i=0\) and
\(\sum_i(J\tau_i)(J\tau_i)^\top=3I/2\) and add the three
longitudinal errors. This proves (4).

## Paying for displacement at every correlation in the band

By construction \(\int s\phi(s)(f(s)-z)\,ds=0\). Thus the
cost of replacing \(f\) by \(z\) in the vector integral depends
only on the deviations from **individual** straight rays. We claim
\[
 \left|\int\phi(f-z)S\right|\le .1\sqrt{3G}.                 \tag{8}
\]
Indeed \(|f-z|\le\max(q(rs/h),.02)\) and
\(q(rs/h)\le\exp(-2s^2)/4\). Apply (6) to each arm after
subtracting \(s v_i\). Below .5 the cost divided by
\(\sqrt{G_i}\) is at most \(\phi(0)\sqrt6\,(.5)^{3/2}/6\).
Above .5 the square-root term costs at most
\[
 \sqrt{G_i}\left(
   \frac{\phi(0)}{16}\frac{\exp(-1)}8+.02^2\,2\phi(0)
            \right)^{1/2}.
\]
Use Cauchy–Schwarz and \(4s^2\ge1+4(s-.5)\) there. The final
\(6sG_i\) term costs at most \(6\phi(0)G_i\).
The three coefficients add to less than .1 for
\(\sqrt{G_i}\le10^{-10}\). This proves (8), including zero
bending by continuity.

Substituting (4) and (8) in (1), the leading displacement
loss is at most \(1.5(z-m)P^2/(\pi(1+r))\). In particular
\[
 \Delta\ge .119G+H+E-.016P^2-.059P\sqrt G-.0017P\sqrt U .     \tag{9}
\]
The following bound supplies more than the required reserve:
\[
                            H\ge .039 P^2 .                    \tag{10}
\]
For \(P>0\) put \(a_i=(-p\cdot\tau_i)_+\) and keep the
same-arm terms with \(a_i>0\). We have
\(\sum_i a_i^2\ge P^2/2\): the three projections sum to
zero and their squares sum to \(3P^2/2\). If two are negative
subtract the square of the remaining one. If one is negative
its square is at least the sum of the two others.
Set \(B_i^*(s)=|u_i(s)-s\tau_i|\).
The nonnegative same-arm unshifted exponent gives
\[
 \zeta_{ii}\ge y-d,\quad
 y=a_i(s+t)/(1+r),\qquad
 d=[P^2+P(B_i^*(s)+B_i^*(t))]/(1+r).
\]
The remainder dominates \((\zeta_{ii})_+^2/2\ge y^2/2-yd\).
Under \(2hJ_d\,ds\,dt\) the joint law is \(1/\pi\) times a
correlated standard Gaussian pair on the positive quadrant,
without renormalization. For fixed \(s\ge0\) write
\(t=rs+hZ\) with \(Z\) standard normal. Then
\[
 \mathbb E[(s+t)^2 1_{\{t>0\}}\mid s]\ge (1+r)^2s^2 .
\]
Indeed the full conditional moment is \((1+r)^2s^2+h^2\).
On \(t\le0\), \((s+t)^2\le s^2+t^2\) and \(|t|\le h|Z|\).
Hence the omitted moment is at most
\(s^2\Phi(-rs/h)+h^2/2\le(.25/r^2+.5)h^2<h^2\),
using \(x^2\Phi(-x)\le x\phi(x)\le\phi(1)<.25\) for \(x\ge0\).
It follows that the \(y^2/2\) integral is at least
\(a_i^2/(4\pi)\).

For the error, \(\int\phi(s)(1+s)B_i^*(s)\,ds\le100\sqrt U\).
Use (6), the extra \(40s\sqrt U\) for rotation, and
\(\int_0^\infty(1+s)^2(1+2s)\phi(s)\,ds<10\).
The conditional first positive moment of \(t\) is at most
\(s+1\), so integrating \(yd\) costs at most
\(1000P^2\sqrt U\) per arm even dropping the denominators.
Hence \(H\ge(1/(8\pi)-3000\sqrt U)P^2\), proving (10).

Keep \(H/10\) and use (10) on the rest. Since
\(.059P\sqrt G\le.08G+.011P^2\) and \(P\le\sqrt U\),
(9) gives \(\Delta\ge .004U\), contradicting our assumption.
This proves UA1. The proof still constrains the apex. It gives
no exclusion of a distant junction from topology alone.

## A translation price estimate

For a balanced planar maximizer write \(F_i=T_r1_{A_i}\),
\(N=1-S_r(A)\), \(C_i=\int_{A_i}x\,d\gamma_2(x)\), and let
\(\beta\) be the centered vector of stationary score prices.
For a correlated pair \(X,Y\), put \(W=(X+Y)/2\),
\(a^2=(1+r)/2\), and \(D=\{A(X)\ne A(Y)\}\).
The vector identity
\[
              2\sum_i\beta_i C_i=-a^{-2}\mathbb E[W1_D]       \tag{UA2}
\]
holds at every positive correlation. Translate all cells by
the same infinitesimal vector. The derivative of the cut is
the right side by the independent midpoint and difference
densities. The mass derivatives are \(-C_i\), and the cut plus
twice the price pairing with the masses is stationary. This
also follows by the Lipschitz maximum integration by parts of
[RR17](THREE_CELL_RANK_ROUNDING.md), with a constant field
and Gaussian cutoff.

Now take \(10^{-115}\le e\le10^{-85}\). In the
[MT1–MT2 frame](THREE_CELL_NEAR_ONE_MULTISCALE_TILT.md)
we have \(L(A)\le2\cdot10^{-49}\), \(d(A,T)\le4\sqrt{L(A)}
<2\cdot10^{-24}\). The map with columns \(C_i\) on the
centered label plane has smallest singular value above .4.
Indeed the tripod has singular value
\(\sqrt{3/2}\sqrt3/(2\sqrt{2\pi})\), and the column errors
are at most \(\sqrt{d(A,T)}\) by Cauchy–Schwarz. For a unit
direction truncate its midpoint projection to \([-32,32]\).
This test is odd and has Lipschitz constant one. The tripod
expectation against the disagreement vanishes by threefold symmetry
for the untruncated vector. For the clipped scalar use the
same tail bound on both partitions. The [CF4 measure bound](THREE_CELL_NEAR_ONE_EFFECTIVE_EXTERIOR.md)
with \(\lambda=\sqrt{d(A,T)}+e<1.5\cdot10^{-12}\) gives
\[
 \frac{|\mathbb E[W1_D]|}{e}
 \le \frac{4\lambda^2+1100\cdot32\lambda}{2}
    +2(32+1/32)\exp(-512)/e <3\cdot10^{-8}.
\]
Indeed the half-sum of the unsigned label differences is the
disagreement indicator. Use \(a\le1\) for the radial tail.
By UA2 and the singular value bound,
\(\operatorname{osc}\beta<10^{-6}h\).
This use of translation avoids the large volume inverse of a
localized field. The latter is still available for the remote
recoloring below.

## Apply the comparison throughout the junction range

By RJ1 there is exactly one adjusted triple in \(B_5\), with
three regular germs. Its physical position satisfies
\[
 \sqrt3\,|p|/2\le (3\cdot10^{51}e)^{3/7}+6e< 8\cdot10^{-15}
\]
by MT2, so the displacement in UA1 is allowed. No other winning
triple occurs up to radius 12. Indeed through radius 6.2 use
the MT2 depth test. For a winning label at radii from 6.2 to 12
use its radius-\(10^{-7}\) disk, where its area is at least
\(10^{-14}/20\) by MT1. The density there exceeds
\(8\cdot10^{-33}\), so a unit winning depth would contradict
\(L(A)\le2\cdot10^{-49}\). Up to 7.11 the same argument with
density above \(10^{-13}\) excludes depth .01. The least
linear label has depth at least \(\sqrt3|x|/2\).

Use the [WR continuation](THREE_CELL_WORST_RATIO_EXCLUSION.md#continue-the-tags)
with tubes of aperture \(1/5\). The closed radius-1.01 balls
centered off these tubes at radii 6 to 6.1 are pure by the
depth test through 7.11, since \(6/\sqrt{26}-1.01>.16\).
By CF5 and the new price bound this gives confinement to the
tubes up to infinity. In each tube the spectator is absent
between 6 and 12 by the unit depth test. To remove it beyond
12, repeat [EG0](THREE_CELL_EXTERIOR_BINARY_GRAPH_PROPAGATION.md)
as in WR. The spectator material in one tube has mass
\(m_*\le\exp(-72)\). Its conditional centers are more than
five units from the inner disk and the repairing fields.
Other exterior spectator directions make angles above \(\pi/2\)
with this tube. The central volume inverse bound \(2\cdot10^5\)
holds by the same \(d<10^{-8}\) comparison. The repair guard
\(6\cdot10^5m_*<10^{-14}\) holds, and the gain per unit mass
of the better recoloring is at least
\[
 h/100-7\exp[-25/(2h^2)]-2\operatorname{osc}\beta
                        -10^{27}hm_*>0 .
\]
Thus there are no other genuine junctions. By the regular
continuation argument [G20](THREE_CELL_GLOBAL_OBSTRUCTIONS.md)
the three distinct single germs at \(p\) give simple proper
arms of the three tags. All remaining components are allowed
by UA1.

Finally, if optimality or uniqueness failed in the added
range, [RJ2](THREE_CELL_ONE_REGULAR_JUNCTION.md) and
[AC6](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md) would give a
rightmost failure with a nonsimplex maximizer at
\(10^{-115}<e\le10^{-85}\) and \(S'_r(A)\le S'_r(T)\).
[Heilman and Tarter, Theorem 1.9](https://arxiv.org/pdf/2011.05583)
puts the maximizer in a plane. The preceding continuation and
UA1 contradict that derivative inequality. This proves UA3.

## The worst disagreement ratio and a two-angle test

Let \(\theta=\arccos r\), and set
\(g_A(u)=S_{\cos u}(A)-S_{\cos u}(T)\). We also obtain
\[
  g_A(2\theta)>2g_A(\theta)
       \quad\text{for }0<\theta\le10^{-50}                   \tag{UA4}
\]
whenever \(A\) is a nonsimplex maximizer at \(r\) with
\(S'_r(A)\le S'_r(T)\). The upper endpoint here uses the
stronger information available if the two-angle test fails.

Indeed UA3 allows us to assume \(e>10^{-85}\). A failure
of UA4 would give \(W_A\le W_T\), the two-step bound (R)
in [RR1–RR7](THREE_CELL_RANK_ROUNDING.md), exactly as for
[WR10](THREE_CELL_WORST_RATIO_EXCLUSION.md). Thus the
[posterior rank and degree argument](THREE_CELL_PREDICTOR_MASSES.md)
and [FA1–FA4](THREE_CELL_WORST_RATIO_ARMS.md) apply. As in
WR10 these steps need only maximality and (R). There is
exactly one regular triple in the disk of radius
\(M=\sqrt{2\log(10^{-22}/\theta)}>11\), with
\[
 |p|<8000\theta^{1/3}<2\cdot10^{-13},\qquad
 L(A)\le421000\theta\le4.21\cdot10^{-45}.
\]
Thus \(d(A,T)<3\cdot10^{-22}\). Repeating the clipped test
of UA2 with \(\lambda<1.8\cdot10^{-11}\) gives normalized
midpoint norm below \(3.2\cdot10^{-7}\), so again
\(\operatorname{osc}\beta<10^{-6}h\).

FA4 gives depth below .015 at radii from 1 through 7.11,
sufficient for the same rolling balls. We need binary tubes
through radius 12 even when \(M<12\). At \(11\le|x|\le12\)
the spectator in a tube has depth above 8. If it wins, apply
FA2 at physical radius \(b=10^{-4}/13\). Its hypotheses
\(4e\le b\le10^{-4}/(1+|x|)\), \(e(1+|x|)\le10^{-6}\)
hold independently of \(M\). Integrating the depth on
that disk as in FA3 gives
\[
 L(A)\ge 8b^2\exp(-72)/5600>4.21\cdot10^{-45}.
\]
This excludes the spectator. Between 6 and 11 use FA4.
Hence the exterior repair and continuation above apply
unchanged. UA1 contradicts the derivative sign, proving UA4.

In particular the [RR8 minimum-ratio witness](THREE_CELL_RANK_ROUNDING.md)
cannot have \(\theta\le10^{-50}\). At a minimum its derivative
is the simplex derivative multiplied by the ratio \(\alpha\le1\),
and \(g_A(2\theta)\le(1-\alpha)N_T(2\theta)\le2g_A(\theta)\)
by the Gaussian rotation chain, with \(N_T(u)=1-S_{\cos u}(T)\).
Also, for every \(0<t\le10^{-50}\), any failure of optimality
or uniqueness at \(0<u\le t\) forces a **strict** failure
at some \(t<u\le2t\). Maximize \(g_A(u)\) up to \(t\), using
UA3 and compactness as in WR10, choosing a nonsimplex
maximizer in the equality case. Its left derivative in angle
is nonnegative, so UA4 applies. Doubling gives a strictly
larger value, necessarily beyond \(t\). This implication does
not supply the missing value comparison on the doubled band.

## Why the quadratic displacement term cannot be global

There is no \(c>0\) such that \(\Delta\ge cP^2\) for the
networks of UA1 with unrestricted \(P\), even at a single
fixed correlation in the band. Indeed take the
[balanced fans with arbitrary vertex](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md#balance-alone-permits-violation-of-the-arm-moment-condition)
by cutting the polar distribution about that vertex into
three consecutive thirds. For each of the nine ordered ray
pairs, extend the arclength integrals to the supporting lines.
The resulting joint integral is the density of two scalar
normal projections evaluated at their line offsets. Their
correlation has modulus at most \(r\), so this density is at
most \(1/(2\pi h)\). The coefficients sum to nine and hence
\[
                 \Delta\le h\mathcal J_r(A)\le9/(2\pi).       \tag{UA5}
\]
Let \(P\) tend to infinity. Thus a global argument using only
this geometry would need a different displacement bound,
for instance one that stays bounded at infinity. This does
not disprove the sign comparison or give a maximizing fan.

The [checker](check_three_cell_uniform_arm_comparison.py) uses
python-flint and assertions. It tests the new scalar bounds
with directed balls. The analytic proofs, including the
single-junction input, are separate. The unrestricted gap
above .90264 and below the UA3 interval remains open.
