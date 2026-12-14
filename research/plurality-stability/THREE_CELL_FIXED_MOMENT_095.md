# One fixed physical moment through .95 and an antipodal test

For the unrestricted problem the contiguous interval still ends at
[.90365](THREE_CELL_RADIAL_MIXTURES.md). We give a common
necessary condition for a counterexample from there through .95.
It uses one fixed radial polynomial and allows arbitrary width
excursions. A second result tests what is lost if the spectrum and
the widths are compared only through the odd Hermite degrees.

Put \(t=|X|^2/2,\ d\nu=e^{-t}dt\) in the plane. Let \(p(t)\) be the
three circular proportions, \(b=\mathbf1/3,\ z=p-b\), with
\(\int z\,d\nu=0\). Write \(X_r\) for the gain over the tripod of
the separately centered arcs of these widths. It bounds the gain
of every ordinary partition with these widths from above. Use the
[two physical D900 probes](THREE_CELL_D900_JOINT_MOMENT_0920.md)
\(\beta_j=\int\phi_j z\,d\nu\) with the same labels at both probes.
Set
\[
 V=\beta_1-\frac{39}{200}\beta_2,\qquad
 E=\int\min(1,\sqrt t)|z|^2\,d\nu,\qquad d=1-r^2 .
\]

**FMP2.** On \([.9035,.95]\) we have
\[
 X_r\le 2|V|^2-.15\delta E
      -\frac{\pi-2}{32\pi}\,r d\,
           \operatorname{Var}_{\Gamma(3/2,d)} z.                   \tag{1}
\]
The gamma parameters are shape and scale. The variance sums the
three label variances. Use the largest applicable \(\delta\).

| Upper rate | .932 | .94 | .9475 | .95 |
| --- | ---: | ---: | ---: | ---: |
| \(\delta\) | .005 | .002 | .001 | .0001 |

In particular \( |V|^2\le .075\delta E\) suffices for strict loss
when \(z\ne0\) in \(L^2\). The variance can vanish only for constant
widths. For equal widths use [equal-width rigidity](THREE_CELL_COMPLETE_POLAR_BAND_080.md).
This includes the entire slice \(\beta_1=.195\beta_2\), with no
bound on the size of either head. The older [AP7](THREE_CELL_SHARP_ALIGNED_PAIR.md#directed-reduction-to-one-radial-probe)
uses different probes across the slabs. The same source exhibits
a positive direction of AP4 at .95 when \(\beta_1=0\) alone.

## A collective reserve for arbitrary widths

**FMP1.** At every \(0<r<1\) one may subtract the following expression
from the right side of [AP4](THREE_CELL_SHARP_ALIGNED_PAIR.md#radial-kernels).
\[
 \mathcal L_r(z)=\tfrac12\iint W k(a)|z(t)-z(s)|^2\,d\nu(t)d\nu(s),
 \quad k(a)=\tfrac12\int_0^{1/4} u\sinh(a\cos(2\pi u))\,du ,
 \quad W=d^{-1}e^{-r^2(t+s)/d},\quad a=2r\sqrt{ts}/d.             \tag{2}
\]
In particular a strictly positive quadratic reserve is possible
after averaging, even though no uniform pairwise improvement of
the AP1 difference coefficient is possible.

Work in the unnormalized angular convention, multiplying AP1–AP3 by
\(I_0(a)\). For two widths \(p,q\) put \(D=|p-q|^2\). The difference
reserve is at least \(I_0(a)\sigma_a D(1-D/2)/2\). We have
\[
  k(a)\le \frac{\pi-2}{32} I_0(a)\sigma_a<.04 I_0(a)\sigma_a .
\]
Indeed \(I_0\sigma_a\ge4 I_1(a)/\pi^2\) by AP3, and with
\(c(u)=\cos(2\pi u)\) we have
\(I_1(a)=4\int_0^{1/4}c(u)\sinh(ac(u))\,du\).
Under the probability density proportional to \(c^2\), the functions
\(u/c\) and \(\sinh(ac)/c\) are oppositely monotone. Thus the
ratio of the two integrals with factors \(u\) and \(c\) is at most
\(\int u c/\int c^2=(\pi-2)/\pi^2\). This proves the bound for
\(a>0\), with both kernels zero at zero.

For \(D\le1.92\) the difference reserve pays \(k(a)D/2\) in full.
Otherwise both squared norms exceed .92. Each width has a unique
largest entry greater than .958, since the maximum \(m\) exceeds
.92 and \(m^2+(1-m)^2\ge |p|^2\) for the first width, and likewise
for the second. The two largest labels must differ. The uncovered
cost is at most \(k(a)\).

For two widths with the **same** largest label above .958, the
midpoint \(s_0=(p+q)/2\) also has such a component. Write
\(B=|s_0-b|^2\). Then \(6B\ge9(.958-1/3)^2>3.5\).
In the notation of [SD1](THREE_CELL_SHARP_ANGULAR_DIAGONAL.md#a-sharp-comparison-for-increasing-convex-angular-kernels),
the midpoint reserve integrates \(6B G_\dagger-G_{s_0}\) against
\(2 e^{ac(u)}du\) on \([0,1/2]\). This difference has zero mean.
Up to \(1/3\), \(G_\dagger=u\) and \(G_{s_0}\le3u\). Thereafter
the ratio \(G_{s_0}/G_\dagger\) is nondecreasing by the single
large component case of SD1. Subtract the value of the exponential
at the sign change. The integrand is now nonnegative everywhere,
and the subtracted value is at most one. The reserve is at least
\[
 \int_0^{1/4}u(e^{ac(u)}-1)\,du\ \ge\ 2k(a).
\]

Let \(f_i\) indicate the radial set \(p_i>.958\). The integral
operator \(K\) with kernel \(Wk(a)\) is positive semidefinite.
Every odd power in \(k\) has a positive coefficient and gives a
rank-one kernel. The series is integrable by the bound by
\(W I_0\sigma_a\) above. Consequently
\[
 \sum_{i\ne j}\langle f_i,K f_j\rangle
 \le 2\sum_i\langle f_i,K f_i\rangle ,
\]
by summing the squares of the three pairwise differences.
Thus the same-label midpoint reserves pay all the exceptional
different-label costs. This proves (2). The first power in \(k\)
has coefficient \((\pi-2)/(16\pi^2)\). Integrating it in (2)
gives the variance term of (1). All higher powers also give
nonnegative variances. Using (2) spends part of both AP2 reserves.

## The common probe and the 19 slabs

Use the [signed basis and tail of AP7](THREE_CELL_SHARP_ALIGNED_PAIR.md#shared-finite-basis-and-a-signed-gram-bound)
on each \([\ell,u]\). Let \(G\) be the centered reciprocal-row Gram,
\(H\) the finite upper energy, \(e\) the directed upper tail factor,
and \(w_\ell\) the AP7 step lower row. The even coordinates of \(v\)
are the physical Laguerre coefficients of \(\phi_1-.195\phi_2\)
divided by \(u^j\) for degree \(j\), padded by zeros. The odd
coordinates are zero. The test in each case is
\[
 (1-\delta-e)G-GHG+2(Gv)(Gv)^\top\succ0 .                       \tag{3}
\]
In the projection inequality \(m^\top G^{-1}m\le\int w_\ell z_i^2d\nu\)
for a label's moment vector \(m\), we have \(v^\top m=V_i\).
Congruence in (3), adding the tail, and summing gives the upper
\(2|V|^2-\delta\int w_\ell |z|^2d\nu\) for AP4. Subtract (2).
The checker verifies \(w_\ell\ge.15\min(1,\sqrt t)\) on every step.

To select the direction, put the two probe columns in \(B_0\),
\(Y=GB_0\), \(D_0=(1-\delta-e)G-GHG\). When the inverses exist,
\(-(Y^\top D_0^{-1}Y)^{-1}\) gives the boundary penalty matrix
from elimination at fixed two-probe values, provided the restriction
to \(\ker Y^\top\) is positive. Its positive direction near .95
suggests the linear combination above. Only (3) is used as evidence.

The successive endpoints are
\[
\begin{gathered}
 .9035,\ .912,\ .92,\ .926,\ .932,\ .936,\ .94,\ .943,\ .945,\ .9465,\\
 .9475,\ .948,\ .9485,\ .949,\ .94925,\ .9495,\ .94965,\ .9498,\ .9499,\ .95.
\end{gathered}
\]
Keep 96 angular modes, with radial order \(72,90,98,108\) through
\(.92,.936,.945,.95\), respectively. Use AP7 refinement four and
the reciprocal tail. From .949 bisect each bounded constant step
once more, using the same positive 270-term series at the new
left endpoints. The origin and unbounded steps are unchanged.
All eliminations use directed Arb arithmetic.

## Absolute exclusions

**FMP3.** A competitive planar nontripod must satisfy the following
strict inequalities, with no restriction on the individual widths.

* Through .92 in the new band, \(|V|>.00036\). Indeed
  [SB92](THREE_CELL_D900_SIGNED_BAND_0920.md) gives
  \(|\beta_2|\le\sqrt{32/3}|\beta_1|\) and
  [IB92](THREE_CELL_D900_INNER_0920.md) gives \(|\beta_1|>.001\).
* Throughout the new band, \(|V|>10^{-149}\). Otherwise (1) gives
  \(E\le 20000 |V|^2/.15 <10^{-292}\). Use the
  [one-sided FB3 estimate](THREE_CELL_FIXED_D900_WIDTH_BASIN.md#a-larger-relative-inner-comparison).
* At .95 itself, \(|V|>10^{-7}\). For the two degree-100 tests
  \(P_i\) of the [endpoint comparison](THREE_CELL_D950_MATRIX_PRESSURE.md),
  the sum of their squared norms under \(d\nu/\min(1,\sqrt t)\)
  is below six. Indeed the reciprocal weight is at most
  \(1+t^{-1/2}\). For \(P=\sum a_j L_j\) use the generating function
  identity \(L_j=\sum_{i\le j}b_{j-i}L_i^{(-1/2)}\),
  \(b_j=4^{-j}\binom{2j}{j}\). Orthogonality gives the upper
  \(\sum a_j^2+\sqrt\pi\sum_i b_i(\sum_{j\ge i}a_j b_{j-i})^2\).
  The checker uses \(1.773>\sqrt\pi\). Thus the sum of the two
  squared moment norms is at most \(6E\), below \(10^{-8}\) if
  \(|V|\le10^{-7}\), so the endpoint comparison applies.

The common absolute exclusion is small. The relative test (1) also
covers large first and second moments when they nearly cancel in \(V\).

## Coupling even weights to antipodal agreement

**FMP4.** For a balanced planar partition let \(W_n\) denote its
total squared Hermite weight in degree \(n\), and let \(A\) be
the probability that \(X\) and \(-X\) have the same label. Write
\(\Phi=(\phi_1,\phi_2)^\top,\ P=\int\Phi\Phi^\top d\nu,\)
\(v_0=\int\Phi(1-t)d\nu,\ \lambda=P^{-1}v_0\). Then
\[
 W_2\le
 \left(\left|\sum_j\lambda_j\beta_j\right|
   +\sqrt{(1-v_0^\top\lambda)(1/6+A/2)}\right)^2+
 \left(\frac{3}{4\pi}+\sqrt{3/8}\,A(1-\log A)\right)^2.          \tag{4}
\]
At zero use the continuous limit. The two physical polynomials
are independent, as also checked by the invertible Gram in the replay.

To prove this, let \(g=(f(X)+f(-X))/2\) for the vector of indicators.
The second degree sees only \(g\). Its centered squared norm
averages to \(1/6+A/2\), so the squared norm of the radial mean
\(z\) is at most that quantity by Jensen. Project \(1-t\) onto
the probe span and use Cauchy–Schwarz on the residual. This gives
the first square in (4).

If the two labels differ, let \(h\) indicate the missing label.
If they coincide, let \(h\) give mass \(1/2\) to each of the other
two. Then \(g=(\mathbf1-h)/2+e_0\), where \(e_0\) vanishes off
the coincidence event and has norm \(\sqrt{3/8}\) there. The
angular part uses \(t(\cos 2\theta,\sin 2\theta)\). Under
\(t\,d\gamma_2\) the doubled angle is uniform and \(h\) is a
fractional labeling. By [RAC1](THREE_CELL_RADIAL_ANGULAR_QUADRATIC_CONTACT.md)
its moment has Frobenius norm at most \(3/(2\pi)\), also for
unequal masses. Indeed the three squared sines sum to at most
\(9/4\) by [CR2](THREE_CELL_CROSS_ROTATION.md#a-radial-bound-for-the-first-weight).
The maximum integral of \(t\) over an event of mass \(A\) is the
upper exponential tail integral \(A(1-\log A)\). This proves (4).

## Why all the odd tests still leave both targets open

**FMP5.** There is a balanced width profile with the exact two
physical moments of the [JAM3 test](THREE_CELL_JOINT_ANGULAR_MIXTURES.md#a-limit-of-the-three-separate-tests),
and a normalized formal spectrum satisfying all the JAM4
inequalities (6) for this same profile. Its scalar agreement
satisfies every angular triangle inequality, has deficit exceeding
.000062 at .9025 and lies below the tripod for \(0<x\le.9035\)
and \(.999\le x<1\). Yet its gain exceeds .000003 on the **whole**
interval \([.92,.95]\). Inequality (4) excludes this combination.
The [CRM3 comparison](THREE_CELL_RADIAL_MIXTURES.md#a-necessary-spectral-condition-at-the-two-longer-targets)
also rules out its family at these moments through .92.
The example concerns a relaxation. It does not assert a violation
of Gaussian stability by a partition.

Take the centered tripod stability \(T(x)\) from the
[exact formula](THREE_CELL_DEFICIT_AND_PERIMETER.md#exact-correlation-derivative-for-the-three-cell-simplex).
Put \(c=.9185,\ e=.0235,\ h=.0001\), and set
\[
 H(x)=T(x)+e x(x-c)(1-x^2)-h x^{50}(1-x^{50}).
\]
The only negative coefficient changes occur at degrees 1, 4 and 50.
Use \(T_1=9/(8\pi)\) and, by the Taylor series of the squared arcsine,
\[
 T_{2j}=\frac{3}{4\pi^2}(1-4^{-j})
            \frac{2^{2j-1}}{j^2\binom{2j}{j}} .
\]
All coefficients remain nonnegative with sum \(2/3\).
For \(x<0\), \(H(x)\ge T(x)\) since
\(x^{50}(1-x^{50})\le25|x|(1-x^2)\), with \(ec>25h\).
For \(x\ge.999\), divide the change by \(1-x^2\) and use
\(25h(.999)^{98}>e(1-c)\). The target gain follows by bounding
each factor on 30 panels of length .001. The checker verifies
\(\partial_\theta^2 H(\cos\theta)>0\) by interval arithmetic
in \(x=\cos\theta\). Thus \(2/3-H(\cos\theta)\) is concave,
starts at zero and is increasing since its derivative at \(\pi\)
is zero. This yields the triangle inequalities for arbitrary
spherical distances, including unequal steps.

Use three radial intervals in \(t\) with cuts .30 and 1.30.
Define the three constant rows of \(z\) by solving the system
with tests \(1,\phi_1,\phi_2\) and right-hand rows
\[
 0,\qquad (.0247,.0098,-.0345),\qquad (0,.02,-.02).
\]
The integral of \(L_j\) above \(s\) for \(j\ge1\) is
\(e^{-s}(L_j(s)-L_{j-1}(s))\). The directed solve verifies
invertibility and \(|z|^2<.012\) on every shell. Each row sums
to zero by uniqueness, so these are feasible balanced widths.
The first coefficient of \(H\) is less than .95 times that of
\(T\), while every higher odd coefficient is at least the tripod
coefficient. The right side in [JAM4 (5)](THREE_CELL_JOINT_ANGULAR_MIXTURES.md#a-necessary-relation-that-excludes-the-spectral-example)
is at least \(1-(2/3)(.012)=.992\) times its value at equal widths
for every nonnegative polynomial test. Scaling the tripod's
inequalities by .95 proves every instance of JAM4 (6), including
its weakenings by moment projection. The argument uses the actual
shell widths for the inequalities and makes no identification
of their aligned gain with \(H-T\).

Finally \(H(-1)=-1/3\), so this spectrum requires \(A=0\).
The system in (4) gives \(|\sum\lambda_j\beta_j|<.044\)
and \(1-v_0^\top\lambda<.16^2\). Even for \(A\le.005\)
the resulting upper bound is below .079, while the second
coefficient of \(H\) exceeds .080. This is a strict separation.
Other spectra could survive the even test.

## Replay

Run the [checker](check_three_cell_fixed_moment_095.py) with
Python 3, python-flint, NumPy and assertions enabled.

    python3 research/plurality-stability/check_three_cell_fixed_moment_095.py --workers 8

The default checks the 19 signed Gram inequalities, row comparison,
endpoint norm, shell system and spectral assertions. The option
`--spectral-only` skips the Gram slabs. The proof uses the earlier
AP4 and AP7 derivations, local comparisons and JAM4. It does not
replay those inputs. The main open step is to exclude profiles
with large enough \(V\) and a spectrum compatible with the same
widths. Neither (1) nor (4) by itself gives that implication.
