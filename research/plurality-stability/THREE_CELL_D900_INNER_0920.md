# A uniform inner comparison and planar stability through .920

For a balanced planar Gaussian three-partition \(A\), let \(p_i(t)\)
be its circular proportions at radius \(\sqrt{2t}\), write
\(d\nu=e^{-t}dt,\ z=p-\mathbf1/3\), and set
\[
 b=\left|\int\phi_{\rm D900} z\,d\nu\right|,\qquad
 m=\tfrac12\int\sum_i|z_i|\,d\nu .
\]
Use the [fixed degree-48 probe](THREE_CELL_D900_JOINT_MOMENT_0920.md)
at every rate. Write \(T\) for the regular tripod,
\(D=S_r(T)-S_r(A)\), and \(d\) for Gaussian label distance to the
nearest rotated or reflected tripod, allowing relabeling.

**IB92.** On \([.9025,.920]\), \(b\le.001\) implies
\[
 X_r(p)\le -.001 b^2,\qquad
 X_r(p)\le -9\cdot10^{-7}\int \min(1,\sqrt t)|z|^2\,d\nu .       \tag{1}
\]
Here \(X_r\) is the independently aligned gain over \(T\), an upper
bound on \(-D\). The ball includes all profiles with \(m\le.0005\)
and hence all partitions with \(d\le.0005\).
There is no bound on individual width excursions.

**IS92.** On the same ball and rate interval,
\[
 D\ \ge\ \max\{10^{-17}d^{27/2},\,e^{-4200}d^2\}.              \tag{2}
\]
The constants are conservative. In particular every competitive
planar nontripod has \(b>.001,\ m>.0005\) and
\(W_1<9/(8\pi)-1.68\cdot10^{-7}\) by
[CR3](THREE_CELL_CROSS_ROTATION.md#a-radial-bound-for-the-first-weight).
The necessary conditions hold on \([.892,.920]\) since
[WC2](THREE_CELL_D900_WEIGHTED.md) already excludes all such
competitors through .9025. They leave the sign outside this ball open.

## One scalar step function supplies both corrections

Use \(b>0\), \(e=\beta_1/b\). At each endpoint choose a scalar
step function \(Z\) of \(\sqrt t\), zero beyond 4. In all sixteen
angular tests of the [mode comparison](THREE_CELL_D875_MULTIPHASE_INNER.md)
use \(Z_m=Z\). In the [radial residual](THREE_CELL_D875_RADIAL_RESIDUAL_PRICES.md)
use \(b e_i g\) for label \(i\), where \(g\) is \(Z\) centered under
\(\nu\) on \(t<16\) and extended by zero. The centering is needed
only for the radial test.

To see why this choice is useful, linearizing the \(m\)-th sine
increment at equal widths gives \(d_m z_i\), with
\(d_m=\cos(m\pi/3)\). On the trial direction \(z_i=b e_i Z\)
all the linearized angular residuals vanish together. The stored
steps were selected by minimizing the finite quadratic approximation
of the deficit under ordinary balance and unit first moment. The
certificate below uses the nonlinear width comparison throughout
and requires no optimality of the trial function.

For the radial estimate put \(\Psi_j=r^j L_j\), \(1\le j\le64\).
Pad the physical direction by sixteen zeros before converting to
these coordinates. With \(a=.000313\), write \(D_*\) for the fine
sharp row and let \(c(t)\) be the stored schedule. The annular Gram
test verifies that
\[
 H=(c-a)D_*-K+\tau\phi\otimes\phi,\qquad
 K=\sum_{j=1}^{64}\Psi_j\otimes\Psi_j
\]
is nonnegative on mean-zero functions, and bounds the radial tail
by \(aD_*\) in quadratic form. Expanding the residual at \(b e_i g\)
and using \(\int\phi z=b e\) gives
\[
 Q_r(z)\le\int cD_*|z|^2d\nu+
 b^2\{\langle g,H_0g\rangle+\tau(1-\langle\phi,g\rangle)^2\}
 -2b\int (H_0g)\,e\cdot z\,d\nu,\qquad H_0=H-\tau\phi\otimes\phi.
\]
Thus in [RP10–RP11](THREE_CELL_RADIAL_ANGULAR_PRICES.md#a-relative-angular-price-basin)
the constant \(\tau\) is replaced by the braces and the response
coefficient \(\gamma\phi-\xi\) by \(\gamma\phi-\xi-2H_0g\).
The identity remains valid as \(b\downarrow0\). No annular lower
cutoff enters either correction.

Retain the first [weighted variance](THREE_CELL_RADIAL_ANGULAR_CHORDS.md#weighted-residuals-for-several-gamma-measures)
with core \(\sqrt t\le.06\), tail \(\sqrt t\ge.54\) and
\(\eta=.34\). On each radial panel optimize RP11 over the full
half-line \(y\ge\min(\sqrt{t_{\rm left}},1)/.001\).
The small-width comparison uses the signed expansion for
\(|z|\le.05\), and the rest uses the triangular lattice of
denominator 480, polar diagonal through degree 56 and the positive
row fallback. The directed support calculation uses 1000 panels per
unit of \(\sqrt t\) through 4, then the analytic tail. Interval
arithmetic and outward rounding bound every point of the panels.

| Rate | Certified lower bound on \(-X_r/b^2\) |
| --- | ---: |
| .9025 | .0277 from [CT1](THREE_CELL_D900_CONTACT_9025.md) |
| .906 | .096 |
| .9095 | .079 |
| .913 | .064 |
| .9165 | .043 |
| .920 | .026 |

## Interpolation with a positive margin

Use the notation of [SB92 and SC92](THREE_CELL_D900_SIGNED_BAND_0920.md).
If \(X_r\ge-.001b^2\) anywhere in a slab, SB92 gives
\(b_2^2\le(.641/.06)b^2,\ J_k<13.48b^2\). Thus TP1 gives
\(Q_r<17.2b^2\) everywhere on that slab. The SC92 calculation for
the scaled deficit \(s(-X_r-.001 b^2)\) has unchanged curvature
because the additional term is linear in \(s\). Its debit coefficient
is at most
\[
 [13.48+.13(17.2-13.48)]\kappa_k<14\kappa_k .
\]
Both endpoint reserves after subtraction exceed .020. SC92 gives
a contradiction. The zero-moment case follows directly from SB92.
Mix the first estimate in (1) with weight .999 and the second SB92
bound with weight .001. The row \(w_{r_k}\) is at least
\(\min(1,\sqrt t)/50\) by direct comparison on every step, giving (1).

Finally ordinary balance permits subtraction of .67 from \(\phi\).
On \(0\le t\le22\) the centered polynomial has modulus below 1.35 by
interval evaluation on 2200 equal subintervals. On the tail use
\(|z|\le\sqrt{2/3}\) and Laguerre orthonormality. Since
\(|z|\le\sum_i|z_i|/\sqrt2\), we have
\[
 b\le1.35\sqrt2\,m+\sqrt{2/3}\,\|\phi-.67\|_2 e^{-11}<.001
 \quad\text{if }m\le.0005.
\]
Each tripod has equal circular proportions, so \(m\le d\).

## From circular masses to one ordinary tripod

We prove IS92. The point of this step is to control the angular
arrangement even when all circular proportions are exactly equal.
Use normalized circle measure. Take
\(\chi(t)=\sqrt t\,e^{-rt/(1-r)}\) and
\(M=\int\chi\,d\nu=\Gamma(3/2)(1-r)^{3/2}>.019\).
Use bars for averages under \(\chi\,d\nu/M\).
Write \(a_i(t)=\int_{A_i(t)}e^{i\theta}\,d\sigma\),
\(l_i(t)=\sin(\pi p_i(t))/\pi,\ V_i=\bar a_i,\ B_i=\bar l_i\),
and \(c=\sqrt3/(2\pi)\). Then
\[
 \delta=\overline{|z|^2}+\sum_i(B_i^2-|V_i|^2)\le 6\cdot10^7 D .
\]
Indeed \(\chi\le\min(1,\sqrt t)\), so (1) controls the first term.
The [first-harmonic estimate in CO2](THREE_CELL_RADIAL_COOCCURRENCE.md#a-measured-first-harmonic-restriction)
bounds the actual rearrangement loss \(D+X_r\) below by
\(2rM^2\sum_i(B_i^2-|V_i|^2)/(1-r^2)^2\).
This part of the proof of CO2 uses circular rearrangement on the
kernel left after subtracting \(ae^{-a}\cos\theta\) from
\(e^{a\cos\theta}\). It applies to every partition without the
maximality assumption of the co-occurrence theorem.

Because the \(V_i\) sum to zero, index labels by \(0,1,2\) and write
\(V_j=P\omega^j+Q\bar\omega^j\), \(\omega=e^{2\pi i/3}\).
Reflect if necessary so \(|P|\ge|Q|\). We claim
\(3(c-|P|)\le500\delta\). In fact
\[
 3(c^2-|P|^2-|Q|^2)\le\delta .
\]
To see this, Taylor expand \(\sin(\pi p)/\pi\) at \(1/3\).
The linear terms sum to zero, hence
\(\sum_i(c-B_i)\le(\pi/2)\overline{|z|^2}\).
Use \(c^2-B_i^2\le2c(c-B_i)\) and \(\pi c<1\).
Also \(\sum_i(c-|V_i|)^2\le2\delta\) by the sine Lipschitz bound
and \((B_i-|V_i|)^2\le B_i^2-|V_i|^2\).
If \(\delta\le c^2\) then \(|P|^2\ge c^2/3\).
The nonconstant Fourier coefficient of \(|V_j|^2\) has modulus
\(|PQ|\), so
\[
 |PQ|^2\le\tfrac13\sum_i(c^2-|V_i|^2)^2\le2\delta/3 .
\]
This gives \(|Q|^2\le2\delta/c^2\) and the claim by division by
\(c+|P|\). For \(\delta>c^2\) the claim follows from \(3c<500c^2\).

Choose tripod directions \(q_j=\omega^j P/|P|\), taking any common
phase if \(P=0\), and write \(\alpha(t)\) for its circular mismatch
with \(A\). Project onto each \(q_j\) and subtract \(1/2\) from
the cosine score, which selects the corresponding third arc.
The subtracted constants cancel in the sum. At angular distance
\(h\in[0,\pi]\) from the center,
\(|\cos h-1/2|\ge |h-\pi/3|/\pi\) by the sine product formula.
The normalized measure within score distance \(s\) of the threshold
is at most \(2s\). Thus a symmetric difference of measure \(u\)
costs at least \(\int_0^{u/2}(u-2s)\,ds=u^2/4\).
The three differences sum to \(2\alpha\). Consequently
\[
 \tfrac13\int\chi\alpha^2\,d\nu\le
 M\sum_j(c-\operatorname{Re}(\bar q_j V_j))
 =3M(c-|P|),\qquad \int\chi\alpha^2\,d\nu\le10^{11}D.        \tag{3}
\]
Truncating at \(t=H\) and using \(\int t^{-1/2}d\nu<2\) yields
\(d\le(2e^{11.5H}10^{11}D)^{1/2}+e^{-H}\).
Take \(H=\log(2/d)\) for the first bound of (2) when \(d>0\).

## Quadratic control on the Gaussian tail

Keep this same tripod, write \(f=1_A-1_T\) as a label vector,
and split at \(H=360\). Set
\(I=\int_{t\le H}\min(1,\sqrt t)\alpha^2\,d\nu\) and
\(J=\int_{t>H}\alpha^2\,d\nu\). By (3), \(I\le10^{11}e^{4140}D\).

For a point of sector \(i\) assigned instead to \(j\), let \(n\)
be the unit normal across their common interface pointing into \(i\)
and \(w\) the unit vector along its ray. Sector \(i\) is
\(\{y_n\ge0,\ y_w\ge-y_n/\sqrt3\}\). Reflecting the Gaussian
integral across the interface gives a nonnegative difference of
the two tripod scores. Restrict its integral in sector \(i\) to
\(y_n\ge rx_n,\ y_w\ge-rx_n/\sqrt3\). Since \(x_w\ge-x_n/\sqrt3\)
and the two coordinates are independent, this gives the lower bound
\[
 \tfrac12\left(\Phi(2rx_n/\sqrt{1-r^2})-\tfrac12\right)
 \ge \tfrac1{10}\min(1,x_n)
\]
by concavity on the positive half-line, with \(\Phi\) the standard
normal distribution function. On a circle at most \(\alpha/2\)
of its mass lies within angular distance \(\pi\alpha/6\) of the
three rays. For the other mismatches on \(t>H\),
\(x_n\ge\sqrt{2t}\sin(\pi\alpha/6)\ge\alpha/3\).
Thus the linear part \(-2\langle f,T_r1_T\rangle\) of \(D\)
is at least \(J/100\).

By positive semidefiniteness the quadratic term
\(\langle f,T_rf\rangle\) is at most twice the sum of its restrictions
to the core and tail. The Mehler kernel relative to product Gaussian
measure is at most \(7e^{(23/48)(t+s)}\) by \(2\sqrt{ts}\le t+s\).
On each slice \(\int |f|\,d\sigma=\sqrt2\,\alpha\).
Cauchy–Schwarz therefore bounds the quadratic term by
\[
 28\left(26 I+24 e^{-H/24}J\right),
\]
using \(\int_0^\infty e^{-t/24}/\min(1,\sqrt t)\,dt\le26\).
It follows that \(J/200\le D+728I\).
Finally \(d^2\le3(I+J)\) by weighted Cauchy–Schwarz.
These estimates imply the second bound of (2).

## Replay

[Directed endpoint and cutoff checker](check_three_cell_d900_inner_0920.py)
· [Common steps, schedule and prices](three_cell_d900_inner_0920.json)
· [SC92 curvature and row checks](check_three_cell_d900_signed_band_0920.py)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_inner_0920.py --workers 5
~~~
